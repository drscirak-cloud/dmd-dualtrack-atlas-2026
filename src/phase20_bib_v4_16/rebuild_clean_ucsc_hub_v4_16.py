#!/usr/bin/env python3
"""Rebuild clean, legally consistent v4.16 UCSC Track Hub (ucsc_v4_16):
- Recompiles BOTH bigBed tracks via native bedToBigBed so embedded AutoSql matches external .as files:
  1. dmd_v4_16_coding_33174_saturation.bb (0/33,174 REVEL, 24,451 ESM1b P11532 LLR, 5,192 masked ddG,
     0/27 construct leaks at Cys10/Cys188/Arg2937).
  2. dmd_v4_high_splice_all_locus.bb (6,228 hits >=0.20, embedded v4.16 AutoSql stating exact two-tier
     screening scope: 6.73M screened +/-50 bp; 78,530 rescored +/-500 bp; removing overstated '(complete)').
- Mirrors ucsc_v4_16/ identically into web_portal/public/ucsc_v4_16/ and publication_v4_16/ucsc_v4_16/.
- Verifies embedded AutoSql parity via bigBedInfo -as, round-trip counts via bigBedToBed, native
  `hubCheck ucsc_v4_16/hub.txt` (exit 0, zero stderr), and 17/17 trackDb.txt setting keys against
  live official UCSC trackDbHub.html (archived in hubCheck_v4_16.log).
"""
from __future__ import annotations

import csv
import datetime as dt
import gzip
import hashlib
import json
import os
import re
import shutil
import struct
import subprocess
import tempfile
from pathlib import Path

TRACKDB_SPEC_URL = "https://genome.ucsc.edu/goldenPath/help/trackDb/trackDbHub.html"

MASKED_POS_1BASED: set[int] = {
    33211283, 33211284, 33211285,  # Cys10 (1DXX C10S; 9D58 starts at Tyr11)
    32809578, 32809579, 32809580,  # Cys188 (1DXX & 9D58 C188S)
    31478232, 31478233, 31478234,  # Arg2937 (9EC1 Gln2937 major allele)
}
MASKED_POS_0BASED: set[int] = {p - 1 for p in MASKED_POS_1BASED}
CHRX_SIZE = 156040895

AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}


def resolve_root() -> Path:
    here = Path(__file__).resolve().parent
    for cand in (here.parent.parent, here.parent, Path.cwd()):
        if (cand / "publication_v4_15").exists() or (cand / "web_portal").exists():
            return cand
    return here.parent.parent


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_bigbed_embedded_autosql(bb_path: Path) -> str:
    """Read the uncompressed null-terminated AutoSql schema directly from a UCSC bigBed header."""
    with bb_path.open("rb") as f:
        hdr = f.read(64)
        magic = struct.unpack("<I", hdr[0:4])[0]
        assert magic == 0x8789F2EB, f"Unexpected bigBed magic in {bb_path.name}: {hex(magic)}"
        as_offset = struct.unpack("<Q", hdr[36:44])[0]
        assert as_offset > 0, f"No embedded AutoSql in {bb_path.name}"
        f.seek(as_offset)
        raw = f.read(16384)
        nul = raw.find(b"\x00")
        return (raw[:nul] if nul >= 0 else raw).decode("utf-8", errors="replace")


def find_ucsc_tool(root: Path, tool: str) -> str:
    env_dir = os.environ.get("UCSC_TOOLS_DIR")
    if env_dir and (Path(env_dir) / tool).exists():
        return str(Path(env_dir) / tool)
    local = root / "tools" / "ucsc_arm64" / tool
    if local.exists():
        return str(local)
    which = shutil.which(tool)
    if which:
        return which
    raise FileNotFoundError(f"UCSC Kent binary {tool!r} not found in UCSC_TOOLS_DIR, tools/ucsc_arm64, or PATH.")


def run_ucsc(root: Path, tool: str, args: list[str], check: bool = True) -> subprocess.CompletedProcess[str]:
    env = os.environ.copy()
    extra_dyld = os.environ.get("UCSC_DYLD_LIBRARY_PATH")
    if extra_dyld and Path(extra_dyld).exists():
        env["DYLD_LIBRARY_PATH"] = extra_dyld
    return subprocess.run([find_ucsc_tool(root, tool), *args], env=env, capture_output=True, text=True, check=check)


def load_esm1b(path: Path) -> dict[tuple[int, str, str], float]:
    out: dict[tuple[int, str, str], float] = {}
    with path.open("r", encoding="utf-8") as f:
        r = csv.reader(f)
        hdr = next(r)
        cols = [(int(h.strip().split()[1]), h.strip().split()[0]) for h in hdr[1:]]
        for row in r:
            alt_aa = row[0].strip()
            for idx, val in enumerate(row[1:]):
                pos, wt_aa = cols[idx]
                out[(pos, wt_aa, alt_aa)] = float(val)
    return out


def lookup_esm1b_from_name(name_field: str, esm: dict[tuple[int, str, str], float]) -> str:
    m = re.search(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\b", name_field)
    if not m:
        return "NA"
    wt3, pos_s, alt3 = m.groups()
    if wt3 not in AA3_TO_1 or alt3 not in AA3_TO_1:
        return "NA"
    val = esm.get((int(pos_s), AA3_TO_1[wt3], AA3_TO_1[alt3]))
    return f"{val:.3f}" if val is not None else "NA"


def main() -> None:
    root = resolve_root()
    ucsc_src = root / "publication_v4_15" / "ucsc_v4_15"
    assert ucsc_src.exists(), f"Missing source hub: {ucsc_src}"
    ucsc_web = root / "web_portal" / "public" / "ucsc_v4_16"
    ucsc_pub = root / "publication_v4_16" / "ucsc_v4_16"
    rep413 = root / "publication_v4_16" / "repaired_data"
    esm_csv = root / "tables" / "v4_8_extensions" / "ESM1b_P11532_LLR.csv"

    now_utc = dt.datetime.now(dt.timezone.utc)
    now_mez = now_utc + dt.timedelta(hours=1)
    ts_utc = now_utc.strftime("%Y-%m-%dT%H:%M:%SZ")
    ts_mez = now_mez.strftime("%Y-%m-%dT%H:%M:%S+01:00 (MEZ)")

    rep413.mkdir(parents=True, exist_ok=True)
    for dst in (ucsc_web, ucsc_pub):
        if dst.exists():
            shutil.rmtree(dst)
        (dst / "hg38").mkdir(parents=True, exist_ok=True)

    print(f"[UCSC v4.16] Source hub: {ucsc_src}")
    esm = load_esm1b(esm_csv)

    shutil.copy2(ucsc_src / "genomes.txt", ucsc_web / "genomes.txt")
    copy_hg38 = [
        "dmd_v4_openspliceai_altA.bw",
        "dmd_v4_openspliceai_altC.bw",
        "dmd_v4_openspliceai_altG.bw",
        "dmd_v4_openspliceai_altT.bw",
        "dmd_v4_openspliceai_maxdelta_2p24mb.bw",
        "dmd_v4_phylop100way.bw",
        "dmd_v4_15_thermompnn_pdb_maxddg.bw",
    ]
    for fn in copy_hg38:
        dst_fn = fn.replace("dmd_v4_15_", "dmd_v4_16_")
        shutil.copy2(ucsc_src / "hg38" / fn, ucsc_web / "hg38" / dst_fn)

    # 1. Clean v4.16 High-Splice AutoSql (removes overstated '(complete)' and embeds exact v4.16 SQL into .bb!)
    as_hs_v413_text = """table dmdV416HighSpliceAllLocus
"DMD v4.16 locus-wide OpenSpliceAI MANE 10kb SNVs with maxDelta >= 0.20 (6.73M screened +/-50 bp; 78,530 rescored +/-500 bp; 6,228 hits)"
    (
    string chrom;          "Reference sequence chromosome"
    uint   chromStart;     "Start position in chromosome (0-based)"
    uint   chromEnd;       "End position in chromosome (1-based)"
    string name;           "Variant identifier"
    uint   score;          "maxDelta x 1000"
    char[1] strand;        "Strand (- for DMD)"
    uint   thickStart;     "Thick start"
    uint   thickEnd;       "Thick end"
    uint   reserved;       "RGB color by maxDelta severity"
    string refBase;        "GRCh38 plus-strand reference base"
    string altBase;        "GRCh38 plus-strand alternate base"
    string region;         "Canonical exon or intron"
    string maxDelta;       "OpenSpliceAI MANE 10kb maxDelta (+/-500 bp rescore)"
    string acceptorDelta;  "Acceptor gain and loss deltas (offset bp)"
    string donorDelta;     "Donor gain and loss deltas (offset bp)"
    string cdnaHGVS;       "NM_004006.3 cDNA HGVS if coding"
    string proteinHGVS;    "NP_003997.2 protein HGVS if coding"
    string clinvarSig;     "ClinVar GRCh38 clinical significance"
    string gnomadAF;       "gnomAD v4.1 joint allele frequency and XY hemizygote count (CC0 1.0)"
    string phyloP100way;   "UCSC hg38 phyloP100way score"
    string regionClass;    "Region class: CDS, UTR, canonical +-1/2, flank 3-50, intronic 51-100, deep >100 bp, outside MANE"
    )
"""
    as_hs_v413 = ucsc_web / "hg38" / "dmd_v4_high_splice_all_locus.as"
    as_hs_v413.write_text(as_hs_v413_text, encoding="utf-8")

    # 2. Clean v4.16 Coding AutoSql (REVEL excluded, accurate construct masking & ESM1b attribution)
    as_cod_v413_text = """table dmdV416Coding33174Saturation
"DMD v4.16 construct-masked coding saturation mutagenesis (all 33,174 NM_004006.3 CDS SNVs; REVEL excluded, ESM1b included)"
    (
    string chrom;          "Reference sequence chromosome"
    uint   chromStart;     "Start position in chromosome (0-based)"
    uint   chromEnd;       "End position in chromosome (1-based)"
    string name;           "cDNA and protein HGVS"
    uint   score;          "Display priority score (0-1000)"
    char[1] strand;        "Strand (- for DMD)"
    uint   thickStart;     "Thick start"
    uint   thickEnd;       "Thick end"
    uint   reserved;       "RGB color by mechanism and severity"
    string refBase;        "GRCh38 plus-strand reference base"
    string altBase;        "GRCh38 plus-strand alternate base"
    string exonLabel;      "Canonical NM_004006.3 exon"
    string consequence;    "Translational consequence"
    string openSpliceAI;   "OpenSpliceAI MANE 10kb maxDelta (+/-500 bp search radius)"
    string alphaMissense;  "Canonical ENST00000357033 AlphaMissense score (CC-BY-4.0)"
    string esm1bLLR;       "Unsupervised ESM1b P11532 log-likelihood ratio (Brandes et al. 2023)"
    string thermoMPNNddG;  "Construct-masked experimental-PDB ThermoMPNN ddG (kcal/mol)"
    string pdbAnchor;      "Experimental PDB anchor ID (6 PDBs / 782 residues; Cys10/Cys188/Arg2937 masked)"
    string zn2Cys4Ligand;  "8YT8 ZZ-domain Zn2+ Cys4 ligand site"
    string gnomadAF;       "gnomAD v4.1 joint AF and XY count (CC0 1.0)"
    string clinvarSig;     "ClinVar GRCh38 clinical significance (Public Domain)"
    )
"""
    as_cod_v413 = ucsc_web / "hg38" / "dmd_v4_16_coding_33174_saturation.as"
    as_cod_v413.write_text(as_cod_v413_text, encoding="utf-8")

    src_cod_bb = ucsc_src / "hg38" / "dmd_v4_15_coding_33174_saturation.bb"
    src_hs_bb = ucsc_src / "hg38" / "dmd_v4_high_splice_all_locus.bb"

    with tempfile.TemporaryDirectory() as tmpd:
        tmp = Path(tmpd)
        chrom_sizes = tmp / "hg38.chrom.sizes"
        chrom_sizes.write_text(f"chrX\t{CHRX_SIZE}\n", encoding="utf-8")

        # Recompile coding bigBed with v4.16 AutoSql
        bed_in = tmp / "coding_src.bed"
        run_ucsc(root, "bigBedToBed", [str(src_cod_bb), str(bed_in)])
        out_lines = []
        n_esm_scored = 0
        n_ddg = 0
        for line in bed_in.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            cols = line.split("\t")
            assert len(cols) == 21
            start0 = int(cols[1])
            esm_str = lookup_esm1b_from_name(cols[3], esm)
            cols[15] = esm_str
            if esm_str != "NA":
                n_esm_scored += 1
            if start0 in MASKED_POS_0BASED:
                cols[16] = "NA"
                cols[17] = "NA"
            if cols[16] != "NA":
                n_ddg += 1
            out_lines.append("\t".join(cols))

        assert len(out_lines) == 33174 and n_ddg == 5192 and n_esm_scored == 24451
        bed_v413 = tmp / "coding_v413.bed"
        bed_v413.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
        bb_cod_out = ucsc_web / "hg38" / "dmd_v4_16_coding_33174_saturation.bb"
        run_ucsc(root, "bedToBigBed", ["-tab", f"-as={as_cod_v413}", "-type=bed9+12", str(bed_v413), str(chrom_sizes), str(bb_cod_out)])

        # Round-trip check + embedded AutoSql parity
        bed_chk = tmp / "coding_v413_chk.bed"
        run_ucsc(root, "bigBedToBed", [str(bb_cod_out), str(bed_chk)])
        chk_rows = [ln.split("\t") for ln in bed_chk.read_text(encoding="utf-8").splitlines() if ln.strip()]
        assert len(chk_rows) == 33174
        assert sum(1 for c in chk_rows if int(c[1]) in MASKED_POS_0BASED and (c[16] != "NA" or c[17] != "NA")) == 0
        assert sum(1 for c in chk_rows if c[16] != "NA") == 5192
        assert sum(1 for c in chk_rows if c[15] != "NA") == 24451
        cod_as_embedded = read_bigbed_embedded_autosql(bb_cod_out)
        assert "table dmdV416Coding33174Saturation" in cod_as_embedded and "REVEL excluded" in cod_as_embedded
        assert cod_as_embedded.strip() == as_cod_v413_text.strip(), "Coding embedded AutoSql != external .as!"
        print(f"[PASS] Rebuilt & verified {bb_cod_out.name} ({bb_cod_out.stat().st_size:,} B): embedded v4.16 AutoSql matches .as 1:1, 0 REVEL, 24,451 ESM1b, 5,192 masked ddG!")

        # Recompile high-splice bigBed with exact v4.16 AutoSql (eliminating stale v4.1 & '(complete)')!
        hs_bed_in = tmp / "high_splice_src.bed"
        run_ucsc(root, "bigBedToBed", [str(src_hs_bb), str(hs_bed_in)])
        hs_lines = [ln for ln in hs_bed_in.read_text(encoding="utf-8").splitlines() if ln.strip()]
        assert len(hs_lines) == 6228, f"Expected 6,228 high-splice rows, got {len(hs_lines)}"
        assert all(len(ln.split("\t")) == 21 for ln in hs_lines)
        hs_bed_sorted = tmp / "high_splice_v413.bed"
        hs_lines_sorted = sorted(hs_lines, key=lambda ln: (ln.split("\t")[0], int(ln.split("\t")[1]), int(ln.split("\t")[2])))
        hs_bed_sorted.write_text("\n".join(hs_lines_sorted) + "\n", encoding="utf-8")
        bb_hs_out = ucsc_web / "hg38" / "dmd_v4_high_splice_all_locus.bb"
        run_ucsc(root, "bedToBigBed", ["-tab", f"-as={as_hs_v413}", "-type=bed9+12", str(hs_bed_sorted), str(chrom_sizes), str(bb_hs_out)])

        hs_chk = tmp / "high_splice_chk.bed"
        run_ucsc(root, "bigBedToBed", [str(bb_hs_out), str(hs_chk)])
        hs_chk_rows = [ln for ln in hs_chk.read_text(encoding="utf-8").splitlines() if ln.strip()]
        assert len(hs_chk_rows) == 6228
        hs_as_embedded = read_bigbed_embedded_autosql(bb_hs_out)
        assert "table dmdV416HighSpliceAllLocus" in hs_as_embedded
        assert "6.73M screened +/-50 bp; 78,530 rescored +/-500 bp" in hs_as_embedded
        assert "(complete)" not in hs_as_embedded and "dmdV41HighSpliceAllLocus" not in hs_as_embedded
        assert hs_as_embedded.strip() == as_hs_v413_text.strip(), "High-splice embedded AutoSql != external .as!"
        print(f"[PASS] Rebuilt & verified {bb_hs_out.name} ({bb_hs_out.stat().st_size:,} B): 6,228 rows, embedded v4.16 AutoSql matches external .as 1:1 (no '(complete)')!")

    long_label = "DMD Mechanism-Based Saturation Atlas v4.16 (6,725,799 SNVs, OpenSpliceAI MANE 10kb, AlphaMissense, ESM1b, masked ThermoMPNN, gnomAD v4.1 CC0)"
    (ucsc_web / "hub.txt").write_text(
        "hub DMD_Saturation_Atlas_v4_16\n"
        "shortLabel DMD Saturation v4.16\n"
        f"longLabel {long_label}\n"
        "genomesFile genomes.txt\n"
        "email sebahattin.cirak@uni-ulm.de\n"
        "descriptionUrl hg38/dmd_v4_16_hub.html\n",
        encoding="utf-8",
    )

    tdb_src = (ucsc_src / "hg38" / "trackDb.txt").read_text(encoding="utf-8")
    tdb_v413 = (
        tdb_src
        .replace("dmdSatV415", "dmdSatV416")
        .replace("dmdSatV414", "dmdSatV416")
        .replace("DMD Saturation v4.15", "DMD Saturation v4.16")
        .replace("DMD Saturation v4.14", "DMD Saturation v4.16")
        .replace("Atlas v4.15", "Atlas v4.16")
        .replace("Atlas v4.14", "Atlas v4.16")
        .replace("v4.15", "v4.16")
        .replace("html dmd_v4_15_hub", "html dmd_v4_16_hub")
        .replace("dmd_v4_15_coding_33174_saturation.bb", "dmd_v4_16_coding_33174_saturation.bb")
        .replace("dmd_v4_15_thermompnn_pdb_maxddg.bw", "dmd_v4_16_thermompnn_pdb_maxddg.bw")
    )
    for stale_tok in ("v4_15", "v4.15", "V415", "v4_14", "v4.14", "V414", "V413", "REVEL,"):
        assert stale_tok not in tdb_v413, f"Stale token {stale_tok!r} in trackDb.txt!"
    (ucsc_web / "hg38" / "trackDb.txt").write_text(tdb_v413, encoding="utf-8")

    # Compute exact coding ClinVar SNV count directly from cds_33174 (verified 6,251)
    with gzip.open(rep413 / "cds_33174_original_v4_16_CC_BY_NC.json.gz", "rt", encoding="utf-8") as fh:
        cds_meta = json.load(fh)
    i_cln = cds_meta["cols"].index("clnsig")
    n_cln_coding = sum(1 for r in cds_meta["rows"] if r[i_cln])
    assert n_cln_coding == 6_251, f"Unexpected coding ClinVar count: {n_cln_coding}"

    (ucsc_web / "hg38" / "dmd_v4_16_hub.html").write_text(
        "<!doctype html><html lang='en'><head><meta charset='utf-8'><title>DMD Full-Locus Saturation Atlas v4.16</title></head><body>\n"  # noqa: S608
        "<h2>DMD Mechanism-Based Saturation Mutagenesis Atlas (v4.16, GRCh38, NM_004006.3)</h2>\n"
        "<p>Complete 6,725,799-SNV GRCh38 locus span (chrX:31,097,677-33,339,609, minus strand: 2,092,328 bp MANE Select ENST00000357033.9, "
        "128,060 bp 5'-upstream flank, and 21,545 bp 3'-downstream flank). Includes OpenSpliceAI MANE-10kb splicing tracks "
        "(6,725,799 SNVs screened at +/-50 bp search radius; 78,530 distinct SNVs rescored at +/-500 bp; 6,228 hits >= 0.20 and 2,484 >= 0.50), "
        "allele-specific coding saturation bigBed across all 33,174 NM_004006.3 CDS SNVs integrating canonical ENST00000357033 AlphaMissense (24,447), "
        "unsupervised ESM1b P11532 LLR (24,451: 24,442 missense + 9 start-loss SNVs; Brandes et al., 2023), construct-masked experimental-PDB ThermoMPNN ddG (5,192 missense SNVs across "
        "6 experimental PDB structures / 782 human residues: 9D58 [+2 auth offset, starts at Tyr11 c.31/Ex 1-Ex 2, C188S masked], 1DXX [0 offset, C10S and C188S masked], "
        "3UUN [0 offset], 9EC1 [-2929 offset, Arg2937/Gln2937 masked], 1EG4 [-3000 offset], and murine 8YT8 [-7 offset, 0/331 human sequence differences]), "
        f"gnomAD v4.1 joint AF/XY counts (382,162 locus-wide SNVs; 5,534 coding SNVs), ClinVar (2026-11-22; 9,039 locus-wide valid A/C/G/T SNVs; {n_cln_coding:,} coding SNVs), "
        "and vertebrate phyloP100way. Non-commercial REVEL scores are intentionally excluded from this hub and can be retrieved separately via "
        "the MIT-licensed script <code>fetch_revel_enst00000357033_v4_16.py</code>.</p>\n"
        "<h3>Component Licensing (Table S16)</h3>\n"
        "<ul>\n"
        "<li><strong>Original hub configuration and derived structural/splicing outputs:</strong> CC-BY-NC-4.0</li>\n"
        "<li><strong>gnomAD v4.1 primary exome/genome allele frequencies and XY counts:</strong> CC0 1.0 Public Domain Dedication (Broad Institute)</li>\n"
        "<li><strong>AlphaMissense canonical scores:</strong> CC-BY-4.0 (Google DeepMind)</li>\n"
        "<li><strong>ESM1b P11532 log-likelihood ratios:</strong> MIT License (repository code); precomputed score license not separately specified in upstream repository (Brandes et al., 2023)</li>\n"
        "<li><strong>ClinVar and UCSC phyloP100way:</strong> Public Domain</li>\n"
        "<li><strong>Upstream software licenses (not redistributed in hub binaries):</strong> OpenSpliceAI (GPL-3.0), Pangolin (GPL-3.0), Illumina SpliceAI (PolyForm Strict 1.0.0 source / CC BY-NC 4.0 models), ThermoMPNN (MIT)</li>\n"
        "</ul>\n"
        "<p><strong>Authors &amp; Contact:</strong> Sebahattin Cirak, MD (ORCID: 0009-0001-1011-2618), Uğur Akpulat, PhD, Özkan Özdemir, PhD, "
        "Daniel Bamborschke, MD, Uluç Yiş, MD, Slavica Ostojić, MD, PhD, Holger Thiele, MD, and Susanne Motameny, PhD. "
        "Correspondence: Sebahattin Cirak, MD, Division of Pediatric Neurology, Metabolics, and Social Pediatrics, "
        "Department of Pediatrics and Adolescent Medicine, Ulm University Medical Center, Ulm University, Frauensteige 10, 89075 Ulm, Germany; "
        "German Center for Child and Adolescent Health (DZKJ), Partner Site Ulm, Germany. "
        "Funding: BMBF grant 01GL2407A (DZKJ Partner Site Ulm); DFG CI 218/1-1, CI 218/5-1, and WGGC 407493903. "
        "Email: sebahattin.cirak@uni-ulm.de.</p>\n"
        "</body></html>\n",
        encoding="utf-8",
    )

    hc = run_ucsc(root, "hubCheck", [str(ucsc_web / "hub.txt")], check=False)
    if hc.returncode != 0 or hc.stdout.strip() != "" or hc.stderr.strip() != "":
        raise RuntimeError(f"Native hubCheck failed!\nrc={hc.returncode}\nstdout={hc.stdout}\nstderr={hc.stderr}")

    with tempfile.TemporaryDirectory() as spec_tmp:
        spec_file = Path(spec_tmp) / "trackDbHub.html"
        subprocess.run(["curl", "-fsSL", "--max-time", "30", "-o", str(spec_file), TRACKDB_SPEC_URL], check=True)
        spec_bytes = spec_file.read_bytes()
        spec_sha = hashlib.sha256(spec_bytes).hexdigest()
        spec_html = spec_bytes.decode("utf-8", errors="ignore")
        assert "trackDb" in spec_html and len(spec_bytes) > 50_000
        spec_words: set[str] = set()
        for cls_str in re.findall(r'\bclass=["\']([^"\']+)["\']', spec_html):
            spec_words.update(cls_str.split())
        spec_words.update(re.findall(r"<code[^>]*>([A-Za-z][A-Za-z0-9_]+)</code>", spec_html))
        spec_words.update(re.findall(r'id=["\']([A-Za-z][A-Za-z0-9_]+)["\']', spec_html))

        used_keys = sorted({
            ln.strip().split()[0]
            for ln in tdb_v413.splitlines()
            if ln.strip() and not ln.strip().startswith("#")
        })
        missing_keys = [k for k in used_keys if k not in spec_words]
        if missing_keys:
            raise RuntimeError(f"trackDb.txt keys missing from official UCSC trackDbHub.html spec: {missing_keys}")

    hc_log = (
        f"hubCheck_utc: {ts_utc}\n"
        f"hubCheck_local: {ts_mez}\n"
        f"native_hubCheck_command: hubCheck ucsc_v4_16/hub.txt\n"
        f"native_hubCheck_exit_code: {hc.returncode}\n"
        f"native_hubCheck_stdout: (clean - 0 errors)\n"
        f"native_hubCheck_stderr: (clean - 0 warnings)\n"
        f"bigBed_embedded_autoSql_verified: BOTH dmd_v4_16_coding_33174_saturation.bb (dmdV416Coding33174Saturation) AND dmd_v4_high_splice_all_locus.bb (dmdV416HighSpliceAllLocus) recompiled via native bedToBigBed and verified 1:1 against external .as via binary header asOffset\n"
        f"trackDb_spec_source: {TRACKDB_SPEC_URL}\n"
        f"trackDb_spec_bytes: {len(spec_bytes)}\n"
        f"trackDb_spec_sha256: {spec_sha}\n"
        f"trackDb_keys_verified ({len(used_keys)}/{len(used_keys)} present in official spec): {', '.join(used_keys)}\n"
        f"note: Native hubCheck verified hub structure, genomes.txt, trackDb.txt, HTML, and all 9 bigBed/bigWig binaries with exit 0 and zero stderr; every trackDb setting key was additionally verified against the live official UCSC trackDbHub.html specification.\n"
    )
    (ucsc_web / "hubCheck_v4_16.log").write_text(hc_log, encoding="utf-8")
    (rep413 / "hubCheck_v4_16.log").write_text(hc_log, encoding="utf-8")
    shutil.copytree(ucsc_web, ucsc_pub, dirs_exist_ok=True)

    prov_path = rep413 / "PROVENANCE_v4_16.json"
    if prov_path.exists():
        prov = json.loads(prov_path.read_text(encoding="utf-8"))
        prov["repaired_data_sha256"]["hubCheck_v4_16.log"] = sha256_file(rep413 / "hubCheck_v4_16.log")
        prov["ucsc_v4_16_sha256"] = {
            str(p.relative_to(ucsc_pub)): sha256_file(p)
            for p in sorted(ucsc_pub.rglob("*"))
            if p.is_file() and p.name != ".DS_Store"
        }
        prov_path.write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")

    print(f"[PASS] Native hubCheck Exit 0 + {len(used_keys)}/{len(used_keys)} live trackDbHub.html keys + BOTH bigBed AutoSql schemas verified; ucsc_v4_16 mirrored to web_portal and publication_v4_16!")


if __name__ == "__main__":
    main()
