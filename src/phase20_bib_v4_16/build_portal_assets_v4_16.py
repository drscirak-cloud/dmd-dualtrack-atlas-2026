#!/usr/bin/env python3
"""Build 100% REVEL-free v4.16 Web Portal assets, clean dataset JSON, manifest_v4_16.json, downloads/, and npm build."""
from __future__ import annotations

import datetime as dt
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PUB = ROOT / "publication_v4_16"
PORTAL = ROOT / "web_portal"
PUBLIC = PORTAL / "public"
ATLAS_DIR = PUBLIC / "web_v4_atlas"
DL_DIR = PUBLIC / "downloads"
DIST_DIR = PORTAL / "dist"

EXACT_AM_N48_MWU_P = 1.7755446831799425e-07

GERMAN_TIER_MAP = {
    "Benigne_Vergleichskontrolle_Populationsfrequenz_BA1_BS1": "Benign control (population frequency BA1/BS1)",
    "Engerer_Protein_Kandidat_mit_Experimenteller_Protein_und_Zn2_Evidenz": "Narrow protein candidate (experimental protein & Zn2+ evidence)",
    "Engerer_Protein_Kandidat_mit_Experimenteller_RNA_und_Biophysik": "Narrow protein candidate (experimental RNA & biophysics)",
    "Engerer_Protein_Kandidat_mit_IHC_Evidenz_ohne_Muskel_RNA": "Narrow protein candidate (IHC evidence, no muscle RNA)",
    "Engerer_Protein_Kandidat_nur_Klinisch_Genetisch_ohne_RNA_oder_Biophysik": "Narrow protein candidate (clinical genetics only)",
    "Exonrand_Donor_Minus1G_mit_Preprint_Minigen_Gemischtem_Produkt": "Exon-end -1G donor (preprint minigene mixed product)",
    "Exonrand_Donor_Minus1G_nur_InSilico_Spleissvorhersage": "Exon-end -1G donor (in silico splice prediction)",
    "Experimentell_belegter_Spleissdefekt (Track2_RNA_Prueffall)": "Experimentally documented splice defect (Track 2 RNA reference)",
}


def remove_stale_portal_repo_files() -> None:
    for stale in [PORTAL / "DEPLOY_GUIDE.md", PORTAL / ".github"]:
        if stale.is_dir():
            shutil.rmtree(stale)
            print(f"[CLEAN] Removed stale nested directory {stale}")
        elif stale.exists():
            stale.unlink()
            print(f"[CLEAN] Removed stale file {stale}")


def clean_portal_dataset_json() -> None:
    ds_path = PORTAL / "src" / "data" / "dmd_v3_2_5_dataset.json"
    d = json.loads(ds_path.read_text(encoding="utf-8"))

    now_utc = dt.datetime.now(dt.timezone.utc)
    now_mez = now_utc.astimezone(dt.timezone(dt.timedelta(hours=1)))
    d["metadata"]["protocolVersion"] = "v4.16"
    d["metadata"]["builtAtUtc"] = now_utc.strftime("%Y-%m-%dT%H:%M:%SZ")
    d["metadata"]["builtAtLocal"] = now_mez.strftime("%Y-%m-%dT%H:%M:%S+01:00 (MEZ)")
    # Remove stale v4.0 UCSC hash map (superseded by ucsc_v4_16 + PROVENANCE_v4_16.json)
    d["metadata"].pop("ucscCompiledBinariesSha256", None)

    # 1. Strip EVERY per-variant REVEL score & translate German curatedTier strings
    for m in d["missense"]:
        m.pop("revel", None)
        tier = m.get("curatedTier", "")
        if tier in GERMAN_TIER_MAP:
            m["curatedTier"] = GERMAN_TIER_MAP[tier]

    # 2. Remove REVEL rows from benchmark and paired tables & fix exact MWU p-value (0.0 -> 1.7755446831799425e-07)
    d["missenseBenchmarks"] = [
        b for b in d["missenseBenchmarks"] if "revel" not in str(b.get("method", "")).lower()
    ]
    for b in d["missenseBenchmarks"]:
        if b.get("subset") == "Narrow_Protein_ExpPDB_Excl_c1310CG_48" and "AlphaMissense" in str(b.get("method", "")):
            b["mwu_p_one_sided"] = EXACT_AM_N48_MWU_P
        assert float(b["mwu_p_one_sided"]) > 0.0, f"Zero MWU p-value remains in {b}!"

    d["missensePairedAuc"] = [
        p for p in d["missensePairedAuc"] if "revel" not in str(p.get("comparison", "")).lower()
    ]

    # 3. Null out banned n<=6 bootstrap CIs on edystrophin_annotated_primary_LOJO
    for row in d["investigation2Summary"]:
        if int(row.get("n_junctions", 0)) <= 6:
            row["CI95_B_minus_C1"] = None
            row["CI95_B_minus_Cfull"] = None
            row["CI95_A_minus_C1"] = None

    # 4. Clean stale phrasing & REVEL string in pdbModules
    for pm in d.get("pdbModules", []):
        if pm.get("id") == "M_ABD1_9D58_1DXX":
            pm["finding"] = "Perfect rank separation (AUC 1.0000 for ThermoMPNN and AlphaMissense)"
        if pm.get("id") == "M_SR24_9EC1":
            pm["finding"] = (
                "Major allele Gln2937 (gnomAD AF 0.923; RefSeq carries rare Arg2937) is construct-masked across all v4.16 saturation-atlas JSON, bigBed, and bigWig outputs and excluded from clean Narrow-47."
            )
        if pm.get("id") == "Exon44_WTFlank_QC_Hotspot":
            pm["finding"] = str(pm.get("finding", "")).replace("Option B", "Relaxed-flank QC")

    ds_path.write_text(json.dumps(d, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(
        f"[OK] Cleaned {ds_path.name}: v4.16, synced builtAtUtc/builtAtLocal, removed stale ucscCompiledBinariesSha256, "
        f"0 revel keys across {len(d['missense'])} missense rows, fixed AlphaMissense n=48 MWU p={EXACT_AM_N48_MWU_P:.6e}, "
        f"{len(d['missenseBenchmarks'])} open bench rows, {len(d['missensePairedAuc'])} open paired rows."
    )


def rebuild_portal_cds_and_manifest() -> None:
    # Remove stale v4_15 / v4_14 / v4_13 / v4_12 / v4_11 / v4_10 artifacts from web_portal/public/
    for stale in [
        PUBLIC / "ucsc_v4_15",
        PUBLIC / "ucsc_v4_14",
        PUBLIC / "ucsc_v4_13",
        PUBLIC / "ucsc_v4_12",
        PUBLIC / "ucsc_v4_11",
        ATLAS_DIR / "manifest_v4_15.json",
        ATLAS_DIR / "manifest_v4_14.json",
        ATLAS_DIR / "manifest_v4_13.json",
        ATLAS_DIR / "manifest_v4_12.json",
        ATLAS_DIR / "manifest_v4_11.json",
        ATLAS_DIR / "manifest_v4_10.json",
        ATLAS_DIR / "curated_noncoding_alleles_v4_15.json",
    ]:
        if stale.is_dir():
            shutil.rmtree(stale)
            print(f"[CLEAN] Removed stale directory {stale}")
        elif stale.exists():
            stale.unlink()
            print(f"[CLEAN] Removed stale file {stale}")

    # Rebuild REVEL-free cds_33174.json.gz with gnomAD CC0 overlay
    cds_src = PUB / "repaired_data" / "cds_33174_original_v4_16_CC_BY_NC.json.gz"
    gnomad_src = PUB / "repaired_data" / "gnomad_v4_1_dmd_cds_overlay_v4_16_CC0.tsv.gz"
    with gzip.open(cds_src, "rt", encoding="utf-8") as fh:
        cds_obj = json.load(fh)
    cols = list(cds_obj["cols"])
    assert "revel" not in [c.lower() for c in cols], f"REVEL column leaked into {cds_src}!"

    gnomad_map: dict[tuple[int, str, str], tuple[float | None, int | None]] = {}
    with gzip.open(gnomad_src, "rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        i_p = hdr.index("pos")
        i_r = hdr.index("ref")
        i_a = hdr.index("alt")
        i_af = hdr.index("gnomad_af") if "gnomad_af" in hdr else hdr.index("af")
        i_hm = hdr.index("gnomad_hemi") if "gnomad_hemi" in hdr else (hdr.index("nhomalt_or_hemi") if "nhomalt_or_hemi" in hdr else -1)
        for ln in fh:
            parts = ln.rstrip("\n").split("\t")
            if len(parts) <= max(i_p, i_r, i_a, i_af):
                continue
            af_s = parts[i_af].strip()
            hm_s = parts[i_hm].strip() if i_hm >= 0 and i_hm < len(parts) else ""
            af_v = float(af_s) if af_s not in ("", "NA", "None", "null") else None
            hm_v = int(float(hm_s)) if hm_s not in ("", "NA", "None", "null") else None
            gnomad_map[(int(parts[i_p]), parts[i_r], parts[i_a])] = (af_v, hm_v)

    if "gnomad_af" not in cols:
        cols.append("gnomad_af")
    if "gnomad_hemi" not in cols:
        cols.append("gnomad_hemi")
    i_pos, i_ref, i_alt = cols.index("pos"), cols.index("ref"), cols.index("alt")
    i_gaf, i_ghm = cols.index("gnomad_af"), cols.index("gnomad_hemi")
    i_esm = cols.index("esm1b_llr")
    i_am = cols.index("am")
    i_ddg = cols.index("ddg")
    i_cln = cols.index("clnsig")

    out_rows = []
    n_am = n_esm = n_ddg = n_gn_coding = n_cln_coding = 0
    for r in cds_obj["rows"]:
        row = list(r)
        while len(row) < len(cols):
            row.append(None)
        key = (int(row[i_pos]), str(row[i_ref]), str(row[i_alt]))
        if key in gnomad_map:
            af_v, hm_v = gnomad_map[key]
            row[i_gaf] = af_v
            row[i_ghm] = hm_v
        if row[i_am] is not None:
            n_am += 1
        if row[i_esm] is not None:
            n_esm += 1
        if row[i_ddg] is not None:
            n_ddg += 1
        if row[i_gaf] is not None:
            n_gn_coding += 1
        if row[i_cln]:
            n_cln_coding += 1
        out_rows.append(row)

    out_cds_path = ATLAS_DIR / "cds_33174.json.gz"
    with gzip.open(out_cds_path, "wt", encoding="utf-8", compresslevel=6) as fh:
        json.dump({"cols": cols, "rows": out_rows}, fh, separators=(",", ":"))
    print(
        f"[OK] Rebuilt {out_cds_path} ({out_cds_path.stat().st_size:,} B): "
        f"n={len(out_rows)}, AM={n_am}, ESM1b={n_esm}, ddG={n_ddg}, coding_gnomAD={n_gn_coding}, coding_ClinVar={n_cln_coding}, REVEL=0"
    )

    # Build V4Manifest schema manifest_v4_16.json from actual 44 shard bins
    bins_dir = ATLAS_DIR / "bins"
    bin_files = sorted(bins_dir.glob("locus_bin_*.bin.gz"))
    assert len(bin_files) == 44, f"Expected 44 shard bins, found {len(bin_files)}"
    bins_meta = []
    total_bases = 0
    for bf in bin_files:
        bid = int(bf.name.split("_")[-1].split(".")[0])
        with gzip.open(bf, "rb") as fh:
            hdr_b = fh.read(16)
        magic = hdr_b[:4].decode("ascii")
        assert magic == "DMD4", f"Bad magic in {bf}: {magic}"
        b_start = int.from_bytes(hdr_b[4:8], "little")
        n_bases = int.from_bytes(hdr_b[8:12], "little")
        rec_bytes = int.from_bytes(hdr_b[12:14], "little")
        assert rec_bytes == 40
        bins_meta.append({
            "bin_id": bid,
            "file": f"bins/{bf.name}",
            "start": b_start,
            "end": b_start + n_bases - 1,
            "n_bases": n_bases,
            "bytes_gz": bf.stat().st_size,
        })
        total_bases += n_bases
    assert total_bases == 2_241_933, f"Expected 2,241,933 total bases, got {total_bases}"

    manifest = {
        "version": "v4.16",
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "counts": {
            "total_snvs": total_bases * 3,
            "coding_snvs": len(out_rows),
            "exon_flank50_snvs": 70_278,
            "high_splice_ge_0p20": 6_228,
            "high_splice_ge_0p50": 2_484,
            "alphamissense_enst00000357033": n_am,
            "esm1b_p11532": n_esm,
            "revel_enst00000357033": 0,
            "thermompnn_pdb_count": 6,
            "thermompnn_clean_human_wt_missense_snvs": n_ddg,
            "thermompnn_clean_human_wt_residues": 782,
            "thermompnn_clean_human_wt_theoretical_subs": 782 * 19,
            "thermompnn_masked_construct_snvs": 27,
            "gnomad_v4_1_snvs": 382_162,
            "coding_gnomad_v4_1_snvs": n_gn_coding,
            "clinvar_grch38_valid_acgt_snvs": 9_039,
            "coding_clinvar_grch38_snvs": n_cln_coding,
        },
        "bin_size": 51_200,
        "n_bins": len(bins_meta),
        "record_bytes": 40,
        "bins": bins_meta,
    }
    m_portal = ATLAS_DIR / "manifest_v4_16.json"
    m_pub = PUB / "repaired_data" / "manifest_v4_16.json"
    m_txt = json.dumps(manifest, indent=2) + "\n"
    m_portal.write_text(m_txt, encoding="utf-8")
    m_pub.write_text(m_txt, encoding="utf-8")
    print(f"[OK] Wrote V4Manifest {m_portal} and {m_pub} (44 bins, 6,725,799 SNVs, locus gnomAD=382,162 / coding={n_gn_coding}, locus ClinVar=9,039 / coding={n_cln_coding}, 0 REVEL)")

    # Build allele-specific curated non-coding ClinVar/RNA overlay from Table S6 & Table S9 (fixes chrX:32348339:T:C)
    import csv as _csv
    curated_map: dict[tuple[int, str, str], dict] = {}
    s9_path = PUB / "tables" / "TableS9_DeepIntronic_ClinVar_and_Candidates_v4_16.csv"
    with s9_path.open("r", encoding="utf-8") as fh:
        for r in _csv.DictReader(fh):
            ps = (r.get("GRCh38_Pos") or "").strip()
            ref_s = (r.get("Ref") or "").strip().upper()
            alt_s = (r.get("Alt") or "").strip().upper()
            if not (ps.isdigit() and len(ref_s) == 1 and len(alt_s) == 1):
                continue
            note = (r.get("Biological_and_Audit_Note") or "").strip()
            m_c = re.search(r"(c\.[0-9+\-*_]+[ACGT]>[ACGT])", note)
            cid_raw = (r.get("ClinVar_ID") or "").strip()
            cid = str(int(float(cid_raw))) if cid_raw and cid_raw not in ("NA", "nan") else ""
            af_raw = (r.get("gnomAD_v4_1_Joint_AF") or "").strip()
            xy_raw = (r.get("gnomAD_v4_1_XY_Allele_Count") or "").strip()
            cln_s9 = (r.get("ClinVar_Significance") or "").strip()
            if cln_s9 in ("", "NA", "nan") or cln_s9.startswith("Not_in_ClinVar"):
                cln_s9 = ""
            curated_map[(int(ps), ref_s, alt_s)] = {
                "pos": int(ps),
                "ref": ref_s,
                "alt": alt_s,
                "cdna": m_c.group(1) if m_c else "",
                "clnsig": cln_s9,
                "clinvar_id": cid,
                "region": (r.get("Intron") or r.get("Region_Class") or "").strip(),
                "source": "Table S9",
                "gnomad_status": (r.get("gnomAD_v4_1_Status") or "").strip(),
                "gnomad_af": float(af_raw) if af_raw not in ("", "NA", "nan") else None,
                "gnomad_hemi": int(float(xy_raw)) if xy_raw not in ("", "NA", "nan") else None,
                "audit_note": note,
            }
    s6_path = PUB / "tables" / "TableS6_External_Experimental_RNA_CrossModel_v4_16.csv"
    with s6_path.open("r", encoding="utf-8") as fh:
        for r in _csv.DictReader(fh):
            ps = (r.get("GRCh38_Pos") or "").strip()
            ref_s = (r.get("Ref") or "").strip().upper()
            alt_s = (r.get("Alt") or "").strip().upper()
            if not (ps.isdigit() and len(ref_s) == 1 and len(alt_s) == 1):
                continue
            k = (int(ps), ref_s, alt_s)
            cln = (r.get("ClinVar_2026_11_22_Snapshot") or "").strip()
            if cln in ("", "NA", "nan") or cln.startswith("Not_in_ClinVar"):
                cln = ""
            cdna = (r.get("cDNA_HGVS_NM004006_3") or "").strip()
            if k in curated_map:
                if cdna and not curated_map[k]["cdna"]:
                    curated_map[k]["cdna"] = cdna
                if cln and not curated_map[k]["clnsig"]:
                    curated_map[k]["clnsig"] = cln
                curated_map[k]["source"] = "Table S6 / Table S9"
            elif cdna or cln:
                curated_map[k] = {
                    "pos": int(ps),
                    "ref": ref_s,
                    "alt": alt_s,
                    "cdna": cdna,
                    "clnsig": cln,
                    "clinvar_id": "",
                    "region": (r.get("Variant_Class") or "").strip(),
                    "source": "Table S6",
                    "gnomad_status": "",
                    "gnomad_af": None,
                    "gnomad_hemi": None,
                    "audit_note": (r.get("Notes") or "").strip(),
                }
    assert (32348339, "T", "C") in curated_map, "Missing chrX:32348339:T:C in curated noncoding overlay!"
    assert curated_map[(32348339, "T", "C")]["clinvar_id"] == "2571778"
    cur_list = [curated_map[k] for k in sorted(curated_map)]
    cur_out = ATLAS_DIR / "curated_noncoding_alleles_v4_16.json"
    cur_out.write_text(json.dumps({"version": "v4.16", "count": len(cur_list), "alleles": cur_list}, indent=2) + "\n", encoding="utf-8")
    print(f"[OK] Wrote {cur_out} ({len(cur_list)} allele-specific Table S6/S9 records; verified chrX:32348339:T:C ClinVar ID 2571778)")


def build_offline_cli_zip(out_zip: Path) -> None:
    """Build standalone REVEL-free offline CLI ZIP bundle for one-click academic portal download."""
    readme_txt = (
        b"# DMD Dual-Track v4.16 | Offline variant triage\n\n"
        b"Extract the entire ZIP. From the extracted directory run either command with Python 3.9 or later:\n\n"
        b"    python3 code_reproducibility/triage_dmd_variant.py --demo --table\n"
        b"    python3 code_reproducibility/triage_dmd_variant.py chrX:31182786:T:C\n\n"
        b"No network connection or third-party package is required. Keep the `code_reproducibility/`, `tables/`, "
        b"and `repaired_data/` directories together. For each in-scope SNV, the JSON output includes a "
        b"`triage_transparency` summary of available layers and open checks. An unavailable score is an unknown result. "
        b"Research use only; outputs provide a review priority rather than a clinical classification.\n\n"
        b"This standalone distribution bundles the original v4.16 triage script and its required REVEL-free v4.16 data files "
        b"(splicing cache limited to 236 curated variants; zero REVEL; zero LOVD bulk cache). "
        b"See `LICENSE` and individual component notices for attribution and terms: code is MIT-licensed; "
        b"bundled data files are restricted to non-commercial academic use (CC-BY-NC-4.0 / CC0 1.0 for gnomAD overlay).\n"
    )

    file_specs = [
        (PUB / "LICENSE", "LICENSE"),
        (PUB / "LICENSE_CODE_MIT.txt", "LICENSE_CODE_MIT.txt"),
        (PUB / "LICENSE_DATA_CC_BY_NC_4_0.txt", "LICENSE_DATA_CC_BY_NC_4_0.txt"),
        (PUB / "LICENSE_GNOMAD_CC0_1_0.txt", "LICENSE_GNOMAD_CC0_1_0.txt"),
        (ROOT / "src" / "phase20_bib_v4_16" / "triage_dmd_variant.py", "code_reproducibility/triage_dmd_variant.py"),
        (PUB / "repaired_data" / "cds_33174_original_v4_16_CC_BY_NC.json.gz", "repaired_data/cds_33174_original_v4_16_CC_BY_NC.json.gz"),
        (PUB / "repaired_data" / "gnomad_v4_1_dmd_cds_overlay_v4_16_CC0.tsv.gz", "repaired_data/gnomad_v4_1_dmd_cds_overlay_v4_16_CC0.tsv.gz"),
        (PUB / "repaired_data" / "high_splice_ge0p20_v4_16_CC_BY_NC.json.gz", "repaired_data/high_splice_ge0p20_v4_16_CC_BY_NC.json.gz"),
        (PUB / "repaired_data" / "spliceai_pangolin_cache_v4_16_NC.json", "repaired_data/spliceai_pangolin_cache_v4_16_NC.json"),
        (PUB / "tables" / "TableS16_Data_Provenance_and_Split_Licenses_v4_16.csv", "tables/TableS16_Data_Provenance_and_Split_Licenses_v4_16.csv"),
        (PUB / "tables" / "TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv", "tables/TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv"),
        (PUB / "tables" / "TableS6_External_Experimental_RNA_CrossModel_v4_16.csv", "tables/TableS6_External_Experimental_RNA_CrossModel_v4_16.csv"),
        (PUB / "tables" / "TableS9_DeepIntronic_ClinVar_and_Candidates_v4_16.csv", "tables/TableS9_DeepIntronic_ClinVar_and_Candidates_v4_16.csv"),
    ]
    payloads: list[tuple[str, bytes]] = [("README.md", readme_txt)]
    for src, arc in file_specs:
        assert src.exists(), f"Missing Offline CLI ZIP source: {src}"
        assert "TableS17" not in arc and "lovd_pdb_missense_cache" not in arc.lower()
        payloads.append((arc, src.read_bytes()))
    payloads.sort(key=lambda x: x[0])

    sum_lines = [f"{hashlib.sha256(data).hexdigest()}  {arc}" for arc, data in payloads]
    sums_bytes = ("\n".join(sum_lines) + "\n").encode("utf-8")

    with zipfile.ZipFile(out_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for arc, data in payloads:
            zf.writestr(arc, data)
        zf.writestr("SHA256SUMS_CLI_v4_16.txt", sums_bytes)

    with zipfile.ZipFile(out_zip, "r") as zf:
        assert zf.testzip() is None, f"CRC error in {out_zip}"
        assert len(zf.namelist()) == len(payloads) + 1
    print(f"[OK] Built standalone REVEL-free {out_zip.name} ({out_zip.stat().st_size:,} B, {len(payloads)} verified files + SHA256SUMS_CLI_v4_16.txt)")


def refresh_portal_downloads() -> None:
    if DL_DIR.exists():
        shutil.rmtree(DL_DIR)
    DL_DIR.mkdir(parents=True, exist_ok=True)

    copies = [
        PUB / "manuscript" / "DMD_DualTrack_v4_16_Manuscript_BriefingsInBioinformatics.docx",
        PUB / "manuscript" / "DMD_DualTrack_v4_16_Supplementary_Notes.docx",
        PUB / "figures_450dpi" / "DMD_DualTrack_v4_16_All_Figures_450DPI.pptx",
        PUB / "tables" / "DMD_DualTrack_v4_16_Main_and_Supplementary_Tables_Open.xlsx",
        ROOT / "src" / "phase20_bib_v4_16" / "fetch_lovd_dmd_pdb_v4_16.py",
        ROOT / "src" / "phase20_bib_v4_16" / "fetch_revel_enst00000357033_v4_16.py",
        PUB / "repaired_data" / "cds_33174_original_v4_16_CC_BY_NC.json.gz",
        PUB / "repaired_data" / "gnomad_v4_1_dmd_cds_overlay_v4_16_CC0.tsv.gz",
        PUB / "repaired_data" / "delEx44_45_InterRun_Seed_Audit_v4_16.csv",
        PUB / "repaired_data" / "Track3_Full_Evaluation_Results_v4_16_strict_precision.json",
    ]
    for p in sorted((PUB / "tables").glob("Table*.csv")):
        if "TableS17" in p.name or "REVEL" in p.name:
            continue
        copies.append(p)
    for p in sorted((PUB / "figures_450dpi").glob("Fig*_v4_16.svg")):
        copies.append(p)

    for src in copies:
        assert src.exists(), f"Missing download source: {src}"
        shutil.copy2(src, DL_DIR / src.name)
    build_offline_cli_zip(DL_DIR / "DMD_v4_16_Offline_CLI_NC.zip")
    print(f"[OK] Refreshed {DL_DIR} with {len(copies)} open files + DMD_v4_16_Offline_CLI_NC.zip.")


def build_and_audit_dist() -> None:
    res = subprocess.run(["npm", "run", "build"], check=False, cwd=str(PORTAL), capture_output=True, text=True)
    if res.returncode != 0:
        print(res.stdout)
        print(res.stderr)
        sys.exit(res.returncode)
    print("[OK] npm run build (tsc --noEmit && vite build) succeeded cleanly!")

    # 1. File presence / stale removal checks
    assert (DIST_DIR / "web_v4_atlas" / "manifest_v4_16.json").exists()
    assert (DIST_DIR / "web_v4_atlas" / "curated_noncoding_alleles_v4_16.json").exists()
    for stale in ["manifest_v4_15.json", "curated_noncoding_alleles_v4_15.json", "manifest_v4_14.json", "manifest_v4_13.json", "manifest_v4_12.json", "manifest_v4_11.json"]:
        assert not (DIST_DIR / "web_v4_atlas" / stale).exists(), f"Stale {stale} in dist!"
    assert (DIST_DIR / "ucsc_v4_16" / "hub.txt").exists()
    for stale_ucsc in ["ucsc_v4_15", "ucsc_v4_14", "ucsc_v4_13", "ucsc_v4_12", "ucsc_v4_11"]:
        assert not (DIST_DIR / stale_ucsc).exists(), f"Stale {stale_ucsc} in dist!"
    assert not list((DIST_DIR / "downloads").glob("*TableS17*"))
    for stale_v in ["*v4_15*", "*v4_14*", "*v4_13*", "*v4_12*", "*v4_11*"]:
        assert not list((DIST_DIR / "downloads").glob(stale_v)), f"Stale download matching {stale_v}!"
    assert (DIST_DIR / "downloads" / "DMD_DualTrack_v4_16_Main_and_Supplementary_Tables_Open.xlsx").exists()
    assert not (DIST_DIR / "downloads" / "DMD_DualTrack_v4_16_Main_and_Supplementary_Tables.xlsx").exists()
    cli_zip = DIST_DIR / "downloads" / "DMD_v4_16_Offline_CLI_NC.zip"
    assert cli_zip.exists(), "Missing DMD_v4_16_Offline_CLI_NC.zip in dist/downloads!"
    with zipfile.ZipFile(cli_zip, "r") as zc:
        assert zc.testzip() is None, "CRC error in dist DMD_v4_16_Offline_CLI_NC.zip!"
        for n in zc.namelist():
            assert "TableS17" not in n and "lovd_pdb_missense_cache" not in n.lower(), f"Forbidden entry in Offline CLI ZIP: {n}"
        sum_lines = [line.strip() for line in zc.read("SHA256SUMS_CLI_v4_16.txt").decode().splitlines() if line.strip()]
        assert len(sum_lines) == 14
        for line in sum_lines:
            h, fn = line.split(None, 1)
            assert hashlib.sha256(zc.read(fn)).hexdigest() == h, f"SHA mismatch in Offline CLI ZIP: {fn}"

    # 2. Check ALL relative href="./..." links from main.ts and index.html resolve inside dist/
    src_texts = (PORTAL / "src" / "main.ts").read_text(encoding="utf-8") + "\n" + (PORTAL / "index.html").read_text(encoding="utf-8")
    hrefs = sorted(set(re.findall(r'href="(\./[^"]+)"', src_texts)))
    for h in hrefs:
        rel = h[2:]
        if not rel:
            continue
        assert (DIST_DIR / rel).exists(), f"Broken relative link in portal dist/: {h}"
    print(f"[OK] Verified {len(hrefs)}/{len(hrefs)} relative portal href='./...' links resolve in dist/!")

    # 3. Audit compiled JS bundle
    js_files = list((DIST_DIR / "assets").glob("*.js"))
    assert js_files, "No built JS bundle found!"
    js_txt = "\n".join(p.read_text(encoding="utf-8") for p in js_files)
    assert "[56,110,114,147,173,225]" in js_txt, "9D58 +2 offset missing in built JS!"
    # Verify double-escaped HTML regex patterns survive Vite minification via exact runtime JSON string decoding!
    m_orcid = re.search(r'id="subOrcidInput"[^>]*pattern="([^"]+)"', js_txt)
    m_wb = re.search(r'id="subWbInput"[^>]*pattern="([^"]+)"', js_txt)
    assert m_orcid and json.loads(f'"{m_orcid.group(1)}"') == r"^\d{4}-\d{4}-\d{4}-\d{3}[\dX]$", (
        f"ORCID regex backslash lost in compiled JS: {m_orcid and m_orcid.group(1)!r}"
    )
    assert m_wb and json.loads(f'"{m_wb.group(1)}"') == r"^(?:100(?:\.0+)?|\d{1,2}(?:\.\d+)?)$", (
        f"WB % regex backslash lost in compiled JS: {m_wb and m_wb.group(1)!r}"
    )
    assert "mwu_p_one_sided:0," not in js_txt and '"mwu_p_one_sided":0' not in js_txt, "Zero MWU p-value leaked into compiled JS!"
    for bad in [
        "revel:", '"revel":', "REVEL 0.865", "REVEL (0.895", "REVEL 0.9818",
        "ucscCompiledBinariesSha256", "Benigne_Vergleichskontrolle",
        "Engerer_Protein_Kandidat", "sync_v4_bundle_from_drive",
        "v4_15", "v4.15", "manifest_v4_15", "ucsc_v4_15",
        "v4_14", "v4.14", "manifest_v4_14", "ucsc_v4_14",
        "v4_13", "v4.13", "manifest_v4_13", "ucsc_v4_13",
        "v4_12", "v4.12", "manifest_v4_12", "ucsc_v4_12", "v4_11",
        "0 / absent", "PM2_Supporting +",
        "0.892-0.975", "drscirak@" + "googlemail.com", "8–63%",
    ]:
        assert bad not in js_txt, f"Forbidden string `{bad}` found in built JS!"
    assert not re.search(r"\bU?SC\d{4}\b", js_txt), "Privacy leak in built JS!"

    # 4. Verify dist/downloads/Track3 JSON is 100% REVEL-free (per-variant) and clean English
    t3_path = DIST_DIR / "downloads" / "Track3_Full_Evaluation_Results_v4_16_strict_precision.json"
    t3_txt = t3_path.read_text(encoding="utf-8")
    for bad in ['"revel":', '"revel_score":', "Benigne_Vergleichskontrolle", "Ulm WES", "7 families", "838 dataset", "838 ", "-0.27168"]:
        assert bad not in t3_txt, f"Forbidden string `{bad}` in dist Track3 JSON!"

    # 5. Verify dist/downloads/Fig5 SVG is 100% REVEL-score-free and shows +0.85
    fig5_svg = (DIST_DIR / "downloads" / "Fig5_Cologne_Clinical_Flowchart_and_Case_Profiles_v4_16.svg").read_text(encoding="utf-8")
    assert "0.865" not in fig5_svg, "Numeric REVEL 0.865 leaked into Fig5 SVG!"
    assert "REVEL 0.8" not in fig5_svg, "Numeric REVEL leaked into Fig5 SVG!"

    # 6. Verify Open Excel in dist/downloads has 19 sheets and ZERO TableS17
    import openpyxl
    wb = openpyxl.load_workbook(DIST_DIR / "downloads" / "DMD_DualTrack_v4_16_Main_and_Supplementary_Tables_Open.xlsx", read_only=True)
    assert len(wb.sheetnames) == 19, f"Expected 19 sheets in Open Excel, got {len(wb.sheetnames)}: {wb.sheetnames}"
    assert all("S17" not in s and "REVEL" not in s.upper() for s in wb.sheetnames)
    wb.close()

    # 7. Verify cds_33174.json.gz in dist has 0 REVEL
    with gzip.open(DIST_DIR / "web_v4_atlas" / "cds_33174.json.gz", "rt", encoding="utf-8") as fh:
        cds_dist = json.load(fh)
    assert "revel" not in [c.lower() for c in cds_dist["cols"]]
    assert len(cds_dist["rows"]) == 33_174

    # 8. Verify sw.js and manifest.webmanifest updated to v4.16
    sw_txt = (DIST_DIR / "sw.js").read_text(encoding="utf-8")
    assert "dmd-dualtrack-v4-16-pub" in sw_txt
    assert "SKIP_CACHE_EXT" in sw_txt
    assert "event.request.mode === 'navigate'" in sw_txt
    wm_txt = (DIST_DIR / "manifest.webmanifest").read_text(encoding="utf-8")
    assert "v4.16" in wm_txt and "v4.15" not in wm_txt and "v4.14" not in wm_txt, f"Stale version in dist/manifest.webmanifest: {wm_txt[:120]}"

    print("[PASS] 100% ZERO-REVEL, regex-verified, link-verified, 19-sheet Open Excel, manifest_v4_16, and privacy audit passed on web_portal/dist/!")


def main() -> None:
    remove_stale_portal_repo_files()
    clean_portal_dataset_json()
    rebuild_portal_cds_and_manifest()
    refresh_portal_downloads()
    build_and_audit_dist()


if __name__ == "__main__":
    main()
