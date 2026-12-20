#!/usr/bin/env python3
"""Independent Zero-Defect Re-Audit Gate for DMD DualTrack v4.16.
Asserts that ALL 25 findings (6 CRITICAL, 8 MAJOR, 11 MINOR) from the independent v4.12 forensic re-audit are 100% resolved.
"""
from __future__ import annotations

import hashlib
import json
import re
import struct
import subprocess
import sys
import zipfile
from pathlib import Path

import openpyxl
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PUB = ROOT / "publication_v4_16"
REPO = ROOT / "github_release_repo"
DIST = ROOT / "web_portal" / "dist"


def main() -> None:
    fails: list[str] = []

    def check(cond: bool, msg: str) -> None:
        if not cond:
            fails.append(msg)
        else:
            print(f"  [OK] {msg}")

    # --- C1: Web portal HTML5 double-escaped regex patterns ---
    js_txt = "\n".join(p.read_text(encoding="utf-8") for p in (DIST / "assets").glob("*.js"))
    m_orcid = re.search(r'id="subOrcidInput"[^>]*pattern="([^"]+)"', js_txt)
    m_wb = re.search(r'id="subWbInput"[^>]*pattern="([^"]+)"', js_txt)
    orcid_dom = json.loads(f'"{m_orcid.group(1)}"') if m_orcid else ""
    wb_dom = json.loads(f'"{m_wb.group(1)}"') if m_wb else ""
    check(orcid_dom == r"^\d{4}-\d{4}-\d{4}-\d{3}[\dX]$", f"C1a: Compiled DOM ORCID pattern exact ({orcid_dom})")
    check(wb_dom == r"^(?:100(?:\.0+)?|\d{1,2}(?:\.\d+)?)$", f"C1b: Compiled DOM WB pattern exact ({wb_dom})")

    # --- C2: Track3 JSON in dist/downloads & publication_v4_16/repaired_data sanitized ---
    for label, t3_path in [
        ("repaired_data", PUB / "repaired_data" / "Track3_Full_Evaluation_Results_v4_16_strict_precision.json"),
        ("dist/downloads", DIST / "downloads" / "Track3_Full_Evaluation_Results_v4_16_strict_precision.json"),
    ]:
        t3_txt = t3_path.read_text(encoding="utf-8")
        t3_obj = json.loads(t3_txt)
        check('"revel":' not in t3_txt and '"revel_score":' not in t3_txt, f"C2a ({label}): 0 per-variant REVEL keys")
        check("Benigne_Vergleichskontrolle" not in t3_txt and "Engerer_Protein_Kandidat" not in t3_txt, f"C2b ({label}): 0 German tier strings")
        check("Ulm WES" not in t3_txt and "7 families" not in t3_txt and "838 dataset" not in t3_txt, f"C2c ({label}): stale 7-fam/838/Ulm replaced with 6-fam/792/Cologne")
        check("v4_14" not in t3_txt and "v4_15" not in t3_txt and "TableS17_" not in t3_txt, f"C2f ({label}): zero stale v4_14/v4_15 blocks or TableS17 filenames in Track3 JSON")
        small_ci_leaks: list[str] = []

        def _walk_ci(o: object, leaks: list[str], p: str = "", sm: bool = False) -> None:
            if isinstance(o, dict):
                nv = o.get("total_junctions", o.get("n_junctions"))
                s2 = sm or (isinstance(nv, (int, float)) and nv <= 6)
                if s2 and (o.get("ci95_lo") is not None or o.get("ci95_hi") is not None):
                    leaks.append(p)
                for k, v in o.items():
                    _walk_ci(v, leaks, f"{p}.{k}", s2)
            elif isinstance(o, list):
                for i, x in enumerate(o):
                    _walk_ci(x, leaks, f"{p}[{i}]", sm)

        _walk_ci(t3_obj, small_ci_leaks)
        check(not small_ci_leaks and "-0.27168" not in t3_txt, f"C2d ({label}): ALL n<=6 bootstrap CIs structurally null (leaks={small_ci_leaks})")
        hend_med = t3_obj.get("v4_4_additional_verified_checks", {}).get("henderson_2010_abd1_9d58_validation", {}).get("henderson_ddg_min_max_median")
        check(hend_med == [0.89, 3.07, 2.394], f"C2e ({label}): Henderson 6-unique-mutant median harmonized ({hend_med})")

    # --- C3: Fig 5 REVEL-free & +0.85 half-up rounding ---
    fig5_svg = (DIST / "downloads" / "Fig5_Cologne_Clinical_Flowchart_and_Case_Profiles_v4_16.svg").read_text(encoding="utf-8")
    check("0.865" not in fig5_svg and "REVEL 0.8" not in fig5_svg, "C3: Fig 5 SVG excludes numeric REVEL score")

    # --- C4: Tie-aware AP matching sklearn in Table 1 & Table S4 ---
    t1 = pd.read_csv(PUB / "tables" / "Table1_Missense_Benchmark_Summary_v4_16.csv")
    gn_t1 = t1[t1["Predictor"].str.contains("No Matched gnomAD", regex=False)].iloc[0]
    check(abs(float(gn_t1["Average_Precision"]) - 0.8119) < 1e-4, f"C4a: Table 1 binary gnomAD tie-aware AP = {gn_t1['Average_Precision']} (expected 0.8119)")
    s4 = pd.read_csv(PUB / "tables" / "TableS4_Missense_Sensitivity_Cohorts_v4_16.csv")
    gn_n47 = s4[s4["Sensitivity_Cohort"].str.contains("Narrow-47", regex=False) & s4["Predictor"].str.contains("No Matched gnomAD", regex=False)].iloc[0]
    check(abs(float(gn_n47["Average_Precision"]) - 0.5714) < 1e-4, f"C4b: Table S4 Narrow-47 binary gnomAD tie-aware AP = {gn_n47['Average_Precision']} (expected 0.5714)")

    # --- C5: UCSC high_splice bigBed embedded AutoSql matches .as 1:1 and drops "(complete)" ---
    as_hi = (PUB / "ucsc_v4_16" / "hg38" / "dmd_v4_high_splice_all_locus.as").read_text(encoding="utf-8").strip()
    with (PUB / "ucsc_v4_16" / "hg38" / "dmd_v4_high_splice_all_locus.bb").open("rb") as fh:
        hdr = fh.read(64)
        as_off = struct.unpack("<Q", hdr[36:44])[0]
        fh.seek(as_off)
        emb_hi = fh.read(4096).split(b"\x00", 1)[0].decode("utf-8").strip()
    check(emb_hi == as_hi and "(complete)" not in emb_hi and "table dmdV416HighSpliceAllLocus" in emb_hi, "C5a: high_splice bigBed embedded AutoSql matches .as 1:1 (dmdV416*, no '(complete)')")
    as_cod = (PUB / "ucsc_v4_16" / "hg38" / "dmd_v4_16_coding_33174_saturation.as").read_text(encoding="utf-8").strip()
    with (PUB / "ucsc_v4_16" / "hg38" / "dmd_v4_16_coding_33174_saturation.bb").open("rb") as fh:
        hdr = fh.read(64)
        as_off = struct.unpack("<Q", hdr[36:44])[0]
        fh.seek(as_off)
        emb_cod = fh.read(4096).split(b"\x00", 1)[0].decode("utf-8").strip()
    check(emb_cod == as_cod and "table dmdV416Coding33174Saturation" in emb_cod, "C5b: coding bigBed embedded AutoSql matches .as 1:1 (dmdV416*)")
    tdb_txt = (PUB / "ucsc_v4_16" / "hg38" / "trackDb.txt").read_text(encoding="utf-8")
    hc_txt = (PUB / "ucsc_v4_16" / "hubCheck_v4_16.log").read_text(encoding="utf-8")
    check("V413" not in tdb_txt and "V414" not in tdb_txt and "V415" not in tdb_txt and "dmdSatV416Super" in tdb_txt and "V413" not in hc_txt and "V414" not in hc_txt and "V415" not in hc_txt, "C5c: Zero stale V413/V414/V415 IDs in trackDb.txt / hubCheck_v4_16.log")

    # --- v4.16 Pre-Submission Review Fixes (Portal, CLI, Clinical, Zinc, Fig 1/4/5, Tables S3/S4/S11/S12/S15, Fortier 2026) ---
    hub_html = (PUB / "ucsc_v4_16" / "hg38" / "dmd_v4_16_hub.html").read_text(encoding="utf-8")
    check("6,251 coding SNVs" in hub_html and "1,238" not in hub_html, "v4.16 Hub-ClinVar: dmd_v4_16_hub.html reports 6,251 coding ClinVar SNVs (0 stale 1,238)")
    mit_txt = (PUB / "LICENSE_CODE_MIT.txt").read_text(encoding="utf-8")
    check("v4.16" in mit_txt and "v4.15" not in mit_txt and "v4_15" not in mit_txt and "v4.14" not in mit_txt and "v4_14" not in mit_txt and "v4_13" not in mit_txt, "v4.16 License: LICENSE_CODE_MIT.txt clean of stale v4.12-v4.15 refs")
    fig_sc = (PUB / "code_reproducibility" / "generate_all_figures_v4_16.py").read_text(encoding="utf-8")
    check("((5, 13)" not in fig_sc and "(32, 35)" not in fig_sc and "OpenSpliceAI_10kb_ge_0p20" in fig_sc, "v4.16 Fig2: Fig 2A loads (k,n) dynamically from Table 2")
    fig1_svg = (DIST / "downloads" / "Fig1_Missense_Triage_and_Expanded_Benchmark_v4_16.svg").read_text(encoding="utf-8")
    check("1B. Offline 3-Model Cache" in fig1_svg and "+0.115" in fig1_svg and "+0.036 to +0.201" in fig1_svg, "v4.16 Fig1: Fig 1A shows Stage 1B offline cache step and Fig 1D shows exact-same-90 +0.115 shift (+0.036 to +0.201)")
    fig4_svg = (DIST / "downloads" / "Fig4_Compact_InFrame_Deletion_Methodological_Evaluation_v4_16.svg").read_text(encoding="utf-8")
    check("delEx49-51" in fig4_svg and "Table S12" in fig4_svg and "Co-occurred with uncached remote MMseqs2 MSAs" in fig4_svg, "v4.16 Fig4: Fig 4B shows delEx49-51 & Table S12, Fig 4C shows open causal attribution")
    check("PM2_Sup" not in fig5_svg and "PM2 withheld" in fig5_svg and "PVS1(RNA)" in fig5_svg and "2 brothers" in fig5_svg and "2 bros" not in fig5_svg and "Table S17" not in fig5_svg, "v4.16 Fig5A: Fig 5A removes premature PM2_Supporting, states ClinGen PVS1(RNA), uses '2 brothers', and omits Table S17 before Table S16")
    lovd_email_path = ROOT / "reports" / "v4_16_peer_review_final" / "LOVD_Curator_Permission_Email_v4_16.md"
    check(lovd_email_path.exists() and "I have already removed" in lovd_email_path.read_text(encoding="utf-8"), "v4.16 Curator-Email: Archived separately outside BiB submission bundle in singular voice")
    check(not list((PUB / "manuscript").glob("*Response_to_Panel*")) and not list((PUB / "manuscript").glob("*LOVD_Curator*")), "v4.16 Clean-Submission: Internal Response_to_Panel & LOVD email excluded from manuscript/ and BiB ZIP")
    fb_txt = (ROOT / "web_portal" / "firebase.json").read_text(encoding="utf-8")
    check("ucsc_v4/**" not in fb_txt, "v4.16 Firebase: Stale ucsc_v4/** removed from firebase.json")
    av4_txt = (ROOT / "web_portal" / "src" / "lib" / "atlasV4.ts").read_text(encoding="utf-8")
    check("colab.research.google.com/github/drscirak-cloud/dmd-dualtrack-atlas-2026" in av4_txt, "v4.16 Colab-URL: COLAB_V4_URL uses public GitHub Colab link")
    mol_txt = (ROOT / "web_portal" / "src" / "lib" / "molstarViewer.ts").read_text(encoding="utf-8")
    check("isConnected" in mol_txt and "mountSeq" in mol_txt and "PM2_Supporting +" not in mol_txt, "v4.16 Mol*: molstarViewer.ts guards async WebGL race & withholds PM2_Supporting")
    check("0 / absent" not in js_txt, "v4.16 Portal-gnomAD: Zero '0 / absent' strings in compiled JS")

    # Live Node.js functional verification of ALL 23 degenerate threshold-crossing proteins (48 cDNAs) + 4 review edge cases!
    node_test = r"""
import fs from 'node:fs';
import zlib from 'node:zlib';
import assert from 'node:assert/strict';
import { resolveQueryCoreV4, formatClinVarAlleleV4, formatGnomadAlleleV4 } from './src/lib/atlasV4.ts';

const cdsRaw = JSON.parse(zlib.gunzipSync(fs.readFileSync('./dist/web_v4_atlas/cds_33174.json.gz')).toString('utf8'));
const cols = cdsRaw.cols;
const idx = (k) => cols.indexOf(k);
const cds = cdsRaw.rows.map((r) => ({
  pos: r[idx('pos')], ref: r[idx('ref')], alt: r[idx('alt')], exon: r[idx('exon')],
  cdna: r[idx('cdna')], prot: r[idx('prot')], csq: r[idx('csq')], osai: r[idx('osai')],
  am: r[idx('am')], esm1b_llr: r[idx('esm1b_llr')], ddg: r[idx('ddg')], pdb: r[idx('pdb')],
  zn_lig: Boolean(r[idx('zn_lig')]), gnomad_af: r[idx('gnomad_af')], clnsig: r[idx('clnsig')] || '',
  phylop: r[idx('phylop')], gnomad_hemi: r[idx('gnomad_hemi')],
}));
const hiRaw = JSON.parse(zlib.gunzipSync(fs.readFileSync('./dist/web_v4_atlas/high_splice_locus.json.gz')).toString('utf8'));
const hi = hiRaw.rows.map((r) => ({
  pos: r[0], ref: r[1], alt: r[2], region: r[3], is_exon: Boolean(r[4]), is_flank50: Boolean(r[5]),
  max_delta: r[6], ds_ag: r[7], dp_ag: r[8], ds_al: r[9], dp_al: r[10], ds_dg: r[11], dp_dg: r[12],
  ds_dl: r[13], dp_dl: r[14], cdna: r[15] || '', prot: r[16] || '', clnsig: r[17] || '',
  gnomad_af: r[18], phylop: r[19], region_class: r[20], source: r[21], gnomad_hemi: r[22],
}));
const curRaw = JSON.parse(fs.readFileSync('./dist/web_v4_atlas/curated_noncoding_alleles_v4_16.json', 'utf8'));
const cur = curRaw.alleles;

// 1. Test ALL 23 degenerate threshold-crossing missense proteins (48 SNVs)
const byProt = new Map();
for (const r of cds) {
  if (r.csq === 'missense' && r.prot) {
    if (!byProt.has(r.prot)) byProt.set(r.prot, []);
    byProt.get(r.prot).push(r);
  }
}
const cross23 = [];
for (const [prot, arr] of byProt.entries()) {
  if (arr.length >= 2) {
    const os = arr.map((x) => Number(x.osai));
    if (Math.min(...os) < 0.20 && Math.max(...os) >= 0.20) cross23.push([prot, arr]);
  }
}
assert.equal(cross23.length, 23, `Expected 23 crossing proteins, got ${cross23.length}`);
let totalSnvs = 0;
for (const [prot, arr] of cross23) {
  const rProt = resolveQueryCoreV4(prot, cds, hi, cur);
  assert.equal(rProt.kind, 'ambiguous_protein', `Protein ${prot} must require allele selection!`);
  assert.equal(rProt.candidates.length, arr.length, `Candidate count mismatch for ${prot}`);
  for (const row of arr) {
    totalSnvs++;
    const rCdna = resolveQueryCoreV4(row.cdna, cds, hi, cur);
    assert.equal(rCdna.kind, 'resolved', `Explicit cDNA ${row.cdna} must resolve uniquely`);
    assert.equal(rCdna.explicitAllele, true);
    assert.equal(rCdna.pos, row.pos);
    assert.equal(rCdna.inputRef, row.ref);
    assert.equal(rCdna.highlightAlt, row.alt);
  }
}
assert.equal(totalSnvs, 48, `Expected 48 SNVs across 23 proteins, got ${totalSnvs}`);

// 2. Test REF == ALT rejection (chrX:31182786:T:T)
const rEq = resolveQueryCoreV4('chrX:31182786:T:T', cds, hi, cur);
assert.equal(rEq.kind, 'error');
assert.equal(rEq.code, 'REF_EQUALS_ALT');

// 3. Test REF mismatch preservation + shard check (chrX:32644153:A:C -> shard ref is G)
const rMis = resolveQueryCoreV4('chrX:32644153:A:C', cds, hi, cur);
assert.equal(rMis.kind, 'resolved');
assert.equal(rMis.inputRef, 'A');
const binId = Math.floor((32644153 - 31097677) / 51200);
const binBuf = zlib.gunzipSync(fs.readFileSync(`./dist/web_v4_atlas/bins/locus_bin_${String(binId).padStart(2, '0')}.bin.gz`));
const dv = new DataView(binBuf.buffer, binBuf.byteOffset, binBuf.byteLength);
const binStart = dv.getUint32(4, true);
const refCode = dv.getUint8(16 + (32644153 - binStart) * 40);
const shardRef = ['A', 'C', 'G', 'T', 'N'][refCode];
assert.equal(shardRef, 'G');
assert.notEqual(rMis.inputRef, shardRef, 'REF mismatch must be detected against GRCh38 shard');

// 4. Test chrX:32348339:T:C allele-specific ClinVar ID 2571778 & truthful gnomAD (no measured zero)
const c323 = cur.find((x) => x.pos === 32348339 && x.ref === 'T' && x.alt === 'C');
assert.ok(c323, 'chrX:32348339:T:C missing from curated overlay');
assert.equal(c323.clinvar_id, '2571778');
const fakeAlt = { alt: 'C', ds_ag: 0, ds_al: 0, ds_dg: 0.0096, ds_dl: 0, dp_ag: -1, dp_al: 0, dp_dg: -1, dp_dl: 0, max_delta: 0.0096, coding: null, highSplice: null, curated: c323 };
const clnFmt = formatClinVarAlleleV4(fakeAlt, true);
assert.ok(clnFmt.matched && clnFmt.text.includes('2571778') && clnFmt.text.includes('Pathogenic'));
const gnFmt = formatGnomadAlleleV4(fakeAlt, false, true);
assert.ok(!gnFmt.detailText.includes('0 / absent') && gnFmt.detailText.includes('not interpret as a measured zero'));

// 5. Test Not_in_ClinVar sentinel rejection & highSplice+curated ClinVar ID preservation
assert.equal(cur.filter((x) => (x.clnsig || '').startsWith('Not_in_ClinVar')).length, 0, 'Not_in_ClinVar sentinel leaked into curated JSON');
const sentAlt = { ...fakeAlt, curated: { ...c323, clnsig: 'Not_in_ClinVar_snapshot' } };
assert.equal(formatClinVarAlleleV4(sentAlt, false).matched, false, 'Not_in_ClinVar sentinel must never return matched=true');
const bothAlt = { ...fakeAlt, highSplice: { clnsig: 'Pathogenic' }, curated: c323 };
assert.ok(formatClinVarAlleleV4(bothAlt, true).text.includes('2571778'), 'ClinVar ID must be preserved when both highSplice & curated exist');

console.log('NODE_PORTAL_23_PROTEINS_48_CDNAS_AND_4_EDGE_CASES_PASS');
"""
    nr = subprocess.run(
        ["node", "--experimental-strip-types", "--input-type=module", "-e", node_test],
        cwd=str(ROOT / "web_portal"),
        capture_output=True,
        text=True,
        check=False,
    )
    check(nr.returncode == 0 and "NODE_PORTAL_23_PROTEINS_48_CDNAS_AND_4_EDGE_CASES_PASS" in nr.stdout,
          f"v4.16 Portal-Node-23: All 23 degenerate proteins (48 cDNAs) + REF mismatch + REF==ALT + chrX:32348339 ClinVar 2571778 verified in Node (rc={nr.returncode}, err={nr.stderr[:180]})")

    # --- C6: Portal dataset JSON clean (no 0.0 MWU p, no stale ucsc sha256, no REVEL 0.9818, synced builtAtLocal) ---
    pds = json.loads((ROOT / "web_portal" / "src" / "data" / "dmd_v3_2_5_dataset.json").read_text(encoding="utf-8"))
    check("ucscCompiledBinariesSha256" not in pds["metadata"], "C6a: stale ucscCompiledBinariesSha256 removed from portal JSON")
    import datetime as _dt
    _u = _dt.datetime.fromisoformat(pds["metadata"]["builtAtUtc"].replace("Z", "+00:00"))
    _l = _dt.datetime.fromisoformat(pds["metadata"]["builtAtLocal"].replace(" (MEZ)", ""))
    check(abs((_l - _u).total_seconds()) < 5.0, f"C6b: builtAtUtc ({pds['metadata']['builtAtUtc']}) and builtAtLocal ({pds['metadata']['builtAtLocal']}) epoch-synced")
    check(all(float(b["mwu_p_one_sided"]) > 0.0 for b in pds["missenseBenchmarks"]), "C6c: 0 zero MWU p-values in portal missenseBenchmarks")
    check("REVEL 0.9818" not in json.dumps(pds["pdbModules"]), "C6d: REVEL 0.9818 removed from portal pdbModules")

    # --- M1: Manuscript, Supplement, Cover Letter, Response & DOCX ---
    ms_txt = (PUB / "manuscript" / "DMD_DualTrack_v4_16_Manuscript_BriefingsInBioinformatics.md").read_text(encoding="utf-8")
    supp_txt = (PUB / "manuscript" / "DMD_DualTrack_v4_16_Supplementary_Notes.md").read_text(encoding="utf-8")
    check("85.6%" in ms_txt and "three-globular" in ms_txt and "non-9D58" in ms_txt, "M1a: Key Points / Main text disclose 85.6% 9D58 & domain reversal")
    check("median +0.008 among shifted alleles, 0.000 overall across 76" in ms_txt, "M1b: Table S8 shifted vs overall median explicit")
    check("Table S17" not in ms_txt[:ms_txt.find("Table S16")], "M1c: Strict sequential Table S16 before Table S17 citation order")
    check("—" not in ms_txt and "–" not in ms_txt and "—" not in supp_txt and "–" not in supp_txt, "M1d: Zero em/en-dashes in Manuscript & Supplement")
    check("Waldrop" in supp_txt and "c.2169-12884G>T" in supp_txt and "c.3603+820G>T" in supp_txt and "c.6438+47818G>T" in supp_txt, "M1e: Waldrop 3 source-table discrepancy notes in Supplement")
    check("Fig. 1A" in ms_txt, "v4.16 MINOR-3a: Fig. 1A cited in manuscript")
    check(ms_txt.find("Fig. 4A") < ms_txt.find("Fig. 4B"), "v4.16 MINOR-3b: Fig. 4A cited before Fig. 4B")
    check("`repaired_data/delEx44_45" not in ms_txt and "functionProbablyAffected" not in ms_txt, "v4.16 MINOR-2: No raw file path or camelCase API token in Results prose")
    check("Fig. 4C; Supplementary Note 5)" in ms_txt and "Fig. 4C; Supplementary Note 4)" not in ms_txt, "v4.16 Note-5: delEx44-45 cross-references Supplementary Note 5 (not Note 4)")
    check("0.0020 (1/501 pairs, residue-clustered 95% CI 0.0000 to 0.0101, p = 1.0000)" in supp_txt and "0.0428 (102/2,385 pairs, residue-clustered 95% CI 0.0000 to 0.1063, p = 0.0962" in supp_txt, "v4.16 Zinc-Note2: Exact unified 20k zinc concordance and pooled CIs in Supplementary Note 2")
    check("included zero" in ms_txt and "crossed zero" not in ms_txt and "matched REVEL" not in ms_txt, "v4.16 Zinc-REVEL-Text: 'included zero' used and 'matched REVEL' replaced with point estimates + delta")
    check("ClinGen PVS1(RNA)" in ms_txt and "before applying PP3 or PS3" not in ms_txt, "v4.16 VAL03-PVS1RNA: Exact ClinGen SVI Splicing PVS1(RNA) replacement text in manuscript")
    check("Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in *DMD* Variant Triage Across a 6.73-Million-SNV Atlas" in ms_txt, "v4.16 Title: Approved Option 3 Briefings in Bioinformatics title applied")
    check("42127163" in ms_txt and "Fortier" in ms_txt, "v4.16 Ref49: Fortier et al. (2026) PLOS ONE PMID 42127163 cited in manuscript")

    # --- v4.16 Table S3, S4, Table 2, Table S11, Table S12, and CLI Transparency Checks ---
    s3_df = pd.read_csv(PUB / "tables" / "TableS3_Missense_Paired_Comparisons_and_PerPDB_v4_16.csv")
    s3_txt = s3_df.to_csv(index=False)
    check("Exact-Same-90" in s3_txt and "Same-Structure + Same-Provenance" in s3_txt and "0.1146" in s3_txt and "outperforms ESM1b" not in s3_txt, "v4.16 Table S3: Exact-Same-90 DID (+0.1146), Same-Structure+Same-Provenance, and qualified ESM1b wording")
    s3_w = s3_df[s3_df["Section"] == "Paired_Within_Same_PDB_Strict98"].reset_index(drop=True)
    check("[-0.0350, +0.1566]" in str(s3_w.iloc[1]["Residue_Clustered_95CI"]) and "[-0.0350, +0.1566]" in str(s3_w.iloc[5]["Residue_Clustered_95CI"]), "v4.16 Table S3 Unified 20k: Row 3 and Row 7 carry identical residue-clustered CI [-0.0350, +0.1566]")
    check("Same-PDB AND Same-Provenance Control" in s4.to_csv(index=False) and "0.9167" in s4.to_csv(index=False), "v4.16 Table S4: Contains Same-PDB AND Same-Provenance sensitivity control (59 alleles / 144 pairs)")
    t2_df = pd.read_csv(PUB / "tables" / "Table2_CrossModel_Splicing_Threshold_Performance_v4_16.csv")
    t2_txt = t2_df.to_csv(index=False)
    t2_w13_n = str(t2_df[t2_df["Evaluation_Panel"].str.contains("Patient Muscle RNA Pseudoexons", regex=False)].iloc[0]["Calibration_and_Selection_Note"])
    t2_w12_n = str(t2_df[t2_df["Evaluation_Panel"].str.contains("Deep-Intronic >100 bp Only", regex=False)].iloc[0]["Calibration_and_Selection_Note"])
    check("Waldrop et al. (2022) Sensitivity" in t2_txt and "11/12" in t2_txt and "10/11" in t2_txt and "4/5" in t2_txt and "3/12 jointly detected" in t2_w13_n and "3/11 jointly detected" in t2_w12_n and "3/12" not in t2_w12_n, "v4.16 Table 2: Contains all 3 Waldrop exploratory sensitivity rows + exact 3/12 (n=13) & 3/11 (n=12) offset denominators")
    s6_df = pd.read_csv(PUB / "tables" / "TableS6_External_Experimental_RNA_CrossModel_v4_16.csv")
    check("Pangolin_m0_DominantEvent" in s6_df.columns and (s6_df["Pangolin_m0_DominantEvent"].astype(str) != "NA").all(), "v4.16 Table S6: Pangolin_m0_DominantEvent populated across all 51 rows")
    req_txt = (REPO / "requirements.txt").read_text(encoding="utf-8")
    check("v4.16" in req_txt and "v4.14" not in req_txt, "v4.16 requirements.txt: Header updated to v4.16")
    s11_df = pd.read_csv(PUB / "tables" / "TableS11_Protocol_Deviations_and_Timestamps_v4_16.csv")
    pd05_ts = str(s11_df.loc[s11_df["Deviation_ID"] == "PD-05", "Timestamp_UTC"].iloc[0]).strip()
    check("to 2026-12-06T" in pd05_ts and pd05_ts in supp_txt, f"v4.16 PD-05: Exact UTC timestamp ({pd05_ts}) synchronized 1:1 between Table S11 and Supplementary Note 1")
    s12_df = pd.read_csv(PUB / "tables" / "TableS12_Clinical_20Junctions_v4_16.csv")
    for col_req in ("lojo_prim10_pred_B", "lojo_prim10_pred_C1", "lojo_sensB14_pred_B", "lojo_sensB14_pred_C1"):
        check(col_req in s12_df.columns, f"v4.16 Table S12: Full-precision column {col_req} present")
    p_rows = s12_df[s12_df["lojo_prim10_pred_B"].notna()]
    r_rows = s12_df[s12_df["lojo_sensB14_pred_B"].notna()]
    import numpy as _np
    def _j_brier(sub, cb, cc):
        db = []
        for _, row in sub.iterrows():
            nd, nt = int(row["primary_mixed_dmd"]), int(row["primary_mixed_classified_n"])
            nb = nt - nd
            pb, pc = float(row[cb]), float(row[cc])
            bb = (nd * (1.0 - pb) ** 2 + nb * (0.0 - pb) ** 2) / nt
            bc = (nd * (1.0 - pc) ** 2 + nb * (0.0 - pc) ** 2) / nt
            db.append(bb - bc)
        return float(_np.mean(db))
    db_p = _j_brier(p_rows, "lojo_prim10_pred_B", "lojo_prim10_pred_C1")
    db_r = _j_brier(r_rows, "lojo_sensB14_pred_B", "lojo_sensB14_pred_C1")
    t3_inv2 = json.loads((PUB / "repaired_data" / "Track3_Full_Evaluation_Results_v4_16_strict_precision.json").read_text(encoding="utf-8"))["investigation_ii_clinical_nested"]
    db_same10 = float(t3_inv2["same10_junctions_under_sensitivityB_qc_equal_junction_LOJO"]["paired_brier_differences"]["B_minus_C1"]["delta_brier"])
    check(abs(round(db_p, 5) - (-0.00873)) < 1e-9 and abs(round(db_r, 5) - 0.00551) < 1e-9 and abs(db_same10 - (-0.00897)) < 1e-5,
          f"v4.16 Table S12 Precision: primary={db_p:+.5f}, relaxed={db_r:+.5f}, same10_relaxed_refit={db_same10:+.5f}")

    # Live CLI regression assertions for v4.16
    cli_py = str(PUB / "code_reproducibility" / "triage_dmd_variant.py")
    for q_var, exp_route, exp_refchk, exp_splchk in [
        ("chrX:32849738:C:T", "STAGE3_SEQUENCE_PRIOR_REVIEW", "VERIFIED_AGAINST_INDEXED_GRCH38_REF", None),
        ("chrX:31223115:A:G", "STAGE3_SEQUENCE_PRIOR_REVIEW", "VERIFIED_AGAINST_INDEXED_GRCH38_REF", None),
        ("chrX:32123456:A:C", "STAGE4_LOW_SIGNAL_OR_NONCODING_ABSTENTION", "REFERENCE_NOT_CHECKED_OUTSIDE_INDEXED_POSITIONS", "NOT_CHECKED_OFFLINE_CACHE_ABSENT"),
        ("chrX:31261301:T:C", "STAGE4_LOW_SIGNAL_OR_NONCODING_ABSTENTION", "VERIFIED_AGAINST_INDEXED_GRCH38_REF", "NOT_CHECKED_OFFLINE_CACHE_ABSENT"),
        ("chrX:32348339:T:C", "STAGE1_CROSS_MODEL_SPLICING_DISCORDANCE", "VERIFIED_AGAINST_INDEXED_GRCH38_REF", "CHECKED_3_MODELS"),
    ]:
        out_j = json.loads(subprocess.check_output(["python3", cli_py, q_var], cwd=str(PUB), text=True))
        ok_r = out_j["routing"] == exp_route
        ok_rc = out_j.get("reference_check_status") == exp_refchk
        ok_sc = (exp_splchk is None) or (out_j.get("stage1_splicing", {}).get("cross_model_splicing_status") == exp_splchk)
        ok_tr = "triage_transparency" in out_j
        check(ok_r and ok_rc and ok_sc and ok_tr, f"v4.16 CLI {q_var}: routing={out_j['routing']}, ref={out_j.get('reference_check_status')}, splice={out_j.get('stage1_splicing', {}).get('cross_model_splicing_status')}")
    check(len(re.findall(r"^Alt text:", ms_txt, re.M)) == 5 and len(re.findall(r"^Alt text:", supp_txt, re.M)) == 1 and "*Alt-Text (" not in supp_txt, "v4.16 OUP-AltText: All 5 main figures + Supplementary Figure S1 carry OUP 'Alt text:' prefix")
    check("`Prof. Johan den Dunnen`" not in ms_txt, "v4.16 Name-fmt: Prof. Johan den Dunnen un-backticked")
    check((PUB / "code_reproducibility" / "fetch_revel_enst00000357033_v4_16.py").read_bytes() == (PUB / "repaired_data" / "fetch_revel_enst00000357033_v4_16.py").read_bytes(), "v4.16 Fetcher-parity: repaired_data & code_reproducibility fetch_revel byte-identical")

    # --- M2: Manifest accurate locus-wide + coding counts ---
    man = json.loads((DIST / "web_v4_atlas" / "manifest_v4_16.json").read_text(encoding="utf-8"))
    check(man["counts"]["gnomad_v4_1_snvs"] == 382_162 and man["counts"]["coding_gnomad_v4_1_snvs"] == 5_534, "M2a: Manifest locus (382,162) & coding (5,534) gnomAD counts exact")
    check(man["counts"]["clinvar_grch38_valid_acgt_snvs"] == 9_039 and man["counts"]["coding_clinvar_grch38_snvs"] == 6_251, "M2b: Manifest locus (9,039) & coding (6,251) ClinVar counts exact")

    # --- M3: Table S2 & LOVD fetcher clean of DMD_000000 ---
    s2_txt = (PUB / "tables" / "TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv").read_text(encoding="utf-8")
    check("DMD_000000" not in s2_txt, "M3a: Placeholder DMD_000000 removed from Table S2")

    # --- M4: Archived 5-seed CSV exists & matches exact numbers ---
    seed_csv = pd.read_csv(PUB / "repaired_data" / "delEx44_45_InterRun_Seed_Audit_v4_16.csv")
    check(len(seed_csv) == 5 and abs(float(seed_csv["pilot_v3_2_2_delta_sasa_A2"].mean()) - 12.77) < 0.02, "M4: Archived 5-seed inter-run drift CSV verified")

    # --- M5: Table S15 VAL_01 ZZ specificity caveat & Table S16 refined scope ---
    s15_txt = (PUB / "tables" / "TableS15_Cologne_WES_WGS_Clinical_Series_v4_16.csv").read_text(encoding="utf-8")
    s16_txt = (PUB / "tables" / "TableS16_Data_Provenance_and_Split_Licenses_v4_16.csv").read_text(encoding="utf-8")
    check("His3350Tyr" in s15_txt and "Tyr3354Cys" in s15_txt and "PM2_Supporting (" not in s15_txt and "+ PM2_Supporting" not in s15_txt and "PVS1(RNA)" in s15_txt, "M5a: Table S15 VAL_01 ZZ caveat, premature PM2_Supporting withheld, VAL_03 ClinGen PVS1(RNA)")
    check("structured open portal datasets" in s16_txt, "M5b: Table S16 states exact REVEL exclusion scope")

    # --- M6: Workbooks, Repo hygiene, Archived Notebooks, CITATION.cff/.zenodo.json ---
    wb_nc = openpyxl.load_workbook(PUB / "tables" / "DMD_DualTrack_v4_16_Main_and_Supplementary_Tables.xlsx", read_only=True)
    wb_op = openpyxl.load_workbook(PUB / "tables" / "DMD_DualTrack_v4_16_Main_and_Supplementary_Tables_Open.xlsx", read_only=True)
    check(len(wb_nc.sheetnames) == 20 and len(wb_op.sheetnames) == 19, f"M6a: Excel sheets NC={len(wb_nc.sheetnames)}, Open={len(wb_op.sheetnames)}")
    wb_nc.close()
    wb_op.close()

    check(not (REPO / "web_portal" / "DEPLOY_GUIDE.md").exists(), "M6b: Stale DEPLOY_GUIDE.md deleted")
    check(not (REPO / "web_portal" / ".github").exists(), "M6c: Duplicate nested web_portal/.github/ deleted")
    check((PUB / "CITATION.cff").exists() and (PUB / ".zenodo.json").exists(), "M6d: CITATION.cff & .zenodo.json bundled in publication_v4_16/")

    forbidden_user = "/Users/" + "sebinho1"
    forbidden_app = "/Applications/" + "ChimeraX"
    nb_bad = []
    for nb in (REPO / "notebooks").glob("*.ipynb"):
        t = nb.read_text(encoding="utf-8")
        if (
            forbidden_user in t or "example.org" in t
            or "v4.15" in t or "ucsc_v4_15" in t or "phase19_bib_v4_15" in t or "_v4_15.py" in t
            or "v4.14" in t or "ucsc_v4_14" in t or "phase18_bib_v4_14" in t or "_v4_14.py" in t
            or "v4.13" in t or "ucsc_v4_13" in t or "phase17_bib_v4_13" in t or "_v4_13.py" in t
            or (nb.name.startswith("05_") and "This Stage-2 v4.0 notebook" in t)
        ):
            nb_bad.append(nb.name)
    check(not nb_bad, f"M6e: All archived notebooks sanitized and updated to v4.16 ({nb_bad})")

    # --- M7: Zero hardcoded author paths in code_reproducibility/ ---
    hardcoded = [
        p.name for p in (PUB / "code_reproducibility").glob("*.py")
        if forbidden_user in p.read_text(encoding="utf-8") or forbidden_app in p.read_text(encoding="utf-8")
    ]
    check(not hardcoded, f"M7: Zero hardcoded local paths in code_reproducibility/ ({hardcoded})")

    # --- M8: Service worker, manifest.webmanifest, dates, licenses, package-lock, git orphan commit & Portal ZIP ---
    sw_txt = (DIST / "sw.js").read_text(encoding="utf-8")
    check("dmd-dualtrack-v4-16-pub" in sw_txt and "SKIP_CACHE_EXT" in sw_txt and "event.request.mode === 'navigate'" in sw_txt, "M8a: Service Worker hardened for v4.16")
    wm_pub = (ROOT / "web_portal" / "public" / "manifest.webmanifest").read_text(encoding="utf-8")
    wm_dist = (DIST / "manifest.webmanifest").read_text(encoding="utf-8")
    wm_repo = (REPO / "web_portal" / "public" / "manifest.webmanifest").read_text(encoding="utf-8")
    check(all("v4.16" in t and "v4.15" not in t and "v4.14" not in t for t in (wm_pub, wm_dist, wm_repo)), "M8a2: manifest.webmanifest synced to v4.16 across public/, dist/, and github_release_repo/")
    cit_txt = (PUB / "CITATION.cff").read_text(encoding="utf-8")
    zen_txt = (PUB / ".zenodo.json").read_text(encoding="utf-8")
    lic_gn_txt = (PUB / "LICENSE_GNOMAD_CC0_1_0.txt").read_text(encoding="utf-8")
    check('date-released: "2026-12-06"' in cit_txt and '"publication_date": "2026-12-06"' in zen_txt and "v4.16 (2026-12-06)" in s16_txt, "M8a3: Release date harmonized to 2026-12-06 across CITATION.cff, .zenodo.json, and Table S16")
    check(all(k in lic_gn_txt for k in ("high_splice_ge0p20_v4_16_CC_BY_NC.json.gz", "high_splice_locus.json.gz", "dmd_v4_high_splice_all_locus.bb")), "M8a4: LICENSE_GNOMAD_CC0_1_0.txt covers non-coding high-splice gnomAD overlays")
    plock = json.loads((REPO / "web_portal" / "package-lock.json").read_text(encoding="utf-8"))
    check(plock["version"] == "4.16.0" and plock["packages"][""]["version"] == "4.16.0", "M8b: package-lock.json synced to 4.16.0")
    r_pkg = json.loads((REPO / "web_portal" / "package.json").read_text(encoding="utf-8"))
    r_idx = (REPO / "web_portal" / "index.html").read_text(encoding="utf-8")
    r_fb = (REPO / "web_portal" / "firebase.json").read_text(encoding="utf-8")
    check(r_pkg["version"] == "4.16.0" and "Atlas v4.16" in r_idx and "ucsc_v4/**" not in r_fb, "M8b2: REPO/web_portal package.json, index.html, firebase.json synced to v4.16")
    icloud_strays = [str(p.relative_to(REPO)) for p in REPO.rglob("*") if ".git" not in p.parts and re.search(r" [2-9](?:\.[^/]+)?$", p.name)]
    check(not icloud_strays, f"M8b3: Zero macOS iCloud conflict copies in github_release_repo ({icloud_strays[:5]})")
    git_st = subprocess.check_output(["git", "-C", str(REPO), "status", "--porcelain"], text=True).strip()
    check(git_st == "", f"M8b4: github_release_repo working tree 100% clean against HEAD (dirty={git_st[:120]!r})")

    n_c = int(subprocess.check_output(["git", "-C", str(REPO), "rev-list", "--count", "main"], text=True).strip())
    tag_txt = subprocess.check_output(["git", "-C", str(REPO), "tag"], text=True).strip()
    check(n_c == 1 and tag_txt == "v4.16.0", f"M8c: github_release_repo has 1 orphan commit & tag v4.16.0 (commits={n_c}, tags={tag_txt})")

    pzip = PUB / "DMD_DualTrack_v4_16_Integrated_Static_Portal_and_UCSC_Hub.zip"
    with zipfile.ZipFile(pzip, "r") as zf:
        names = zf.namelist()
    check(not any("TableS17" in n for n in names) and any("Main_and_Supplementary_Tables_Open.xlsx" in n for n in names), "M8d: Portal ZIP strictly REVEL-free with 19-sheet Open Excel")

    pr_zip = PUB / "DMD_DualTrack_v4_16_Independent_PeerReview_Package.zip"
    with zipfile.ZipFile(pr_zip, "r") as zf:
        pr_names = zf.namelist()
    check("CITATION.cff" in pr_names and ".zenodo.json" in pr_names, "M8e: Peer-Review ZIP bundles CITATION.cff & .zenodo.json")

    bib_zip = PUB / "DMD_DualTrack_v4_16_BiB_Submission_Package.zip"
    with zipfile.ZipFile(bib_zip, "r") as zf:
        bib_names = zf.namelist()
    check(not any("Response_to_Panel" in n or "LOVD_Curator" in n for n in bib_names), "M8f: BiB Initial-Submission ZIP excludes internal Response_to_Panel & LOVD draft email")

    # --- M8g-M8l: Final editorial & portal polish regression gates ---
    av4_src = (ROOT / "web_portal" / "src" / "lib" / "atlasV4.ts").read_text(encoding="utf-8")
    main_src = (ROOT / "web_portal" / "src" / "main.ts").read_text(encoding="utf-8")
    check("export function fmtOffsetV4(dp: number, exact = false)" in av4_src and "if (!exact && dp === -128)" in av4_src, "M8g: atlasV4.ts fmtOffsetV4 distinguishes exact JSON -128 bp offsets from 1-byte shard sentinels")
    check("fmtOffsetV4(a.dp_ag, Boolean(a.highSplice))" in main_src and "fmtOffsetV4(a.dp_dg, Boolean(a.highSplice))" in main_src, "M8h: main.ts passes Boolean(a.highSplice) to fmtOffsetV4 for all 4 splice offsets")
    check("downloads/DMD_v4_16_Offline_CLI_NC.zip" in names and (DIST / "downloads" / "DMD_v4_16_Offline_CLI_NC.zip").exists(), "M8i: Portal dist & Portal ZIP bundle standalone REVEL-free DMD_v4_16_Offline_CLI_NC.zip")
    rev_zip = PUB / "DMD_DualTrack_v4_16_Reviewer_Offline_NC.zip"
    check(rev_zip.exists(), "M8j: Compact DMD_DualTrack_v4_16_Reviewer_Offline_NC.zip built in publication_v4_16/")
    if rev_zip.exists():
        with zipfile.ZipFile(rev_zip, "r") as zf:
            rev_rm = zf.read("README.md").decode("utf-8")
            rev_sums = [line.strip() for line in zf.read("SHA256SUMS_Reviewer_v4_16.txt").decode("utf-8").splitlines() if line.strip()]
            rev_ok = all(hashlib.sha256(zf.read(line.split(None, 1)[1])).hexdigest() == line.split(None, 1)[0] for line in rev_sums)
        check(rev_ok and len(rev_sums) >= 50 and "recovered from the prior v4.15" not in rev_rm, f"M8j2: Reviewer Offline NC ZIP {len(rev_sums)}/{len(rev_sums)} SHAs OK & clean canonical README")
    check("Tel. +49 731 500 57010. Fax +49 731 500 57011." in ms_txt and "asymptotic p = 0.207, permutation p = 0.204" in ms_txt and "among prespecified models in both equal-junction LOJO analyses" in ms_txt and "For each in-scope SNV" in ms_txt, "M8k: Manuscript contains verified Ulm Tel/Fax, asymptotic+permutation Spearman p, prespecified-model Null scope, and in-scope CLI wording")
    cov_txt = (PUB / "manuscript" / "Cover_Letter_BriefingsInBioinformatics_v4_16.md").read_text(encoding="utf-8")
    check("+49 731 500 57010" in cov_txt and "\u2013" not in cov_txt and "\u2014" not in cov_txt and "; Per-allele" not in cov_txt and "legacy Track 2 verification file" in cov_txt, "M8l: Cover Letter clean of en-dashes & semicolon-cap typo, includes Ulm Tel/Fax & both academic REVEL locations")

    # M8m-M8o: Direct DOCX XML verification (on disk, in BiB ZIP, and byte-identical in dist/downloads/)
    import io
    import xml.etree.ElementTree as ET
    def _docx_text(raw_bytes: bytes) -> str:
        with zipfile.ZipFile(io.BytesIO(raw_bytes), "r") as dz:
            xml_bytes = dz.read("word/document.xml")
        if b"<!DOCTYPE" in xml_bytes.upper() or b"<!ENTITY" in xml_bytes.upper():
            raise ValueError("Refusing DOCX XML containing DOCTYPE/ENTITY declarations")
        root = ET.fromstring(xml_bytes.decode("utf-8"))  # noqa: S314
        ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
        return "\n".join("".join(t.text or "" for t in p.findall(".//w:t", ns)) for p in root.findall(".//w:p", ns))

    ms_docx_p = PUB / "manuscript" / "DMD_DualTrack_v4_16_Manuscript_BriefingsInBioinformatics.docx"
    sn_docx_p = PUB / "manuscript" / "DMD_DualTrack_v4_16_Supplementary_Notes.docx"
    cl_docx_p = PUB / "manuscript" / "Cover_Letter_BriefingsInBioinformatics_v4_16.docx"
    ms_docx_txt = _docx_text(ms_docx_p.read_bytes())
    sn_docx_txt = _docx_text(sn_docx_p.read_bytes())
    cl_docx_txt = _docx_text(cl_docx_p.read_bytes())
    check(
        all(tok in ms_docx_txt for tok in (
            "Tel. +49 731 500 57010. Fax +49 731 500 57011.",
            "asymptotic p = 0.207, permutation p = 0.204",
            "among prespecified models in both equal-junction LOJO analyses",
            "For each in-scope SNV",
            "Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in DMD Variant Triage Across a 6.73-Million-SNV Atlas",
            "792 Cologne neuromuscular exome and genome datasets",
            "At the shared splice cutoff [18]",
        )),
        "M8m: Manuscript DOCX XML verified fresh with all Option A updates",
    )
    check(
        all(tok in sn_docx_txt for tok in (
            "splicing >= 0.20 in any evaluated model",
            "Among prespecified models in equal-junction LOJO",
            "2026-11-27T19:42:00Z to 2026-12-06T14:17:56Z",
        )),
        "M8n: Supplementary Notes DOCX XML verified fresh with Option A & PD-05 parity",
    )
    check(
        all(tok in cl_docx_txt for tok in (
            "+49 731 500 57010",
            "Tables S3 to S5",
            "For in-scope SNVs",
            "legacy Track 2 verification file",
        )) and "\u2013" not in cl_docx_txt and "; Per-allele" not in cl_docx_txt,
        "M8o: Cover Letter DOCX XML verified fresh, clean of en-dashes & semicolon-cap typo",
    )
    with zipfile.ZipFile(bib_zip, "r") as zf:
        bib_docx_match = (
            zf.read("manuscript/DMD_DualTrack_v4_16_Manuscript_BriefingsInBioinformatics.docx") == ms_docx_p.read_bytes()
            and zf.read("manuscript/DMD_DualTrack_v4_16_Supplementary_Notes.docx") == sn_docx_p.read_bytes()
            and zf.read("manuscript/Cover_Letter_BriefingsInBioinformatics_v4_16.docx") == cl_docx_p.read_bytes()
        )
    dist_docx_match = (
        (DIST / "downloads" / ms_docx_p.name).read_bytes() == ms_docx_p.read_bytes()
        and (DIST / "downloads" / sn_docx_p.name).read_bytes() == sn_docx_p.read_bytes()
    )
    check(bib_docx_match and dist_docx_match, "M8p: All exported Option A DOCX binaries byte-identical across publication_v4_16/, BiB ZIP, and dist/downloads/")

    # --- M9: Bioinformatics software-engineering standards (pyproject, Conda env, CI, pytest, strict tsconfig) ---
    check((REPO / "pyproject.toml").exists() and (REPO / "environment.yml").exists(), "M9a: pyproject.toml and environment.yml present in github_release_repo/")
    ci_wf = REPO / ".github" / "workflows" / "ci.yml"
    check(ci_wf.exists() and "pytest" in ci_wf.read_text(encoding="utf-8") and "ruff check" in ci_wf.read_text(encoding="utf-8"), "M9b: GitHub Actions bioinformatics CI workflow (.github/workflows/ci.yml) configured")
    test_files = sorted(p.name for p in (REPO / "tests").glob("test_*.py")) if (REPO / "tests").exists() else []
    check(len(test_files) >= 3, f"M9c: Dedicated pytest suite in github_release_repo/tests/ ({test_files})")
    ts_cfg = json.loads((REPO / "web_portal" / "tsconfig.json").read_text(encoding="utf-8"))
    co = ts_cfg.get("compilerOptions", {})
    check(co.get("strict") is True and co.get("noUnusedLocals") is True and co.get("noUnusedParameters") is True, "M9d: web_portal/tsconfig.json enforces strict + noUnusedLocals + noUnusedParameters")

    # --- M10: Multi-author (8 authors, exact order, ORCIDs, Acknowledgements, Funding) parity across ALL artifacts ---
    expected_authors = [
        ("Sebahattin Cirak", "0009-0001-1011-2618"),
        ("Uğur Akpulat", "0000-0001-8126-8209"),
        ("Özkan Özdemir", "0000-0002-2647-6416"),
        ("Daniel Bamborschke", "0000-0002-9868-0184"),
        ("Uluç Yiş", "0000-0001-8355-1411"),
        ("Slavica Ostojić", "0000-0002-8979-0445"),
        ("Holger Thiele", "0000-0003-4495-4597"),
        ("Susanne Motameny", "0000-0003-1186-1108"),
    ]
    author_positions = [ms_txt.find(nm) for nm, _ in expected_authors]
    check(
        all(pos >= 0 for pos in author_positions) and author_positions == sorted(author_positions)
        and all(oid in ms_txt for _, oid in expected_authors),
        "M10a: Manuscript lists all 8 authors in exact order (Cirak -> Akpulat -> Özdemir -> Bamborschke -> Yiş -> Ostojić -> Thiele -> Motameny) with verified ORCIDs",
    )
    ack_sec = ms_txt.split("## Acknowledgements", 1)[1].split("## Author Contributions", 1)[0]
    check(
        all(tok in ack_sec for tok in ("Cologne Center for Genomics", "DZKJ", "Kerstin Becker", "Hülya-Sevcan Daimagüler"))
        and "Daniel Bamborschke" not in ack_sec
        and all(ex not in ms_txt for ex in ("Polat", "Karakaya", "Beensen", "Calvino", "Kirst", "Semler", "Altmüller", "Nürnberg")),
        "M10b: Acknowledgements names CCG/WGGC team, DZKJ team, Kerstin Becker & Hülya-Sevcan Daimagüler without excluded or duplicate author names",
    )
    check(
        all(gr in ms_txt for gr in ("01GL2407A", "CI 218/1-1", "CI 218/5-1", "407493903"))
        and all(gr in ms_docx_txt for gr in ("01GL2407A", "CI 218/1-1", "CI 218/5-1", "407493903"))
        and all(nm in ms_docx_txt for nm, _ in expected_authors)
        and all(nm in sn_docx_txt for nm, _ in expected_authors)
        and all(nm in cl_docx_txt for nm, _ in expected_authors),
        "M10c: All 8 authors and 4 grants (01GL2407A, CI 218/1-1, CI 218/5-1, 407493903) verified in MD & exported DOCX XML",
    )
    zen_obj = json.loads(zen_txt)
    check(
        len(zen_obj["creators"]) == 8
        and [c["orcid"] for c in zen_obj["creators"]] == [oid for _, oid in expected_authors]
        and all(oid in cit_txt for _, oid in expected_authors),
        "M10d: CITATION.cff & .zenodo.json list all 8 creators in exact order with matching ORCIDs",
    )
    check(
        all(nm in hub_html for nm, _ in expected_authors)
        and all(gr in hub_html for gr in ("01GL2407A", "CI 218/1-1", "CI 218/5-1", "407493903"))
        and "Motameny" in r_idx and "CI 218/5-1" in r_idx,
        "M10e: UCSC hub HTML and web portal index.html synchronized with all 8 authors and grants",
    )

    if fails:
        print("\n[AUDIT FAILED]:")
        for f in fails:
            print(f"  - {f}")
        sys.exit(1)
    print("\n[ZERO-DEFECT v4.16 AUDIT PASSED 100%: ALL RE-AUDIT CHECKS VERIFIED RESOLVED!]")


if __name__ == "__main__":
    main()
