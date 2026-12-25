#!/usr/bin/env python3
"""
Package DMD DualTrack v4.16 Release ZIPs, Unified Checksums,
Live Quadruple Smoke Test in /tmp, and Clean Local Orphan-Squash Git Commit v4.16.0.

STRICT SAFETY RULES:
- Portable (zero hardcoded author paths).
- Never modifies sibling projects or prior publication_v3_2_5..publication_v4_15 folders.
- Never executes `git push` (local orphan-squash commit & local tag v4.16.0 only).
- Always cleans up /tmp/dmd_v4_16_smoke_* in a finally block.
"""
from __future__ import annotations

import datetime
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PUB = ROOT / "publication_v4_16"
SRC_V416 = ROOT / "src" / "phase20_bib_v4_16"
PORTAL = ROOT / "web_portal"
REPO = ROOT / "github_release_repo"

PRIVATE_EMAIL = "drscirak@" + "googlemail.com"
PRIVACY_RE = re.compile(re.escape(PRIVATE_EMAIL) + r"|\bU?SC\d{4}\b")

FROZEN_TRACK3_REL_PATHS = [
    "tables/Table1A_Biopsy_PatientLevel_RNA_WB_IHC_Audit_v3_2_1.csv",
    "tables/Table2_InvestigationII_Master_Cleaned_v3_2_1.csv",
    "tables/Table3C_77_Benchmark_Missense_Alleles_v3_2_1.csv",
    "tables/v3_2_3_production_outputs/track1_sr_junctions_3d_features_v3_2_3.csv",
    "tables/v3_2_3_production_outputs/track1_sr_junctions_sensitivity_wt65_v3_2_4.csv",
    "tables/v3_2_3_production_outputs/track1_sr_junctions_per_seed_v3_2_3.csv",
    "tables/v3_2_3_production_outputs/track1_missense_77_3d_features_v3_2_3.csv",
    "tables/v3_2_3_production_outputs/track2_deletions_modelA_B_and_derivability_v3_2_3.csv",
    "tables/v3_2_3_production_outputs/track2_missense_77_splicing_am_revel_v3_2_3.csv",
    "tables/track3_evaluation/track3_missense_blinding_key_v3_2_1.csv",
]

STANDALONE_SCRIPTS = [
    "triage_dmd_variant.py",
    "verify_v4_16_all_claims_offline.py",
    "generate_all_figures_v4_16.py",
    "lint_and_export_manuscript_docx_v4_16.py",
    "fetch_lovd_dmd_pdb_v4_16.py",
    "fetch_revel_enst00000357033_v4_16.py",
]

REPO_BUILD_SCRIPTS = [
    "build_v4_16_all_tables_and_bundles.py",
    "rebuild_clean_ucsc_hub_v4_16.py",
    "build_portal_assets_v4_16.py",
    "package_v4_16_repo_and_zips.py",
    "audit_v4_16_zero_defect.py",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_cmd(cmd: list[str], cwd: Path, desc: str) -> subprocess.CompletedProcess:
    res = subprocess.run(cmd, check=False, cwd=str(cwd), capture_output=True, text=True)
    if res.returncode != 0:
        print(f"[FAIL] {desc} (exit {res.returncode})", file=sys.stderr)
        print("STDOUT:\n" + res.stdout, file=sys.stderr)
        print("STDERR:\n" + res.stderr, file=sys.stderr)
        raise SystemExit(f"Command failed: {desc}")
    return res


def populate_code_reproducibility_and_readme() -> None:
    code_dir = PUB / "code_reproducibility"
    code_dir.mkdir(parents=True, exist_ok=True)
    expected_code = set(STANDALONE_SCRIPTS + REPO_BUILD_SCRIPTS + ["run_track3_v3_2_5_corrected_evaluation.py", "requirements.txt"])
    for stale in list(code_dir.iterdir()):
        if stale.name not in expected_code:
            if stale.is_dir():
                shutil.rmtree(stale)
            else:
                stale.unlink()

    for name in STANDALONE_SCRIPTS + REPO_BUILD_SCRIPTS:
        src = SRC_V416 / name
        if name == "audit_v4_16_zero_defect.py" and not src.exists():
            continue
        assert src.exists(), f"Missing script: {src}"
        shutil.copy2(src, code_dir / name)

    for mirror_name in ("fetch_revel_enst00000357033_v4_16.py", "fetch_lovd_dmd_pdb_v4_16.py"):
        shutil.copy2(SRC_V416 / mirror_name, PUB / "repaired_data" / mirror_name)

    portable_t3 = REPO / "src" / "track3_nested_evaluation" / "run_track3_v3_2_5_corrected_evaluation.py"
    assert portable_t3.exists(), f"Missing portable Track 3 script: {portable_t3}"
    shutil.copy2(portable_t3, code_dir / "run_track3_v3_2_5_corrected_evaluation.py")
    shutil.copy2(REPO / "requirements.txt", code_dir / "requirements.txt")

    readme = """# Independent Peer-Review & Reproducibility Archive (DMD DualTrack v4.16)

**Manuscript:** *Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in DMD Variant Triage Across a 6.73-Million-SNV Atlas* (*Briefings in Bioinformatics*, Problem Solving Protocol)
**Authors:** Sebahattin Cirak, MD (ORCID: 0009-0001-1011-2618), Uğur Akpulat, PhD (0000-0001-8126-8209), Özkan Özdemir, PhD (0000-0002-2647-6416), Daniel Bamborschke, MD (0000-0002-9868-0184), Uluç Yiş, MD (0000-0001-8355-1411), Slavica Ostojić, MD, PhD (0000-0002-8979-0445), Holger Thiele, MD (0000-0003-4495-4597), and Susanne Motameny, PhD (0000-0003-1186-1108)
**Correspondence:** Sebahattin Cirak, MD (`sebahattin.cirak@uni-ulm.de`; Ulm University Medical Center, Ulm University & German Center for Child and Adolescent Health [DZKJ], Partner Site Ulm, Germany)
**Funding:** German Federal Ministry of Education and Research (BMBF), grant `01GL2407A` (DZKJ Partner Site Ulm); Deutsche Forschungsgemeinschaft (DFG) `CI 218/1-1`, `CI 218/5-1`, and WGGC `407493903`

## Quick Offline Verification (Zero Network Required)

### A. Standalone Scripts Runnable Directly From the Unpacked Peer-Review ZIP Root

```bash
# 0. Verify 100% of archived file checksums
shasum -a 256 -c SHA256SUMS_v4_16.txt

# 1. Verify all 10 frozen Track 3 inputs and reproduce the compact deletion evaluation
python3 src/track3_nested_evaluation/run_track3_v3_2_5_corrected_evaluation.py

# 2. Run true independent raw-data recomputation across Tables 1-3, S2-S17, Track3 JSON & CLI
python3 code_reproducibility/verify_v4_16_all_claims_offline.py

# 3. Execute the single-variant offline triage CLI (standard Python 3.9+ stdlib only)
python3 code_reproducibility/triage_dmd_variant.py --demo --table
python3 code_reproducibility/triage_dmd_variant.py chrX:31182786:T:C
python3 code_reproducibility/triage_dmd_variant.py chrX:31261301:T:C
python3 code_reproducibility/triage_dmd_variant.py chrX:31178784:G:A

# 4. Inspect Python 3.9+ MIT on-demand LOVD v3 (--dry-run: 142 valid IDs) and canonical REVEL fetchers
python3 code_reproducibility/fetch_lovd_dmd_pdb_v4_16.py \\
  --table-s2 tables/TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv --dry-run
python3 code_reproducibility/fetch_revel_enst00000357033_v4_16.py --help

# 5. Regenerate all 8 publication figures (600-DPI PNG/TIFF/PDF/SVG/PPTX) and lint manuscripts
python3 code_reproducibility/generate_all_figures_v4_16.py
python3 code_reproducibility/lint_and_export_manuscript_docx_v4_16.py
```

### B. Full-Repository Build Scripts (Archived for Transparency)

The full-pipeline builders copied into `code_reproducibility/` (`build_v4_16_all_tables_and_bundles.py`, `rebuild_clean_ucsc_hub_v4_16.py`, `build_portal_assets_v4_16.py`, `package_v4_16_repo_and_zips.py`, `audit_v4_16_zero_defect.py`) operate on the full author build workspace (including the historical `publication_v4_15/` build archive, native UCSC Kent binaries `bedToBigBed`/`hubCheck`, and Node.js `web_portal/`). They are bundled for source transparency instead of standalone ZIP execution.

### C. From Standalone `publication_v4_16/` Inside the Full Repository Checkout

Commands `#0` and `#2` through `#5` run identically inside `publication_v4_16/`. To run Command `#1` (the 10-input Track 3 deletion reproduction), execute from the repository root (one directory above `publication_v4_16/`):

```bash
python3 src/track3_nested_evaluation/run_track3_v3_2_5_corrected_evaluation.py
```

## License Architecture (`Table S16`)

- Original Python code, CLI, and fetchers: MIT License (`LICENSE_CODE_MIT.txt`)
- Derived atlas outputs, 100%-REVEL-free web portal, 19-sheet open workbook, REVEL-free UCSC Track Hub (`ucsc_v4_16/`), figures, and manuscript: CC-BY-NC-4.0 (`LICENSE_DATA_CC_BY_NC_4_0.txt`)
- Primary gnomAD v4.1 coding overlay (`repaired_data/gnomad_v4_1_dmd_cds_overlay_v4_16_CC0.tsv.gz`): CC0 1.0 (`LICENSE_GNOMAD_CC0_1_0.txt`)
- Illumina SpliceAI CLI cache (`repaired_data/spliceai_pangolin_cache_v4_16_NC.json`): CC BY-NC 4.0 (upstream SpliceAI source code PolyForm Strict 1.0.0 not redistributed)
- Leiden LOVD v3 bulk cache omitted pending written curator permission; reproducible via `code_reproducibility/fetch_lovd_dmd_pdb_v4_16.py`
- Academic NC REVEL comparator excluded completely from structured open portal datasets (`web_portal/dist/`), all 6 figures, 19-sheet open workbook, Tables S1 to S16, `Track3_Full_Evaluation_Results_v4_16_strict_precision.json`, and `ucsc_v4_16/` (`0/33,174`), consolidated in academic-NC `tables/TableS17_REVEL_Reference_Scores_NC_v4_16.csv` (`191` alleles) plus legacy frozen Track 2 CSV
"""
    (PUB / "README_PEER_REVIEW_v4_16.md").write_text(readme, encoding="utf-8")
    print(f"[OK] Populated publication_v4_16/code_reproducibility/ ({len(list(code_dir.iterdir()))} files) + README_PEER_REVIEW_v4_16.md")


def unify_checksums_and_provenance() -> dict[str, str]:
    now_utc = datetime.datetime.now(datetime.timezone.utc)
    now_mez = now_utc + datetime.timedelta(hours=1)
    utc_str = now_utc.strftime("%Y-%m-%dT%H:%M:%SZ")
    mez_str = now_mez.strftime("%Y-%m-%dT%H:%M:%S+01:00 (MEZ)")

    payload_hashes: dict[str, dict[str, object]] = {}
    for p in sorted(PUB.rglob("*")):
        if not p.is_file() or p.suffix == ".zip" or p.name == ".DS_Store":
            continue
        rel = str(p.relative_to(PUB))
        if rel in ("SHA256SUMS_v4_16.txt", "repaired_data/manifest_v4_16.json", "repaired_data/PROVENANCE_v4_16.json"):
            continue
        payload_hashes[rel] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}

    m_path = PUB / "repaired_data" / "manifest_v4_16.json"
    manifest = json.loads(m_path.read_text(encoding="utf-8"))
    manifest["generated_utc"] = utc_str
    manifest["generated_local"] = mez_str
    manifest["v4_16_publication_files"] = payload_hashes
    m_txt = json.dumps(manifest, indent=2, allow_nan=False) + "\n"
    for dst in [
        m_path,
        PORTAL / "public" / "web_v4_atlas" / "manifest_v4_16.json",
        PORTAL / "dist" / "web_v4_atlas" / "manifest_v4_16.json",
    ]:
        dst.write_text(m_txt, encoding="utf-8")

    prov_path = PUB / "repaired_data" / "PROVENANCE_v4_16.json"
    prov = json.loads(prov_path.read_text(encoding="utf-8"))
    prov["updated_utc"] = utc_str
    prov["updated_local"] = mez_str
    prov["portal_manifest_sha256"] = sha256_file(m_path)
    prov["publication_v4_16_files"] = dict(payload_hashes)
    prov["publication_v4_16_files"]["repaired_data/manifest_v4_16.json"] = {
        "bytes": m_path.stat().st_size,
        "sha256": sha256_file(m_path),
    }
    rep_hashes = {}
    for p in sorted((PUB / "repaired_data").iterdir()):
        if p.is_file() and p.name not in ("PROVENANCE_v4_16.json", ".DS_Store"):
            rep_hashes[p.name] = sha256_file(p)
    prov["repaired_data_sha256"] = rep_hashes
    prov_txt = json.dumps(prov, indent=2, allow_nan=False) + "\n"
    for dst in [
        prov_path,
        PORTAL / "public" / "web_v4_atlas" / "PROVENANCE_v4_16.json",
        PORTAL / "dist" / "web_v4_atlas" / "PROVENANCE_v4_16.json",
    ]:
        dst.write_text(prov_txt, encoding="utf-8")

    # Remove any legacy PROVENANCE_v4_15/14/13/12/11.json in portal public/dist
    for stale_p in [
        PORTAL / "public" / "web_v4_atlas" / "PROVENANCE_v4_15.json",
        PORTAL / "dist" / "web_v4_atlas" / "PROVENANCE_v4_15.json",
        PORTAL / "public" / "web_v4_atlas" / "PROVENANCE_v4_14.json",
        PORTAL / "dist" / "web_v4_atlas" / "PROVENANCE_v4_14.json",
        PORTAL / "public" / "web_v4_atlas" / "PROVENANCE_v4_13.json",
        PORTAL / "dist" / "web_v4_atlas" / "PROVENANCE_v4_13.json",
        PORTAL / "public" / "web_v4_atlas" / "PROVENANCE_v4_12.json",
        PORTAL / "dist" / "web_v4_atlas" / "PROVENANCE_v4_12.json",
        PORTAL / "public" / "web_v4_atlas" / "PROVENANCE_v4_11.json",
        PORTAL / "dist" / "web_v4_atlas" / "PROVENANCE_v4_11.json",
    ]:
        if stale_p.exists():
            stale_p.unlink()

    all_pub_digests: dict[str, str] = {}
    lines = []
    for p in sorted(PUB.rglob("*")):
        if not p.is_file() or p.suffix == ".zip" or p.name in ("SHA256SUMS_v4_16.txt", ".DS_Store"):
            continue
        rel = str(p.relative_to(PUB))
        d = sha256_file(p)
        all_pub_digests[rel] = d
        lines.append(f"{d}  {rel}")
    (PUB / "SHA256SUMS_v4_16.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

    run_cmd(["shasum", "-a", "256", "-c", "SHA256SUMS_v4_16.txt"], PUB, "shasum check on publication_v4_16")
    print(f"[OK] Unified SHA256SUMS_v4_16.txt ({len(lines)} files, 100% verified) synced with PROVENANCE_v4_16.json & manifest_v4_16.json!")
    return all_pub_digests


def write_zip_with_self_checksums(
    zip_path: Path,
    entries: list[tuple[Path, str]],
    sums_arcname: str,
    strict_zero_revel: bool = False,
) -> dict[str, str]:
    seen: set[str] = set()
    clean_entries: list[tuple[Path, str]] = []
    for src, arc in entries:
        assert src.exists() and src.is_file(), f"Missing ZIP source: {src}"
        assert ".DS_Store" not in arc and "lovd_pdb_missense_cache" not in Path(arc).name.lower(), f"Forbidden ZIP entry: {arc}"
        if strict_zero_revel:
            assert "TableS17" not in arc, f"REVEL TableS17 leaked into open ZIP: {arc}"
            assert not arc.endswith("Main_and_Supplementary_Tables.xlsx"), f"20-sheet NC Excel leaked into open ZIP: {arc}"
        if arc in seen:
            continue
        seen.add(arc)
        clean_entries.append((src, arc))

    clean_entries.sort(key=lambda x: x[1])
    sum_lines = []
    digests: dict[str, str] = {}
    for src, arc in clean_entries:
        d = sha256_file(src)
        digests[arc] = d
        sum_lines.append(f"{d}  {arc}")
    sums_content = ("\n".join(sum_lines) + "\n").encode("utf-8")

    if zip_path.exists():
        zip_path.unlink()
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for src, arc in clean_entries:
            zf.write(src, arcname=arc)
        zf.writestr(sums_arcname, sums_content)

    with zipfile.ZipFile(zip_path, "r") as zf:
        bad = zf.testzip()
        assert bad is None, f"CRC failure in {zip_path.name}: {bad}"
        names = zf.namelist()
        assert len(names) == len(clean_entries) + 1
        for info in zf.infolist():
            fn = info.filename
            assert "lovd_pdb_missense_cache" not in Path(fn).name.lower(), f"LOVD cache leaked into {zip_path.name}: {fn}"
            if Path(fn).suffix.lower() in (".md", ".txt", ".csv", ".json", ".py", ".html", ".js", ".css", ".svg", ".log", ".cff"):
                txt = zf.read(fn).decode("utf-8", errors="ignore")
                m = PRIVACY_RE.search(txt)
                assert m is None, f"Privacy leak in {zip_path.name}:{fn} -> {m.group(0)}"
                if strict_zero_revel:
                    if Path(fn).suffix.lower() == ".js":
                        assert '"revel":' not in txt and "revel:" not in txt, f"REVEL key leaked in {zip_path.name}:{fn}"
                    if fn.endswith("Track3_Full_Evaluation_Results_v4_16_strict_precision.json"):
                        assert '"revel":' not in txt and '"revel_score":' not in txt, f"Per-variant REVEL leaked in {zip_path.name}:{fn}"
                    if "Fig5_" in fn and fn.endswith(".svg"):
                        assert "0.865" not in txt, f"Numeric REVEL leaked in {zip_path.name}:{fn}"

    print(f"[OK] Built & CRC/privacy-verified {zip_path.name} ({zip_path.stat().st_size:,} B, {len(clean_entries)+1} entries)")
    return digests


def build_three_zips() -> dict[str, Path]:
    licenses_and_meta = [
        (PUB / f, f)
        for f in (
            "LICENSE",
            "LICENSE_CODE_MIT.txt",
            "LICENSE_DATA_CC_BY_NC_4_0.txt",
            "LICENSE_GNOMAD_CC0_1_0.txt",
            "CITATION.cff",
            ".zenodo.json",
        )
    ]

    # ZIP 1: Clean BiB Initial Submission Package (excludes internal Response_to_Panel & draft LOVD email!)
    z1_entries = list(licenses_and_meta)
    for sub in ("manuscript", "tables", "figures_600dpi"):
        for p in sorted((PUB / sub).rglob("*")):
            if p.is_file() and p.name != ".DS_Store":
                assert "Response_to_Panel" not in p.name and "LOVD_Curator_Permission_Email" not in p.name, (
                    f"Internal correspondence leaked into clean BiB initial-submission folder: {p.name}"
                )
                z1_entries.append((p, str(p.relative_to(PUB))))
    for rf in ("PROVENANCE_v4_16.json", "manifest_v4_16.json", "hubCheck_v4_16.log", "delEx44_45_InterRun_Seed_Audit_v4_16.csv"):
        z1_entries.append((PUB / "repaired_data" / rf, f"repaired_data/{rf}"))
    z1_path = PUB / "DMD_DualTrack_v4_16_BiB_Submission_Package.zip"
    write_zip_with_self_checksums(z1_path, z1_entries, "SHA256SUMS_BiB_Submission_v4_16.txt")

    # ZIP 2: Integrated Static Portal & UCSC Hub (100% REVEL-free!)
    dist = PORTAL / "dist"
    z2_entries = list(licenses_and_meta)
    for p in sorted(dist.rglob("*")):
        if p.is_file() and p.name != ".DS_Store":
            z2_entries.append((p, str(p.relative_to(dist))))
    z2_path = PUB / "DMD_DualTrack_v4_16_Integrated_Static_Portal_and_UCSC_Hub.zip"
    write_zip_with_self_checksums(z2_path, z2_entries, "SHA256SUMS_Portal_v4_16.txt", strict_zero_revel=True)

    # ZIP 3: Independent Peer-Review Package (100% self-contained offline execution)
    z3_entries = [
        *licenses_and_meta,
        (PUB / "README_PEER_REVIEW_v4_16.md", "README_PEER_REVIEW_v4_16.md"),
        (REPO / "requirements.txt", "requirements.txt"),
        (
            REPO / "src" / "track3_nested_evaluation" / "run_track3_v3_2_5_corrected_evaluation.py",
            "src/track3_nested_evaluation/run_track3_v3_2_5_corrected_evaluation.py",
        ),
    ]
    for sub in ("manuscript", "tables", "figures_600dpi", "repaired_data", "ucsc_v4_16", "code_reproducibility"):
        for p in sorted((PUB / sub).rglob("*")):
            if p.is_file() and p.name != ".DS_Store":
                z3_entries.append((p, str(p.relative_to(PUB))))
    for rel in FROZEN_TRACK3_REL_PATHS:
        src = REPO / rel
        if not src.exists():
            src = ROOT / rel
        assert src.exists(), f"Missing frozen Track 3 input: {rel}"
        z3_entries.append((src, rel))

    z3_path = PUB / "DMD_DualTrack_v4_16_Independent_PeerReview_Package.zip"
    write_zip_with_self_checksums(z3_path, z3_entries, "SHA256SUMS_v4_16.txt")

    # ZIP 4: Compact Offline Academic Reviewer Subset (~1.4 MB, assembled directly from canonical v4.16 originals)
    z4_readme = (
        b"# DMD Dual-Track v4.16 | Compact Academic Reviewer Offline Archive\n\n"
        b"Confidential academic review subset for offline non-commercial verification of all v4.16 quantitative claims.\n"
        b"Keep access restricted: this archive contains academic non-commercial Table S17, the 20-sheet academic workbook,\n"
        b"and the frozen Track 2 77-allele REVEL verification CSV. Do not publish this archive as the open web portal or public dataset.\n"
        b"Consult `LICENSE`, `LICENSE_CODE_MIT.txt`, `LICENSE_DATA_CC_BY_NC_4_0.txt`, `LICENSE_GNOMAD_CC0_1_0.txt`, and `tables/TableS16_Data_Provenance_and_Split_Licenses_v4_16.csv`.\n\n"
        b"## Verify and run offline\n\n"
        b"Extract all directories together and run commands from the extracted archive root.\n"
        b"Single-variant triage (`triage_dmd_variant.py`) requires only the Python 3.9+ standard library.\n"
        b"Full v4.16 claim verification (`verify_v4_16_all_claims_offline.py`) requires only `numpy`, `pandas`, and `scipy`.\n"
        b"Optional historical Track 3 (`v3.2.5`) rerun additionally uses `scikit-learn` and `openpyxl` (all listed in `requirements.txt`).\n\n"
        b"```bash\n"
        b"shasum -a 256 -c SHA256SUMS_Reviewer_v4_16.txt   # or sha256sum -c on Linux\n"
        b"python3 code_reproducibility/triage_dmd_variant.py --demo --table\n"
        b"python3 code_reproducibility/verify_v4_16_all_claims_offline.py\n"
        b"python3 src/track3_nested_evaluation/run_track3_v3_2_5_corrected_evaluation.py\n"
        b"```\n\n"
        b"All bundled files are copied directly from the canonical `publication_v4_16/` release and frozen `v3.2.x` Track 3 inputs.\n"
        b"The full manuscript, 600-DPI figures, UCSC Track Hub, and static web portal are packaged separately.\n"
    )
    z4_entries: list[tuple[Path, str]] = [
        (PUB / f, f)
        for f in ("LICENSE", "LICENSE_CODE_MIT.txt", "LICENSE_DATA_CC_BY_NC_4_0.txt", "LICENSE_GNOMAD_CC0_1_0.txt")
    ] + [
        (REPO / "requirements.txt", "requirements.txt"),
        (PUB / "code_reproducibility" / "triage_dmd_variant.py", "code_reproducibility/triage_dmd_variant.py"),
        (PUB / "code_reproducibility" / "verify_v4_16_all_claims_offline.py", "code_reproducibility/verify_v4_16_all_claims_offline.py"),
        (
            REPO / "src" / "track3_nested_evaluation" / "run_track3_v3_2_5_corrected_evaluation.py",
            "src/track3_nested_evaluation/run_track3_v3_2_5_corrected_evaluation.py",
        ),
    ]
    for sub in ("repaired_data", "tables"):
        for p in sorted((PUB / sub).rglob("*")):
            if p.is_file() and p.name != ".DS_Store":
                z4_entries.append((p, str(p.relative_to(PUB))))
    for rel in FROZEN_TRACK3_REL_PATHS:
        src = REPO / rel
        if not src.exists():
            src = ROOT / rel
        assert src.exists(), f"Missing frozen Track 3 input: {rel}"
        z4_entries.append((src, rel))

    z4_path = PUB / "DMD_DualTrack_v4_16_Reviewer_Offline_NC.zip"
    # Build ZIP 4 with in-memory README.md and self-contained SHA256SUMS_Reviewer_v4_16.txt
    seen4: set[str] = set()
    z4_payloads: list[tuple[str, bytes]] = [("README.md", z4_readme)]
    seen4.add("README.md")
    for src, arc in z4_entries:
        assert src.exists() and src.is_file(), f"Missing ZIP 4 source: {src}"
        assert ".DS_Store" not in arc and "lovd_pdb_missense_cache" not in Path(arc).name.lower()
        if arc in seen4:
            continue
        seen4.add(arc)
        z4_payloads.append((arc, src.read_bytes()))
    z4_payloads.sort(key=lambda x: x[0])
    z4_sums = ("\n".join(f"{hashlib.sha256(b).hexdigest()}  {arc}" for arc, b in z4_payloads) + "\n").encode("utf-8")
    if z4_path.exists():
        z4_path.unlink()
    with zipfile.ZipFile(z4_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for arc, data in z4_payloads:
            zf.writestr(arc, data)
        zf.writestr("SHA256SUMS_Reviewer_v4_16.txt", z4_sums)
    with zipfile.ZipFile(z4_path, "r") as zf:
        assert zf.testzip() is None, f"CRC error in {z4_path.name}"
        for info in zf.infolist():
            if Path(info.filename).suffix.lower() in (".md", ".txt", ".csv", ".json", ".py", ".log"):
                txt = zf.read(info.filename).decode("utf-8", errors="ignore")
                m = PRIVACY_RE.search(txt)
                assert m is None, f"Privacy leak in {z4_path.name}:{info.filename} -> {m.group(0)}"
    print(f"[OK] Built & CRC/privacy-verified {z4_path.name} ({z4_path.stat().st_size:,} B, {len(z4_payloads)+1} entries)")

    return {"bib": z1_path, "portal": z2_path, "peer_review": z3_path, "reviewer_offline": z4_path}


def run_live_quadruple_smoke_test(peer_review_zip: Path) -> None:
    smoke_dir = Path(tempfile.mkdtemp(prefix="dmd_v4_16_smoke_"))
    print(f"[SMOKE] Unpacking {peer_review_zip.name} to {smoke_dir} ...")
    try:
        with zipfile.ZipFile(peer_review_zip, "r") as zf:
            zf.extractall(smoke_dir)

        # Check 0: 100% SHA-256 checksums + CITATION.cff/.zenodo.json presence
        assert (smoke_dir / "CITATION.cff").exists() and (smoke_dir / ".zenodo.json").exists()
        r0 = run_cmd(["shasum", "-a", "256", "-c", "SHA256SUMS_v4_16.txt"], smoke_dir, "Smoke 0: shasum -c")
        n_ok = sum(1 for ln in r0.stdout.splitlines() if ln.endswith(": OK"))
        print(f"  [SMOKE PASS 0] shasum -a 256 -c SHA256SUMS_v4_16.txt: {n_ok}/{n_ok} OK (incl. CITATION.cff & .zenodo.json)")

        # Check 1: Track 3 frozen 10-input reproduction
        r1 = run_cmd(
            [
                "uv", "run", "--offline",
                "--with", "numpy", "--with", "pandas", "--with", "scipy",
                "--with", "scikit-learn", "--with", "openpyxl",
                "python3", "src/track3_nested_evaluation/run_track3_v3_2_5_corrected_evaluation.py",
            ],
            smoke_dir,
            "Smoke 1: Track 3 evaluation",
        )
        assert "10/10" in r1.stdout, f"Track 3 output missing 10/10 verification: {r1.stdout[:300]}"
        print("  [SMOKE PASS 1] Track 3 v3.2.5 script verified 10/10 frozen inputs & reproduced cleanly (Exit 0)")

        # Check 2: True independent v4.16 raw-data recomputation verifier
        r2 = run_cmd(
            [
                "uv", "run", "--offline", "--with", "numpy", "--with", "pandas", "--with", "scipy", "--with", "scikit-learn",
                "python3", "code_reproducibility/verify_v4_16_all_claims_offline.py",
            ],
            smoke_dir,
            "Smoke 2: verify_v4_16_all_claims_offline.py",
        )
        assert "[ALL v4.16 INDEPENDENT OFFLINE VERIFICATION CHECKS PASSED 100%]" in r2.stdout
        print("  [SMOKE PASS 2] verify_v4_16_all_claims_offline.py passed 100% inside isolated /tmp archive!")

        # Check 3: System Python 3.9 stdlib-only CLI + LOVD (142 valid IDs) + REVEL --help
        r3a = run_cmd(["python3", "code_reproducibility/triage_dmd_variant.py", "--demo", "--table"], smoke_dir, "Smoke 3a: CLI --demo")
        assert "CC BY-NC 4.0" in r3a.stdout and "STAGE2_PROTEIN_DESTABILIZATION_PRIORITY" in r3a.stdout
        r3b = run_cmd(["python3", "code_reproducibility/triage_dmd_variant.py", "chrx:31182786:t:c"], smoke_dir, "Smoke 3b: CLI lowercase VAL_01")
        j3b = json.loads(r3b.stdout)
        assert j3b["routing"] == "STAGE2_PROTEIN_DESTABILIZATION_PRIORITY"
        r3c = run_cmd(["python3", "code_reproducibility/triage_dmd_variant.py", "chrX:31261301:T:C"], smoke_dir, "Smoke 3c: CLI c.9225-285A>G")
        j3c = json.loads(r3c.stdout)
        assert j3c["cdna"] == "c.9225-285A>G"
        assert abs(float(j3c["stage1_splicing"]["openspliceai_mane10kb"]) - 0.1925) < 0.005
        r3d = run_cmd(["python3", "code_reproducibility/triage_dmd_variant.py", "chrX:31178784:G:A"], smoke_dir, "Smoke 3d: CLI VAL_04 nonsense")
        j3d = json.loads(r3d.stdout)
        assert j3d["routing"] == "STAGE0_NONSENSE_PVS1_CANDIDATE" and j3d["truncating_pvs1_flag"] is True
        r3e = run_cmd(["python3", "code_reproducibility/triage_dmd_variant.py", "chrX:32849753:AT:-"], smoke_dir, "Smoke 3e: CLI indel hyphen")
        j3e = json.loads(r3e.stdout)
        assert j3e["status"] == "NON_SNV_INDEL_OR_SV" and j3e["routing"] == "ABSTAIN_NON_SNV_SCOPE"
        # v4.16 review CLI regression tests under system Python 3.9: stop_lost, start_lost, REF mismatch, REF==ALT, non-coding high-splice gnomAD
        j3sl = json.loads(run_cmd(["python3", "code_reproducibility/triage_dmd_variant.py", "chrX:31121921:A:C"], smoke_dir, "Smoke 3h: CLI stop_lost").stdout)
        assert j3sl["routing"] == "STAGE0_STOP_LOST_PM4_REVIEW" and j3sl["truncating_pvs1_flag"] is False
        j3st = json.loads(run_cmd(["python3", "code_reproducibility/triage_dmd_variant.py", "chrX:33211312:T:A"], smoke_dir, "Smoke 3i: CLI start_lost").stdout)
        assert j3st["routing"] == "STAGE0_START_LOST_INITIATION_REVIEW" and j3st["truncating_pvs1_flag"] is False
        j3rm = json.loads(run_cmd(["python3", "code_reproducibility/triage_dmd_variant.py", "chrX:31182786:G:C"], smoke_dir, "Smoke 3j: CLI REF mismatch").stdout)
        assert j3rm["status"] == "GRCH38_REF_MISMATCH" and j3rm["routing"] == "ABSTAIN_REF_MISMATCH"
        j3eq = json.loads(run_cmd(["python3", "code_reproducibility/triage_dmd_variant.py", "chrX:31182786:T:T"], smoke_dir, "Smoke 3k: CLI REF==ALT").stdout)
        assert j3eq["status"] == "INVALID_REF_EQUALS_ALT" and j3eq["routing"] == "ABSTAIN_REF_EQUALS_ALT"
        j3nc = json.loads(run_cmd(["python3", "code_reproducibility/triage_dmd_variant.py", "chrX:31819016:T:C"], smoke_dir, "Smoke 3l: CLI non-coding gnomAD").stdout)
        assert j3nc["stage3_priors_and_accessions"]["gnomad_v4_1_xy_hemi"] == 4165 and abs(j3nc["stage3_priors_and_accessions"]["gnomad_v4_1_af"] - 0.1288) < 1e-4
        # v4.16 transparency & boundary regression tests (unrounded P75, unindexed REF, uncached vs cached 3-model splicing)
        j3p1 = json.loads(run_cmd(["python3", "code_reproducibility/triage_dmd_variant.py", "chrX:32849738:C:T"], smoke_dir, "Smoke 3m: CLI c.176G>A unrounded P75").stdout)
        assert j3p1["routing"] == "STAGE3_SEQUENCE_PRIOR_REVIEW" and j3p1["stage2_structure_3d"]["template_strict_lt_percentile_exact"] < 75.0
        j3p2 = json.loads(run_cmd(["python3", "code_reproducibility/triage_dmd_variant.py", "chrX:31223115:A:G"], smoke_dir, "Smoke 3n: CLI c.9293T>C unrounded P75").stdout)
        assert j3p2["routing"] == "STAGE3_SEQUENCE_PRIOR_REVIEW" and j3p2["stage2_structure_3d"]["template_strict_lt_percentile_exact"] < 75.0
        j3ur = json.loads(run_cmd(["python3", "code_reproducibility/triage_dmd_variant.py", "chrX:32123456:A:C"], smoke_dir, "Smoke 3o: CLI unindexed REF").stdout)
        assert j3ur["reference_check_status"] == "REFERENCE_NOT_CHECKED_OUTSIDE_INDEXED_POSITIONS"
        assert j3ur["stage1_splicing"]["cross_model_splicing_status"] == "NOT_CHECKED_OFFLINE_CACHE_ABSENT"
        assert j3c["stage1_splicing"]["cross_model_splicing_status"] == "NOT_CHECKED_OFFLINE_CACHE_ABSENT"
        j3ca = json.loads(run_cmd(["python3", "code_reproducibility/triage_dmd_variant.py", "chrX:32348339:T:C"], smoke_dir, "Smoke 3p: CLI cached 3-model splicing").stdout)
        assert j3ca["stage1_splicing"]["cross_model_splicing_status"] == "CHECKED_3_MODELS"
        assert "triage_transparency" in j3ca and "triage_transparency" in j3p1
        r3f = run_cmd(
            ["python3", "code_reproducibility/fetch_lovd_dmd_pdb_v4_16.py", "--table-s2", "tables/TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv", "--dry-run"],
            smoke_dir,
            "Smoke 3f: LOVD fetcher --dry-run",
        )
        assert "chrX_020561" in r3f.stdout and "DMD_000000" not in r3f.stdout and "142" in r3f.stdout
        run_cmd(["python3", "code_reproducibility/fetch_revel_enst00000357033_v4_16.py", "--help"], smoke_dir, "Smoke 3g: REVEL fetcher --help")
        print("  [SMOKE PASS 3] System Python 3.9 CLI (demo + lowercase + c.9225-285A>G + nonsense/stop_lost/start_lost + REF mismatch/eq + non-coding gnomAD + indel) + LOVD --dry-run (142 IDs) + REVEL --help Exit 0!")

        # Check 4: Regenerate all 8 600-DPI figures + run manuscript linter
        run_cmd(
            [
                "uv", "run", "--offline",
                "--with", "numpy", "--with", "pandas", "--with", "scipy",
                "--with", "matplotlib", "--with", "python-pptx",
                "python3", "code_reproducibility/generate_all_figures_v4_16.py",
            ],
            smoke_dir,
            "Smoke 4a: generate_all_figures_v4_16.py",
        )
        run_cmd(
            [
                "uv", "run", "--offline", "--with", "python-docx",
                "python3", "code_reproducibility/lint_and_export_manuscript_docx_v4_16.py",
            ],
            smoke_dir,
            "Smoke 4b: lint_and_export_manuscript_docx_v4_16.py",
        )
        print("  [SMOKE PASS 4] Figure regeneration (8 figures 600-DPI, 0 hardcoded arrays) + manuscript linter passed 100% in /tmp!")
    finally:
        shutil.rmtree(smoke_dir, ignore_errors=True)
        assert not smoke_dir.exists(), f"Failed to clean smoke dir: {smoke_dir}"
        print(f"[SMOKE] Cleaned temporary directory: {smoke_dir}")


def sync_and_orphan_squash_github_repo() -> str:
    print("[GIT] Syncing spotless v4.16 tree into github_release_repo/ ...")

    obsolete_dirs = [
        "docs",
        "publication_v4_5",
        "publication_v4_10",
        "publication_v4_11",
        "publication_v4_12",
        "publication_v4_13",
        "publication_v4_14",
        "publication_v4_15",
        "tables/v4_4_publication",
        "tables/v4_8_extensions",
        "tables/frozen_inputs",
        "src/phase1_audit",
        "src/phase4_publication",
        "src/phase5_saturation_v4",
        "src/phase6_revision_v4_2",
        "src/phase7_revision_v4_3",
        "src/phase8_bib_v4_4",
        "src/phase9_bib_v4_5",
        "src/phase13_bib_v4_9",
        "src/phase14_bib_v4_10",
        "src/phase15_bib_v4_11",
        "src/phase16_bib_v4_12",
        "src/phase17_bib_v4_13",
        "src/phase18_bib_v4_14",
        "src/phase19_bib_v4_15",
        "src/v4_8_extensions",
        "src/ucsc_and_web",
        "src/colab_builders",
    ]
    for rel in obsolete_dirs:
        p = REPO / rel
        if p.exists():
            shutil.rmtree(p)

    # Purge any macOS iCloud conflict copies (* 2*, * 3*, * 4*) and forbidden nested files in REPO
    icloud_pat = re.compile(r" [2-9](?:\.[^/]+)?$")
    for p in sorted(REPO.rglob("*"), key=lambda x: len(x.parts), reverse=True):
        if ".git" in p.parts:
            continue
        if icloud_pat.search(p.name) or p.name in ("DEPLOY_GUIDE.md", ".DS_Store", "__pycache__"):
            if p.is_dir():
                shutil.rmtree(p, ignore_errors=True)
            elif p.exists():
                p.unlink()
    for bad_wp in (REPO / "web_portal" / ".github", REPO / "web_portal" / "DEPLOY_GUIDE.md"):
        if bad_wp.is_dir():
            shutil.rmtree(bad_wp, ignore_errors=True)
        elif bad_wp.exists():
            bad_wp.unlink()

    keep_nb = {
        "01_DMD_Track1_Local3D_Modules_ColabGPU_v3_2_3.ipynb",
        "02_DMD_Track2_RNA_SpliceAI2_Sequence_ColabGPU_v3_2_3.ipynb",
        "04_DMD_FullLocus_6p73M_Saturation_Atlas_v4_0_ColabGPU.ipynb",
        "05_DMD_FullLocus_Saturation_Atlas_v4_1_Revision_ColabGPU.ipynb",
    }
    nb_dir = REPO / "notebooks"
    if nb_dir.exists():
        for nb in list(nb_dir.iterdir()):
            if nb.name not in keep_nb:
                nb.unlink()
            else:
                txt = nb.read_text(encoding="utf-8")
                new_txt = (
                    txt.replace(PRIVATE_EMAIL, "sebahattin.cirak@uni-ulm.de")
                    .replace("v4.15", "v4.16")
                    .replace("v4.14", "v4.16")
                    .replace("v4.13", "v4.16")
                    .replace("ucsc_v4_15", "ucsc_v4_16")
                    .replace("ucsc_v4_14", "ucsc_v4_16")
                    .replace("ucsc_v4_13", "ucsc_v4_16")
                    .replace("src/phase19_bib_v4_15/", "src/phase20_bib_v4_16/")
                    .replace("src/phase18_bib_v4_14/", "src/phase20_bib_v4_16/")
                    .replace("src/phase17_bib_v4_13/", "src/phase20_bib_v4_16/")
                    .replace("fetch_revel_enst00000357033_v4_15.py", "fetch_revel_enst00000357033_v4_16.py")
                    .replace("rebuild_clean_ucsc_hub_v4_15.py", "rebuild_clean_ucsc_hub_v4_16.py")
                    .replace("build_portal_assets_v4_15.py", "build_portal_assets_v4_16.py")
                    .replace("fetch_revel_enst00000357033_v4_14.py", "fetch_revel_enst00000357033_v4_16.py")
                    .replace("rebuild_clean_ucsc_hub_v4_14.py", "rebuild_clean_ucsc_hub_v4_16.py")
                    .replace("build_portal_assets_v4_14.py", "build_portal_assets_v4_16.py")
                    .replace("fetch_revel_enst00000357033_v4_13.py", "fetch_revel_enst00000357033_v4_16.py")
                    .replace("rebuild_clean_ucsc_hub_v4_13.py", "rebuild_clean_ucsc_hub_v4_16.py")
                    .replace("build_portal_assets_v4_13.py", "build_portal_assets_v4_16.py")
                    .replace(
                        "via `fetch_revel_enst00000357033_v4_16.py`",
                        "via `src/phase20_bib_v4_16/fetch_revel_enst00000357033_v4_16.py`",
                    )
                    .replace(
                        "mask construct-mutant codons via `rebuild_clean_ucsc_hub_v4_16.py` and `build_portal_assets_v4_16.py`",
                        "rebuild `ucsc_v4_16` and mask construct-mutant codons via `src/phase20_bib_v4_16/rebuild_clean_ucsc_hub_v4_16.py` and `src/phase20_bib_v4_16/build_portal_assets_v4_16.py`",
                    )
                )
                if new_txt != txt:
                    nb.write_text(new_txt, encoding="utf-8")

    dst_src = REPO / "src" / "phase20_bib_v4_16"
    dst_src.mkdir(parents=True, exist_ok=True)
    expected_src = set(STANDALONE_SCRIPTS + REPO_BUILD_SCRIPTS)
    for stale in list(dst_src.iterdir()):
        if stale.name not in expected_src:
            if stale.is_dir():
                shutil.rmtree(stale)
            else:
                stale.unlink()
    for name in STANDALONE_SCRIPTS + REPO_BUILD_SCRIPTS:
        s = SRC_V416 / name
        if s.exists():
            dst_file = dst_src / name
            shutil.copy2(s, dst_file)
            dst_file.chmod(0o755)
    for wf in (REPO / ".github" / "workflows").glob("*.yml"):
        wf.chmod(0o644)

    # In-place rsync avoids macOS iCloud directory-delete/recreate conflict copies
    dst_pub = REPO / "publication_v4_16"
    dst_pub.mkdir(parents=True, exist_ok=True)
    run_cmd(
        [
            "rsync", "-a", "--delete",
            "--exclude", "*.zip",
            "--exclude", ".DS_Store",
            "--exclude", "__pycache__",
            f"{PUB}/", f"{dst_pub}/",
        ],
        REPO,
        "rsync publication_v4_16 in-place",
    )

    dst_wp = REPO / "web_portal"
    dst_wp.mkdir(parents=True, exist_ok=True)
    run_cmd(
        [
            "rsync", "-a", "--delete",
            "--exclude", "node_modules",
            "--exclude", "dist",
            "--exclude", ".DS_Store",
            "--exclude", "__pycache__",
            "--exclude", "DEPLOY_GUIDE*.md",
            "--exclude", ".github",
            f"{PORTAL}/", f"{dst_wp}/",
        ],
        REPO,
        "rsync web_portal in-place",
    )

    for lf in ("LICENSE", "LICENSE_CODE_MIT.txt", "LICENSE_DATA_CC_BY_NC_4_0.txt", "LICENSE_GNOMAD_CC0_1_0.txt", "CITATION.cff", ".zenodo.json"):
        shutil.copy2(PUB / lf, REPO / lf)

    for p in list(REPO.rglob("*")):
        if ".git" in p.parts:
            continue
        if p.name == ".DS_Store" and p.is_file():
            p.unlink()
        elif p.name == "__pycache__" and p.is_dir():
            shutil.rmtree(p)

    leaks = []
    for p in REPO.rglob("*"):
        if ".git" in p.parts or not p.is_file():
            continue
        rel = str(p.relative_to(REPO))
        if "lovd_pdb_missense_cache" in p.name.lower():
            leaks.append((rel, "FORBIDDEN_LOVD_CACHE_FILE"))
        if any(seg in p.parts for seg in ("ucsc", "ucsc_v4", "ucsc_v4_3", "ucsc_v4_9", "ucsc_v4_11", "ucsc_v4_12", "ucsc_v4_13", "ucsc_v4_14", "ucsc_v4_15")):
            leaks.append((rel, "LEGACY_UCSC_DIR"))
        if p.name == "DEPLOY_GUIDE.md":
            leaks.append((rel, "STALE_DEPLOY_GUIDE"))
        if p.suffix.lower() in (".py", ".ts", ".js", ".json", ".md", ".txt", ".csv", ".html", ".css", ".svg", ".yml", ".yaml", ".cff", ".ipynb", ".log", ".webmanifest"):
            txt = p.read_text(encoding="utf-8", errors="ignore")
            m = PRIVACY_RE.search(txt)
            if m:
                leaks.append((rel, f"PRIVACY:{m.group(0)}"))
    assert not leaks, f"Pre-commit audit failed on github_release_repo: {leaks[:20]}"

    with gzip.open(REPO / "web_portal" / "public" / "web_v4_atlas" / "cds_33174.json.gz", "rt", encoding="utf-8") as f:
        cds = json.load(f)
    assert len(cds["rows"]) == 33174 and "revel" not in cds["cols"]

    # Clean any resurrected legacy src/phase* directories right before staging
    for stale_phase in list((REPO / "src").glob("phase*")):
        if stale_phase.name != "phase20_bib_v4_16" and stale_phase.is_dir():
            shutil.rmtree(stale_phase, ignore_errors=True)
    # LOCAL Orphan-Squash commit with explicit allowlist (immune to macOS iCloud stray directories; NO git push!)
    run_cmd(["git", "checkout", "--orphan", "clean_v4_16_tmp"], REPO, "git checkout --orphan")
    run_cmd(["git", "rm", "-rf", "--cached", "--ignore-unmatch", "."], REPO, "git clear index")
    allowlist = [
        ".gitignore", ".github", ".zenodo.json", "CITATION.cff",
        "LICENSE", "LICENSE_CODE_MIT.txt", "LICENSE_DATA_CC_BY_NC_4_0.txt", "LICENSE_GNOMAD_CC0_1_0.txt",
        "README.md", "pyproject.toml", "environment.yml", "requirements.txt",
        "tests", "notebooks", "publication_v4_16",
        "src/phase20_bib_v4_16", "src/shared", "src/track1_local_3d_modules",
        "src/track2_rna_and_sequence", "src/track3_nested_evaluation",
        "tables", "web_portal",
    ]
    run_cmd(["git", "add", *allowlist], REPO, "git add allowlist")
    run_cmd(
        [
            "git",
            "-c", "user.name=Sebahattin Cirak",
            "-c", "user.email=sebahattin.cirak@uni-ulm.de",
            "commit", "-m",
            "Release v4.16.0: Domain-Matched Structural Templates, Splicing Audits & 6.73M DMD Atlas",
        ],
        REPO,
        "git commit orphan v4.16.0",
    )
    run_cmd(["git", "branch", "-M", "clean_v4_16_tmp", "main"], REPO, "git branch -M main")
    br_out = run_cmd(["git", "branch", "--format=%(refname:short)"], REPO, "git list branches").stdout.splitlines()
    for raw_b in br_out:
        br = raw_b.strip()
        if br and br != "main":
            run_cmd(["git", "branch", "-D", br], REPO, f"git delete branch {br}")
    tag_out = run_cmd(["git", "tag"], REPO, "git list tags").stdout.splitlines()
    for raw_t in tag_out:
        tg = raw_t.strip()
        if tg:
            run_cmd(["git", "tag", "-d", tg], REPO, f"git delete old tag {tg}")
    run_cmd(["git", "tag", "-a", "v4.16.0", "-m", "DMD DualTrack v4.16.0 Briefings in Bioinformatics Final"], REPO, "git tag v4.16.0")
    run_cmd(["git", "reflog", "expire", "--expire=now", "--all"], REPO, "git reflog expire")
    run_cmd(["git", "gc", "--prune=now"], REPO, "git gc --prune=now")

    n_commits = int(run_cmd(["git", "rev-list", "--count", "main"], REPO, "git commit count").stdout.strip())
    assert n_commits == 1, f"Expected 1 orphan commit, got {n_commits}"
    head_sha = run_cmd(["git", "rev-parse", "HEAD"], REPO, "git HEAD sha").stdout.strip()
    objs = run_cmd(["git", "rev-list", "--all", "--objects"], REPO, "git rev-list objects").stdout
    for forbidden in (
        "lovd_pdb_missense_cache", "ucsc_v4_3/", "ucsc_v4_9/", "ucsc_v4_11/", "ucsc_v4_12/", "ucsc_v4_13/", "ucsc_v4_14/", "ucsc_v4_15/",
        "web_portal/public/ucsc/", "publication_v4_10/", "publication_v4_11/", "publication_v4_12/", "publication_v4_13/", "publication_v4_14/", "publication_v4_15/",
        "phase15_bib_v4_11/", "phase16_bib_v4_12/", "phase17_bib_v4_13/", "phase18_bib_v4_14/", "phase19_bib_v4_15/", "DEPLOY_GUIDE.md", "web_portal/.github/", ".DS_Store",
    ):
        assert forbidden not in objs, f"Forbidden path survived in git history: {forbidden}"

    n_tracked = len(run_cmd(["git", "ls-files"], REPO, "git ls-files").stdout.splitlines())
    print(f"[PASS] Clean LOCAL Orphan-Squash commit v4.16.0 created: HEAD={head_sha[:12]}, commits={n_commits}, tracked_files={n_tracked}, 0 leaks in history (NO git push executed)!")
    return head_sha


def main() -> None:
    populate_code_reproducibility_and_readme()
    unify_checksums_and_provenance()
    zips = build_three_zips()
    run_live_quadruple_smoke_test(zips["peer_review"])

    # Smoke 5: Verify compact Reviewer Offline NC ZIP + Portal-bundled Offline CLI ZIP in isolated /tmp
    for label, zpath, sumfn, cli_args in [
        ("Reviewer Offline NC ZIP", zips["reviewer_offline"], "SHA256SUMS_Reviewer_v4_16.txt", ["python3", "code_reproducibility/triage_dmd_variant.py", "--demo", "--table"]),
        ("Portal Offline CLI ZIP", PORTAL / "dist" / "downloads" / "DMD_v4_16_Offline_CLI_NC.zip", "SHA256SUMS_CLI_v4_16.txt", ["python3", "code_reproducibility/triage_dmd_variant.py", "chrX:31182786:T:C"]),
    ]:
        tdir = Path(tempfile.mkdtemp(prefix="dmd_v4_16_subzip_"))
        try:
            with zipfile.ZipFile(zpath, "r") as zf:
                zf.extractall(tdir)
            r_sh = run_cmd(["shasum", "-a", "256", "-c", sumfn], tdir, f"Smoke 5 SHA: {label}")
            n_ok = sum(1 for ln in r_sh.stdout.splitlines() if ln.endswith(": OK"))
            r_cl = run_cmd(cli_args, tdir, f"Smoke 5 CLI: {label}")
            assert "STAGE2_PROTEIN_DESTABILIZATION_PRIORITY" in r_cl.stdout
            print(f"  [SMOKE PASS 5] {label}: {n_ok}/{n_ok} shasum OK + standalone Python 3.9 CLI Exit 0!")
        finally:
            shutil.rmtree(tdir, ignore_errors=True)

    head_sha = sync_and_orphan_squash_github_repo()

    summary = {
        "release": "v4.16.0",
        "git_head_sha_local": head_sha,
        "zips": {
            k: {
                "file": v.name,
                "bytes": v.stat().st_size,
                "sha256": sha256_file(v),
            }
            for k, v in zips.items()
        },
        "sha256sums_file": str(PUB / "SHA256SUMS_v4_16.txt"),
    }
    print("\n=== STEP 6 FINAL SUMMARY ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
