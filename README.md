# DMD Dual-Track Systematics & Full-Locus Saturation Atlas (v4.16)

**Manuscript:** *Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in DMD Variant Triage Across a 6.73-Million-SNV Atlas* ([medRxiv Preprint: 10.64898/2026.12.30.26371754](https://doi.org/10.64898/2026.12.30.26371754) · [Europe PMC PPR1405509](https://europepmc.org/article/PPR/PPR1405509))  
**Authors:** Sebahattin Cirak, MD ([0009-0001-1011-2618](https://orcid.org/0009-0001-1011-2618)), Uğur Akpulat, PhD ([0000-0001-8126-8209](https://orcid.org/0000-0001-8126-8209)), Özkan Özdemir, PhD ([0000-0002-2647-6416](https://orcid.org/0000-0002-2647-6416)), Daniel Bamborschke, MD ([0000-0002-9868-0184](https://orcid.org/0000-0002-9868-0184)), Uluç Yiş, MD ([0000-0001-8355-1411](https://orcid.org/0000-0001-8355-1411)), Slavica Ostojić, MD, PhD ([0000-0002-8979-0445](https://orcid.org/0000-0002-8979-0445)), Holger Thiele, MD ([0000-0003-4495-4597](https://orcid.org/0000-0003-4495-4597)), and Susanne Motameny, PhD ([0000-0003-1186-1108](https://orcid.org/0000-0003-1186-1108))  
**Correspondence:** Univ.-Prof. Dr. med. Sebahattin Cirak, Division of Neuropediatrics, Metabolics and Social Pediatrics, Department of Pediatrics and Adolescent Medicine, Ulm University Medical Center, Ulm University, Frauensteige 10, 89075 Ulm, Germany; German Center for Child and Adolescent Health (DZKJ), Partner Site Ulm, Ulm, Germany; Center for Molecular Medicine Cologne (CMMC), Faculty of Medicine, University of Cologne, Cologne, Germany · `sebahattin.cirak@uni-ulm.de` | Tel. +49 731 500 57025 | Fax +49 731 500 57011  
**Funding:** German Federal Ministry of Education and Research (BMBF), grant `01GL2407A` (DZKJ Partner Site Ulm); Deutsche Forschungsgemeinschaft (DFG) Emmy Noether Programme (`CI 218/1-1`), sequencing grant `CI 218/5-1`, and West German Genome Center (WGGC, `407493903`)  
**Ethics (retrospective clinical case illustration):** University of Cologne Medical Faculty Ethics Committee approval `19-1269`

---

## Public Access Links (Release `v4.16.0`)

- **Code, Verification Scripts & Primary Tables (this repository):** https://github.com/drscirak-cloud/dmd-dualtrack-atlas-2026
- **Interactive Web Portal (100% REVEL-Free, 6.73M-SNV Static Shard Explorer & Mol* 3D Viewer):** https://drscirak-cloud.github.io/dmd-dualtrack-atlas-2026/
- **UCSC Genome Browser Track Hub (`hg38`, `ucsc_v4_16`, REVEL-Free, `hubCheck` Exit 0):** https://drscirak-cloud.github.io/dmd-dualtrack-atlas-2026/ucsc_v4_16/hub.txt
- **Full 6.73M-SNV Companion Dataset Archive (Zenodo, CC-BY-NC-4.0, code-free):** https://doi.org/10.5281/zenodo.25627577

---

## For Peer Reviewers: Independent Mathematical Verification (Quick Start)

Because ScholarOne blocks `.py` files inside journal uploads, all executable mathematical/statistical verification scripts, the clinical triage CLI, and primary source tables (including academic non-commercial `TableS17_REVEL_Reference_Scores_NC_v4_16.csv`) are organized directly here for one-step offline verification:

| What to Verify | Exact Script | Command (run from repository root) |
|---|---|---|
| **1. All manuscript point estimates, Tables 1–3 & S1–S17, McNemar tests, Holm-Bonferroni, Henderson & 13 CLI tests** | `src/phase20_bib_v4_16/verify_v4_16_all_claims_offline.py` | `python3 src/phase20_bib_v4_16/verify_v4_16_all_claims_offline.py` |
| **2. All 10,000/20,000 bootstrap 95% CIs, DID shift (`+0.115`, `p = 0.0054`), LOVD-49 & Table 3 LOJO deletion refits** | `src/phase20_bib_v4_16/recompute_all_bootstraps_and_table3_v4_16.py` | `python3 src/phase20_bib_v4_16/recompute_all_bootstraps_and_table3_v4_16.py` |
| **3. Offline single-variant clinical triage CLI (Python 3.9+ stdlib only, zero external packages)** | `src/phase20_bib_v4_16/triage_dmd_variant.py` | `python3 src/phase20_bib_v4_16/triage_dmd_variant.py --demo --table` |
| **4. Full Track 3 unblinded deletion & initial 77-allele benchmark from 10 frozen CSV inputs** | `src/track3_nested_evaluation/run_track3_v3_2_5_corrected_evaluation.py` | `python3 src/track3_nested_evaluation/run_track3_v3_2_5_corrected_evaluation.py` |

Primary numeric tables are located in `publication_v4_16/tables/` (CSVs + workbooks) and `tables/` (10 frozen Track 1/2/3 inputs); compact caches and `PROVENANCE_v4_16.json` are in `publication_v4_16/repaired_data/`.

### Additional CLI & Fetcher Examples

Standalone CLI and on-demand fetchers run on standard **Python 3.9+** stdlib only (`triage_dmd_variant.py`, `fetch_lovd_dmd_pdb_v4_16.py`, `fetch_revel_enst00000357033_v4_16.py`). Independent raw-data verification (`verify_v4_16_all_claims_offline.py`) requires only `numpy`, `pandas`, and `scipy`; bootstrap/Table 3 recomputation (`recompute_all_bootstraps_and_table3_v4_16.py`) and Track 3 deletion modeling additionally require `scikit-learn` (and `openpyxl` for Track 3 workbook output):

```bash
# Query any GRCh38 DMD SNV (example: clinical VAL_01 p.His3309Arg; case-insensitive)
python3 src/phase20_bib_v4_16/triage_dmd_variant.py chrX:31182786:T:C

# Verify v4.16 transparency flags (unrounded P75 boundary, uncached 3-model splicing, unindexed GRCh38 REF)
python3 src/phase20_bib_v4_16/triage_dmd_variant.py chrX:32849738:C:T   # c.176G>A (74.96757% -> Stage 3)
python3 src/phase20_bib_v4_16/triage_dmd_variant.py chrX:31261301:T:C   # uncached comparator flag
python3 src/phase20_bib_v4_16/triage_dmd_variant.py chrX:32123456:G:C   # unindexed GRCh38 site (returns REFERENCE_NOT_CHECKED)
python3 src/phase20_bib_v4_16/triage_dmd_variant.py chrX:32123456:A:C   # non-REF mismatch test at unindexed site

# Dry-run live Leiden LOVD v3 accession parser (142 valid DMD_/chrX_ IDs)
python3 src/phase20_bib_v4_16/fetch_lovd_dmd_pdb_v4_16.py \
  --table-s2 publication_v4_16/tables/TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv --dry-run
```

---

## Software Engineering, Automated Test Suite & Reproducible Environments

All source scripts and TypeScript modules follow automated CI verification (`.github/workflows/ci.yml`, Python `3.9` to `3.12` + Node.js `22`) using configuration declared in `pyproject.toml`, `environment.yml`, and `web_portal/tsconfig.json` (`strict`, `noUnusedLocals`, `noUnusedParameters`):

```bash
# Reproducible Conda/Mamba environment (conda-forge)
conda env create -f environment.yml && conda activate dmd-dualtrack-v4-16

# Static code quality, security linting, type checking, and unit/integration test suite
ruff check src/phase20_bib_v4_16/ tests/
mypy src/phase20_bib_v4_16/triage_dmd_variant.py \
     src/phase20_bib_v4_16/fetch_lovd_dmd_pdb_v4_16.py \
     src/phase20_bib_v4_16/fetch_revel_enst00000357033_v4_16.py \
     src/phase20_bib_v4_16/verify_v4_16_all_claims_offline.py
pytest -v

# Strict TypeScript check and static web portal build
cd web_portal && npm ci && npm run build
```

---

## Headline Verified Benchmarks (Table 1, Table 2, Table 3 & Table S3)

| Benchmark Domain | Primary Metric | Exact Verified Result (`v4.16`) | Source Table |
|---|---|---|---|
| **Strict-98 Missense (5 PDBs; 53 P/LP, 45 B/LB; 501 within-PDB pairs)** | Within-Same-PDB Concordance (10k template-stratified 95% CI) & Matched 90-Allele Shift | AlphaMissense `0.958 [0.910, 0.992]`; ThermoMPNN +Zn `0.942 [0.894, 0.980]`; **Apo ThermoMPNN `0.940 [0.892, 0.978]`**; REVEL (NC ref) `0.939 [0.874, 0.984]`; ESM1b `0.888 [0.798, 0.952]`; Binary gnomAD `0.775 [0.656, 0.893]`. Matched 90-allele (excl. `9EC1`) within-minus-pooled `apo - ESM1b` shift **`+0.115 [+0.036, +0.201]`**, `p = 0.005` | `Table 1`, `Table S3` |
| **Paired Within-Same-PDB & Same-Provenance Controls** | Paired Delta & Two-Sided Bootstrap `p` | Apo vs Binary gnomAD: **`+0.165 [+0.047, +0.284]`, strat `p = 0.005`, res-clust `p = 0.008`**; Apo vs ESM1b: `+0.052`, template-stratified `p = 0.213` (`[-0.026, +0.146]`), residue-clustered `p = 0.270` (`[-0.035, +0.157]`). Same-PDB + Same-Provenance (`59` alleles, `144` pairs, `129` in `9D58`): Apo `0.917` vs ESM1b `0.861` (`+0.056`, 20k res-clust `[-0.123, +0.278]`). +Zn vs Apo: `+0.0020` (`+1/501` pairs, `p = 1.000`) | `Table S3`, `Table S4` |
| **Domain Heterogeneity & Equal-Template Macro-Averages** | Per-PDB, Non-9D58 (72p), 3-Globular & 4-PDB Macro | Apo per-PDB: `9D58` `0.970` (`429p`), `8YT8` `0.906` (`32p`), `1EG4` `0.481` (`27p`), `3UUN` `1.000` (`13p`, `n_pos=1`). Non-9D58 `72p`: REVEL `0.903`, **gnomAD `0.903`**, AM `0.875`, Apo `0.764`, ESM1b `0.625`. 4-PDB Macro: REVEL `0.929`, AM `0.910`, gnomAD `0.864`, Apo `0.839` (3-globular `0.786`), ESM1b `0.752` | `Table 1`, `Table S3` |
| **Strict-62 No-gnomAD & Symmetric Sensitivities** | Within-PDB (Pooled AUC) & Template Retention | Strict-62 (`196p`, 3 PDBs): Apo `0.944` (`0.831`) vs ESM1b `0.908` (`0.920`); 11-control LOO (`Table S5`). Multi-Report-71 (`266p`, 4 PDBs): Apo `0.955` vs ESM1b `0.929`. Symmetric Strict-52 (`127p`: `9D58` `125p` + `3UUN` `2p`; `1EG4`/`8YT8` drop out): Apo `1.000` (`0.904`) vs ESM1b `0.898` (`0.920`) | `Table S4`, `Table S5` |
| **External Muscle-RNA Splicing (Waldrop 2022; n = 13 intronic >50 bp)** | Sensitivity at `>= 0.20` (Exact Clopper-Pearson 95% CI) & Exploratory Subsets | Illumina SpliceAI (`m0`/`m1`) & Pangolin (`m0`): **`12/13` (`92.3% [64.0%, 99.8%]`)** vs OpenSpliceAI MANE-10kb: **`6/13` (`46.2% [19.2%, 74.9%]`)**, unadjusted exact McNemar `p = 0.031` (`>100 bp` `n=12`: `p = 0.063`; excl. 2 pseudo-terminal `n=11`: `p = 0.125`; non-ClinVar `n=5`: `p = 1.000`) | `Table 2`, `Table S6` |
| **Full-Locus Atlas, Isoform Audit & Henderson 2010** | 6,725,799 GRCh38 SNVs & Construct Masking | `33,174` coding SNVs (`24,447` AM, `24,451` ESM1b [`24,442` missense + `9` start-loss], `5,192` masked ddG across 6 PDBs / 782 residues, `0` REVEL). Isoform-max shifts `36/76` AM alleles (`3` benign developer-tier shifts; `9` ClinGen-2025 calibrated tier shifts: `2` likely pathogenic + `7` benign; `Table S8`). Henderson 2010: `5/6 >= 75th pct` on `9D58` (`6` mutants from `7` SNV rows; `Table S10`) | `Table S7`, `Table S8`, `Table S10` |
| **In-Frame Spectrin-Repeat Deletions (134 SR junctions)** | Equal-Junction DeltaBrier (`B - C1`) & MDE | Primary `n = 10` (`33` patients): `-0.009 [-0.044, +0.025]`, `p = 0.55`, MDE `0.057`. Relaxed-flank `n = 14` (`59` patients): `+0.006 [-0.013, +0.025]`, `p = 0.60`, MDE `0.030` (exact same-10 junctions under relaxed-flank: `-0.009`; full-precision LOJO in `Table S12`). Junction QC permutation `p = 0.174`; 5-seed drift `+5.5 A^2` (`delEx44_45_InterRun_Seed_Audit_v4_16.csv`) | `Table 3`, `Tables S11-S14` |

---

## Component Licensing Architecture (Table S16)

- **Original Source Code & Scripts (`src/`, `code_reproducibility/`, `web_portal/src/`):** MIT License (`LICENSE_CODE_MIT.txt`). Zero GPL-3.0 or PolyForm source code is redistributed.
- **Original Derived Atlas Outputs, 100%-REVEL-Free Web Portal (`web_portal/dist/`), 19-Sheet Open Workbook (Tables 1-3 and S1-S16), REVEL-Free UCSC Hub (`ucsc_v4_16/`), All 8 Figures (Figs. 1-6 and Figs. S1-S2; 600 DPI) & Manuscript:** CC-BY-NC-4.0 (`LICENSE_DATA_CC_BY_NC_4_0.txt`).
- **Primary gnomAD v4.1 Allele Frequencies & XY Counts:** CC0 1.0 Public Domain Dedication (`LICENSE_GNOMAD_CC0_1_0.txt`, verified live against Broad Institute `terms.md`, subject to no-re-identification policy).
- **Illumina SpliceAI:** Upstream code under PolyForm Strict License 1.0.0 (not redistributed); trained models and bundled 236-variant CLI cache (`spliceai_pangolin_cache_v4_16_NC.json`) under CC BY-NC 4.0 (academic/non-commercial use only).
- **Leiden LOVD v3 DMD:** Curator copyright (Prof. Johan T. den Dunnen, LUMC). Bulk cache and raw third-party columns omitted pending written curator permission; `LOVD_DBID` pointers retained in `Table S2` and reproducible live via `fetch_lovd_dmd_pdb_v4_16.py`.
- **REVEL (dbNSFP v4.8a):** Academic/non-commercial use only. Per-variant REVEL scores are excluded completely from all structured open portal datasets (`web_portal/dist/`), all 7 publication figures (Figs. 1-6 and Fig. S1), the 19-sheet open workbook (`DMD_DualTrack_v4_16_Main_and_Supplementary_Tables_Open.xlsx`, Tables 1-3 and S1-S16), `Tables S1` to `S16`, `Track3_Full_Evaluation_Results_v4_16_strict_precision.json`, and `ucsc_v4_16/` (aggregate benchmark summaries appear in Fig. 2, Table 1, and Tables S3, S4, and S7). Consolidated exclusively in academic-NC `Table S17` (`191` alleles, including `VAL_01` `p.His3309Arg` and full Pejaver 2022 `BP4`/`PP3` tiers; also bundled as Sheet 20 in the 20-sheet academic-NC review workbook `DMD_DualTrack_v4_16_Main_and_Supplementary_Tables.xlsx`), and reproducible on demand via `fetch_revel_enst00000357033_v4_16.py`.
- **Retrospective Clinical Case Material (`Table S15`, `Figure 6`, and linked case labels in `Figures 1` and `3`):** De-identified variant-level summaries (zero patient IDs, dates, pedigrees, or raw sequencing reads) covered by University of Cologne Ethics `19-1269` and written informed consent for pseudonymized academic publication and companion-repository release under CC-BY-NC-4.0 (`Table S16`, Row 11).
