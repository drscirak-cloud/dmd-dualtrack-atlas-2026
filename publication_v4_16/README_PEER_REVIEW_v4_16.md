# Peer-Review & Reproducibility Archive (DMD Variant Triage Protocol, v4.16)

**Manuscript:** *Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in DMD Variant Triage Across a 6.73-Million-SNV Atlas* (*Briefings in Bioinformatics*, Problem Solving Protocol)
**Authors:** Sebahattin Cirak, MD (ORCID: 0009-0001-1011-2618), Uğur Akpulat, PhD (0000-0001-8126-8209), Özkan Özdemir, PhD (0000-0002-2647-6416), Daniel Bamborschke, MD (0000-0002-9868-0184), Uluç Yiş, MD (0000-0001-8355-1411), Slavica Ostojić, MD, PhD (0000-0002-8979-0445), Holger Thiele, MD (0000-0003-4495-4597), and Susanne Motameny, PhD (0000-0003-1186-1108)
**Correspondence:** Sebahattin Cirak, MD (`sebahattin.cirak@uni-ulm.de`; Ulm University Medical Center, Ulm University & German Center for Child and Adolescent Health [DZKJ], Partner Site Ulm, Germany)
**Funding:** German Federal Ministry of Education and Research (BMBF), grant `01GL2407A` (DZKJ Partner Site Ulm); Deutsche Forschungsgemeinschaft (DFG) `CI 218/1-1`, `CI 218/5-1`, and WGGC `407493903`

## Quick Offline Verification (Zero Network Required)

### A. Standalone Commands Runnable Directly From the Archive Root (`publication_v4_16/`)

```bash
# 0. Verify 100% of archived file checksums
shasum -a 256 -c SHA256SUMS_v4_16.txt

# 1. Run automated raw-data recomputation and consistency verification across Tables 1-3, S2-S17, JSON & CLI
python3 code_reproducibility/verify_v4_16_all_claims_offline.py

# 1b. Recompute selected bootstrap CIs (Tables 1, S3, S4) and Table 3 deletion sensitivities directly from archived CSVs (does not recompute Table S7)
python3 code_reproducibility/recompute_all_bootstraps_and_table3_v4_16.py

# 2. Execute the single-variant offline triage CLI (standard Python 3.9+ stdlib only)
python3 code_reproducibility/triage_dmd_variant.py --demo --table
python3 code_reproducibility/triage_dmd_variant.py chrX:31182786:T:C
python3 code_reproducibility/triage_dmd_variant.py chrX:31261301:T:C
python3 code_reproducibility/triage_dmd_variant.py chrX:31178784:G:A
python3 code_reproducibility/triage_dmd_variant.py chrX:32123456:G:C   # unindexed GRCh38 site (true REF G; returns REFERENCE_NOT_CHECKED)
python3 code_reproducibility/triage_dmd_variant.py chrX:32123456:A:C   # labeled non-REF mismatch test at same unindexed site

# 3. Inspect Python 3.9+ MIT on-demand LOVD v3 (--dry-run: 142 valid IDs) and canonical REVEL fetchers
python3 code_reproducibility/fetch_lovd_dmd_pdb_v4_16.py \
  --table-s2 tables/TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv --dry-run
python3 code_reproducibility/fetch_revel_enst00000357033_v4_16.py --help

# 4. Regenerate all 8 publication figures (Figs. 1-6 and Figs. S1-S2; 600-DPI PNG/TIFF/PDF/SVG/PPTX) from primary CSV/JSON tables
python3 code_reproducibility/generate_all_figures_v4_16.py
```

### B. Full Repository Checkout Only (10-Input In-Frame Deletion Reproduction)

Reproducing the full nested in-frame deletion regression from the 10 upstream frozen input CSVs (`run_track3_v3_2_5_corrected_evaluation.py`) requires the full repository checkout containing the parent `tables/` input directories one level above `publication_v4_16/`:

```bash
# Run from the repository root (one directory above publication_v4_16/)
python3 src/track3_nested_evaluation/run_track3_v3_2_5_corrected_evaluation.py
```

## License Architecture (`Table S16`)

- Original Python code, CLI, figure, verification, and fetcher scripts: MIT License (`LICENSE_CODE_MIT.txt`)
- Derived atlas outputs, 100%-REVEL-free web portal, 19-sheet open workbook (Tables 1-3 and S1-S16), REVEL-free UCSC Track Hub (`ucsc_v4_16/`), all 8 figures (Figs. 1-6 and Figs. S1-S2; 600 DPI), and manuscript: CC-BY-NC-4.0 (`LICENSE_DATA_CC_BY_NC_4_0.txt`)
- Primary gnomAD v4.1 coding overlay (`repaired_data/gnomad_v4_1_dmd_cds_overlay_v4_16_CC0.tsv.gz`): CC0 1.0 (`LICENSE_GNOMAD_CC0_1_0.txt`)
- Illumina SpliceAI CLI cache (`repaired_data/spliceai_pangolin_cache_v4_16_NC.json`): CC BY-NC 4.0 (upstream SpliceAI source code PolyForm Strict 1.0.0 not redistributed)
- Leiden LOVD v3 bulk cache omitted pending written curator permission; reproducible via `code_reproducibility/fetch_lovd_dmd_pdb_v4_16.py`
- Per-variant REVEL scores (academic non-commercial use) are excluded completely from all structured open portal datasets (`web_portal/dist/`), all 8 figures (Figs. 1 to 6 and Figs. S1 to S2), the 19-sheet open workbook (`DMD_DualTrack_v4_16_Main_and_Supplementary_Tables_Open.xlsx`, Tables 1-3 and S1-S16), Tables S1 to S16, `Track3_Full_Evaluation_Results_v4_16_strict_precision.json`, and `ucsc_v4_16/` (`0/33,174`), consolidated exclusively in academic-NC `tables/TableS17_REVEL_Reference_Scores_NC_v4_16.csv` (`191` alleles; also bundled as Sheet 20 in the 20-sheet academic-NC review workbook `DMD_DualTrack_v4_16_Main_and_Supplementary_Tables.xlsx`; aggregate benchmark summaries appear in Fig. 2, Table 1, and Tables S3, S4, and S7, and the single-variant illustrative score cited in prose (VAL_01, REVEL 0.865) cross-references Table S17).
- Retrospective clinical case summaries (`Table S15`, `Figure 6`, and linked case labels in `Figures 1`, `3`, and `S2`; University of Cologne Ethics `19-1269`): de-identified variant-level summaries (zero patient IDs, dates, pedigrees, or raw sequencing reads) covered by Ethics `19-1269` and written informed consent for pseudonymized academic publication and companion-repository release under CC-BY-NC-4.0 (`Table S16`, Data Row 10 / spreadsheet Row 11).

## Legacy Column and Key Concordance

For backward traceability to frozen intermediate exports, selected table columns and keys in `Track3_Full_Evaluation_Results_v4_16_strict_precision.json` retain internal stage labels: `Track 1 / Track 2 / Track 3` correspond to the structural, genomic/splicing, and integrated evaluation layers; `Option B` / `sensB` corresponds to Relaxed-Flank QC (`WT pLDDT >= 65.0`, `chimera >= 70.0`); `pilot_v3_2_2` / `production_v3_2_3` correspond to `Run 1` / `Run 2` in `delEx44_45_InterRun_Seed_Audit_v4_16.csv`; and historical JSON section keys (`table_s6_section_c_exact_cis`, `table_s7_reading_frame_and_ptc_summary`, `fig3b_exact_mwu`) map to current `Table S7`, `Table S9`, and `Fig. S1B`.

## LLM Assistance Disclosure

As disclosed in the manuscript Acknowledgments, Cover Letter, and Supplementary Note 6, Google Antigravity (version 2.43.1; Google DeepMind large language model assistant) was used under direct author supervision for Python workflow scripting, automated checksum and numeric consistency verification (`verify_v4_16_all_claims_offline.py`), and language editing. No primary clinical or experimental data or images were created or altered by generative AI. All computations, tables, figures, and references were independently verified by the authors against primary outputs.
