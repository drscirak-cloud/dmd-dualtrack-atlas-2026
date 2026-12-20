# Cover Letter: *Briefings in Bioinformatics* (Problem Solving Protocol)

**Date:** December 20, 2026

**To:** The Editors, *Briefings in Bioinformatics* (Oxford University Press)

**From:** Sebahattin Cirak, MD (ORCID: 0009-0001-1011-2618), on behalf of all co-authors

**Authors:** Sebahattin Cirak, Uğur Akpulat, Özkan Özdemir, Daniel Bamborschke, Uluç Yiş, Slavica Ostojić, Holger Thiele, and Susanne Motameny

**Affiliation:** Division of Pediatric Neurology, Metabolics, and Social Pediatrics, Department of Pediatrics and Adolescent Medicine, Ulm University Medical Center, Ulm University, Frauensteige 10, 89075 Ulm, Germany; German Center for Child and Adolescent Health (DZKJ), Partner Site Ulm, Ulm, Germany; Center for Molecular Medicine Cologne (CMMC), Faculty of Medicine, University of Cologne, Cologne, Germany

**Email:** sebahattin.cirak@uni-ulm.de | **Tel. / Fax:** +49 731 500 57010 / +49 731 500 57011

**Funding:** German Federal Ministry of Education and Research (BMBF), grant 01GL2407A (DZKJ Partner Site Ulm); Deutsche Forschungsgemeinschaft (DFG) grants CI 218/1-1, CI 218/5-1, and WGGC 407493903

**Subject:** Submission of Problem Solving Protocol: "Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in *DMD* Variant Triage Across a 6.73-Million-SNV Atlas"

Dear Editors,

On behalf of all co-authors, I submit the Problem Solving Protocol "Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in *DMD* Variant Triage Across a 6.73-Million-SNV Atlas" for consideration in *Briefings in Bioinformatics*.

Benchmarking variant predictors on large multi-domain disease genes faces two recurring methodological traps: pooling variants across domains can reverse predictor rankings, and a shared score threshold can yield different detection rates across splicing models. In 98 *DMD* missense variants with OpenSpliceAI scores below 0.20 (five masked PDB templates; Table 1), restricting pairs to identical structures reversed pooled rankings. For the same 90 alleles after exclusion of 9EC1, within-template pairing shifted apo ThermoMPNN minus ESM1b by +0.115 (95% CI +0.036 to +0.201; Table S3). Within matched templates (429 of 501 within-template pairs from ABD1 structure 9D58), apo ThermoMPNN reached 0.940 versus binary gnomAD absence (0.775, p = 0.005) and ESM1b (0.888, template-stratified p = 0.21; residue-clustered p = 0.27). Outside 9D58, apo ThermoMPNN scored 0.764 across 72 pairs versus 0.903 for gnomAD absence and dropped to 0.481 on 1EG4 (three LOVD-only P/LP alleles lying 10.57 to 20.20 Å from beta-dystroglycan; therefore gated out of Stage-2 CLI destabilization priority alongside 9EC1 and domain-swap 1DXX). Tables S3 to S5 report the provenance-matched and sensitivity analyses. Across 13 patient skeletal-muscle RNA intronic variants (Table 2; Table S6), OpenSpliceAI MANE-10kb detected 6 of 13 at 0.20 versus 12 of 13 for Illumina SpliceAI and Pangolin (unadjusted exact McNemar p = 0.031).

We implemented these checks in a Python 3.9+ offline triage CLI (`triage_dmd_variant.py`) and a 6,725,799-SNV GRCh38 saturation atlas anchored to MANE Select NM_004006.3. Canonical anchoring prevents 36 of 76 AlphaMissense elevations, three developer-tier shifts, and seven ClinGen-2025 benign tier shifts. Companion resources include a REVEL-free web portal with a standalone offline CLI archive, a 19-sheet open workbook, and a REVEL-free UCSC Track Hub (`ucsc_v4_16`, validated with UCSC `hubCheck` without warnings). For in-scope SNVs, the CLI reports available data layers, threshold decisions based on unrounded values, and outstanding checks (including uncached SpliceAI/Pangolin alleles and unindexed GRCh38 reference positions). A targeted deletion evaluation across 134 spectrin-repeat junctions showed no clear improvement in Brier score (-0.009 primary, +0.006 relaxed-flank), and retrospective screening of 792 neuromuscular datasets illustrates offline triage across six pseudonymized families (Table S15).

All retrospective clinical datasets were evaluated under University of Cologne Medical Faculty Ethics Committee approval 19-1269 with written informed consent under the Declaration of Helsinki and full pseudonymization. Component licenses are documented across all license notices and Table S16: original source code and fetchers carry the MIT License, while the derived atlas, portal, 19-sheet open workbook, and `ucsc_v4_16` carry CC-BY-NC-4.0. Primary gnomAD v4.1 overlays follow CC0 1.0 under current Broad Institute terms, and Illumina SpliceAI models and the 236-variant CLI cache carry CC BY-NC 4.0 (source PolyForm Strict 1.0.0). Bulk Leiden LOVD caches are omitted pending written curator permission from Prof. Johan den Dunnen and remain reproducible via MIT script `fetch_lovd_dmd_pdb_v4_16.py`. Per-variant REVEL scores are excluded from all open portal datasets, all seven figures, Tables S1 to S16, and `ucsc_v4_16`, are isolated in academic Table S17 (191 alleles, including all 77 original ClinVar alleles), and remain reproducible via `fetch_revel_enst00000357033_v4_16.py`. Large language model assistants were used under direct author supervision for Python workflow scripting, automated checksum and numeric consistency checks, and language editing, as disclosed in the manuscript Acknowledgements. The authors independently verified all computations and assume full responsibility for all content. The manuscript comprises a 249-word structured Abstract (245 words excluding subheadings), a 4,789-word main text (4,882 words including section headings, within the 5,000-word Problem Solving Protocol limit), six main figures, three main tables, one supplementary figure, 17 supplementary tables, and six supplementary notes. This manuscript is an original initial submission approved by all co-authors, has not been published elsewhere, is not under consideration by another journal, and carries no conflicts of interest. It has not been posted as a preprint; the GitHub repository and Zenodo archive (`v4.16.0`) are prepared for public release and DOI activation upon submission.

Sincerely,

Sebahattin Cirak, MD  
Ulm University Medical Center & DZKJ Partner Site Ulm  
Email: sebahattin.cirak@uni-ulm.de  
ORCID: 0009-0001-1011-2618
