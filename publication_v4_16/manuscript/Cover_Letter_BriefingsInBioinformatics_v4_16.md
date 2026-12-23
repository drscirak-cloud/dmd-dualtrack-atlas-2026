# Cover Letter: *Briefings in Bioinformatics* (Problem Solving Protocol)

**Date:** Ulm, December 23, 2026

**To:** Professor Shuangge Ma, PhD, Editor-in-Chief, and Members of the Editorial Board, *Briefings in Bioinformatics* (Oxford University Press)

**From:** Sebahattin Cirak, MD (ORCID: 0009-0001-1011-2618), on behalf of all co-authors

**Authors:** Sebahattin Cirak, Uğur Akpulat, Özkan Özdemir, Daniel Bamborschke, Uluç Yiş, Slavica Ostojić, Holger Thiele, and Susanne Motameny

**Subject:** Problem Solving Protocol | Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in *DMD* Variant Triage Across a 6.73-Million-SNV Atlas

Dear Professor Ma and Members of the Editorial Board,

On behalf of all co-authors, I submit our Problem Solving Protocol, *"Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in DMD Variant Triage Across a 6.73-Million-SNV Atlas,"* for consideration in *Briefings in Bioinformatics*. Benchmarking variant predictors across large multi-domain disease genes faces two recurring methodological traps. Pooling variants across structurally uneven domains can reverse predictor rankings, while applying a shared splicing threshold across different deep-learning models yields divergent cryptic-gain recall. Using the 2.24 Mb *DMD* locus on MANE Select NM_004006.3 as a stringent model, we provide an executable Python 3.9+ offline triage CLI (`triage_dmd_variant.py`). Companion resources include a 6,725,799-SNV GRCh38 saturation atlas, an interactive web portal, and a REVEL-free UCSC Track Hub (`ucsc_v4_16`).

Four methodological findings establish generalizable guidelines for *Briefings in Bioinformatics* readers. First, splitting 2,385 Strict-98 missense pairs across five masked PDB structures into 501 within-template and 1,884 cross-template pairs reversed pooled rankings. Across identical 90 alleles, within-template pairing shifted apo ThermoMPNN minus ESM1b by +0.115 (95% CI +0.036 to +0.201, p = 0.0054). Inside matched structures, apo ThermoMPNN reached 0.940 concordance versus gnomAD absence at 0.775 (p = 0.005) and ESM1b at 0.888 (p = 0.21). Core discrimination reached 0.970 on ABD1 template 9D58 and 0.906 on ZZ template 8YT8. Outside 9D58, apo ThermoMPNN scored 0.764 versus 0.903 for gnomAD absence and fell to 0.481 on WW-EF template 1EG4. All three 1EG4 LOVD-only P/LP alleles lie 10.57 to 22.44 Å from beta-dystroglycan, motivating CLI template-reliability gating. Second, apo stability predictors under-score pathogenic cysteines at the tetrahedral 8YT8 Zn2+ site with median +0.44 kcal/mol. Categorical zinc annotation recovers five pathogenic alleles in single-variant triage, whereas pooled AUC gains of +0.043 arise from 101 of 102 added cross-template pairs. Third, at the 0.20 SpliceAI cutoff, OpenSpliceAI MANE-10kb detected 6 of 13 muscle-RNA intronic variants versus 12 of 13 for SpliceAI and Pangolin (exact McNemar p = 0.031). Negative OpenSpliceAI calls therefore require multi-model comparator checks. Fourth, anchoring AlphaMissense to muscle isoform ENST00000357033 prevented 36 of 76 isoform-maximum elevations, three developer-tier shifts, and nine ClinGen-2025 calibrated tier shifts (two likely pathogenic, seven benign). Leave-one-junction-out AlphaFold2 deletion modeling yielded no Brier gain over clinical priors (ΔBrier -0.009, p = 0.55). Retrospective screening of 792 neuromuscular sequencing datasets illustrated six triage families and scope boundaries.

All retrospective clinical datasets were evaluated under University of Cologne Medical Faculty Ethics Committee approval 19-1269 with written informed consent under the Declaration of Helsinki and full pseudonymization. Component licenses are documented in Table S16 and bundled notices. Original source code, CLI, figure, bootstrap/Table-3 recomputation, verification, and live fetcher scripts carry the MIT License. Derived atlas outputs, portal, 19-sheet open workbook (Tables 1-3 and S1-S16), `ucsc_v4_16`, figures, and manuscript carry CC-BY-NC-4.0. Primary gnomAD v4.1 overlays carry CC0 1.0, and Illumina SpliceAI models plus the 236-variant CLI cache carry CC BY-NC 4.0 (source PolyForm Strict 1.0.0). Bulk Leiden LOVD caches are omitted pending curator permission and remain reproducible via `fetch_lovd_dmd_pdb_v4_16.py`. Per-variant REVEL scores are excluded from all open datasets, all seven figures, Tables S1 to S16, and `ucsc_v4_16`. They are isolated in academic Table S17 across 191 alleles as Sheet 20 of the 20-sheet review workbook and reproducible via `fetch_revel_enst00000357033_v4_16.py`. Large language model assistants supported Python scripting, checksum and numeric consistency checks, and language editing under direct author supervision, as disclosed in Acknowledgements. The authors independently verified all computations and assume full scientific responsibility.

The manuscript comprises a 238-word structured Abstract (234 words excluding subheadings) and a 4,990-word main text excluding headings (within the 5,000-word limit). Companion items comprise six main figures, three main tables, 60 references, one supplementary figure, 17 supplementary tables, and six supplementary notes. This original initial submission is approved by all co-authors, has not been published or posted as a preprint, is not under review elsewhere, and carries no competing interests. The GitHub repository and Zenodo archive (`v4.16.0`) are planned release locations prepared for public release and DOI activation pending final download verification and permission confirmation.

Yours sincerely,

Sebahattin Cirak

Univ.-Prof. Dr. med. Sebahattin Cirak  
Head, Division of Pediatric Neurology, Metabolics and Social Pediatrics  
Department of Pediatrics and Adolescent Medicine, Ulm University Medical Center, Ulm University, Germany  
Corresponding author | sebahattin.cirak@uni-ulm.de | ORCID: 0009-0001-1011-2618
