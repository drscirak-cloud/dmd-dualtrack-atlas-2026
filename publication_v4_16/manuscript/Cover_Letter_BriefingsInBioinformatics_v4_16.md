Problem Solving Protocol  |  Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in DMD Variant Triage Across a 6.73-Million-SNV Atlas

Dear Professor Ma and Members of the Editorial Board,

On behalf of all co-authors, I submit our Problem Solving Protocol, "Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in DMD Variant Triage Across a 6.73-Million-SNV Atlas," for Briefings in Bioinformatics. Using the 2.24 Mb DMD locus anchored to MANE Select NM_004006.3 (Dp427m), we deliver a locally executable Python 3.9+ triage CLI (triage_dmd_variant.py) that uploads no patient data, a 6,725,799-SNV GRCh38 saturation atlas, an interactive web portal, and a REVEL-free UCSC Track Hub.

Four methodological findings define the protocol. First, matching 90 missense alleles within structural templates shifted apo ThermoMPNN vs. ESM1b from -0.063 pooled to +0.052 (shift +0.115, 95% CI +0.036 to +0.201, p = 0.0054, Holm p = 0.015; direct p = 0.270), with concordance 0.970 on ABD1 template 9D58 vs. 0.481 on WW-EF template 1EG4 and 0.940 vs. 0.775 for gnomAD absence (Holm p = 0.015); omitting 8YT8 ended the reversal, and percentile normalization confirmed template composition over raw scale. Second, categorical Zn2+ flagging recovered five benchmark-positive cysteines below P75. Third, at the 0.20 cutoff, OpenSpliceAI MANE-10kb detected 6 of 13 muscle-RNA intronic variants vs. 12 of 13 for SpliceAI and Pangolin (exact McNemar p = 0.031, Holm p = 0.031), requiring cross-model checks on negative calls. Fourth, scoring AlphaMissense on canonical Dp427m prevented 36 of 76 elevations and nine ClinGen 2025 PP3/BP4 shifts (seven benign, two likely pathogenic). AlphaFold2 deletion hydrophobicity added no Brier gain (primary QC ΔBrier -0.009, p = 0.551), and screening 792 neuromuscular datasets illustrated six triage families under parallel ACMG/AMP and Stepwise ABC grading.

Clinical datasets were evaluated under University of Cologne Ethics approval 19-1269 with written informed consent under the Declaration of Helsinki and full pseudonymization. Component licenses and data provenance are detailed in Table S16. Large language model assistants were used under direct author supervision for Python scripting, automated checksum and numeric consistency checks, and language editing. The authors designed the study, independently verified all computations, tables, figures, and references against primary outputs, reviewed and approved the manuscript text, and assume full scientific responsibility for all content.

The manuscript contains a 249-word structured Abstract (245 words excluding subheadings) and a 4,867-word main text (4,974 words including headings, within the 5,000-word limit). It includes six main figures, three main tables, 68 references, two supplementary figures (all figures exported at 600 DPI and vector PDF/SVG), 17 supplementary tables, and six supplementary notes. This original submission is approved by all co-authors, has not been published or posted as a preprint, is not under review elsewhere, and carries no competing interests. All code, tables, and verification scripts are supplied in the confidential peer-review archives (including the full 6.73-million-SNV atlas shards and figure-generation script), with planned public release on GitHub and Zenodo upon publication.

Yours sincerely,

Sebahattin Cirak

Univ.-Prof. Dr. med. Sebahattin Cirak

Head, Division of Neuropediatrics, Metabolics and Social Pediatrics

Department of Pediatrics and Adolescent Medicine, Ulm University Medical Center, Ulm University, Germany

Corresponding author | sebahattin.cirak@uni-ulm.de | ORCID: 0009-0001-1011-2618
