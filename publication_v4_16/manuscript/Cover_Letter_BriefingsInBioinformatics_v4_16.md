Problem Solving Protocol  |  Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in DMD Variant Triage Across a 6.73-Million-SNV Atlas

Dear Professor Ma and Members of the Editorial Board,

On behalf of all eight authors, I submit our Problem Solving Protocol, "Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in DMD Variant Triage Across a 6.73-Million-SNV Atlas," for consideration in Briefings in Bioinformatics. Modern variant interpretation routinely runs protein-stability, language-model, and splicing predictors independently across databases. In large multi-domain disease genes, that standard workflow conceals systematic confounding that inverts predictor rankings and misclassifies clinical variants. Using the 2.24 Mb DMD locus anchored to canonical full-length muscle dystrophin Dp427m (NM_004006.3 / ENST00000357033.9), we establish an auditable protocol exposing four silent failure modes across human genetics.

Four reproducible methodological results define this protocol. First, matching 90 missense alleles within identical experimental structures shifted apo ThermoMPNN vs. ESM1b concordance from −0.063 pooled to +0.052 (shift +0.115, p = 0.0054), showing that uneven template pooling can invert predictor rankings. Second, categorical zinc-coordination flagging recovered five benchmark-positive cysteines missed below the stability cutoff, exposing a recurring blind spot of heteroatom-free models. Third, at the 0.20 cutoff, OpenSpliceAI MANE-10kb detected 6 of 13 muscle-RNA intronic variants vs. 12 of 13 for Illumina SpliceAI and Pangolin (p = 0.031), showing that negative splicing calls require cross-model checks. Fourth, anchoring AlphaMissense to canonical muscle Dp427m prevented cross-isoform inflation in 36 of 76 alleles and avoided nine ClinGen 2025 PP3/BP4 evidence-tier shifts.

Beyond positive benchmarks, the protocol enforces rigorous negative controls and delivers immediately reusable software. Local AlphaFold2 modeling of 134 internal in-frame deletion junctions added no predictive gain over sequence architecture in nested leave-one-junction-out validation (primary QC ΔBrier −0.009, p = 0.551), setting an empirical boundary against unvalidated structural heuristics. To support reproducible deployment, we provide a locally executable Python 3.9+ triage command-line tool that uploads no patient data, a 6,725,799-SNV GRCh38 saturation atlas, an interactive web portal, and a REVEL-free UCSC Track Hub. Retrospective screening of 792 neuromuscular datasets illustrates six clinical triage families under parallel ACMG/AMP and Stepwise ABC grading. A companion multi-build chromatin and TAD map across GRCh37, GRCh38, and T2T-CHM13v2.0 (Fig. S2) frames future non-coding and structural-variant annotation.

Clinical datasets were analyzed under University of Cologne Ethics approval 19-1269 with written informed consent under the Declaration of Helsinki and complete pseudonymization. Component-level licenses and data provenance are detailed in Table S16. Per-variant academic REVEL scores are isolated in Table S17 for confidential peer review and excluded from the 19-sheet public workbook, web portal, and UCSC Track Hub. Complete source code, tables, figure-generation and verification scripts, and full 6.73-million-SNV atlas shards are supplied in the confidential peer-review archives and staged for public release on GitHub and Zenodo upon publication. Large language model assistants were used under direct author supervision for Python scripting, automated checksum and numeric consistency checks, and language editing; no primary clinical or experimental images were created or altered by generative AI. The authors designed the study, independently verified all computations, tables, figures, and references against primary outputs, reviewed and approved the manuscript text, and assume full scientific responsibility for all content.

The manuscript comprises a 249-word structured Abstract (245 words excluding subheadings) and a 4,867-word main text (4,974 words including headings, within the 2,000 to 5,000-word Problem Solving Protocol guideline). It includes six main figures, three main tables, 68 references, two supplementary figures (all figures at 600 DPI and vector PDF/SVG), 17 supplementary tables, and six supplementary notes. I confirm that all eight authors have fulfilled the criteria for authorship and approved this submission. This original work has not been published or posted as a preprint, is not under consideration elsewhere, and has no related or overlapping manuscripts submitted or published by the authors. All authors declare no competing financial or non-financial interests. We thank you and the Editorial Board for considering our protocol for Briefings in Bioinformatics.

Yours sincerely,

Sebahattin Cirak

Univ.-Prof. Dr. med. Sebahattin Cirak

W3 Professor of Neuropediatrics and Social Pediatrics, Medical Faculty, Ulm University

Head, Laboratory for Functional Genomics and Translational Myology (Eythstraße 24, 89075 Ulm)

Head, Division of Neuropediatrics, Metabolics and Social Pediatrics

Inpatient: University Children's Hospital, Eythstraße 24  |  Outpatient & SPZ: Frauensteige 10, 89075 Ulm

German Center for Child and Adolescent Health (DZKJ), Partner Site Ulm  |  sebahattin.cirak@uni-ulm.de  |  ORCID: 0009-0001-1011-2618
