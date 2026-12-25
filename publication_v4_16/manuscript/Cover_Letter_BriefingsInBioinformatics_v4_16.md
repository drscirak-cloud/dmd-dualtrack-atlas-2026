Problem Solving Protocol  |  Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in DMD Variant Triage Across a 6.73-Million-SNV Atlas

Dear Professor Ma and Members of the Editorial Board,

We are pleased to submit our Problem Solving Protocol, "Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in DMD Variant Triage Across a 6.73-Million-SNV Atlas," for Briefings in Bioinformatics. Standard variant pipelines combine stability, language-model, and splicing tools without controlling for domain composition, isoform choice, or threshold transferability. Using the 2.24 Mb DMD locus (Dp427m, NM_004006.3), we establish a reusable computational framework eliminating these errors.

Our framework advances variant bioinformatics on three fronts. First, within-template pairwise benchmarking across masked PDB complexes shows that uneven domain pooling shifts apo ThermoMPNN vs. ESM1b from −0.063 pooled to +0.052. Cofactor-aware zinc gating recovers five benchmark-positive alleles missed by heteroatom-free stability models. Second, locking all 6,725,799 GRCh38 SNVs to Dp427m prevents 36/76 cross-isoform AlphaMissense inflations (nine ClinGen 2025 shifts), and cross-model splicing audits expose a 6/13 vs. 12/13 OpenSpliceAI sensitivity gap at 0.20. Third, modeling 134 AlphaFold2 deletions and validating 10 primary and 14 relaxed-QC clinical junctions via leave-one-junction-out cross-validation sets a negative benchmark against structural heuristics. We deploy this architecture as a zero-upload Python 3.9+ CLI, binary-sharded atlas, REVEL-free portal and UCSC hub, multi-build chromatin map (Fig. S2), and 792-dataset screening workflow.

All eight authors have fulfilled the criteria for authorship and approved this submission. This original work has not been published or posted as a preprint, is not under review elsewhere, and has no overlapping submissions. Ethics approval (University of Cologne 19-1269), consent, funding, licensing, and competing interests are disclosed in the manuscript; editorial declarations, licensing, AI disclosure, and file details appear on page 2.

Yours sincerely,

Sebahattin Cirak

Univ.-Prof. Dr. med. Sebahattin Cirak

W3 Professor of Neuropediatrics and Social Pediatrics, Medical Faculty, Ulm University

Head, Laboratory for Functional Genomics and Translational Myology (Eythstraße 24, 89075 Ulm)

Head, Division of Neuropediatrics, Metabolics and Social Pediatrics

Inpatient: University Children's Hospital, Eythstraße 24  |  Outpatient & SPZ: Frauensteige 10, 89075 Ulm

German Center for Child and Adolescent Health (DZKJ), Partner Site Ulm  |  sebahattin.cirak@uni-ulm.de  |  ORCID: 0009-0001-1011-2618

---

## Editorial declarations, funding details, licensing governance, and accompanying files

**Manuscript specifications and Problem Solving Protocol fit**

The manuscript comprises a 249-word structured Abstract (244 words excluding subheadings) and a 4,874-word main text (4,981 words including headings, within the 2,000 to 5,000-word Problem Solving Protocol guideline of Briefings in Bioinformatics). It includes six main figures, three main tables, 68 references, two supplementary figures (all figures exported at 600 DPI and vector PDF/SVG), 17 supplementary tables, and six supplementary notes.

**Funding and role of the funders**

This work was supported by the German Federal Ministry of Education and Research (BMBF), grant 01GL2407A, within the German Center for Child and Adolescent Health (DZKJ), Partner Site Ulm. Sequencing and cohort generation in Cologne were supported by the Deutsche Forschungsgemeinschaft (DFG, German Research Foundation) Emmy Noether Programme (CI 218/1-1) and grant CI 218/5-1 (S.C.). Additional sequencing support was provided by the West German Genome Center (WGGC), funded by the DFG (project number 407493903). The funders had no role in study design, data analysis, decision to publish, or manuscript preparation.

**Ethics approval, patient consent, and competing interests**

Retrospective screening of 792 Varbank 2.0 neuromuscular datasets proceeded under University of Cologne Ethics approval 19-1269 in accordance with the Declaration of Helsinki. Written informed consent, parental or guardian where applicable, covered research, pseudonymized publication, and de-identified variant sharing for VAL_01 to VAL_06 without raw sequencing reads or direct identifiers (Table S16). All eight authors declare no competing financial or non-financial interests.

**Component licensing, REVEL isolation, and open release**

Component-level licenses are detailed in Table S16: original scripts and the local triage CLI carry the MIT License; derived atlas outputs, the 19-sheet open workbook, REVEL-free web portal, UCSC Track Hub, 600-DPI figures, and manuscript carry CC-BY-NC-4.0; primary gnomAD v4.1 overlays follow CC0 1.0. Academic per-variant REVEL scores (191 alleles) are isolated in Table S17 (Sheet 20 of the 20-sheet review workbook) and excluded from all public portal, UCSC, 19-sheet, and Zenodo resources. Per journal policy, the MIT-licensed CLI and code are open at https://github.com/drscirak-cloud/dmd-dualtrack-atlas-2026 (portal: https://drscirak-cloud.github.io/dmd-dualtrack-atlas-2026/), and the 6.73M-SNV atlas is archived at Zenodo DOI 10.5281/zenodo.25627577.

**Use of AI-assisted technologies**

Google Antigravity (version 2.43.1; Google DeepMind large language model assistant) was used under direct author supervision for Python scripting, automated checksum and numeric consistency checks, and language editing. No primary clinical or experimental data or images were created or altered by generative AI. The authors designed the study, independently verified all computations, tables, figures, and references against primary outputs, reviewed and approved the manuscript text, and assume full scientific responsibility for all content.

**Accompanying submission files**

Uploaded files comprise the Main Manuscript, Main Tables 1 to 3, 600-DPI TIFF files for Figs. 1 to 6 and S1 to S2 (zero PDFs per production rules), Supplementary Notes 1 to 6, and the 19-sheet REVEL-free open workbook (Tables 1 to 3 and S1 to S16). All code, verification scripts, and 44-shard atlas data are open on GitHub (v4.16.0) and Zenodo (DOI 10.5281/zenodo.25627577), and mirrored in Reviewer_Offline_NC.zip (which also isolates the academic-NC 20-sheet workbook with Table S17 solely for peer review).
