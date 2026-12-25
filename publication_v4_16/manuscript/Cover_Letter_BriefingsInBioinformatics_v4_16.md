Problem Solving Protocol  |  Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in DMD Variant Triage Across a 6.73-Million-SNV Atlas

Dear Professor Ma and Members of the Editorial Board,

We are pleased to submit our Problem Solving Protocol, "Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in DMD Variant Triage Across a 6.73-Million-SNV Atlas," for Briefings in Bioinformatics. Independent per-variant predictor runs across large multi-domain genes introduce silent confounding that inverts rankings and misclassifies variants. Anchoring the 2.24 Mb DMD locus to canonical muscle dystrophin Dp427m (NM_004006.3) resolves these pitfalls.

Integrating masked 3D templates, zinc flags, and cross-model splicing audits across all 6,725,799 GRCh38 DMD SNVs exposes four generalizable pitfalls. Matching 90 missense alleles within identical experimental structures shifts apo ThermoMPNN vs. ESM1b concordance from −0.063 pooled to +0.052, showing that uneven template pooling can invert rankings. Categorical zinc flagging recovers five benchmark-positive cysteines missed by heteroatom-free models, while muscle-RNA audits reveal a 6/13 vs. 12/13 sensitivity gap for OpenSpliceAI against SpliceAI and Pangolin at the 0.20 cutoff. Locking AlphaMissense to Dp427m prevents cross-isoform inflation in 36 of 76 alleles and nine ClinGen 2025 tier shifts. Local AlphaFold2 modeling of 134 in-frame deletion junctions adds no gain over sequence architecture, delimiting structural deletion heuristics. Paired with a zero-upload Python CLI, REVEL-free portal, UCSC hub, six clinical families from 792 datasets, and a multi-build chromatin map (Fig. S2), this protocol advances large-gene variant triage.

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

The manuscript comprises a 249-word structured Abstract (245 words excluding subheadings) and a 4,867-word main text (4,974 words including headings, within the 2,000 to 5,000-word Problem Solving Protocol guideline of Briefings in Bioinformatics). It includes six main figures, three main tables, 68 references, two supplementary figures (all figures exported at 600 DPI and vector PDF/SVG), 17 supplementary tables, and six supplementary notes.

**Funding and role of the funders**

This work was supported by the German Federal Ministry of Education and Research (BMBF), grant 01GL2407A, within the German Center for Child and Adolescent Health (DZKJ), Partner Site Ulm. Sequencing and cohort generation in Cologne were supported by the Deutsche Forschungsgemeinschaft (DFG, German Research Foundation) Emmy Noether Programme (CI 218/1-1) and grant CI 218/5-1 (S.C.). Additional sequencing support was provided by the West German Genome Center (WGGC), funded by the DFG (project number 407493903). The funders had no role in study design, data analysis, decision to publish, or manuscript preparation.

**Ethics approval, patient consent, and competing interests**

Retrospective screening of 792 Varbank 2.0 neuromuscular datasets proceeded under University of Cologne Ethics approval 19-1269 in accordance with the Declaration of Helsinki. Written informed consent, parental or guardian where applicable, covered research, pseudonymized publication, and de-identified variant sharing for VAL_01 to VAL_06 without raw sequencing reads or direct identifiers (Table S16). All eight authors declare no competing financial or non-financial interests.

**Component licensing, REVEL isolation, and staged open release**

Component-level licenses and data provenance are detailed in Table S16. Original analysis, benchmarking, verification, and figure-generation scripts and the locally executable triage CLI carry the MIT License. Derived atlas files, the 19-sheet public workbook, REVEL-free web portal, REVEL-free UCSC Track Hub, 600-DPI figures, and manuscript text carry CC-BY-NC-4.0, while primary gnomAD v4.1 overlays follow CC0 1.0. Academic per-variant REVEL scores across 191 alleles are isolated in Table S17 inside the 20-sheet review workbook for confidential peer review and excluded from all public resources. Code and dataset archives are staged for public release on GitHub and Zenodo upon publication.

**Use of AI-assisted technologies**

Large language model assistants were used under direct author supervision for Python scripting, automated checksum and numeric consistency checks, and language editing. No primary clinical or experimental data or images were created or altered by generative AI. The authors designed the study, independently verified all computations, tables, figures, and references against primary outputs, reviewed and approved the manuscript text, and assume full scientific responsibility for all content.

**Accompanying submission files**

Public submission files include the Main Manuscript, Main Tables 1 to 3, and standalone 600-DPI TIFF and vector PDF files for Main Figures 1 to 6 and Supplementary Figures S1 to S2. They also include Supplementary Notes 1 to 6 and the 19-sheet open workbook (Tables 1 to 3 and S1 to S16). Confidential peer-review-only files comprise the 20-sheet academic-NC workbook including Table S17, the offline code, CLI, verification, and figure-script archive (Reviewer_Offline_NC.zip), and the 44-shard 6.73-million-SNV atlas archive (FullLocus_6p73M_Atlas_Shards_CC_BY_NC.zip).
