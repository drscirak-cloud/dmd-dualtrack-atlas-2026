**Problem Solving Protocol  |  Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in *DMD* Variant Triage Across a 6.73-Million-SNV Atlas**

Dear Professor Ma and Members of the Editorial Board,

On behalf of all co-authors, I submit our Problem Solving Protocol, "Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in *DMD* Variant Triage Across a 6.73-Million-SNV Atlas," for *Briefings in Bioinformatics*. Using the 2.24 Mb *DMD* locus anchored to MANE Select NM_004006.3, we deliver an offline Python 3.9+ triage CLI (triage_dmd_variant.py), a 6,725,799-SNV GRCh38 saturation atlas, an interactive web portal, and a REVEL-free UCSC Track Hub.

Two methodological findings define the protocol. First, restricting missense comparisons to the same structural template on 90 alleles shifted apo ThermoMPNN minus ESM1b from -0.063 pooled to +0.052 within templates (shift +0.115, 95% CI +0.036 to +0.201, p = 0.0054; direct within-template p = 0.2702). Omitting ZZ template 8YT8 alone removed this reversal, and concordance reached 0.970 on ABD1 template 9D58 versus 0.481 on WW-EF template 1EG4. Categorical Zn²⁺ flagging recovered five benchmark-positive alleles below P75 in single-variant triage. Second, at the 0.20 SpliceAI cutoff, OpenSpliceAI MANE-10kb detected 6 of 13 muscle-RNA intronic variants versus 12 of 13 for SpliceAI and Pangolin (exact McNemar p = 0.03125), requiring multi-model checks on negative calls. Canonical Dp427m anchoring prevented 36 of 76 AlphaMissense elevations and nine ClinGen-2025 shifts. Adding hydrophobic ΔSASA to sequence Model B yielded no consistent Brier gain (primary QC Model B minus C1 ΔBrier -0.009, p = 0.55), and screening 792 neuromuscular datasets illustrated six triage families.

Clinical datasets were evaluated under University of Cologne Ethics approval 19-1269 with written informed consent under the Declaration of Helsinki and full pseudonymization. Component licenses and data provenance are detailed in Table S16. Large language model assistants were used under direct author supervision for Python scripting, automated checksum and numeric consistency checks, and language editing (Acknowledgements); the authors independently verified all computations and assume full scientific responsibility.

The manuscript contains a 239-word structured Abstract (235 words excluding subheadings) and a 4,896-word main text (4,996 words including headings, within the 5,000-word limit). It includes six main figures, three main tables, 62 references, one supplementary figure, 17 supplementary tables, and six supplementary notes. This original initial submission is approved by all co-authors, has not been published or posted as a preprint, is not under review elsewhere, and carries no competing interests. All code, tables, and verification scripts are supplied in the offline peer-review archives (including the full 6.73M-SNV atlas shards and figure script), with planned public release on GitHub and Zenodo upon publication.

Yours sincerely,

Sebahattin Cirak

Univ.-Prof. Dr. med. Sebahattin Cirak

Head, Division of Pediatric Neurology, Metabolics, and Social Pediatrics

Department of Pediatrics and Adolescent Medicine, Ulm University Medical Center, Ulm University, Germany

Corresponding author | sebahattin.cirak@uni-ulm.de | ORCID: 0009-0001-1011-2618
