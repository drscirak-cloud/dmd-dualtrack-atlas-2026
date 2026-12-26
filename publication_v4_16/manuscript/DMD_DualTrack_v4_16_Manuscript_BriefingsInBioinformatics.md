Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in DMD Variant Triage Across a 6.73-Million-SNV Atlas

Article Type: Problem Solving Protocol (Briefings in Bioinformatics)

Running Title: Domain-Matched DMD Variant Triage Protocol

Authors: Sebahattin Cirak, MD¹˒²˒³ (ORCID: 0009-0001-1011-2618), Uğur Akpulat, PhD⁴ (ORCID: 0000-0001-8126-8209), Özkan Özdemir, PhD⁵˒³ (ORCID: 0000-0002-2647-6416), Daniel Bamborschke, MD⁶˒³ (ORCID: 0000-0002-9868-0184), Uluç Yiş, MD⁷ (ORCID: 0000-0001-8355-1411), Slavica Ostojić, MD, PhD⁸˒⁹ (ORCID: 0000-0002-8979-0445), Holger Thiele, MD¹⁰˒¹¹ (ORCID: 0000-0003-4495-4597), and Susanne Motameny, PhD¹⁰˒¹¹ (ORCID: 0000-0003-1186-1108)

Affiliations:

1. Division of Neuropediatrics, Metabolics and Social Pediatrics, Department of Pediatrics and Adolescent Medicine, Ulm University Medical Center, Ulm University, Frauensteige 10, 89075 Ulm, Germany

2. German Center for Child and Adolescent Health (DZKJ), Partner Site Ulm, Ulm, Germany

3. Center for Molecular Medicine Cologne (CMMC), Faculty of Medicine, University of Cologne, Cologne, Germany

4. Department of Medical Biology, Faculty of Medicine, Kastamonu University, Kastamonu, Türkiye

5. Department of Medical Biology and Department of Translational Medicine, Institute of Health Sciences, Acıbadem Mehmet Ali Aydınlar University, Istanbul, Türkiye

6. Department of Neuropediatrics, University Hospital Bonn, University of Bonn, Bonn, Germany

7. Division of Pediatric Neurology, Department of Pediatrics, Faculty of Medicine, Dokuz Eylül University, Izmir, Türkiye

8. Department of Neurology, Mother and Child Health Care Institute of Serbia "Dr Vukan Čupić", Belgrade, Serbia

9. Faculty of Medicine, University of Belgrade, Belgrade, Serbia

10. Cologne Center for Genomics (CCG), Faculty of Medicine and University Hospital Cologne, University of Cologne, Cologne, Germany

11. West German Genome Center (WGGC), Faculty of Medicine, University of Cologne, Cologne, Germany

Correspondence: Univ.-Prof. Dr. med. Sebahattin Cirak, Division of Neuropediatrics, Metabolics and Social Pediatrics, Department of Pediatrics and Adolescent Medicine, Ulm University Medical Center, Ulm University, Frauensteige 10, 89075 Ulm, Germany. Tel. +49 731 500 57025. Fax +49 731 500 57011. Email: sebahattin.cirak@uni-ulm.de

Licensing: Source code under MIT License; original derived atlas outputs, REVEL-free structured open web portal, 19-sheet open workbook (Tables 1-3 and S1-S16), REVEL-free UCSC Track Hub (ucsc_v4_16/), all eight figures, and manuscript under CC-BY-NC-4.0; gnomAD v4.1 primary allele-frequency overlay under CC0 1.0; Illumina SpliceAI models and CLI cache under CC BY-NC 4.0 (source PolyForm Strict 1.0.0).

Abstract

Background: Classifying non-truncating rare coding and deep-intronic DMD variants outside reading-frame deletions remains a diagnostic challenge in Duchenne/Becker muscular dystrophy. On full-length canonical muscle isoform Dp427m (NM_004006.3), pathogenicity arises from cryptic splicing, misfolding, or disrupted zinc binding and F-actin, beta-dystroglycan, or sarcoglycan interactions.

Methods: To address this challenge, we built a local triage tool and 6,725,799-SNV Dp427m atlas (ENST00000357033.9) integrating 3D stability, zinc flags, and splicing. We evaluated apo ThermoMPNN, ESM1b, AlphaMissense, and REVEL on 98 ClinVar/LOVD alleles, audited OpenSpliceAI vs. SpliceAI/Pangolin on RNA variants, modeled 134 deletions, and screened 792 clinical datasets.

Results: Matching 90 alleles within templates shifted apo ThermoMPNN vs. ESM1b concordance from -0.063 pooled to +0.052 (shift +0.115, p = 0.0054; within-template p = 0.270; ZZ-dependent). Apo ThermoMPNN reached 0.940 vs. 0.775 for gnomAD absence (p = 0.0050) and 0.958 for AlphaMissense, scoring 0.970 in actin-binding domain 1 vs. 0.481 in WW-EF. Zinc flags recovered five benchmark-positive alleles below P75. At 0.20, OpenSpliceAI detected 6/13 RNA-validated intronic variants vs. 12/13 for SpliceAI/Pangolin (p = 0.031). Scoring AlphaMissense on Dp427m prevented cross-isoform inflation in 36/76 alleles and nine PP3/BP4 shifts (seven benign, two likely pathogenic). AlphaFold2 ΔSASA did not improve primary deletion Brier scores; screening illustrated six families.

Conclusions: Independent per-variant runs hide four silent errors: cross-template pooling bias, unmodeled zinc cofactors, cross-isoform maxima, and divergent splicing cutoffs. Locking variants to Dp427m in a template-gated atlas with cross-model splicing checks exposes each error and assigns mechanism-based DMD evidence.

Availability: Code, portal, and CLI: https://github.com/drscirak-cloud/dmd-dualtrack-atlas-2026; atlas: https://doi.org/10.5281/zenodo.25627577.

Keywords

Duchenne muscular dystrophy; DMD; within-template structural concordance; splicing threshold comparison; saturation mutagenesis atlas; OpenSpliceAI

Key Points

Matching 90 alleles within templates shifted apo ThermoMPNN vs. ESM1b from -0.063 pooled to +0.052 (shift +0.115, 95% CI +0.036 to +0.201, five-test Holm p = 0.025; within-template p = 0.270); omitting ZZ template 8YT8 ended the reversal, and percentile normalization preserved the pooled gap.

Apo ThermoMPNN reached 0.970 on ABD1 (9D58) vs. 0.764 on non-9D58 pairs and 0.481 on WW-EF template 1EG4 (three LOVD-only P/LP alleles); categorical zinc flagging recovered five benchmark-positive alleles below P75 while improving 1 of 501 within-template pairs.

At 0.20, OpenSpliceAI MANE-10kb detected 6 of 13 muscle-RNA intronic variants vs. 12 of 13 for Illumina SpliceAI and Pangolin (exact McNemar p = 0.031, five-test Holm p = 0.094), requiring cross-model checks on negative calls.

Canonical muscle Dp427m anchoring prevented 36 of 76 AlphaMissense elevations, three developer-tier shifts, and nine ClinGen 2025 calibrated PP3/BP4 shifts (seven benign, two likely pathogenic), while AlphaFold2 ΔSASA added no primary Brier gain.

A locally executable Python 3.9+ triage CLI, 6.73-million-SNV atlas, and REVEL-free UCSC hub expose template gating, zinc flags, cache coverage, and parallel ACMG/AMP plus Stepwise ABC context for auditable triage.

Introduction

Pathogenic DMD variants cause Duchenne muscular dystrophy (DMD) and milder Becker muscular dystrophy (BMD) [1]. Reading-frame rules classify most multi-exon deletions, whereas clinical severity and biopsy dystrophin levels vary widely among internal in-frame rod deletions and modifiers [1-10]. Sequencing also detects non-truncating rare coding and deep-intronic pseudoexon variants outside reading-frame rules. Interpreting the 2.24 Mb DMD locus on full-length canonical muscle isoform Dp427m (NM_004006.3; 79 exons, 3,685 amino acids) requires separating cryptic splicing, misfolding [11,12], and disrupted zinc binding [13] or F-actin, beta-dystroglycan, and sarcoglycan interactions.

Running predictors independently across multi-domain genes hides four error modes. First, clinical curation uses allele frequency, so gnomAD absence alone exceeds an area under the receiver operating characteristic curve (AUC) of 0.90 on small ClinVar sets [14-16]. Pooling uneven templates also confounds domain balance with variant discrimination. Second, heteroatom-free (apo) stability models omit zinc cofactors and binding partners. Third, aggregators taking maxima across non-muscle isoforms inflate scores relative to canonical Dp427m. Fourth, ClinGen splicing cutoffs calibrated for Illumina SpliceAI at 0.20 and 0.10 [17,18] transfer unevenly to OpenSpliceAI [19] across single-nucleotide variants (SNVs) under differing annotations and radii [18,20].

To test whether unified anchoring exposes these pitfalls, we built a locally executable command-line interface (CLI) tool (Fig. 1A) and 6,725,799-SNV GRCh38 atlas on Dp427m (Supplementary Note 1). Anchored to Matched Annotation from NCBI and EMBL-EBI (MANE) Select NM_004006.3 / ENST00000357033.9, this template-gated framework integrates 3D stability, zinc flags, and cross-model splicing checks. We merged public ClinVar and Leiden Open Variation Database (LOVD) v3 alleles [21,22] across six masked Protein Data Bank (PDB) templates covering F-actin, rod, beta-dystroglycan, and zinc-finger (ZZ)-sarcoglycan interfaces (Fig. 1B) [23-28]. We benchmarked apo ThermoMPNN [29], zinc flags [13], ESM1b [30], AlphaMissense [31], and REVEL [32,33] vs. gnomAD absence [34] using within-template concordance and provenance controls. We also audited OpenSpliceAI MANE-10kb [19] vs. Illumina SpliceAI [17] and Pangolin [35] on ClinVar, muscle RNA [36-40], and minigenes [41,42], modeled internal deletions with AlphaFold2 [43-45], and screened 792 datasets.

Results

Restricting comparisons to variants on the same structural template reversed the ranking of apo ThermoMPNN and ESM1b

The initial ClinVar panel comprised 77 non-conflicting ≥ 1-star missense alleles: 13 pathogenic or likely pathogenic (P/LP) and 64 benign or likely benign (B/LB) variants (Table S1). On the 49-allele structure subset, absence of matched gnomAD v4.1 coding records alone reached AUC 0.925, rising to 0.930 overall.

Merging ClinVar with 141 of 272 unique LOVD v3 missense SNVs yielded 164 template alleles: 162 on five benchmark structures plus two ClinVar-conflicting alleles on 1DXX (Table S2; Supplementary Note 2). Without a definitive ClinVar class, concordant LOVD reported effects defined operational P/LP and B/LB benchmark groups, distinct from formal American College of Medical Genetics and Genomics and Association for Molecular Pathology (ACMG/AMP) classes; all 487 LOVD concluded-effect fields were blank. Excluding ClinVar likely-benign p.Leu341Gln (conflicting LOVD polarity), 21 ClinVar-conflicting rows, and nine OpenSpliceAI ≥ 0.20 alleles left Broad-133: 81 P/LP, 52 B/LB. Removing 35 broad-only LOVD entries gave Strict-98: 53 P/LP, 45 B/LB, including 42 P/LP and 7 B/LB from LOVD alone, of which 14 are ClinVar variants of uncertain significance (VUS): 10 positive, 4 negative (Table 1; Fig. 2A, C).

Strict-98 classes split unevenly: actin-binding domain 1 (ABD1) 9D58 held 33 P/LP and 13 B/LB alleles, 429 of 501 within-template pairs or 85.6%, while 8YT8 held 16 and 2 across 32 pairs. Templates 1EG4 with 27 pairs, 3UUN with 13, and 9EC1 with zero P/LP contributed mainly controls. Within-template concordance measures correctly ranked positive-vs.-negative pairs on the same structure, separating discrimination from class balance. Splitting 2,385 pairs into 501 within-template and 1,884 cross-template pairs reversed pooled rankings (Table 1; Table S3; Fig. 2C). Excluding 9EC1 confirmed this on the identical 90 alleles, where pooled 1,961-pair concordance favored ESM1b 0.902 over ThermoMPNN 0.839. Within-template pairing reversed that gap to +0.052, a +0.115 shift (residue-clustered 95% CI +0.036 to +0.201, p = 0.0054; five-test Holm p = 0.025; Table S3).

Higher apo ThermoMPNN ΔΔG in kcal/mol indicates destabilization, whereas negative ESM1b log-likelihood ratios (LLR; inverted to -LLR for positive-direction ranking) indicate evolutionary intolerance. Inside matched structures, ThermoMPNN reached 0.940 concordance, stratified 95% CI 0.892 to 0.978, exceeding binary gnomAD absence 0.775 (stratified p = 0.0050, five-test Holm p = 0.0250; residue-clustered p = 0.0076; Table 1). Continuous gnomAD frequency and hemizygote baselines matched at 0.776 and 0.782. The direct contrast vs. ESM1b 0.888 had a wide interval, residue-clustered 95% CI -0.035 to +0.157, p = 0.270 and stratified p = 0.213, while REVEL reached 0.939 and AlphaMissense 0.958 (Table S3). Pooled Strict-98 AUC placed ThermoMPNN 0.847 behind gnomAD 0.859, ESM1b 0.914, AlphaMissense 0.959, and REVEL 0.968 as cross-template concordance fell to 0.822. Within-template percentile normalization preserved the -0.063 pooled gap on the matched 90 alleles, confirming template composition over raw ΔΔG scale (Supplementary Note 2). Among four template omissions on those 90 alleles, only removing ZZ template 8YT8 ended the reversal, leaving 72 alleles favoring ThermoMPNN pooled (+0.023) and within templates (+0.034; Table S3).

Within-template concordance reached 0.970 on ABD1 9D58, 0.906 on ZZ 8YT8, and 0.481 on tryptophan-tryptophan and EF-hand (WW-EF) 1EG4 (Fig. 1C-D; Table S3), while rod 3UUN reached 1.000 on one positive allele. Only three positives contributed to 1EG4, all LOVD-only, lying 10.57 to 22.44 Å from beta-dystroglycan. These include ClinVar VUS p.Arg3232His with four gnomAD hemizygotes and single-report p.Gly3059Asp, consistent with sparse curation noise (Table S2). On 72 non-9D58 pairs, ThermoMPNN scored 0.764 behind REVEL and gnomAD absence at 0.903 each and AlphaMissense 0.875, exceeding ESM1b 0.625, and macro-averages likewise favored sequence ensembles and gnomAD (Table 1; Fig. 2C).

Before template gating, splicing ≥ 0.20, zinc ligands, or unrounded 75th-percentile (P75) stability flagged 41 of 53 P/LP and 5 of 45 B/LB alleles: 29/33 and 1/13 on 9D58 vs. 0/3 and 3/9 on 1EG4. Replaying the template-gated triage CLI in-sample routed 41 of 53 P/LP and 2 of 45 B/LB alleles to Stages 1-2, moving three 1EG4 controls to Stage 3 (Table S2). Canonical AlphaMissense alone at ≥ 0.792 flagged 48 of 53 P/LP and 3 of 45 B/LB alleles; nine of the 12 remaining P/LP alleles exceed 0.792 in Stage 3, while two are captured by Stages 1-2 alone.

We next tested whether provenance, population frequency, or variant-level filtering altered rankings (Tables S4 and S5; Supplementary Note 2). Because 42 of 53 P/LP vs. 7 of 45 B/LB alleles were LOVD-only, 357 of 501 within-template pairs crossed provenance. Restricting pairs to identical template and provenance retained 59 alleles across 144 pairs: ThermoMPNN 0.917 vs. ESM1b 0.861 (95% CI -0.123 to +0.278) and binary gnomAD 0.698 (Tables S3 and S4).

In ClinVar-only Narrow-47 (61 pairs), ThermoMPNN reached 0.984 within templates vs. ESM1b 0.967, REVEL 0.951, and gnomAD 0.836, whereas pooled AUCs inverted against gnomAD (Table S4). Among 62 gnomAD-absent Strict-98 alleles, within-template ThermoMPNN reached 0.944 vs. ESM1b 0.908 over 196 pairs, whereas pooled AUCs inverted to 0.831 vs. 0.920 (Fig. 2A). Leave-one-control-out, symmetric filtering, multi-report, splicing-exclusion, and Pure LOVD-49 sensitivity checks appear in Fig. S1A, Tables S4 and S5, and Supplementary Note 2.

Zinc-ligand loss reveals an apo blind spot with cross-template AUC inflation

Apo ThermoMPNN strips heteroatoms and partners, scoring ClinVar likely pathogenic p.Cys3313Phe at -0.30 kcal/mol at tetrahedral Zn2+ site E:3401 of ZZ cryogenic electron microscopy (cryo-EM) structure 8YT8 [13,28]. Experimental Zn2+-S bonds measure 2.32 to 2.33 Å, and six positive or conflicting ZZ sites in 8YT8 contact sarcoglycan or beta-dystroglycan within 2.64 to 4.28 Å. Two exceed P75, His3309 and Pro3320, whereas four fall below P75 (Table S2). In Broad-133, eight non-splicing positives, six in Strict-98, hit Cys3313, Cys3337, or Cys3340 with zero benign or gnomAD alleles, alongside two conflicting alleles including splice-positive p.Cys3313Gly at OpenSpliceAI 0.994 (Fig. 1E; Fig. 2B). Non-splicing zinc-ligand alleles showed modest apo ΔΔG from -0.30 to +0.93 kcal/mol, median +0.44 vs. +2.13 kcal/mol for non-zinc positives (Fig. 2B).

Comparing categorical zinc flagging, an exploratory +10 kcal/mol rank offset, within vs. between templates separated single-variant triage from pooled benchmarking (Table 1; Table S3; Fig. 2C). Zinc flagging captured five Strict-98 positives below P75: two ClinVar P/LP, one VUS, and two LOVD-only (Table S2). Even so, it improved only 1 of 501 within-template pairs, 0.940 to 0.942, p = 1.000. Over 2,385 Strict-98 pairs, the bonus raised pooled AUC from 0.847 to 0.890 via 102 gained pairs, 101 crossing templates, with allele-level p = 0.0024 and residue-clustered 95% CI 0.000 to +0.106, p = 0.096. Broad-133 showed the same split: +0.036 pooled, allele-level p = 0.0002, residue-clustered interval spanning zero, with 152 cross-template vs. 1 of 958 within-template pairs (Table S3).

Cross-model splicing comparisons identify cryptic-gain misses in OpenSpliceAI

We evaluated three splicing models in four configurations at 0.20 [18]: OpenSpliceAI MANE-10kb, unmasked SpliceAI m0, masked SpliceAI m1, and unmasked Pangolin m0 (Table 2; Fig. 3A). In 77 ClinVar missense alleles, all four models flagged the same 5 of 13 P/LP alleles, 38.5%, and 0 of 64 B/LB controls, with OpenSpliceAI vs. SpliceAI m0 P/LP Spearman ρ = 0.872. Four were exon-interior variants c.9560A>G [40] and c.1351G>T [39] or exon-end -1G substitutions c.6614G>T and c.6290G>T. The fifth, Exon 11 c.1310C>G encoding p.Ala437Gly at 0.797 to 0.965, was reported clinically [46] and creates a 26-nt deletion donor [41]. Splicing triage prevented misapplying benign evidence (BP4) [47] from AlphaMissense 0.161 and low REVEL. In 105 strict 5-PDB alleles, SpliceAI flagged one extra P/LP allele, c.358G>T, excluded in Strict-97, with zero B/LB hits, while Broad-131 also excluded c.92A>G (Table 2; Table S4).

External RNA series showed lower cryptic-gain sensitivity in OpenSpliceAI MANE-10kb at this threshold (Fig. 3A-C; Table 2; Table S6; Supplementary Note 3). Waldrop et al. [36] confirmed 13 muscle-RNA intronic variants beyond 50 bp, 12 beyond 100 bp plus c.5448+67A>G, spanning pseudoexons and cryptic terminal exons. OpenSpliceAI flagged 6 of 13 variants, 46.2% (95% CI 19.2% to 74.9%), at 0.20 and 8 of 13, 61.5%, at 0.10. Illumina SpliceAI m0 and m1 and Pangolin m0 flagged the same 12 of 13 variants, 92.3% (95% CI 64.0% to 99.8%; exact McNemar p = 0.031, five-test Holm p = 0.094). All three missed c.2949+909C>T at 0.000, 0.019, and 0.008 (Fig. 3C).

Both exact McNemar comparisons shared the same six discordant cryptic gains, three donor gains and three acceptor gains, forming one disagreement pattern. Stratified subset checks by intronic distance, pseudo-terminal exon exclusion, peak-offset concordance, and matched ±500 bp windows preserved this pattern (Fig. 3C; Table 2; Table S6; Supplementary Note 3).

In 38 SpliceAI-selected HEK293T minigenes reported in a 2024 preprint [41] and an accepted peer-reviewed study [42] (counted once; four overlapping ClinVar-77), OpenSpliceAI flagged 32 of 35 positive constructs, or 91.4% (95% CI 76.9% to 98.2%; Fig. 3A-B; Table S6). At 0.20, OpenSpliceAI missed three positives, recovering two at 0.10, while comparators flagged all 35 (Table S6). On three minigene-negative variants, OpenSpliceAI scored 0.006 to 0.030, flagging 0 of 3, whereas SpliceAI flagged all three by design and Pangolin flagged one (Table 2). Pre-selected negative controls quantify inter-model discordance under construct guidelines [20].

Full-locus saturation atlas, isoform anchoring, biophysical comparison, and command-line triage

An open GRCh38 atlas spans 6,725,799 SNVs over the 2,241,933 bp minus-strand DMD locus from chrX:31,097,677 to 33,339,609 (Fig. 4A; Table S7; Supplementary Note 4). It covers 6,276,984 MANE Select SNVs over 2,092,328 bp vs. 6,276,987 in the accepted gene-wide screen [42], a three-SNV 1 bp span difference, plus 384,180 5'-upstream and 64,635 3'-downstream SNVs. Among 33,174 coding SNVs, AlphaMissense covered all 24,447 missense SNVs, whereas ESM1b covered 24,442 missense and nine start-loss SNVs, omitting five Arg2937 SNVs. Structural layers add 5,192 masked ThermoMPNN scores across 782 residues, 21.2% of Dp427m, omitting spectrin repeats SR2-SR23 including the SR16-17 neuronal nitric oxide synthase (nNOS) site, hinges, and C-terminal syntrophin and alpha-dystrobrevin coils. Exploratory 1DXX adds 36 edge SNVs gated out of P75, and mismatch sites C10S, C188S, and Gln2937 at gnomAD allele frequency 0.923 are masked (Fig. 4A). To assess cross-build coordinate portability, alignment of NM_004006.3 across GRCh37, GRCh38, and T2T-CHM13v2.0 [48] confirmed identical lengths across all 79 canonical exons (Fig. S2A, E). Between GRCh38 and T2T-CHM13v2.0, 50 of 78 introns diverged by 1,423 bp cumulatively, net -33 bp, led by Intron 2 at +400 bp and Intron 1 at -290 bp. Deep-intronic migration to T2T-CHM13v2.0 therefore requires chain-based liftover or native rescoring instead of a fixed offset.

Scoring AlphaMissense on canonical muscle Dp427m (ENST00000357033.9) prevented cross-isoform inflation (Table S8; Fig. 4B). Among 76 paired myvariant.info alleles, 36 of 76, 47.4%, rose by > 0.0005 under cross-isoform maxima, with median increase +0.008 among elevated alleles and maximum +0.228, shifting three benign controls across developer tiers (Table S8). Under ClinGen 2025 PP3/BP4 calibrations [49], those three remain indeterminate, whereas nine others shifted calibrated tiers, comprising two likely pathogenic alleles and seven benign controls (Supplementary Note 4). Even on ENST00000357033.9, 3 of 45 Strict-98 B/LB controls in AlphaMissense and 11 of 45 in ESM1b triggered genome-wide PP3 without DMD-specific calibration. Non-muscle isoforms Dp427c/p, Dp260, Dp140, Dp116, Dp71, and Dp40 [50], alternative first exons, Exons 71 and 78 splicing [50,51], and the Exon-5 internal ribosome entry site [52] lie outside MANE models.

Over the full locus, 6,228 SNVs scored ≥ 0.20 in OpenSpliceAI, including 2,484 at ≥ 0.50 and 2,987 deep-intronic SNVs with 496 at ≥ 0.50 (Table S7). In ClinVar deep-intronic comparisons, OpenSpliceAI flagged 21 of 35 P/LP variants and zero of 336 B/LB controls, yielding AUC 0.975, 95% CI 0.939 to 0.997, and multi-submitter AUC 0.961 on 67 variants (Tables S7 and S9). The precomputed SpliceAI and Pangolin cache covers 236 variants: 223 of 33,174 coding SNVs, 0.67%, plus 13 Waldrop intronic variants. Among 28 uncached deep-intronic ClinVar P/LP alleles, 10 scored below 0.20 in OpenSpliceAI (Table S9), including c.9225-285A>G at 0.193 mapping verified 58-nt pseudoexon borders [37,38], triggering an uncached-comparator flag in the CLI. Intersecting the 6,228 high-splice hits with regulatory tracks showed 1,299 hits inside 900 pan-tissue ENCODE4 candidate cis-regulatory elements (cCREs) across chrX:31,119,222-33,339,388 [53] and 845 across 13 GENCODE V50 overlapping non-coding gene bodies (Fig. S2B, D, F). These overlaps include 557 deep-intronic ENCODE4 hits and 727 hits across 3'-extending antisense long non-coding RNA (lncRNA) ENSG00000297249, comprising 690 canonical DMD exon or flank SNVs, 37 deep-intronic hits, and zero exon hits.

Comparison with six ABD1 mutants from Henderson et al. [11] showed upper-quartile destabilization matching parallel unfolding studies [12] (Fig. 4C; Table S10). Among 1,542 missense SNVs in 9D58, 87.7% with positive ΔΔG, five of six exceeded P75 at percentiles 77.4 to 98.2. Actin-interface mutant p.Lys18Asn [11,12] scored at percentile 57.2 (+0.89 kcal/mol; seven SNV rows for six substitutions; Table S10; Supplementary Note 4). Three mutants cluster in calponin homology domain 2 (CH2) residues 165 to 172, and two overlap Strict-98.

Methodological evaluation of in-frame spectrin-repeat deletions

Five-seed AlphaFold2 modeling generated 670 paired wild-type and chimera triples for 134 internal spectrin-repeat junctions, excluding 22 chirality inversions. Primary quality control (QC), wild-type and chimera predicted Local Distance Difference Test (pLDDT) ≥ 70.0, kept 102 junctions, 76.1%, while relaxed-flank QC, wild-type pLDDT ≥ 65.0 and chimera ≥ 70.0, kept 108, 80.6% (Table S11). Among 20 clinical junctions covering 96 patients [6-8], primary QC kept 10 junctions spanning 33 patients, 10 DMD and 23 BMD, whereas relaxed-flank QC kept 14 spanning 59 patients, 11 DMD and 48 BMD (Fig. 5A; Table 3; Table S12). We compared sequence-and-biophysics Model B against Model C1 adding hydrophobic solvent-accessible surface area change ΔSASA (Table 3).

Positive ΔBrier, Model B minus C1, favors adding ΔSASA. Adding junctional hydrophobic ΔSASA to Model B did not consistently reduce prediction error. Under primary QC, equal-junction ΔBrier was -0.009, 95% CI -0.044 to +0.025, p = 0.551. Under relaxed-flank QC, ΔBrier was +0.006, 95% CI -0.013 to +0.025, p = 0.595 (Table 3; Table S12). Refitting relaxed-flank leave-one-junction-out (LOJO) regression on the 10 primary junctions kept ΔBrier at -0.009, lowering loss on 4 of 10 junctions. Eighty-percent-power minimum detectable effects (MDEs) were 0.057 under primary QC and 0.030 Brier units under relaxed-flank QC. Among prespecified models, the intercept-only Null prior gave the lowest equal-junction Brier scores: 0.287 and 0.241 in Table 3. Junction Spearman correlations were ρ = +0.437, p = 0.207, in primary QC and ρ = +0.370, p = 0.192, in relaxed-flank QC (Fig. 5B). Length-plus-heptad-phase (mod7) baselines, the six-junction eDystrophin subset, and a 60-deletion matrix likewise showed no ΔSASA gain (Tables 3 and S13).

Primary QC excluded recurrent BMD deletions delEx45-47 and delEx45-48, enriching DMD cases among retained junctions (30.3% vs. 9.5%; Fig. 5A; Table 3; Supplementary Note 5). Independent repeat runs of delEx44-45 shifted ΔSASA upward across all five seeds despite stable pLDDT (Fig. 5C; Supplementary Note 5). Eight Gherardi et al. [9] biopsy benchmarks appear descriptively in Fig. S1B and Table S14 given non-linear dystrophin-severity curves [10,54].

Retrospective neuromuscular cohort illustration across 792 sequencing datasets

We screened 792 GRCh38 neuromuscular Varbank 2.0 datasets under University of Cologne ethics approval 19-1269 after excluding 46 out-of-scope whole-genome sequencing (WGS) datasets from 838 total. The series comprised 485 whole-exome, 159 Mendeliome, and 148 WGS datasets from 404 family IDs, identifying eight families with hemizygous DMD findings. Excluding one Xp21 contiguous-deletion project and one unlocalized copy-number variant (CNV) left six pseudonymized families with seven affected males (Fig. 6A; Table S15; data provenance in Table S16).

These families illustrate three triage outcomes and three scope boundaries under provisional ACMG/AMP criteria [18,47,55] and parallel Stepwise ABC grading (Fig. 6A-C; Table S15; Methods). In VAL_01, an adult male with BMD, focal cortical dysplasia [56], epilepsy, and cognitive delay carried Exon 68 c.9926A>G encoding p.His3309Arg, a ClinVar VUS absent from gnomAD and LOVD probably-affected in Broad-133 (Table S2). Canonical REVEL 0.865 (Table S17) supported provisional PP3_Moderate [47] alongside 8YT8 stability +1.38 kcal/mol at percentile 90.2, ESM1b -12.99, AlphaMissense 0.9996 [49], splicing 0.001 to 0.006, and ABC Class D, 3+3. Both likely benign 8YT8 controls also fell in REVEL PP3_Moderate, and PM2_Supporting was withheld without depth checks across VAL_01, VAL_03, and VAL_04. Reclassification requires segregation and protein assays; cortical dysplasia requires separate etiological evaluation (Supplementary Note 6).

In pediatric case VAL_02, Exon 3 c.160_162del encoding p.(Leu54del) is a PM4 candidate with biopsy-supported PP4 candidacy, ABC Class D at 4+3. It deletes one leucine in calponin homology domain 1 (CH1) helix C with an ~100° register shift, triggering indel abstention, while six Leu54 missense SNVs in 9D58 span percentiles 54.8 to 99.6 as context only (Fig. 6C). In VAL_03, an individual with mild myopathy and normal creatine kinase (CK), Exon 20 c.2621A>G encoding ClinVar-conflicting p.Lys874Arg sits at the -2 Exon 20 donor position, AAG|gt to AGG|gt, as ABC Class 0. SpliceAI +0.449 at +19 bp and Pangolin +0.296 predicted an upstream cryptic donor, whereas OpenSpliceAI 0.031, AlphaMissense 0.081, and ESM1b -5.22 scored low on unmodeled SR5 (Fig. 3B-C; Fig. 6B). Without RNA and with normal CK, PP3 was withheld pending muscle RNA to assess splicing completeness for ClinGen PVS1(RNA) [18].

Three families marked truncating and structural boundaries: Exon 70 p.Arg3370Ter in two brothers (VAL_04), an Exon 51 deletion (VAL_06), and a 56.26 kb Intron 60 balanced insertional translocation (VAL_05). VAL_04 and VAL_06 are pathogenic under PVS1_VeryStrong plus supporting phenotypic and recurrence criteria, ABC Class A at 5+5, whereas VAL_05 remains a VUS, ABC Class 0. In VAL_04, Exon 70 truncation disrupts Dp427m through Dp71 via nonsense-mediated decay and truncates the terminal Dp40 exon by 39 amino acids, matching severe DMD and cognitive delay [50,57]. Skipping 137-nt Exon 70 disrupts the reading frame, while concurrent SpliceAI 0.224 requires RNA confirmation. Follow-up confirmed adolescent ambulation on prednisolone in VAL_02, whereas VAL_05 was non-ambulant with scoliosis and maternal inheritance (Table S15). Preserved sarcolemmal dystrophin immunostaining (rod Dys1, C-terminal Dys2, N-terminal Dys3) with absent alpha-dystroglycan on a fibrofatty biopsy indicates an alpha-dystroglycanopathy differential requiring RNA, Western blot, and dystroglycanopathy-gene reanalysis beyond this DMD screen. In human skeletal muscle Hi-C, the VAL_05 breakpoint sits inside distal topologically associating domain (TAD) 3 within Intron 60, which harbors 54 ENCODE4 cCREs alongside embedded non-coding loci ENSG00000303923 and AC079177.1 (Fig. S2C, D).

Discussion

Missense benchmarks in multi-domain disease genes require pairing allele-frequency baselines with within-template concordance, per-template breakdowns, and provenance controls so template composition does not reverse rankings. Prior work showed how circularity turns small ClinVar sets into frequency proxies [14-16]. Matching identical structures on identical alleles shifted apo ThermoMPNN upward vs. ESM1b, and percentile normalization confirmed template composition over raw ΔΔG scale. Inside matched structures dominated by ABD1, apo stability outperformed binary and continuous gnomAD baselines and ranked above language modeling with overlapping intervals; non-ABD1 pairs and macro-averages favored sequence ensembles and gnomAD. High concordance on ABD1 9D58 and ZZ 8YT8 contrasted with chance scoring on WW-EF 1EG4, where three LOVD-only positives lie outside the beta-dystroglycan interface and reflect sparse curation noise, motivating CLI gating of 1EG4, 9EC1, and 1DXX. Template imbalance drove nearly every pooled pair gained by zinc flagging, whereas single-variant triage recovered five benchmark-positive alleles below P75.

On metalloproteins, apo stability predictors require cofactor annotation, and splicing workflows require explicit threshold and cache reporting. Apo ThermoMPNN assigned low scores to positive ZZ cysteines at the single resolved 8YT8 Zn2+ site, whereas 9C3C resolves none, contrasting with two-zinc ZZ models [13,58,59]. It also omits sarcoglycan and beta-dystroglycan contacts resolved in native complexes PDB 8YT8 and 9C3C [28,60]. At 0.20 [18], OpenSpliceAI MANE-10kb missed half of the RNA-confirmed intronic variants flagged by both comparators. RefSeq MANE v1.3 training [19] may lower cryptic-gain recall vs. broader transcript training, and SpliceVarDB [61] can separate annotations from architecture. Independent benchmarking confirmed deep-intronic recall diverges across training pipelines despite shared architectures [62]. Beyond sequence-only splice models, muscle regulators MBNL1 and RBFOX1/2 and exonic regulatory motifs govern pseudoexon inclusion, reinforcing explicit model reporting and external query settings.

For internal in-frame deletions, adding local AlphaFold2 hydrophobicity yielded no consistent Brier reduction, and prespecified models did not outperform the intercept-only Null prior. Confidence filtering removed the two largest BMD junctions from primary analysis, while uncached alignments and unseeded minimization shifted ΔSASA upward across identical seeds despite stable pLDDT. Beyond junction folding, intronic cis-regulators such as Intron 44 and Dp140 elements plus trans modifiers LTBP4, SPP1, and CD40 shape severity. Testing structural modifiers requires harmonized multi-center registries with hundreds of breakpoint-resolved junctions and frozen alignment caches.

Multi-build chromatin mapping places structural rearrangements in a regulatory context beyond local folding (Fig. S2; Supplementary Note 4). The Intron 44-Intron 55 deletion hotspot spans 298 ENCODE4 elements, 14 CTCF anchors, and the ~31.70 Mb muscle and cortical TAD boundary, which fuses in heart. Large deletions, duplications, inversions, and balanced translocations such as VAL_05 can sever enhancers, breach CTCF boundaries, or perturb intronic and antisense lncRNAs [9,63,64]. Flanking chromatin is asymmetric: a 790 kb gene desert buffers the 5' end, whereas nested 3' boundaries adjoin TAB3, GK, TASL, dosage-sensitive NR0B1, and IL1RAPL1, exposing metabolic, inflammatory, endocrine, or synaptic loci to cis-regulatory rewiring [64]. Testing these mechanisms defines a separate next phase combining breakpoint-resolved long-read WGS or optical genome mapping on GRCh38 and T2T-CHM13v2.0 with patient skeletal-muscle, cardiac, or induced pluripotent stem cell (iPSC)-derived myotube assays. Strand-specific RNA-seq for cryptic splicing, antisense transcripts, and flanking-gene expression should be paired with H3K27ac and CTCF profiling, Hi-C maps, and dedicated regulatory sequence models.

ClinGen 2025 calibrations show genome-wide scores trigger false-positive PP3 calls among benign dystrophin variants [49], and cross-isoform maxima compound this bias across calibrated tiers. Independent per-variant scripts leave users blind to template-composition confounding, unmodeled zinc cofactors, cross-isoform inflation, and splicing cutoff divergence. Anchoring variants to canonical Dp427m in a template-gated atlas with cross-model splicing checks exposes all four discordances directly. This separates mechanistic evidence across splicing, stability, cofactors, and conservation from clinical curation alongside Stepwise ABC grading.

Methodological boundaries define the scope for prospective validation. One investigator performed curation, QC specification, and modeling; SHA-256 hashes logged intermediate outputs before evaluation without independent blinding (Supplementary Note 1; Table S11). ClinVar and LOVD vary in curation, gnomAD absence lacks depth checks, and REVEL reflects historical training circularity. Because two Henderson mutants, three clustered CH2 variants, and VAL_01 overlap benchmark sets, future deep mutational scanning could supply an independent functional reference [15,16]. Strict-98 template eligibility rules also require freezing before external testing. Splicing controls rest on three SpliceAI-selected minigenes, the ±50 bp pre-screen below 0.05 can miss 51-500 bp activation, deep-intronic ClinVar negative controls were not scored with SpliceAI or Pangolin, and VAL_03 lacks RNA. ThermoMPNN scores static apo templates over one-fifth of Dp427m, omitting SR16-17 nNOS, C-terminal syntrophin and alpha-dystrobrevin coils, cofactor-bound complexes, and paralogous utrophin-F-actin-bound states [65]. The CLI retains single-positive 3UUN with a limited-evidence flag and abstains on indels and SR2-SR23. Small deletion clusters and exon-level breakpoints limit structural detection, so clinical deployment requires prospective validation in independent cohorts.

Methods

Protocol execution, prerequisites, and command-line workflow

To evaluate DMD variants under unified isoform, template, and threshold rules locally without uploading patient data, triage_dmd_variant.py (Fig. 1A) uses Python 3.9+ standard libraries and queries a 1.1 MB bundle in under 2 s. Each JSON output includes a triage_transparency summary listing layers, rationale, and open checks.

1. Stage 0: Validation, reference check, and consequence split. Run the CLI on GRCh38 coordinates formatted as chrX:pos:ref:alt or chrX:g.posRef>Alt.

python3 code_reproducibility/triage_dmd_variant.py chrX:31182786:T:C

python3 code_reproducibility/triage_dmd_variant.py --demo --table

The tool checks GRCh38 DMD bounds, validates indexed reference bases and NC_000023.11 Human Genome Variation Society (HGVS) notation, and flags unindexed sites for external review. Non-missense coding SNVs route into nonsense PVS1 [66], stop-loss PM4 [55], and start-loss [66] classes with ≥ 0.20 splicing alerts; detailed Stage 0 counts appear in Supplementary Note 6.

2. Stage 1: OpenSpliceAI and precomputed 3-model cache. The CLI queries indexed OpenSpliceAI MANE-10kb scores across coding and high-splice sites alongside the 236-variant CC BY-NC 4.0 SpliceAI/Pangolin cache (Tables S6 and S9). Non-truncating hits reaching 0.20 receive splicing priority, discordant hits raise a discordance flag, and uncached alleles print external unmasked m0 query parameters (Supplementary Note 6).

3. Stage 2: Masked 3D stability and Zn2+. The CLI abstains on construct-mismatch sites, flags 8YT8 Zn2+-coordinating cysteines for cofactor-loss review, and compares unrounded cumulative stability percentiles (relative to each template's missense saturation distribution) against ≥ 75.0 (Supplementary Note 6). Eligible templates 9D58, 8YT8, and flagged single-positive 3UUN receive destabilization priority, whereas gated templates 1EG4, 9EC1, and 1DXX route to Stage 3.

4. Stages 3 and 4: Priors, fetchers, and scope abstention. Stage 3 attaches ESM1b LLR, canonical AlphaMissense, CC0 gnomAD v4.1 overlays, ClinVar, and LOVD_DBID pointers, while Stage 4 assigns scope-abstention codes (Supplementary Note 6). Standalone MIT scripts retrieve live LOVD v3 metadata and canonical REVEL scores.

Reference anchor, variant curation, and protocol amendments

Coordinates followed GRCh38 minus-strand chrX:31,097,677-33,339,609 (2,241,933 bp) and MANE Select NM_004006.3 (ENST00000357033.9, 79 exons, NP_003997.2, 3,685 residues). The initial 77-allele panel selected non-conflicting ≥ 1-star ClinVar missense SNVs in four modules (Table S1). For the 5-PDB benchmark, 41,895 Leiden LOVD v3 entries [22] (2026-12-04) were merged with ClinVar (2026-11-22) across five benchmark structures plus 1DXX. Because effect_concluded is blank across all 487 mapped entries, reported-effect consensus defined 164 alleles filtered to Strict-98 (Table 1; Tables S2, S4, S5, and S11; Supplementary Notes 1 and 2). Cross-build comparisons, embedded non-coding annotations, ENCODE4 cis-regulatory overlaps, and tissue Hi-C TAD boundaries in Fig. S2 were compiled offline. Primary sources comprised NCBI RefSeq across GRCh37, GRCh38, and T2T-CHM13v2.0 [48], GENCODE V50, T2T-CHM13 Comparative Annotation Toolkit (CAT)/Liftoff v1, the pan-tissue ENCODE4 cCRE Registry v4 (extending ENCODE3 [53]), and 3D Genome Browser tissue Hi-C/Micro-C maps.

Structural stability, language modeling, splicing engines, and UCSC Track Hub

We ran ThermoMPNN v1.0 [29] for apo ΔΔG (kcal/mol) on six RCSB PDB templates: 9D58, 3UUN, 9EC1, 1EG4, murine 8YT8, and 1DXX [23-28]. Direct RCSB mmCIF alignment confirmed 100.0% identity across all 331 resolved murine 8YT8 residues and masked mismatch sites C10S, C188S, and Gln2937, while 8YT8 Zn2+ cysteines carried a categorical zinc flag (Supplementary Note 4) [13].

ESM1b -LLR scores for UniProt P11532 across 24,442 missense and 9 start-loss SNVs came from Brandes et al. [30]. Canonical ENST00000357033.9 AlphaMissense [31] and dbNSFP v4.8a REVEL [32,33] scores were matched by transcript ID; 76 paired myvariant.info comparisons from 2026-11-21 appear in Table S8. Locus-wide splicing ran unmasked SHA-256-pinned OpenSpliceAI MANE-10kb (10,000 nt context, fp16 GPU atlas vs. fp32 CPU checks) [19] at ±500 bp across exons/flanks and ±50 bp deep-intronic pre-screen rescored at ±500 bp when ≥ 0.05. Exactly 236 variants were queried via Broad SpliceAI-Lookup using Illumina SpliceAI m0/m1 [17] and Pangolin m0 [35] at ±500 bp. Population counts came from gnomAD v4.1 chrX (730,947 exomes, 76,215 genomes) [34], while UCSC Hub ucsc_v4_16/hub.txt (two bigBeds, seven bigWigs) passed hubCheck.

Local AlphaFold2 deletion modeling and statistical analysis

Paired chimera and wild-type triples for 134 junctions were modeled with template-free ColabFold 1.6.3 (alphafold2_ptm model 1, three recycles, seeds 42 to 46) [43,44], followed by 200-step OpenMM 8.6.1 minimization [45] and FreeSASA ΔSASA quantification after excluding chirality inversions. Clinical deletion modeling used nested L2-regularized LOJO logistic regression (solver lbfgs, C ∈ {0.05, 0.2, 1.0, 5.0}) [6-8] across Models A (11 features), B (16), C1 (17), and C_full (19). Parallel analyses computed Spearman correlations and a 60-junction literature matrix (Table 3; Tables S12 and S13; Supplementary Note 5).

Paired-t 80%-power MDEs, exact QC and biopsy permutations, and seed-2026 bootstrap 95% CIs (10,000 stratified; 10,000 Table 1 or 20,000 Table S3 residue-clustered draws) are detailed in Supplementary Notes 2 and 5 and reproduced by recompute_all_bootstraps_and_table3_v4_16.py. Tables 1 and S4 report tie-aware average precision; splicing used Clopper-Pearson CIs and exact McNemar tests (Table 2). An exploratory Holm-Bonferroni sensitivity adjustment spanned all five primary contrasts (ThermoMPNN vs. gnomAD, matched-90 shift, Waldrop McNemar, within-template ThermoMPNN vs. ESM1b, and primary deletion ΔBrier; Supplementary Note 2).

Retrospective clinical case illustration and ethics

Retrospective screening of 792 Varbank 2.0 datasets from 838 total, excluding 46 out-of-scope WGS datasets, proceeded under University of Cologne Ethics approval 19-1269. Written informed consent, parental or guardian where applicable, covered research, pseudonymized publication, and de-identified variant sharing for VAL_01 to VAL_06 under the Declaration of Helsinki (Table S16). Alongside ACMG/AMP criteria [18,47,55,66], variants were graded in parallel with the Stepwise ABC system (Steps A/B 0-5, A+B class, Step C comment; Table S15) [67,68].

Data and Code Availability

The locally executable CLI, tables, verification scripts, and static web portal source are openly available in the GitHub repository (https://github.com/drscirak-cloud/dmd-dualtrack-atlas-2026; release v4.16.0), with the live REVEL-free web portal at https://drscirak-cloud.github.io/dmd-dualtrack-atlas-2026/ and REVEL-free UCSC Track Hub at https://drscirak-cloud.github.io/dmd-dualtrack-atlas-2026/ucsc_v4_16/hub.txt. The code-free 6,725,799-SNV GRCh38 companion atlas, UCSC hub files, and 19 open benchmark tables are archived permanently on Zenodo (https://doi.org/10.5281/zenodo.25627577) with SHA-256 checksum and provenance manifests.

Component licenses are documented per resource layer in Table S16 and the bundled LICENSE files. All original analysis, benchmarking, verification, and API fetcher scripts, together with the locally executable triage CLI (triage_dmd_variant.py) and bootstrap/Table 3 recomputation script (recompute_all_bootstraps_and_table3_v4_16.py), carry the MIT License. Derived saturation-atlas files, the REVEL-free UCSC Track Hub, the 19-sheet open workbook covering Tables 1-3 and S1-S16, the structured REVEL-free web portal, 600-DPI figures, and manuscript text carry CC-BY-NC-4.0. Primary gnomAD v4.1 exome and genome allele frequencies and hemizygote counts follow the Broad Institute CC0 1.0 Public Domain Dedication under the gnomAD no-re-identification policy.

Third-party tools follow their respective upstream terms. Illumina SpliceAI source code carries PolyForm Strict License 1.0.0 and is not redistributed, whereas trained models and the bundled 236-variant CLI cache carry CC BY-NC 4.0 for academic non-commercial use. Upstream OpenSpliceAI and Pangolin repositories carry GPL-3.0 and are not redistributed inside the MIT code repository. ESM1b repository code in ntranoslab/esm-variants carries the MIT License, while precomputed ESM1b scores support non-commercial academic research with full citation [30]. To honor Leiden LOVD v3 curator copyright held by Prof. Johan den Dunnen at Leiden University Medical Center, bulk LOVD caches and raw third-party columns are omitted pending written permission. Table S2 retains verified LOVD_DBID accessions reproducible live via fetch_lovd_dmd_pdb_v4_16.py. Per-variant academic non-commercial REVEL scores are excluded from the web portal, the 19-sheet open workbook, all eight figures, Tables S1 to S16, and the UCSC Track Hub. Aggregate benchmark summaries appear in Fig. 2, Table 1, and Tables S3, S4, and S7; commercial clinical laboratories require separate upstream licensing for CC-BY-NC-4.0 resources. Academic per-variant REVEL scores are isolated in Table S17 across 191 alleles with Pejaver et al. [47] BP4/PP3 tiers, bundled as Sheet 20 in the 20-sheet academic-NC review workbook and reproducible via fetch_revel_enst00000357033_v4_16.py. De-identified variant-level summaries for VAL_01 to VAL_06 in Table S15, Figs. 1, 3, and 6, and Fig. S2 are shared under Ethics 19-1269 and CC-BY-NC-4.0 without raw reads or identifiers (Table S16).

Author Contributions

Sebahattin Cirak: Conceptualization, Methodology, Software, Validation, Formal Analysis, Investigation, Data Curation, Writing - Original Draft, Writing - Review & Editing, Visualization, Supervision, Project Administration, and Funding Acquisition. Uğur Akpulat: Validation and Writing - Review & Editing. Özkan Özdemir: Data Curation, Investigation, Resources, and Writing - Review & Editing. Daniel Bamborschke: Data Curation, Investigation, Resources, and Writing - Review & Editing. Uluç Yiş: Investigation, Resources, and Writing - Review & Editing. Slavica Ostojić: Investigation, Resources, and Writing - Review & Editing. Holger Thiele: Data Curation, Resources, Software, and Writing - Review & Editing. Susanne Motameny: Data Curation, Resources, Software, Supervision, and Writing - Review & Editing.

Conflicts of Interest

The authors declare no competing financial or non-financial interests.

Author Biographies

Univ.-Prof. Dr. med. Sebahattin Cirak is W3 Professor of Neuropediatrics and Social Pediatrics and clinician-scientist at Ulm University Medical Center and the German Center for Child and Adolescent Health (DZKJ), specializing in neuromuscular genetics, dystrophinopathies, and translational variant interpretation.

Uğur Akpulat, PhD, is an associate professor of medical biology at Kastamonu University focusing on Duchenne muscular dystrophy, skeletal muscle atrophy, non-coding RNAs, and molecular biomarkers.

Özkan Özdemir, PhD, is a geneticist and bioinformatician at Acıbadem Mehmet Ali Aydınlar University, previously at the Center for Molecular Medicine Cologne, focusing on rare-disease genomics and clinical variant reanalysis.

Daniel Bamborschke, MD, is a pediatric neurologist at University Hospital Bonn, previously at the Center for Molecular Medicine Cologne, University of Cologne, focusing on neurogenetics, neuromuscular disorders, and pediatric epilepsy.

Uluç Yiş, MD, is a professor of pediatric neurology at Dokuz Eylül University Faculty of Medicine specializing in inherited neuromuscular and neurogenetic disorders.

Slavica Ostojić, MD, PhD, is a pediatric neurologist at the Mother and Child Health Care Institute of Serbia "Dr Vukan Čupić" and the University of Belgrade Faculty of Medicine focusing on neuromuscular and neurogenetic diseases.

Holger Thiele, MD, is a platform manager and bioinformatician at the Cologne Center for Genomics (CCG) and West German Genome Center (WGGC), Faculty of Medicine and University Hospital Cologne, University of Cologne, specializing in clinical exome and genome pipelines.

Susanne Motameny, PhD, is head of NGS bioinformatics at the Cologne Center for Genomics (CCG) and West German Genome Center (WGGC), Faculty of Medicine and University Hospital Cologne, University of Cologne, focusing on genome analysis workflows and monogenic disease bioinformatics.

Acknowledgments

The authors thank the Cologne Center for Genomics (CCG) and West German Genome Center (WGGC) team, the German Center for Child and Adolescent Health (DZKJ) team, Kerstin Becker, and Hülya-Sevcan Daimagüler for sequencing infrastructure and cohort support. We also thank the participating patients and their families. Google Antigravity (version 2.43.1; Google DeepMind large language model assistant) was used under direct author supervision for Python scripting, automated checksum and numeric consistency checks, and language editing. No primary clinical or experimental data or images were created or altered by generative AI. The authors designed the study, independently verified all computations, tables, figures, and references against primary outputs, reviewed and approved the manuscript text, and assume full scientific responsibility for all content.

Funding

This work was supported by the German Federal Ministry of Education and Research (BMBF), grant 01GL2407A, within the German Center for Child and Adolescent Health (DZKJ), Partner Site Ulm. Sequencing and cohort generation in Cologne were supported by the Deutsche Forschungsgemeinschaft (DFG, German Research Foundation) Emmy Noether Programme (CI 218/1-1) and grant CI 218/5-1 (SC). Additional sequencing support was provided by the West German Genome Center (WGGC), funded by the DFG (project number 407493903). The funders had no role in study design, data analysis, decision to publish, or manuscript preparation.

References

1. Monaco AP, Bertelson CJ, Liechti-Gallati S, Moser H, Kunkel LM. An explanation for the phenotypic differences between patients bearing partial deletions of the DMD locus. Genomics. 1988;2(1):90-95. PMID: 3384440.

2. Anthony K, Cirak S, Torelli S, et al. Dystrophin quantification and clinical correlations in Becker muscular dystrophy: implications for clinical trials. Brain. 2011;134(Pt 12):3547-3559. PMID: 22102647.

3. Anthony K, Arechavala-Gomeza V, Ricotti V, et al. Biochemical characterization of patients with in-frame or out-of-frame DMD deletions pertinent to exon 44 or 45 skipping. JAMA Neurol. 2014;71(1):32-40. PMID: 24217213.

4. Nicolas A, Lucchetti-Miganeh C, Ben Yaou R, et al. Assessment of the structural and functional impact of in-frame mutations of the DMD gene, using the tools included in the eDystrophin online database. Orphanet J Rare Dis. 2012;7:45. PMID: 22776072.

5. Nicolas A, Raguénès-Nicol C, Ben Yaou R, et al. Becker muscular dystrophy severity is linked to the structure of dystrophin. Hum Mol Genet. 2015;24(5):1267-1279. PMID: 25348330.

6. Lim KRQ, Nguyen Q, Yokota T. Genotype-Phenotype Correlations in Duchenne and Becker Muscular Dystrophy Patients from the Canadian Neuromuscular Disease Registry. J Pers Med. 2020;10(4):241. PMID: 33238405.

7. Yun U, Lee SA, Choi WA, et al. Clinical and genetic spectra in patients with dystrophinopathy in Korea: A single-center study. PLoS One. 2021;16(7):e0255011. PMID: 34297739.

8. Gaina G, Vossen RHAM, Manole E, Plesca DA, Ionica E. Combining Protein Expression and Molecular Data Improves Mutation Characterization of Dystrophinopathies. Front Neurol. 2021;12:718396. PMID: 34950096.

9. Gherardi S, Bovolenta M, Passarelli C, et al. Transcriptional and epigenetic analyses of the DMD locus reveal novel cis-acting DNA elements that govern muscle dystrophin expression. Biochim Biophys Acta Gene Regul Mech. 2017;1860(11):1138-1147. PMID: 28867298. Corrigendum: Biochim Biophys Acta Gene Regul Mech. 2020;1863(11):194646. PMID: 33144059.

10. Fiorillo AA, Heier CR, Novak JS, et al. TNF-α-Induced microRNAs Control Dystrophin Expression in Becker Muscular Dystrophy. Cell Rep. 2015;12(10):1678-1690. PMID: 26321630.

11. Henderson DM, Lee A, Ervasti JM. Disease-causing missense mutations in actin binding domain 1 of dystrophin induce thermodynamic instability and protein aggregation. Proc Natl Acad Sci U S A. 2010;107(21):9632-9637. PMID: 20457930.

12. Singh SM, Kongari N, Cabello-Villegas J, Mallela KM. Missense mutations in dystrophin that trigger muscular dystrophy decrease protein stability and lead to cross-beta aggregates. Proc Natl Acad Sci U S A. 2010;107(34):15069-15074. PMID: 20696926.

13. Vulin A, Wein N, Talsness DM, et al. The ZZ domain of dystrophin in DMD: making sense of missense mutations. Hum Mutat. 2014;35(2):257-264. PMID: 24302611.

14. Grimm DG, Azencott CA, Aicheler F, et al. The evaluation of tools used to predict the impact of missense variants is hindered by two types of circularity. Hum Mutat. 2015;36(5):513-523. PMID: 25684150.

15. Livesey BJ, Marsh JA. Updated benchmarking of variant effect predictors using deep mutational scanning. Mol Syst Biol. 2023;19(8):e11474. PMID: 37310135.

16. Livesey BJ, Marsh JA. Variant effect predictor correlation with functional assays is reflective of clinical classification performance. Genome Biol. 2025;26(1):104. PMID: 40264194.

17. Jaganathan K, Kyriazopoulou Panagiotopoulou S, McRae JF, et al. Predicting Splicing from Primary Sequence with Deep Learning. Cell. 2019;176(3):535-548.e24. PMID: 30661751.

18. Walker LC, Hoya M, Wiggins GAR, et al. Using the ACMG/AMP framework to capture evidence related to predicted and observed impact on splicing: Recommendations from the ClinGen SVI Splicing Subgroup. Am J Hum Genet. 2023;110(7):1046-1067. PMID: 37352859.

19. Chao KH, Mao A, Liu A, Salzberg SL, Pertea M. OpenSpliceAI provides an efficient modular implementation of SpliceAI enabling easy retraining across nonhuman species. eLife. 2025;14:RP107454. PMID: 41165728.

20. Canson DM, Wiggins GAR, Velasco-Sampedro EA, Pearson JF, Walker LC, Spurdle AB. Evidence-based recommendations for application of construct-based splicing data in clinical variant classification. Genome Med. 2026;18(1):176. doi:10.1186/s13073-026-01746-3. PMID: 43010041.

21. Landrum MJ, Chitipiralla S, Kaur K, et al. ClinVar: updates to support classifications of both germline and somatic variants. Nucleic Acids Res. 2025;53(D1):D1313-D1321. PMID: 39578691.

22. Fokkema IFAC, Kroon M, López Hernández JA, et al. The LOVD3 platform: efficient genome-wide sharing of genetic variants. Eur J Hum Genet. 2021;29(12):1796-1803. PMID: 34521998.

23. Streeter O, Shi K, Vavra J, et al. Human dystrophin tandem calponin homology actin-binding domain crystallized in a closed-state conformation. Acta Crystallogr D Struct Biol. 2025;81(Pt 3):122-129. PMID: 40007458.

24. Norwood FL, Sutherland-Smith AJ, Keep NH, Kendrick-Jones J. The structure of the N-terminal actin-binding domain of human dystrophin and how mutations in this domain may cause Duchenne or Becker muscular dystrophy. Structure. 2000;8(5):481-491. PMID: 10801490.

25. Muthu M, Richardson KA, Sutherland-Smith AJ. The crystal structures of dystrophin and utrophin spectrin repeats: implications for domain boundaries. PLoS One. 2012;7(7):e40066. PMID: 22911693.

26. Streeter O, Shi K, Bui H, et al. The atomic structure of human dystrophin spectrin-like repeat 24. Acta Crystallogr F Struct Biol Commun. 2026;82(Pt 5):184-193. PMID: 42024151.

27. Huang X, Poy F, Zhang R, Joachimiak A, Sudol M, Eck MJ. Structure of a WW domain containing fragment of dystrophin in complex with beta-dystroglycan. Nat Struct Biol. 2000;7(8):634-638. PMID: 10932245.

28. Wan L, Ge X, Xu Q, et al. Structure and assembly of the dystrophin glycoprotein complex. Nature. 2025;637(8048):1252-1260. PMID: 39663450.

29. Dieckhaus H, Brocidiacono M, Randolph NZ, Kuhlman B. Transfer learning to leverage larger datasets for improved prediction of protein stability changes. Proc Natl Acad Sci U S A. 2024;121(6):e2314853121. PMID: 38285937.

30. Brandes N, Goldman G, Wang CH, Ye CJ, Ntranos V. Genome-wide prediction of disease variant effects with a deep protein language model. Nat Genet. 2023;55(9):1512-1522. PMID: 37563329.

31. Cheng J, Novati G, Pan J, et al. Accurate proteome-wide missense variant effect prediction with AlphaMissense. Science. 2023;381(6664):eadg7492. PMID: 37733863.

32. Ioannidis NM, Rothstein JH, Pejaver V, et al. REVEL: An Ensemble Method for Predicting the Pathogenicity of Rare Missense Variants. Am J Hum Genet. 2016;99(4):877-885. PMID: 27666373.

33. Liu X, Li C, Mou C, Dong Y, Tu Y. dbNSFP v4: a comprehensive database of transcript-specific functional predictions and annotations for human nonsynonymous and splice-site SNVs. Genome Med. 2020;12(1):103. PMID: 33261662.

34. gnomAD Consortium. Genome Aggregation Database (gnomAD) v4.1 joint allele frequencies (730,947 exomes and 76,215 genomes; release/4.1/vcf/joint, CC0 1.0 primary exome/genome data; https://gnomad.broadinstitute.org; see also Chen S, Francioli LC, Goodrich JK, et al. A genomic mutational constraint map using variation in 76,156 human genomes. Nature. 2024;625(7993):92-100. PMID: 38057664).

35. Zeng T, Li YI. Predicting RNA splicing from DNA sequence using Pangolin. Genome Biol. 2022;23(1):103. PMID: 35449021.

36. Waldrop MA, Moore SA, Mathews KD, et al. Intron mutations and early transcription termination in Duchenne and Becker muscular dystrophy. Hum Mutat. 2022;43(4):511-528. PMID: 35165973.

37. Lu X, Han C, Mai J, et al. Novel Intronic Mutations Introduce Pseudoexons in DMD That Cause Muscular Dystrophy in Patients. Front Genet. 2021;12:657040. PMID: 33936175.

38. Tufféry-Giraud S, Saquet C, Chambert S, Claustres M. Pseudoexon activation in the DMD gene as a novel mechanism for Becker muscular dystrophy. Hum Mutat. 2003;21(6):608-614. PMID: 12754707.

39. Savarese M, Qureshi T, Torella A, et al. Identification and Characterization of Splicing Defects by Single-Molecule Real-Time Sequencing Technology (PacBio). J Neuromuscul Dis. 2020;7(4):477-481. PMID: 32597815.

40. Magri F, Del Bo R, D'Angelo MG, et al. Clinical and molecular characterization of a cohort of patients with novel nucleotide alterations of the Dystrophin gene detected by direct sequencing. BMC Med Genet. 2011;12:37. PMID: 21396098.

41. Davydenko K, Filatova A, Skoblov M. Revision of splicing variants in the DMD gene. bioRxiv (preprint). 2024. doi:10.1101/2024.01.31.578175.

42. Skoblov M, Filatova A, Davydenko K. Gene-wide prediction and minigene analysis of splice-altering single-nucleotide variants in the dystrophinopathy gene DMD. Front Genet. 2026 (in press). doi:10.3389/fgene.2026.2061684.

43. Jumper J, Evans R, Pritzel A, et al. Highly accurate protein structure prediction with AlphaFold. Nature. 2021;596(7873):583-589. PMID: 34265844.

44. Mirdita M, Schütze K, Moriwaki Y, et al. ColabFold: making protein folding accessible to all. Nat Methods. 2022;19(6):679-682. PMID: 35637307.

45. Eastman P, Galvelis R, Peláez RP, et al. OpenMM 8: Molecular Dynamics Simulation with Machine Learning Potentials. J Phys Chem B. 2024;128(1):109-116. PMID: 38154096.

46. Kumar SH, Athimoolam K, Suraj M, et al. Comprehensive genetic analysis of 961 unrelated Duchenne Muscular Dystrophy patients: Focus on diagnosis, prevention and therapeutic possibilities. PLoS One. 2020;15(6):e0232654. PMID: 32559196.

47. Pejaver V, Byrne AB, Feng BJ, et al. Calibration of computational tools for missense variant pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria. Am J Hum Genet. 2022;109(12):2163-2177. PMID: 36413997.

48. Nurk S, Koren S, Rhie A, et al. The complete sequence of a human genome. Science. 2022;376(6588):44-53. PMID: 35357919.

49. Bergquist T, Stenton SL, Nadeau EAW, et al. Calibration of additional computational tools expands ClinGen recommendation options for variant classification with PP3/BP4 criteria. Genet Med. 2025;27(6):101402. doi:10.1016/j.gim.2025.101402. PMID: 40084623.

50. Muntoni F, Torelli S, Ferlini A. Dystrophin and mutations: one gene, several proteins, multiple phenotypes. Lancet Neurol. 2003;2(12):731-740. doi:10.1016/s1474-4422(03)00585-4. PMID: 14636778.

51. Rau F, Lainé J, Ramanoudjame L, et al. Abnormal splicing switch of DMD's penultimate exon compromises muscle fibre maintenance in myotonic dystrophy. Nat Commun. 2015;6:7205. doi:10.1038/ncomms8205. PMID: 26018658.

52. Wein N, Vulin A, Falzarano MS, et al. Translation from a DMD exon 5 IRES results in a functional dystrophin isoform that attenuates dystrophinopathy in humans and mice. Nat Med. 2014;20(9):992-1000. doi:10.1038/nm.3628. PMID: 25108525.

53. Moore JE, Purcaro MJ, Pratt HE, et al. Expanded encyclopaedias of DNA elements in the human and mouse genomes. Nature. 2020;583(7818):699-710. PMID: 32728249.

54. van den Bergen JC, Wokke BH, Janson AA, et al. Dystrophin levels and clinical severity in Becker muscular dystrophy patients. J Neurol Neurosurg Psychiatry. 2014;85(7):747-753. PMID: 24292997.

55. Richards S, Aziz N, Bale S, et al. Standards and guidelines for the interpretation of sequence variants: a joint consensus recommendation of the American College of Medical Genetics and Genomics and the Association for Molecular Pathology. Genet Med. 2015;17(5):405-424. PMID: 25741868.

56. Najm I, Lal D, Alonso Vanegas M, et al. The ILAE consensus classification of focal cortical dysplasia: An update proposed by an ad hoc task force of the ILAE diagnostic methods commission. Epilepsia. 2022;63(8):1899-1919. doi:10.1111/epi.17301. PMID: 35706131.

57. Ricotti V, Mandy WP, Scoto M, et al. Neurodevelopmental, emotional, and behavioural problems in Duchenne muscular dystrophy in relation to underlying dystrophin gene mutations. Dev Med Child Neurol. 2016;58(1):77-84. doi:10.1111/dmcn.12922. PMID: 26365034.

58. Ponting CP, Blake DJ, Davies KE, Kendrick-Jones J, Winder SJ. ZZ and TAZ: new putative zinc fingers in dystrophin and other proteins. Trends Biochem Sci. 1996;21(1):11-13. PMID: 8848831.

59. Hnia K, Zouiten D, Cantel S, et al. ZZ domain of dystrophin and utrophin: topology and mapping of a beta-dystroglycan interaction site. Biochem J. 2007;401(3):667-677. doi:10.1042/BJ20061051. PMID: 17009962.

60. Liu S, Su T, Xia X, Zhou ZH. Native DGC structure rationalizes muscular dystrophy-causing mutations. Nature. 2025;637(8048):1261-1271. doi:10.1038/s41586-024-08324-w. PMID: 39663457.

61. Sullivan PJ, Quinn JMW, Wu W, Pinese M, Cowley MJ. SpliceVarDB: A comprehensive database of experimentally validated human splicing variants. Am J Hum Genet. 2024;111(10):2164-2175. doi:10.1016/j.ajhg.2024.08.002. PMID: 39226898.

62. Fortier N, Rudy G, Scherer A. Analyzing the performance of deep learning splice prediction algorithms. PLoS One. 2026;21(5):e0348885. doi:10.1371/journal.pone.0348885. PMID: 42127163.

63. Bovolenta M, Erriquez D, Valli E, et al. The DMD locus harbours multiple long non-coding RNAs which orchestrate and control transcription of muscle dystrophin mRNA isoforms. PLoS One. 2012;7(9):e45328. PMID: 23028937.

64. Spielmann M, Lupiáñez DG, Mundlos S. Structural variation in the 3D genome. Nat Rev Genet. 2018;19(7):453-467. PMID: 29692413.

65. Kumari A, Kesarwani S, Javoor MG, Vinothkumar KR, Sirajuddin M. Structural insights into actin filament recognition by commonly used cellular actin markers. EMBO J. 2020;39(14):e104006. doi:10.15252/embj.2019104006. PMID: 32567727.

66. Abou Tayoun AN, Pesaran T, DiStefano MT, et al. Recommendations for interpreting the loss of function PVS1 ACMG/AMP variant criterion. Hum Mutat. 2018;39(11):1517-1524. PMID: 30192042.

67. Houge G, Laner A, Cirak S, de Leeuw N, Scheffer H, den Dunnen JT. Stepwise ABC system for classification of any type of genetic variant. Eur J Hum Genet. 2022;30(2):150-159. doi:10.1038/s41431-021-00903-z. PMID: 33981013.

68. Houge G, Bratland E, Aukrust I, et al. Comparison of the ABC and ACMG systems for variant classification. Eur J Hum Genet. 2024;32(7):797-805. doi:10.1038/s41431-024-01617-8. PMID: 38778080.

Figure Legends

Figure 1. Mechanism-based DMD variant triage protocol, biophysical costamere architecture, and experimental 3D templates. Panel A shows the deterministic ISO-5807 decision graph anchored to DMD MANE Select NM_004006.3 across 6,725,799 GRCh38 SNVs. Top database cylinders index the GRCh38 atlas, OpenSpliceAI plus the 236-allele splicing cache, construct-masked PDB templates, and canonical sequence and population priors. Control flow enters from input v through Stage 0 reference validation and five boolean gates, G0, S1, and S2a to S2c. Branches separate truncating or structural scope boundaries (Figs. 5 and 6), Stage 1 splicing priority (Fig. 3), Stage 2 3D destabilization (9D58: 0.970; Fig. 2), Zn2+ cofactor flags, and Stages 3 to 4 priors with explicit abstention. Panel B maps proportional human dystrophin Dp427m costamere architecture (UniProt P11532; 3,685 residues, 79 exons; 21.2% PDB-modeled) bridging F-actin and the sarcolemmal dystrophin-glycoprotein complex (DGC). Globular CH1 and CH2 spheres form ABD1 (9D58, 1DXX), while four coiled mechanical springs mark flexible proline-rich hinges H1 to H4. Twenty-four modular blocks depict spectrin-like repeats R1 to R24, marking modeled R1 (3UUN) and R24 (9EC1), R5 (VAL_03), ABD2 (R11 to R17), and nNOS (R16 to R17). Globular ovals denote WW, EF1, EF2 (1EG4), and brick-red ZZ with Zn2+ (8YT8), followed by paired coiled-coils CC1 and CC2 (SNTB1 and alpha-dystrobrevin) and the wavy disordered C-tail. Panels C to E display deposited RCSB 3D templates. Panel C shows 9D58 ABD1 with Ala168Asp, Leu172His, Leu54Arg (+2.92 kcal/mol; VAL_02 context), Tyr231Asn (+3.07 kcal/mol), and masked C188S. Panel D shows 1EG4 WW-EF bound to beta-dystroglycan peptide (Chain P) with LOVD-only alleles 10.57 to 22.44 Å from the peptide. Panel E shows murine 8YT8 ZZ with tetrahedral Zn2+ coordination at 2.32 to 2.33 Å by Cys3313, Cys3316, Cys3337, and Cys3340 alongside VAL_01 His3309Arg (+1.38 kcal/mol; 90.2%).

Alt text: Five-panel protocol and 3D structure figure. Panel A shows an ISO-5807 decision graph linking four top indexed database cylinders to input v, Stage 0, and five Boolean diamond gates. Five color-coded terminal cards denote scope boundaries, splicing priority, priors and abstention, Zn2+ flagging, and 3D destabilization priority. Panel B depicts 3,685-residue dystrophin Dp427m anchored between left F-actin and right sarcolemma DGC pillars. It displays globular CH1 and CH2 spheres, four helical spring hinges H1 to H4, 24 numbered spectrin repeats, globular WW, EF1, EF2, and ZZ plus Zn2+ ovals, paired CC1 and CC2 coiled-coils, and a wavy disordered C-tail. Panels C, D, and E display three 3D ribbon models for 9D58 ABD1, 1EG4 WW-EF with beta-dystroglycan peptide, and 8YT8 ZZ with tetrahedral zinc coordination and VAL_01 His3309Arg.

Figure 2. Strict-98 pooled benchmark, apo Zn2+-Cys blind spot, and within-template vs. pooled concordance. (A) Pooled ROC-AUC with 95% class-stratified bootstrap intervals over 10,000 draws compares 98 strict missense variants with OpenSpliceAI < 0.20 (navy) against 62 variants lacking gnomAD v4.1 records (steel blue). Binary gnomAD absence fixes at 0.500 on those 62 variants, where pooled AUCs reach 0.831 for apo ThermoMPNN vs. 0.920 for ESM1b (within-template concordances 0.944 and 0.908 in Table S4). (B) Apo ThermoMPNN ΔΔG spans 52 Broad-133 benchmark-negative controls and 73 non-zinc benchmark-positive variants (median +2.13 kcal/mol), whereas all eight non-splicing benchmark-positive zinc-coordinating cysteine alleles at Cys3313, Cys3337, and Cys3340 show zero benign alleles and median +0.44 kcal/mol. (C) Primary within-same-PDB concordance over 501 pairs with 95% template-stratified CIs (navy) alongside pooled Strict-98 AUC over 2,385 pairs (light gray), four-PDB macro-average ochre diamonds, and three-globular macro-average brick-red open squares excluding 3UUN. Within-template concordance reached 0.970 on 9D58 vs. 0.481 on 1EG4, with non-9D58 gnomAD at 0.903 vs. apo ThermoMPNN at 0.764. Matching the 90 alleles shifted ThermoMPNN minus ESM1b by +0.115 (20,000-draw residue-clustered 95% CI +0.036 to +0.201; Tables 1 and S3). Paired template-stratified bootstrap tests yielded p = 0.0050 vs. gnomAD and p = 0.213 vs. ESM1b, with residue-clustered p = 0.0076 and p = 0.270 in Table S3. The asterisk marks +1 of 501 within-PDB vs. +101 cross-template pairs gained by zinc annotation.

Alt text: Three-panel missense benchmark figure. Panel A shows horizontal pooled ROC-AUC bars with 95% confidence whiskers comparing six predictors on 98 strict variants and 62 variants without matched gnomAD records. Panel B shows jittered apo ThermoMPNN ΔΔG plots across Broad-133 benchmark-negative controls, non-zinc benchmark-positive alleles, and eight benchmark-positive zinc-coordinating cysteine alleles clustered near zero. Panel C shows a full-width grouped bar chart comparing within-same-PDB concordance with 95% CI whiskers, four-PDB macro-average diamonds, three-globular macro-average squares, and pooled Strict-98 ROC-AUC across six predictors.

Figure 3. Cross-model splicing threshold performance on ClinVar, muscle RNA, and HEK293T minigenes. (A) Detection proportions at ≥ 0.20 with exact Clopper-Pearson 95% CIs compare navy OpenSpliceAI MANE-10kb, brick-red Illumina SpliceAI m0 and m1, and ochre Pangolin m0. Panels cover 77 ClinVar missense alleles, 13 Waldrop et al. 2022 muscle-RNA intronic variants (exact McNemar p = 0.031), and 38 SpliceAI-preselected HEK293T minigenes [41,42] (labeled Davyd.*; 35 positive, 3 negative). Preselected negative constructs measure inter-model discordance at 0.20. (B) Variant-level scatter compares OpenSpliceAI and Illumina SpliceAI m0 for Waldrop diamonds, steel-blue minigene-positive circles, open negative squares, and clinical candidate VAL_03 (ochre star). Markers for c.10149A>C (0.005, 0.840) and c.5448+67A>G (0.010, 0.831) nearly coincide near the upper-left discordant boundary. (C) Full-width dumbbell chart of all 13 Waldrop muscle-RNA variants and VAL_03, with parenthetical site labels marking Illumina SpliceAI m0 dominant sites. Both exact McNemar comparisons reflect the same six discordant variants (three donor gains and three acceptor gains). The open marker shows ±500 bp rescoring of c.5448+67A>G from 0.010 to 0.034; c.2949+909C>T lacked a wider OpenSpliceAI run.

Alt text: Three-panel splicing comparison figure. Panel A shows grouped bars with Clopper-Pearson error bars across 77 ClinVar alleles, 13 Waldrop intronic variants, and 38 Davydenko minigenes. On Waldrop variants, bars contrast 6 of 13 for OpenSpliceAI against 12 of 13 for SpliceAI and Pangolin. Panel B plots OpenSpliceAI vs. SpliceAI scores marking the upper-left discordant quadrant and clear annotations for c.5448+67A>G and VAL_03. Panel C shows a horizontal dumbbell chart across all 13 Waldrop variants and VAL_03 relative to the decision cutoff, marking ±50 bp screened deep-intronic rows and full-precision ±500 bp points.

Figure 4. Full-locus 6.73-million-SNV saturation atlas, AlphaMissense isoform anchoring, and Henderson 2010 comparison. (A) Bar height gives the count of coding SNVs with OpenSpliceAI ≥ 0.20 across all 79 MANE Select exons, colored by whether any SNV in that exon carries a structural score. Shaded spans mark the five benchmark templates: 9D58 Exons 1-8, 3UUN Exons 10-12, 9EC1 Exons 59-61, 1EG4 Exons 61-68, and 8YT8 Exons 68-70; exploratory 1DXX adds 8 atlas scores in Exon 1 and 28 in Exon 8. Deposited 1DXX and 8YT8 chains span broader regions, and the full minus-strand locus spans 2,241,933 bp and 6,725,799 SNVs, including 128,060 bp 5'-upstream and 21,545 bp 3'-downstream flanks. (B) Canonical ENST00000357033.9 AlphaMissense scores vs. isoform-aggregated maxima for 76 paired alleles (Table S8). Thirty-six alleles rise by more than 0.0005 above canonical (shifted median +0.008, overall 0.000, maximum +0.228). Three benign or likely benign alleles shift AlphaMissense developer tiers (brick-red diamonds: p.Arg13Lys and p.Asp3134Tyr from likely benign to ambiguous; p.Cys3153Phe from ambiguous to likely pathogenic). Under ClinGen 2025 calibrated intervals (dashed cutoffs; Bergquist et al. 2025, Table S8), those three remain indeterminate while nine disjoint alleles (hollow navy squares: two likely pathogenic, seven benign) shift PP3/BP4 tiers alongside 24 elevated within-tier alleles (ochre) and 40 concordant alleles (gray). (C) Density histogram of ThermoMPNN ΔΔG over all 1,542 missense SNVs in 9D58 with a dashed ochre 75th percentile at +1.40 kcal/mol. Stepped vertical lines mark the six Henderson et al. 2010 ABD1 mutants (two SNVs encode p.Lys18Asn, so seven rows represent six substitutions), colored by P75 status with 5 of 6 at or above P75 (Table S10). Three mutants cluster in CH2 residues 165 to 172, asterisks mark Leu54Arg and Tyr231Asn overlapping Strict-98, and three overlap Broad-133.

Alt text: Three-panel atlas figure. Panel A spans exons 1 to 79 with shaded spans for all five benchmark PDB structures and separate markers for 1DXX in Exon 1 and Exon 8. Panel B plots canonical ENST00000357033.9 AlphaMissense against isoform-aggregated maxima across 76 alleles with dashed ClinGen 2025 calibrated thresholds, marking 40 concordant gray points, 24 elevated ochre points, 3 brick-red developer-tier diamonds, and 9 hollow navy square ClinGen 2025 PP3/BP4 tier flips. Panel C shows a density histogram of 1,542 missense ΔΔG scores in 9D58 with a dashed 75th-percentile threshold, stepped vertical markers for six Henderson 2010 mutants labeled by percentile, and a top color key.

Figure 5. In-frame deletion evaluation: quality-control shift, power limits, and inter-run drift. (A) Classified clinical patient counts for 20 in-frame spectrin-repeat junctions (navy, 10 primary QC passes; ochre, 4 relaxed-flank rescues; gray, 6 double exclusions). Primary QC excluded delEx45-47 (1 DMD, 28 BMD) and delEx45-48 (13 BMD), accounting for 42 of 63 excluded patients; only delEx45-48 passed relaxed-flank QC. Comparing DMD fractions across included vs. excluded junctions gave patient-weighted permutation p = 0.174 and junction-rank Mann-Whitney p = 0.629. (B) Junction-level Spearman correlation between hydrophobic ΔSASA and DMD proportion for 10 primary junctions (ρ = +0.437, p = 0.207) and 14 relaxed-flank junctions (ρ = +0.370, p = 0.192). Circles show the 10 primary junctions, squares mark the four relaxed-flank rescues, and symbol size scales with classified patient count. The relaxed correlation uses all 14 junctions and their relaxed-flank ΔSASA values, where delEx45-51, delEx45-55, and delEx49-51 shift horizontally as additional seeds pass QC (Table S12). The dotted line marks the equal-junction primary mean at 42.4% DMD against 30.3% over 10 of 33 patients. Table 3 reports equal-junction ΔBrier 95% CIs, both of which include zero, alongside MDEs of 0.057 and 0.030 (Supplementary Note 5). (C) Paired bar chart comparing steel-blue Run 1 (+12.8 ± 10.0 Å²) and navy Run 2 (+18.3 ± 11.8 Å²) for delEx44-45 ΔSASA over seeds 42 to 46 (Supplementary Note 5). All five seeds shifted upward by +0.8 to +10.5 Å² (mean +5.5 Å²) alongside uncached alignments and unseeded minimization.

Alt text: Three-panel deletion figure. Panel A is a horizontal bar chart of patient counts across 20 junctions marking delEx45-47 with 1 DMD and 28 BMD and delEx45-48 with 13 BMD. Only delEx45-48 enters relaxed-flank QC among those two primary-QC exclusions. Panel B is a scatter plot of junction ΔSASA against DMD proportion across 10 primary and 14 relaxed-flank junctions, marking delEx49-51 and the equal-junction mean at 42.4%. Panel C compares Run 1 and Run 2 ΔSASA bars across seeds 42 to 46 on delEx44-45, with systematically higher Run 2 values in all five seeds under uncached alignments and unseeded minimization.

Figure 6. Pseudonymized clinical neuromuscular case illustration from 792 datasets and native-scale variant profiles. Panel A shows a STROBE cohort attrition diagram from 838 Varbank 2.0 neuromuscular datasets to 792 in-scope datasets across 404 family IDs, excluding 46 out-of-scope WGS datasets outside University of Cologne Ethics approval 19-1269. Screening identified eight candidate DMD families, excluded one Xp21 contiguous deletion and one unlocalized Mendeliome CNV, and retained six families (seven affected males) in a structured summary table with triage outcomes and Stepwise ABC grades (Table S15). Panel B compares native-scale evidence layers for VAL_01 p.His3309Arg (ZZ VUS; Broad-133) against VAL_03 p.Lys874Arg (splicing discordance without RNA). Subpanels separate splicing scores against the dashed 0.20 cutoff, 3D percentile (VAL_01 at 90.2 on 8YT8; hatched abstention box for VAL_03), and native AlphaMissense alongside hatched ESM1b -LLR bars with raw LLR labels. Panel C shows structural residue context for all six missense SNVs at ABD1 residue Leu54 in 9D58 spanning +0.85 to +3.41 kcal/mol and percentiles 54.8 to 99.6. An asterisk marks Henderson 2010 mutant Leu54Arg, and bars provide structural residue context only for VAL_02 p.(Leu54del).

Alt text: Multi-panel case illustration figure. Panel A displays a STROBE attrition flowchart from 838 Varbank 2.0 datasets (46 out-of-scope WGS excluded) to 792 in-scope datasets and eight DMD families with two excluded. A six-row summary table lists families VAL_01 through VAL_06 with variant, triage outcome, and Stepwise ABC grades. Panel B splits VAL_01 and VAL_03 into three native-scale plots: splicing scores with a dashed 0.20 cutoff, 3D percentiles with VAL_01 at 90.2 and a hatched abstention box for VAL_03, and AlphaMissense plus hatched ESM1b priors. Panel C shows a bar chart of 9D58 ΔΔG values across all six Leu54 missense substitutions with explicit legend notation for the Henderson 2010 Leu54Arg mutant.
