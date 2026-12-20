export interface SeedMetric {
  seed: number;
  chim_plddt: number | null;
  wtL_plddt: number | null;
  wtR_plddt: number | null;
  delta_sasa_A2: number | null;
  delta_core_contacts: number | null;
  backbone_strain_deg: number | null;
  passed_strict: boolean;
}

export interface DeletionRecord {
  id: string;
  fusion: string;
  exonStart: number;
  exonEnd: number;
  grch38Start: number;
  grch38End: number;
  sr134: boolean;
  deletedAA: number;
  eDystrophin: string;
  derivedLenClass: string;
  mod7Offset: number | null;
  kdDelta: number | null;
  hmDelta: number | null;
  cohortTag: string;
  inClinical20: boolean;
  dmdCount: number | null;
  bmdCount: number | null;
  classifiedN: number | null;
  severeProp: number | null;
  lojoPrim10PredB: number | null;
  lojoPrim10PredC1: number | null;
  lojoSensB14PredB: number | null;
  lojoSensB14PredC1: number | null;
  inGherardi8: boolean;
  gherardiPatient: string | null;
  gherardiWB: number | null;
  presence60Cat: string;
  qcStrictV323: boolean;
  nTriplesStrict: number;
  deltaSasaStrict: number | null;
  seedSdStrict: number | null;
  qcSensBV324: boolean;
  nTriplesSensB: number;
  deltaSasaSensB: number | null;
  seedSdSensB: number | null;
  backboneStrain: number | null;
  rank1ChimPlddt: number | null;
  seeds: SeedMetric[];
}

export interface MissenseRecord {
  blindedId: string;
  vcv: string;
  group: string;
  mechTag: string;
  exon: number;
  cdna: string;
  protein: string;
  aaPos: number;
  grch38Variant: string;
  grch38Pos: number;
  module: string;
  pdbSource: string;
  narrowProteinEligible: boolean;
  expPdbEvaluable: boolean;
  zzZnEvaluable: boolean;
  thermoMPNN: number | null;
  exploratoryCompositeRank: number | null;
  inv9EC1: number | null;
  znLigandsPresent: number | null;
  znLigandsLe27A: number | null;
  znMeanDistA: number | null;
  znMaxDistA: number | null;
  znTetRmsdDeg: number | null;
  openSpliceAI: number;
  donorGainDelta: number;
  donorGainDistBp: number;
  donorGainPos: number;
  donorLossDelta: number;
  donorLossDistBp: number;
  donorLossPos: number;
  acceptorGainDelta: number;
  acceptorGainDistBp: number;
  acceptorLossDelta: number;
  acceptorLossDistBp: number;
  alphaMissense: number | null;
  curatedTier: string;
  track1Missing: string;
  track2Missing: string;
}

export interface Inv2SummaryRow {
  analysis: string;
  n_junctions: number;
  n_patients: number;
  n_dmd: number;
  n_bmd: number;
  n_length_in_range_94_124aa: number;
  weighting: string;
  cv_mode: string;
  Brier_Null: number;
  Brier_A: number;
  Brier_B: number;
  Brier_C1_dSASA: number | null;
  Brier_C_full_3D: number | null;
  Brier_3D_only_dSASA: number | null;
  DeltaBrier_B_minus_C1: number | null;
  CI95_B_minus_C1: string | null;
  p_perm_B_minus_C1: number | null;
  DeltaBrier_B_minus_Cfull: number | null;
  CI95_B_minus_Cfull: string | null;
  DeltaBrier_A_minus_C1: number | null;
  CI95_A_minus_C1: string | null;
  AUC_A: number | null;
  AUC_B: number | null;
  AUC_C1: number | null;
  AUC_C_full: number | null;
}

export interface MissenseBenchRow {
  subset: string;
  method: string;
  n_eval: number;
  n_plp: number;
  n_blb: number;
  roc_auc: number;
  auc_ci95_lo: number;
  auc_ci95_hi: number;
  pr_auc_ap: number;
  mwu_p_one_sided: number;
  median_plp: number;
  median_blb: number;
}

export interface PairedAucRow {
  comparison: string;
  n_eval: number;
  n_plp: number;
  n_blb: number;
  auc_method1: number;
  auc_method2: number;
  delta_auc_m1_minus_m2: number;
  ci95_lo: number;
  ci95_hi: number;
}

export interface ExonItem {
  exon: number;
  ensembl_exon_id: string;
  start: number;
  end: number;
  bp: number;
  aa_start: number;
  aa_end: number;
  in_frame_single: boolean;
}

export interface PdbModuleItem {
  id: string;
  pdbIds: string;
  aaSpan: string;
  exonSpan: string;
  grch38Start: number;
  grch38End: number;
  missenseCount: string;
  role: string;
  finding: string;
}

export interface DmdDataset {
  metadata: {
    project: string;
    protocolVersion: string;
    builtAtUtc: string;
    builtAtLocal: string;
    canonicalReference: Record<string, string | number>;
    coverage: Record<string, any>;
    modelingParameters: Record<string, any>;
    verifiedInputSha256: Record<string, string>;
    v325OutputSha256: Record<string, string>;
    ucscCompiledBinariesSha256?: Record<string, string>;
  };
  exons: ExonItem[];
  deletions: DeletionRecord[];
  investigation1: Record<string, any>;
  investigation2Summary: Inv2SummaryRow[];
  investigation2Presence60: Record<string, any>;
  investigation2LeaveLeeOut: Record<string, any>;
  missense: MissenseRecord[];
  missenseBenchmarks: MissenseBenchRow[];
  missensePairedAuc: PairedAucRow[];
  pdbModules: PdbModuleItem[];
}
