/**
 * Full-Locus DMD Saturation Mutagenesis Atlas (v4.16) Binary Shard Client.
 *
 * Reads static 40-byte/base gzipped binary shards (magic "DMD4", 44 x 51.2 kb bins covering
 * GRCh38 chrX:31,097,677-33,339,609 = 2,241,933 bp -> 6,725,799 SNVs) directly in the browser
 * via native DecompressionStream('gzip') with O(1) random access (< 30 ms per query) and zero backend.
 * v4.16: Enforces strict GRCh38 reference-base validation, REF == ALT rejection, multi-allele
 * disambiguation for all 2,523 degenerate missense protein labels (including 23 threshold-crossing
 * proteins spanning 48 SNVs), allele-matched curated non-coding ClinVar annotations (Table S6/S9),
 * and truthful gnomAD overlay reporting (never displaying a missing overlay as a measured zero).
 */

export const DMD_LOCUS_START = 31097677;
export const DMD_LOCUS_END = 33339609;
export const DMD_LOCUS_LEN = 2241933;
export const DMD_BIN_SIZE = 51200;
export const COLAB_V4_URL =
  'https://colab.research.google.com/github/drscirak-cloud/dmd-dualtrack-atlas-2026/blob/main/notebooks/04_DMD_FullLocus_6p73M_Saturation_Atlas_v4_0_ColabGPU.ipynb';

const BASES = ['A', 'C', 'G', 'T', 'N'] as const;
const ALTS_BY_REF: Record<string, [string, string, string]> = {
  A: ['C', 'G', 'T'],
  C: ['A', 'G', 'T'],
  G: ['A', 'C', 'T'],
  T: ['A', 'C', 'G'],
  N: ['A', 'C', 'G'],
};

export interface V4Manifest {
  version: string;
  generated_utc: string;
  counts: {
    total_snvs: number;
    coding_snvs: number;
    exon_flank50_snvs: number;
    high_splice_ge_0p20: number;
    high_splice_ge_0p50: number;
    alphamissense_enst00000357033: number;
    esm1b_p11532?: number;
    revel_enst00000357033: number;
    thermompnn_pdb_count?: number;
    thermompnn_pdb_subs?: number;
    thermompnn_clean_human_wt_theoretical_subs?: number;
    thermompnn_clean_human_wt_missense_snvs?: number;
    thermompnn_clean_human_wt_residues?: number;
    thermompnn_masked_construct_snvs?: number;
    gnomad_v4_1_snvs: number;
    coding_gnomad_v4_1_snvs?: number;
    clinvar_grch38_valid_acgt_snvs?: number;
    coding_clinvar_grch38_snvs?: number;
    clinvar_grch38_snvs?: number;
  };
  bin_size: number;
  n_bins: number;
  record_bytes: number;
  bins: Array<{ bin_id: number; file: string; start: number; end: number; n_bases: number; bytes_gz: number }>;
}

export interface V4CuratedAllele {
  pos: number;
  ref: string;
  alt: string;
  cdna: string;
  clnsig: string;
  clinvar_id: string;
  region: string;
  source: string;
  gnomad_status?: string;
  gnomad_af?: number | null;
  gnomad_hemi?: number | null;
  audit_note?: string;
}

export interface V4AltPrediction {
  alt: string;
  ds_ag: number;
  ds_al: number;
  ds_dg: number;
  ds_dl: number;
  dp_ag: number;
  dp_al: number;
  dp_dg: number;
  dp_dl: number;
  max_delta: number;
  coding?: V4CodingRow | null;
  highSplice?: V4HighSpliceRow | null;
  curated?: V4CuratedAllele | null;
}

export interface V4BaseLookup {
  pos: number;
  ref: string;
  phylop: number | null;
  isExon: boolean;
  isCds: boolean;
  isFlank50: boolean;
  hasClinvar: boolean;
  hasGnomad: boolean;
  hasPdb: boolean;
  isOutsideMane: boolean;
  isCanonicalSplice: boolean;
  alts: V4AltPrediction[];
}

export interface V4CodingRow {
  pos: number;
  ref: string;
  alt: string;
  exon: number;
  cdna: string;
  prot: string;
  csq: string;
  osai: number | null;
  am: number | null;
  esm1b_llr: number | null;
  ddg: number | null;
  pdb: string | null;
  zn_lig: boolean;
  gnomad_af: number | null;
  clnsig: string;
  phylop: number | null;
  gnomad_hemi?: number | null;
}

export interface V4HighSpliceRow {
  pos: number;
  ref: string;
  alt: string;
  region: string;
  is_exon: boolean;
  is_flank50: boolean;
  max_delta: number;
  ds_ag: number;
  dp_ag: number;
  ds_al: number;
  dp_al: number;
  ds_dg: number;
  dp_dg: number;
  ds_dl: number;
  dp_dl: number;
  cdna: string;
  prot: string;
  clnsig: string;
  gnomad_af: number | null;
  phylop: number | null;
  region_class?: string;
  source?: string;
  gnomad_hemi?: number | null;
}

export type V4QueryResolution =
  | {
      kind: 'resolved';
      pos: number;
      inputRef?: string;
      highlightAlt?: string;
      explicitAllele: boolean;
    }
  | {
      kind: 'ambiguous_protein';
      query: string;
      proteinLabel: string;
      candidates: V4CodingRow[];
    }
  | {
      kind: 'error';
      code: 'EMPTY_QUERY' | 'REF_EQUALS_ALT' | 'REF_MISMATCH' | 'OUT_OF_LOCUS' | 'UNRESOLVED';
      message: string;
      pos?: number;
      inputRef?: string;
      expectedRef?: string;
      inputAlt?: string;
    };

export type V4ValidatedLookup =
  | {
      kind: 'resolved';
      lookup: V4BaseLookup;
      highlightAlt?: string;
      explicitAllele: boolean;
    }
  | {
      kind: 'ambiguous_protein';
      query: string;
      proteinLabel: string;
      candidates: V4CodingRow[];
    }
  | {
      kind: 'error';
      code: 'EMPTY_QUERY' | 'REF_EQUALS_ALT' | 'REF_MISMATCH' | 'OUT_OF_LOCUS' | 'UNRESOLVED';
      message: string;
      pos?: number;
      inputRef?: string;
      expectedRef?: string;
      inputAlt?: string;
    };

let cachedManifest: V4Manifest | null | undefined = undefined;
const binCache = new Map<number, ArrayBuffer>();
let cachedCds: V4CodingRow[] | null = null;
let cachedCdsByKey: Map<string, V4CodingRow> | null = null;
let cachedHighSplice: V4HighSpliceRow[] | null = null;
let cachedHighByKey: Map<string, V4HighSpliceRow> | null = null;
let cachedCurated: V4CuratedAllele[] | null = null;
let cachedCuratedByKey: Map<string, V4CuratedAllele> | null = null;

async function fetchGunzipBytes(url: string): Promise<ArrayBuffer> {
  const res = await fetch(url);
  if (!res.ok) throw new Error(`HTTP ${res.status} loading ${url}`);
  const raw = await res.arrayBuffer();
  const u8 = new Uint8Array(raw);
  if (u8.length >= 2 && u8[0] === 0x1f && u8[1] === 0x8b) {
    if (typeof DecompressionStream === 'undefined') {
      throw new Error('Browser does not support DecompressionStream("gzip").');
    }
    const ds = new DecompressionStream('gzip');
    const decompStream = new Blob([raw]).stream().pipeThrough(ds);
    return await new Response(decompStream).arrayBuffer();
  }
  return raw;
}

export async function loadV4Manifest(): Promise<V4Manifest | null> {
  if (cachedManifest !== undefined) return cachedManifest;
  for (const name of ['manifest_v4_16.json']) {
    try {
      const res = await fetch(`./web_v4_atlas/${name}`, { cache: 'no-cache' });
      if (!res.ok) continue;
      const parsed = (await res.json()) as V4Manifest;
      if (parsed && parsed.counts && typeof parsed.counts.total_snvs === 'number' && Array.isArray(parsed.bins)) {
        cachedManifest = parsed;
        return cachedManifest;
      }
    } catch {
      /* manifest unavailable */
    }
  }
  cachedManifest = null;
  return null;
}

/** Format a splice-site offset; -128 is the signed-byte shard sentinel for |offset| > 127 bp unless an exact JSON offset is provided. */
export function fmtOffsetV4(dp: number, exact = false): string {
  if (!exact && dp === -128) return '>127 bp (unresolved in 1-byte shard)';
  return `${dp >= 0 ? '+' : ''}${dp}`;
}

export const REGION_CLASS_LABELS: Record<string, string> = {
  Exonic_CDS: 'Exonic (CDS)',
  Exonic_UTR: 'Exonic (UTR)',
  Canonical_splice_1_2bp: 'Canonical splice site (±1/2)',
  Splice_flank_3_50bp: 'Splice flank (3-50 bp)',
  Intronic_51_100bp: 'Intronic (51-100 bp)',
  Deep_intronic_gt100bp: 'Deep intronic (>100 bp)',
  Outside_MANE_gene_span: 'Outside MANE (gene span)',
};

export async function loadV4CodingRows(): Promise<V4CodingRow[]> {
  if (cachedCds) return cachedCds;
  const buf = await fetchGunzipBytes('./web_v4_atlas/cds_33174.json.gz');
  const txt = new TextDecoder().decode(buf);
  const parsed = JSON.parse(txt) as { cols?: string[]; rows: any[][] };
  const cols = parsed.cols ?? [
    'pos', 'ref', 'alt', 'exon', 'cdna', 'prot', 'csq', 'osai', 'am',
    'esm1b_llr', 'ddg', 'pdb', 'zn_lig', 'gnomad_af', 'clnsig', 'phylop', 'gnomad_hemi',
  ];
  const idx = (name: string) => cols.indexOf(name);
  const iPos = idx('pos'), iRef = idx('ref'), iAlt = idx('alt'), iEx = idx('exon');
  const iCdna = idx('cdna'), iProt = idx('prot'), iCsq = idx('csq');
  const iOsai = idx('osai'), iAm = idx('am'), iEsm = idx('esm1b_llr');
  const iDdg = idx('ddg'), iPdb = idx('pdb'), iZn = idx('zn_lig');
  const iGaf = idx('gnomad_af'), iCln = idx('clnsig'), iPhy = idx('phylop'), iGhemi = idx('gnomad_hemi');

  cachedCds = parsed.rows.map((r) => ({
    pos: r[iPos],
    ref: r[iRef],
    alt: r[iAlt],
    exon: r[iEx],
    cdna: r[iCdna],
    prot: r[iProt],
    csq: r[iCsq],
    osai: iOsai >= 0 ? r[iOsai] : null,
    am: iAm >= 0 ? r[iAm] : null,
    esm1b_llr: iEsm >= 0 ? r[iEsm] : null,
    ddg: iDdg >= 0 ? r[iDdg] : null,
    pdb: iPdb >= 0 ? r[iPdb] : null,
    zn_lig: iZn >= 0 ? Boolean(r[iZn]) : false,
    gnomad_af: iGaf >= 0 ? r[iGaf] : null,
    clnsig: iCln >= 0 ? (r[iCln] || '') : '',
    phylop: iPhy >= 0 ? r[iPhy] : null,
    gnomad_hemi: iGhemi >= 0 ? r[iGhemi] : null,
  }));
  cachedCdsByKey = new Map();
  for (const row of cachedCds) {
    cachedCdsByKey.set(`${row.pos}:${row.ref}:${row.alt}`, row);
  }
  return cachedCds;
}

export async function loadV4HighSpliceRows(): Promise<V4HighSpliceRow[]> {
  if (cachedHighSplice) return cachedHighSplice;
  const buf = await fetchGunzipBytes('./web_v4_atlas/high_splice_locus.json.gz');
  const txt = new TextDecoder().decode(buf);
  const parsed = JSON.parse(txt) as { rows: any[][] };
  cachedHighSplice = parsed.rows.map((r) => ({
    pos: r[0],
    ref: r[1],
    alt: r[2],
    region: r[3],
    is_exon: Boolean(r[4]),
    is_flank50: Boolean(r[5]),
    max_delta: r[6],
    ds_ag: r[7],
    dp_ag: r[8],
    ds_al: r[9],
    dp_al: r[10],
    ds_dg: r[11],
    dp_dg: r[12],
    ds_dl: r[13],
    dp_dl: r[14],
    cdna: r[15] || '',
    prot: r[16] || '',
    clnsig: r[17] || '',
    gnomad_af: r[18],
    phylop: r[19],
    region_class: r.length > 20 ? r[20] : undefined,
    source: r.length > 21 ? r[21] : undefined,
    gnomad_hemi: r.length > 22 ? r[22] : null,
  }));
  cachedHighByKey = new Map();
  for (const row of cachedHighSplice) {
    cachedHighByKey.set(`${row.pos}:${row.ref}:${row.alt}`, row);
  }
  return cachedHighSplice;
}

export async function loadV4CuratedNoncodingAlleles(): Promise<V4CuratedAllele[]> {
  if (cachedCurated) return cachedCurated;
  try {
    const res = await fetch('./web_v4_atlas/curated_noncoding_alleles_v4_16.json', { cache: 'no-cache' });
    if (!res.ok) {
      cachedCurated = [];
      cachedCuratedByKey = new Map();
      return cachedCurated;
    }
    const parsed = (await res.json()) as { alleles?: V4CuratedAllele[] };
    cachedCurated = Array.isArray(parsed.alleles) ? parsed.alleles : [];
  } catch {
    cachedCurated = [];
  }
  cachedCuratedByKey = new Map();
  for (const row of cachedCurated) {
    cachedCuratedByKey.set(`${row.pos}:${row.ref.toUpperCase()}:${row.alt.toUpperCase()}`, row);
  }
  return cachedCurated;
}

export async function lookupAnyBaseV4(pos: number): Promise<V4BaseLookup> {
  if (pos < DMD_LOCUS_START || pos > DMD_LOCUS_END) {
    throw new Error(
      `Coordinate chrX:${pos.toLocaleString()} lies outside DMD (chrX:${DMD_LOCUS_START.toLocaleString()}-${DMD_LOCUS_END.toLocaleString()}).`
    );
  }
  const binId = Math.floor((pos - DMD_LOCUS_START) / DMD_BIN_SIZE);
  let buf = binCache.get(binId);
  if (!buf) {
    const padId = String(binId).padStart(2, '0');
    buf = await fetchGunzipBytes(`./web_v4_atlas/bins/locus_bin_${padId}.bin.gz`);
    binCache.set(binId, buf);
  }
  const dv = new DataView(buf);
  const magic = String.fromCharCode(dv.getUint8(0), dv.getUint8(1), dv.getUint8(2), dv.getUint8(3));
  if (magic !== 'DMD4') throw new Error(`Invalid shard magic: ${magic}`);
  const binStart = dv.getUint32(4, true);
  const nBases = dv.getUint32(8, true);
  const recBytes = dv.getUint16(12, true);
  const idx = pos - binStart;
  if (idx < 0 || idx >= nBases) throw new Error(`Position ${pos} out of shard bounds [${binStart}, ${binStart + nBases - 1}]`);

  const off = 16 + idx * recBytes;
  const refCode = dv.getUint8(off);
  const flags = dv.getUint8(off + 1);
  const phylopRaw = dv.getInt16(off + 2, true);
  const ref = BASES[refCode] ?? 'N';
  const altLetters = ALTS_BY_REF[ref] ?? ['A', 'C', 'G'];

  const isCds = Boolean(flags & (1 << 1));
  if (isCds && !cachedCdsByKey) {
    await loadV4CodingRows().catch(() => {});
  }
  if (!cachedHighByKey) {
    await loadV4HighSpliceRows().catch(() => {});
  }
  if (!cachedCuratedByKey) {
    await loadV4CuratedNoncodingAlleles().catch(() => {});
  }

  const alts: V4AltPrediction[] = [];
  for (let k = 0; k < 3; k++) {
    const baseOff = off + 4 + k * 12;
    const ds_ag = dv.getUint16(baseOff + 0, true) / 10000;
    const ds_al = dv.getUint16(baseOff + 2, true) / 10000;
    const ds_dg = dv.getUint16(baseOff + 4, true) / 10000;
    const ds_dl = dv.getUint16(baseOff + 6, true) / 10000;
    const dp_ag = dv.getInt8(baseOff + 8);
    const dp_al = dv.getInt8(baseOff + 9);
    const dp_dg = dv.getInt8(baseOff + 10);
    const dp_dl = dv.getInt8(baseOff + 11);
    const alt = altLetters[k];
    const key = `${pos}:${ref}:${alt}`;
    const hi = cachedHighByKey?.get(key) ?? null;
    const cur = cachedCuratedByKey?.get(key) ?? null;
    alts.push({
      alt,
      ds_ag: hi ? hi.ds_ag : ds_ag,
      ds_al: hi ? hi.ds_al : ds_al,
      ds_dg: hi ? hi.ds_dg : ds_dg,
      ds_dl: hi ? hi.ds_dl : ds_dl,
      dp_ag: hi ? hi.dp_ag : dp_ag,
      dp_al: hi ? hi.dp_al : dp_al,
      dp_dg: hi ? hi.dp_dg : dp_dg,
      dp_dl: hi ? hi.dp_dl : dp_dl,
      max_delta: hi ? hi.max_delta : Math.max(ds_ag, ds_al, ds_dg, ds_dl),
      coding: cachedCdsByKey?.get(key) ?? null,
      highSplice: hi,
      curated: cur,
    });
  }

  return {
    pos,
    ref,
    phylop: phylopRaw === -32768 ? null : phylopRaw / 100,
    isExon: Boolean(flags & (1 << 0)),
    isCds,
    isFlank50: Boolean(flags & (1 << 2)),
    hasClinvar: Boolean(flags & (1 << 3)),
    hasGnomad: Boolean(flags & (1 << 4)),
    hasPdb: Boolean(flags & (1 << 5)),
    isOutsideMane: Boolean(flags & (1 << 6)),
    isCanonicalSplice: Boolean(flags & (1 << 7)),
    alts,
  };
}

const AA1_TO_3: Record<string, string> = {
  A: 'Ala', C: 'Cys', D: 'Asp', E: 'Glu', F: 'Phe',
  G: 'Gly', H: 'His', I: 'Ile', K: 'Lys', L: 'Leu',
  M: 'Met', N: 'Asn', P: 'Pro', Q: 'Gln', R: 'Arg',
  S: 'Ser', T: 'Thr', V: 'Val', W: 'Trp', Y: 'Tyr',
  '*': 'Ter', X: 'Ter',
};

const AA3_SET = new Set([
  'ala', 'arg', 'asn', 'asp', 'cys', 'gln', 'glu', 'gly', 'his', 'ile',
  'leu', 'lys', 'met', 'phe', 'pro', 'ser', 'thr', 'trp', 'tyr', 'val', 'ter',
]);

/**
 * Pure deterministic query resolver (testable without browser fetch):
 * - Rejects REF == ALT immediately.
 * - Preserves inputRef on genomic queries for mandatory GRCh38 shard reference validation.
 * - Returns ALL matching coding alleles (kind: 'ambiguous_protein') whenever a protein-only
 *   query corresponds to >= 2 distinct nucleotide SNVs (all 2,523 degenerate missense labels).
 * - Resolves explicit cDNA unambiguously across coding, high-splice, and curated non-coding overlays.
 */
export function resolveQueryCoreV4(
  rawQuery: string,
  cds: V4CodingRow[],
  hiRows: V4HighSpliceRow[],
  curatedRows: V4CuratedAllele[]
): V4QueryResolution {
  const q = rawQuery.trim();
  if (!q) {
    return { kind: 'error', code: 'EMPTY_QUERY', message: 'Enter a GRCh38 coordinate, cDNA HGVS, or protein HGVS.' };
  }

  // 1. GRCh38 genomic coordinate formats (chrX:pos:ref:alt, chrX:pos:ref>alt, chrX:pos ref>alt,
  //    chrX:g.posref>alt, chrX-pos-ref-alt, X:pos:ref:alt, or bare pos)
  const mGeo = q
    .replace(/,/g, '')
    .match(/^(?:(?:chr)?x(?::g\.|[:\-\s]+))?(\d{7,9})(?:(?:\s+|[:\-])([ACGT])(?:>|[:\-])([ACGT])|([ACGT])>([ACGT]))?$/i);
  if (mGeo) {
    const pos = Number(mGeo[1]);
    if (pos < DMD_LOCUS_START || pos > DMD_LOCUS_END) {
      return {
        kind: 'error',
        code: 'OUT_OF_LOCUS',
        pos,
        message: `Coordinate chrX:${pos.toLocaleString()} lies outside GRCh38 DMD (chrX:${DMD_LOCUS_START.toLocaleString()}-${DMD_LOCUS_END.toLocaleString()}).`,
      };
    }
    const inputRef = (mGeo[2] ?? mGeo[4])?.toUpperCase();
    const inputAlt = (mGeo[3] ?? mGeo[5])?.toUpperCase();
    if (inputRef && inputAlt && inputRef === inputAlt) {
      return {
        kind: 'error',
        code: 'REF_EQUALS_ALT',
        pos,
        inputRef,
        inputAlt,
        message: `Invalid SNV input (${q}): REF and ALT bases are identical (${inputRef} == ${inputAlt}). Evaluation halted.`,
      };
    }
    return {
      kind: 'resolved',
      pos,
      inputRef,
      highlightAlt: inputAlt,
      explicitAllele: Boolean(inputRef && inputAlt),
    };
  }

  const ql = q.toLowerCase();

  // 2. Explicit cDNA queries (always single-allele unambiguous)
  if (ql.startsWith('c.')) {
    const exactCds = cds.find((r) => r.cdna.toLowerCase() === ql);
    if (exactCds) {
      return { kind: 'resolved', pos: exactCds.pos, inputRef: exactCds.ref, highlightAlt: exactCds.alt, explicitAllele: true };
    }
    const exactHi = hiRows.find((r) => r.cdna && r.cdna.toLowerCase() === ql);
    if (exactHi) {
      return { kind: 'resolved', pos: exactHi.pos, inputRef: exactHi.ref, highlightAlt: exactHi.alt, explicitAllele: true };
    }
    const exactCur = curatedRows.find((r) => r.cdna && r.cdna.toLowerCase() === ql);
    if (exactCur) {
      return { kind: 'resolved', pos: exactCur.pos, inputRef: exactCur.ref, highlightAlt: exactCur.alt, explicitAllele: true };
    }
    // Bare exonic c.<digits> fallback without selecting a single alt base
    const mBareCdna = ql.match(/^c\.(\d+)$/);
    if (mBareCdna) {
      const rxCdna = new RegExp(`^c\\.${mBareCdna[1]}[acgt]>[acgt]$`, 'i');
      const hit = cds.find((r) => rxCdna.test(r.cdna));
      if (hit) return { kind: 'resolved', pos: hit.pos, explicitAllele: false };
    }
    return {
      kind: 'error',
      code: 'UNRESOLVED',
      message: `Could not resolve cDNA identifier ${q} in NM_004006.3 coding, high-splice (>=0.20), or curated intronic overlays.`,
    };
  }

  // 3. Protein HGVS queries (3-letter or 1-letter): collect ALL matching coding SNVs!
  let normalizedProt: string | null = null;
  const mOneLetter = q.match(/^(?:p\.)?([ACDEFGHIKLMNPQRSTVWY*X])(\d{1,4})([ACDEFGHIKLMNPQRSTVWY*X=])$/i);
  if (mOneLetter) {
    const ref3 = AA1_TO_3[mOneLetter[1].toUpperCase()];
    const altChar = mOneLetter[3].toUpperCase();
    const alt3 = altChar === '=' ? '=' : AA1_TO_3[altChar];
    if (ref3 && alt3) {
      normalizedProt = `p.${ref3}${mOneLetter[2]}${alt3}`.toLowerCase();
    }
  }

  const protMatches = cds.filter(
    (r) =>
      r.prot.toLowerCase() === ql ||
      r.prot.toLowerCase().replace(/^p\./, '') === ql ||
      (normalizedProt !== null && r.prot.toLowerCase() === normalizedProt)
  );
  if (protMatches.length === 1) {
    const only = protMatches[0];
    return { kind: 'resolved', pos: only.pos, inputRef: only.ref, highlightAlt: only.alt, explicitAllele: true };
  }
  if (protMatches.length >= 2) {
    return {
      kind: 'ambiguous_protein',
      query: q,
      proteinLabel: protMatches[0].prot,
      candidates: protMatches,
    };
  }

  // 4. Anchored residue-position lookup (e.g. p.Thr261 or p.L54) — always returns multi-allele disambiguation!
  const mProt3 = ql.match(/^(?:p\.)?([a-z]{3})(\d{1,4})$/);
  if (mProt3 && AA3_SET.has(mProt3[1])) {
    const rx = new RegExp(`^p\\.${mProt3[1]}${mProt3[2]}(?:[a-z]{3}|=|$)`, 'i');
    const hits = cds.filter((r) => rx.test(r.prot));
    if (hits.length >= 2) {
      return { kind: 'ambiguous_protein', query: q, proteinLabel: `p.${mProt3[1][0].toUpperCase()}${mProt3[1].slice(1)}${mProt3[2]}`, candidates: hits };
    }
    if (hits.length === 1) {
      return { kind: 'resolved', pos: hits[0].pos, inputRef: hits[0].ref, highlightAlt: hits[0].alt, explicitAllele: true };
    }
  }
  const mProt1 = q.match(/^p\.([ACDEFGHIKLMNPQRSTVWY*X])(\d{1,4})$/i);
  if (mProt1) {
    const ref3 = AA1_TO_3[mProt1[1].toUpperCase()];
    if (ref3) {
      const rx = new RegExp(`^p\\.${ref3}${mProt1[2]}(?:[a-z]{3}|=|$)`, 'i');
      const hits = cds.filter((r) => rx.test(r.prot));
      if (hits.length >= 2) {
        return { kind: 'ambiguous_protein', query: q, proteinLabel: `p.${ref3}${mProt1[2]}`, candidates: hits };
      }
      if (hits.length === 1) {
        return { kind: 'resolved', pos: hits[0].pos, inputRef: hits[0].ref, highlightAlt: hits[0].alt, explicitAllele: true };
      }
    }
  }

  return {
    kind: 'error',
    code: 'UNRESOLVED',
    message: `Could not parse ${q}. Enter a GRCh38 coordinate (chrX:pos:ref:alt), NM_004006.3 cDNA (c.782C>G), or protein HGVS (p.Thr261Ser).`,
  };
}

/**
 * Full async lookup + GRCh38 shard reference-base verification (halts immediately on REF mismatch).
 */
export async function resolveAndValidateQueryV4(rawQuery: string): Promise<V4ValidatedLookup> {
  const [cds, hiRows, curatedRows] = await Promise.all([
    loadV4CodingRows().catch(() => []),
    loadV4HighSpliceRows().catch(() => []),
    loadV4CuratedNoncodingAlleles().catch(() => []),
  ]);
  const res = resolveQueryCoreV4(rawQuery, cds, hiRows, curatedRows);
  if (res.kind !== 'resolved') return res;

  const lookup = await lookupAnyBaseV4(res.pos);
  if (res.inputRef && res.inputRef !== lookup.ref) {
    return {
      kind: 'error',
      code: 'REF_MISMATCH',
      pos: lookup.pos,
      inputRef: res.inputRef,
      expectedRef: lookup.ref,
      inputAlt: res.highlightAlt,
      message: `GRCh38 reference-base mismatch at chrX:${lookup.pos.toLocaleString()}: input specifies REF=${res.inputRef}, but GRCh38 reference base is ${lookup.ref}. Evaluation halted; verify coordinate and plus-strand orientation.`,
    };
  }
  return {
    kind: 'resolved',
    lookup,
    highlightAlt: res.highlightAlt,
    explicitAllele: res.explicitAllele,
  };
}

/** Format allele-specific ClinVar annotation truthfully across coding, high-splice, and curated non-coding overlays. */
export function formatClinVarAlleleV4(alt: V4AltPrediction, baseHasClinvar: boolean): { text: string; matched: boolean } {
  const isRealClnsig = (s?: string | null): s is string =>
    Boolean(s && s.trim() && !s.trim().startsWith('Not_in_ClinVar') && s.trim() !== 'NA' && s.trim() !== 'nan');

  if (isRealClnsig(alt.coding?.clnsig)) return { text: alt.coding.clnsig.trim(), matched: true };
  if (isRealClnsig(alt.highSplice?.clnsig)) {
    const idPart = alt.curated?.clinvar_id
      ? ` (ClinVar ID ${alt.curated.clinvar_id}; ${alt.curated.source})`
      : '';
    return { text: `${alt.highSplice.clnsig.trim()}${idPart}`, matched: true };
  }
  if (isRealClnsig(alt.curated?.clnsig)) {
    const idPart = alt.curated.clinvar_id ? ` (ClinVar ID ${alt.curated.clinvar_id}; ${alt.curated.source})` : ` (${alt.curated.source})`;
    return { text: `${alt.curated.clnsig.trim()}${idPart}`, matched: true };
  }
  if (baseHasClinvar) {
    return { text: 'No matched record for this alt allele in bundled snapshot (another allele exists at this base)', matched: false };
  }
  return { text: 'No matched allele in bundled ClinVar snapshot', matched: false };
}

/** Format allele-specific gnomAD v4.1 annotation truthfully — NEVER emits a measured zero when overlay/coverage is absent. */
export function formatGnomadAlleleV4(
  alt: V4AltPrediction,
  isCds: boolean,
  baseHasGnomad: boolean
): { shortText: string; detailText: string; af: number | null; hemi: number | null; source: string } {
  const c = alt.coding;
  const hi = alt.highSplice;
  const cur = alt.curated;

  if (c && c.gnomad_af !== null && c.gnomad_af !== undefined) {
    const hemi = c.gnomad_hemi ?? null;
    const shortText = `${c.gnomad_af.toExponential(2)}${hemi !== null ? ` · XY ${hemi}` : ''}`;
    return {
      shortText,
      detailText: `AF ${c.gnomad_af.toExponential(3)}${hemi !== null ? `, XY hemizygotes ${hemi}` : ''} (gnomAD v4.1 joint coding overlay, CC0 1.0)`,
      af: c.gnomad_af,
      hemi,
      source: 'gnomad_v4_1_coding_overlay',
    };
  }
  if (hi && hi.gnomad_af !== null && hi.gnomad_af !== undefined) {
    const hemi = hi.gnomad_hemi ?? null;
    const shortText = `${hi.gnomad_af.toExponential(2)}${hemi !== null ? ` · XY ${hemi}` : ''}`;
    return {
      shortText,
      detailText: `AF ${hi.gnomad_af.toExponential(3)}${hemi !== null ? `, XY hemizygotes ${hemi}` : ''} (gnomAD v4.1 joint high-splice overlay, CC0 1.0)`,
      af: hi.gnomad_af,
      hemi,
      source: 'gnomad_v4_1_high_splice_overlay',
    };
  }
  if (cur && cur.gnomad_af !== null && cur.gnomad_af !== undefined) {
    const hemi = cur.gnomad_hemi ?? null;
    const shortText = `${cur.gnomad_af.toExponential(2)}${hemi !== null ? ` · XY ${hemi}` : ''}`;
    return {
      shortText,
      detailText: `AF ${cur.gnomad_af.toExponential(3)}${hemi !== null ? `, XY hemizygotes ${hemi}` : ''} (${cur.source})`,
      af: cur.gnomad_af,
      hemi,
      source: 'curated_overlay',
    };
  }
  if (isCds && c) {
    return {
      shortText: 'Not in overlay*',
      detailText: 'Not observed in bundled gnomAD v4.1 coding overlay (local site coverage not queried; not a measured zero)',
      af: null,
      hemi: null,
      source: 'absent_in_coding_overlay_coverage_unverified',
    };
  }
  if (hi) {
    return {
      shortText: 'Not in overlay*',
      detailText: 'Not observed in bundled gnomAD v4.1 high-splice overlay (local site coverage not queried; not a measured zero)',
      af: null,
      hemi: null,
      source: 'absent_in_high_splice_overlay_coverage_unverified',
    };
  }
  const baseHint = baseHasGnomad
    ? ' (locus-level flag reflects another allele at this base; allele-level dataset not bundled for <0.20 non-coding sites)'
    : ' (allele-level dataset not bundled for <0.20 non-coding sites)';
  return {
    shortText: 'No allele dataset*',
    detailText: `No matching allele-level gnomAD v4.1 record bundled${baseHint}; do not interpret as a measured zero.`,
    af: null,
    hemi: null,
    source: 'no_noncoding_allele_overlay_bundled',
  };
}
