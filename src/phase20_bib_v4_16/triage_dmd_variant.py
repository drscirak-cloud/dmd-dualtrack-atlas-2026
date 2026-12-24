#!/usr/bin/env python3
"""Offline Single-Variant Mechanism-Based DMD Triage Protocol CLI (v4.16, MIT License).

Self-contained and fully portable (Python 3.9+ standard library only; zero hardcoded author paths).
Runs identically from code_reproducibility/ inside the repository or an
unpacked Independent Peer-Review archive with zero network access.

Executes the mechanism-based DMD variant triage protocol anchored to GRCh38 / MANE Select
NM_004006.3 (ENST00000357033.9, NP_003997.2, UniProt P11532):
  Stage 0: Input validation (locus bounds, REF == ALT rejection, non-SNV scope abstention, and
           pre-lookup GRCh38 reference-base consistency check across all indexed positions) plus
           separated non-missense translational consequence routing:
             - nonsense / stop_gained (1,738 SNVs) -> STAGE0_NONSENSE_PVS1_CANDIDATE
             - stop_lost (8 SNVs; protein extension) -> STAGE0_STOP_LOST_PM4_REVIEW
             - start_lost (9 SNVs; alternative initiation) -> STAGE0_START_LOST_INITIATION_REVIEW
           All Stage 0 flags are screening cues only and assign no formal ACMG/AMP criterion.
  Stage 1: Cross-model splicing triage (OpenSpliceAI MANE-10kb + cached Illumina SpliceAI & Pangolin)
           with explicit search-radius reporting (+/-500 bp vs compact bundle scope boundary).
  Stage 2: Residue-masked experimental 3D ThermoMPNN folding stability for missense SNVs
           (6 atlas PDBs / 5 benchmark PDBs; Cys10 in 1DXX, Cys188 in 1DXX & 9D58, and Arg2937 in
           9EC1 masked -> ABSTAIN_CONSTRUCT_MASKED / STAGE2_STRUCTURAL_ABSTENTION) + categorical
           ZZ-domain Zn2+-ligand check (murine 8YT8 Chain E; 0/331 human sequence differences).
  Stage 3: Sequence-level priors (ESM1b P11532 LLR, canonical ENST00000357033 AlphaMissense,
           CC0 gnomAD v4.1 across BOTH coding and non-coding high-splice >=0.20 overlays with
           explicit source labeling) plus Table S2/S6/S9 ClinVar & LOVD_DBID accession lookup.
  Stage 4: Explicit scope abstention codes for non-coding/synonymous low-signal sites.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
from pathlib import Path
from typing import Any

CONSTRUCT_MASKED_RESIDUES = {
    (33211283, 33211284, 33211285): "Cys10 (1DXX C10S construct mutant; 9D58 starts at Tyr11)",
    (32809578, 32809579, 32809580): "Cys188 (1DXX and 9D58 C188S construct mutant)",
    (31478232, 31478233, 31478234): "Arg2937 (9EC1 Gln2937 major allele, gnomAD AF 0.923)",
}
ZN_LIGAND_POSITIONS = {3313, 3316, 3337, 3340}
NONSENSE_CSQS = {"nonsense", "stop_gained"}

DEMO_CASES = [
    ("VAL_01_ZZ_VUS_p.His3309Arg", "chrX:31182786:T:C"),
    ("VAL_03_SpliceDiscordance_p.Lys874Arg", "chrX:32491278:T:C"),
    ("Zn2_CofactorLoss_p.Cys3313Phe", "chrX:31182774:C:A"),
    ("CrypticExonicSplice_c.1310C>G", "chrX:32644153:G:C"),
    ("WaldropIntronicGap_c.5448+67A>G", "chrX:32348339:T:C"),
    ("ConstructMaskedControl_p.Arg2937Gln", "chrX:31478233:C:T"),
]

SPLICE_CACHE_NOTICE = (
    "[LICENSE NOTICE] Cached Illumina SpliceAI scores in spliceai_pangolin_cache_v4_16_NC.json "
    "originate from CC BY-NC 4.0 models (source PolyForm Strict 1.0.0; academic/non-commercial use only)."
)

CDS_ANCHOR_NAME = "cds_33174_original_v4_16_CC_BY_NC.json.gz"


def resolve_pub_root() -> Path:
    here = Path(__file__).resolve().parent
    candidates = [
        here.parent,
        here.parent.parent / "publication_v4_16",
        Path.cwd(),
        Path.cwd() / "publication_v4_16",
    ]
    for cand in candidates:
        if (cand / "repaired_data" / CDS_ANCHOR_NAME).exists():
            return cand
    raise FileNotFoundError(
        f"Cannot locate repaired_data/{CDS_ANCHOR_NAME} relative to {here} or {Path.cwd()}."
    )


def _normalize_chrom(raw_chrom: str) -> str:
    c = raw_chrom.strip()
    if re.match(r"^NC_000023(?:\.\d+)?$", c, re.IGNORECASE):
        return "chrX"
    if c.lower().startswith("chr"):
        c = c[3:]
    c_up = c.upper()
    if c_up == "MT":
        return "chrM"
    return f"chr{c_up}"


def parse_query(q: str) -> tuple[str, int, str, str]:
    raw = q.strip().replace(",", "")
    m_hgvs_indel = re.match(
        r"^(?:((?:chr)?[A-Za-z0-9_.]+):)?g\.(\d+)(?:_\d+)?(?:delins[A-Za-z]*|del[A-Za-z]*|ins[A-Za-z]*|dup[A-Za-z]*|inv)$",
        raw,
        re.IGNORECASE,
    )
    if m_hgvs_indel:
        chrom = _normalize_chrom(m_hgvs_indel.group(1) or "X")
        return chrom, int(m_hgvs_indel.group(2)), "INDEL", "NON_SNV"

    m_hgvs = re.match(
        r"^(?:((?:chr)?[A-Za-z0-9_.]+):)?g\.(\d+)([A-Za-z\-]+)>([A-Za-z\-]+)$",
        raw,
        re.IGNORECASE,
    )
    if m_hgvs:
        chrom = _normalize_chrom(m_hgvs.group(1) or "X")
        return chrom, int(m_hgvs.group(2)), m_hgvs.group(3).upper(), m_hgvs.group(4).upper()

    if ":" in raw:
        parts = [p.strip() for p in raw.split(":") if p.strip() != ""]
        if len(parts) == 3 and ">" in parts[2]:
            r_a = parts[2].split(">", 1)
            parts = [parts[0], parts[1], r_a[0], r_a[1]]
        elif len(parts) == 2 and ">" in parts[1]:
            r_a = parts[1].split(">", 1)
            parts = ["chrX", parts[0], r_a[0], r_a[1]]
        elif len(parts) == 3 and parts[0].isdigit():
            parts = ["chrX", parts[0], parts[1], parts[2]]
        if len(parts) == 4 and parts[1].isdigit():
            return _normalize_chrom(parts[0]), int(parts[1]), parts[2].upper(), parts[3].upper()
        raise ValueError(f"Expected chrX:pos:ref:alt (e.g. chrX:31182786:T:C), got: {q!r}")

    m_space_indel = re.match(
        r"^(?:((?:chr)?[A-Za-z0-9_]+)\s+)?(\d+)\s+([A-Za-z]+|-)\s+([A-Za-z]+|-)$",
        raw,
        re.IGNORECASE,
    )
    if m_space_indel:
        chrom = _normalize_chrom(m_space_indel.group(1) or "X")
        return chrom, int(m_space_indel.group(2)), m_space_indel.group(3).upper(), m_space_indel.group(4).upper()

    m_sep = re.match(
        r"^(?:((?:chr)?[A-Za-z0-9_]+)[\-\s]+)?(\d+)[\-\s]+([A-Za-z]+)[\-\s>]+([A-Za-z]+)$",
        raw,
        re.IGNORECASE,
    )
    if m_sep:
        chrom = _normalize_chrom(m_sep.group(1) or "X")
        return chrom, int(m_sep.group(2)), m_sep.group(3).upper(), m_sep.group(4).upper()

    raise ValueError(f"Expected chrX:pos:ref:alt (e.g. chrX:31182786:T:C), got: {q!r}")


def _parse_grch38_variant(s: str) -> tuple[int, str, str] | None:
    m = re.search(r"(\d{7,9})\s*([ACGT])>([ACGT])", s.replace(",", ""), re.IGNORECASE)
    if not m:
        return None
    return int(m.group(1)), m.group(2).upper(), m.group(3).upper()


def _extract_cdna_from_note(note: str | None) -> str | None:
    if not note:
        return None
    m = re.search(r"(c\.[0-9+\-*_]+[ACGT]>[ACGT])", note)
    return m.group(1) if m else None


def _clean_float(val: Any) -> float | None:
    if val in (None, "", "NA", "nan", "None"):
        return None
    return float(val)


def _clean_int(val: Any) -> int | None:
    if val in (None, "", "NA", "nan", "None"):
        return None
    return int(float(val))


def load_resources(pub: Path) -> dict[str, Any]:
    rep = pub / "repaired_data"
    tab = pub / "tables"

    def _to_dicts(obj: Any) -> list[dict[str, Any]]:
        if isinstance(obj, dict) and "cols" in obj and "rows" in obj:
            cols = obj["cols"]
            return [dict(zip(cols, r)) if isinstance(r, list) else r for r in obj["rows"]]
        return obj["rows"] if isinstance(obj, dict) and "rows" in obj else obj

    pos_to_ref: dict[int, str] = {}

    def _reg_ref(pos: int, ref: str) -> None:
        r = ref.upper()
        if len(r) == 1 and r in "ACGT":
            prev = pos_to_ref.get(pos)
            if prev is None:
                pos_to_ref[pos] = r
            elif prev != r:
                raise ValueError(f"GRCh38 REF conflict at chrX:{pos}: {prev} vs {r}")

    with gzip.open(rep / CDS_ANCHOR_NAME, "rt", encoding="utf-8") as f:
        cds_rows = _to_dicts(json.load(f))
    cds_map: dict[tuple[int, str, str], dict[str, Any]] = {}
    pdb_ddgs: dict[str, list[float]] = {}
    for r in cds_rows:
        pos = int(r["pos"])
        ref, alt = str(r["ref"]).upper(), str(r["alt"]).upper()
        _reg_ref(pos, ref)
        cds_map[(pos, ref, alt)] = r
        if r.get("csq") == "missense" and r.get("pdb") and r.get("ddg") is not None:
            pdb_ddgs.setdefault(str(r["pdb"]), []).append(float(r["ddg"]))

    with gzip.open(rep / "high_splice_ge0p20_v4_16_CC_BY_NC.json.gz", "rt", encoding="utf-8") as f:
        hs_rows = _to_dicts(json.load(f))
    hs_map: dict[tuple[int, str, str], dict[str, Any]] = {}
    for r in hs_rows:
        pos, ref, alt = int(r["pos"]), str(r["ref"]).upper(), str(r["alt"]).upper()
        _reg_ref(pos, ref)
        hs_map[(pos, ref, alt)] = r

    gnomad_map: dict[tuple[int, str, str], dict[str, Any]] = {}
    with gzip.open(rep / "gnomad_v4_1_dmd_cds_overlay_v4_16_CC0.tsv.gz", "rt", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            pos, ref, alt = int(row["pos"]), row["ref"].upper(), row["alt"].upper()
            _reg_ref(pos, ref)
            gnomad_map[(pos, ref, alt)] = row

    sp_wrap = json.loads((rep / "spliceai_pangolin_cache_v4_16_NC.json").read_text(encoding="utf-8"))
    sp_notice = sp_wrap.get("_license_notice", SPLICE_CACHE_NOTICE)
    sp_raw = sp_wrap.get("variants", sp_wrap)
    sp_map: dict[tuple[int, str, str], dict[str, Any]] = {}
    for k, v in sp_raw.items():
        if not isinstance(v, dict):
            continue
        p_parts = k.replace("chrX-", "").replace("X-", "").replace(":", "-").split("-")
        if len(p_parts) >= 3 and p_parts[0].isdigit():
            pos, ref, alt = int(p_parts[0]), p_parts[1].upper(), p_parts[2].upper()
            _reg_ref(pos, ref)
            sp_map[(pos, ref, alt)] = v

    s2_map: dict[tuple[int, str, str], dict[str, Any]] = {}
    with (tab / "TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv").open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            pos, ref, alt = int(row["pos"]), row["ref"].upper(), row["alt"].upper()
            _reg_ref(pos, ref)
            s2_map[(pos, ref, alt)] = row

    s6_map: dict[tuple[int, str, str], dict[str, Any]] = {}
    with (tab / "TableS6_External_Experimental_RNA_CrossModel_v4_16.csv").open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            pos, ref, alt = int(row["GRCh38_Pos"]), row["Ref"].upper(), row["Alt"].upper()
            _reg_ref(pos, ref)
            s6_map[(pos, ref, alt)] = row

    s9_map: dict[tuple[int, str, str], dict[str, Any]] = {}
    s9_path = tab / "TableS9_DeepIntronic_ClinVar_and_Candidates_v4_16.csv"
    if s9_path.exists():
        with s9_path.open("r", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                pos_s = (row.get("GRCh38_Pos") or "").strip()
                ref_s = (row.get("Ref") or "").strip().upper()
                alt_s = (row.get("Alt") or "").strip().upper()
                if pos_s.isdigit() and ref_s and alt_s:
                    _reg_ref(int(pos_s), ref_s)
                    s9_map[(int(pos_s), ref_s, alt_s)] = row
                elif row.get("GRCh38_Variant"):
                    parsed = _parse_grch38_variant(row["GRCh38_Variant"])
                    if parsed:
                        _reg_ref(parsed[0], parsed[1])
                        s9_map[parsed] = row

    return {
        "pos_to_ref": pos_to_ref,
        "cds": cds_map,
        "pdb_ddgs": pdb_ddgs,
        "high_splice": hs_map,
        "gnomad": gnomad_map,
        "splice_cache": sp_map,
        "splice_license_notice": sp_notice,
        "table_s2": s2_map,
        "table_s6": s6_map,
        "table_s9": s9_map,
    }


def masked_reason(pos: int) -> str | None:
    for span, desc in CONSTRUCT_MASKED_RESIDUES.items():
        if pos in span:
            return desc
    return None


def _clean_str(val: Any) -> str | None:
    if val is None:
        return None
    s = str(val).strip()
    if s in ("", "NA", "nan", "None", "none"):
        return None
    return s


def triage_one(query: str, res: dict[str, Any]) -> dict[str, Any]:
    chrom, pos, ref, alt = parse_query(query)
    if chrom != "chrX" or not (31097677 <= pos <= 33339609):
        return {"query": query, "status": "OUT_OF_DMD_LOCUS_SCOPE", "routing": "ABSTAIN_OUTSIDE_DMD_LOCUS"}
    if ref == "INDEL" and alt == "NON_SNV":
        return {"query": query, "status": "NON_SNV_INDEL_OR_SV", "routing": "ABSTAIN_NON_SNV_SCOPE"}
    def valid_allele(s: str) -> bool:
        return bool(s) and (s == "-" or all(ch in "ACGT" for ch in s))
    if not valid_allele(ref) or not valid_allele(alt):
        return {
            "query": f"{chrom}:{pos}:{ref}:{alt}",
            "status": "INVALID_NUCLEOTIDE_INPUT",
            "routing": "ABSTAIN_INVALID_INPUT",
            "message": f"Invalid nucleotide allele(s) supplied (REF={ref!r}, ALT={alt!r}); expected A/C/G/T (or '-' for indel abstention).",
        }
    if ref != "-" and ref == alt:
        return {
            "query": f"{chrom}:{pos}:{ref}:{alt}",
            "status": "INVALID_REF_EQUALS_ALT",
            "routing": "ABSTAIN_REF_EQUALS_ALT",
            "message": f"Invalid variant input: REF and ALT alleles are identical ({ref} == {alt}). Evaluation halted.",
        }
    if len(ref) != 1 or len(alt) != 1 or ref == "-" or alt == "-":
        return {"query": query, "status": "NON_SNV_INDEL_OR_SV", "routing": "ABSTAIN_NON_SNV_SCOPE"}

    # Pre-lookup GRCh38 reference-base consistency check across all indexed positions
    expected_ref = res["pos_to_ref"].get(pos)
    if expected_ref is not None and expected_ref != ref:
        return {
            "query": f"{chrom}:{pos}:{ref}:{alt}",
            "status": "GRCH38_REF_MISMATCH",
            "reference_check_status": "REF_MISMATCH_HALTED",
            "expected_grch38_ref": expected_ref,
            "supplied_ref": ref,
            "routing": "ABSTAIN_REF_MISMATCH",
            "message": f"GRCh38 reference mismatch at {chrom}:{pos}: expected {expected_ref}, received {ref}. Evaluation halted.",
        }
    ref_checked = expected_ref is not None
    reference_check_status = (
        "VERIFIED_AGAINST_INDEXED_GRCH38_REF"
        if ref_checked
        else "REFERENCE_NOT_CHECKED_OUTSIDE_INDEXED_POSITIONS"
    )

    key = (pos, ref, alt)
    cds = res["cds"].get(key)
    hs = res["high_splice"].get(key)
    gn = res["gnomad"].get(key)
    sp = res["splice_cache"].get(key)
    s2 = res["table_s2"].get(key)
    s6 = res["table_s6"].get(key)
    s9 = res["table_s9"].get(key)

    osai: float | None = None
    osai_radius: str
    if cds and cds.get("osai") is not None:
        osai = float(cds["osai"])
        osai_radius = "+/-500 bp (Exon+Flank50 pass)"
    elif s6 and _clean_str(s6.get("Atlas_OpenSpliceAI_maxDelta")):
        osai = float(s6["Atlas_OpenSpliceAI_maxDelta"])
        osai_radius = str(s6["OpenSpliceAI_Atlas_Search_Radius"])
    elif hs and hs.get("max_delta") is not None:
        osai = float(hs["max_delta"])
        osai_radius = "+/-500 bp (high-splice >=0.20 pass)"
    elif s9 and _clean_str(s9.get("OpenSpliceAI_maxDelta")):
        osai = float(s9["OpenSpliceAI_maxDelta"])
        osai_radius = _clean_str(s9.get("Scoring_Window_Source")) or "+/-500 bp (Table S9 non-coding entry)"
    else:
        osai = None
        osai_radius = "Not in compact 1.1 MB offline CLI bundle (<0.20 non-coding; query 44-shard atlas or web portal for exact OpenSpliceAI score and radius)"

    sai_m0 = None
    pan_m0 = None
    if sp:
        if isinstance(sp.get("sai_m0"), dict) and sp["sai_m0"].get("max_delta") is not None:
            sai_m0 = float(sp["sai_m0"]["max_delta"])
        elif sp.get("sai_m0_max") is not None:
            sai_m0 = float(sp["sai_m0_max"])
        if isinstance(sp.get("pan_m0"), dict) and sp["pan_m0"].get("max_abs_delta") is not None:
            pan_m0 = float(sp["pan_m0"]["max_abs_delta"])
        elif sp.get("pan_m0_max") is not None:
            pan_m0 = float(sp["pan_m0_max"])
    if sai_m0 is None and s6 and _clean_str(s6.get("Illumina_SpliceAI_m0_maxDelta_pm500")):
        sai_m0 = float(s6["Illumina_SpliceAI_m0_maxDelta_pm500"])
    if pan_m0 is None and s6 and _clean_str(s6.get("Pangolin_m0_maxAbsDelta_pm500")):
        pan_m0 = float(s6["Pangolin_m0_maxAbsDelta_pm500"])

    csq = str(cds.get("csq")) if cds and cds.get("csq") else None
    is_missense = csq == "missense"
    is_nonsense = csq in NONSENSE_CSQS
    is_stop_lost = csq == "stop_lost"
    is_start_lost = csq == "start_lost"

    # Stage 0 separated translational consequence screening cues (assign NO formal ACMG criterion)
    stage0_flag: str | None = None
    stage0_acmg_note: str | None = None
    if is_nonsense:
        stage0_flag = "nonsense_pvs1_candidate"
        stage0_acmg_note = (
            "Nonsense SNV candidate for PVS1 evaluation under Abou Tayoun et al. (2018); "
            "this screening flag assigns no formal ACMG/AMP criterion."
        )
    elif is_stop_lost:
        stage0_flag = "stop_lost_pm4_review"
        stage0_acmg_note = (
            "Stop-loss can cause C-terminal protein extension as opposed to truncation; "
            "evaluate under PM4 (Richards et al., 2015 Table 3), not PVS1. "
            "This screening flag assigns no formal ACMG/AMP criterion."
        )
    elif is_start_lost:
        stage0_flag = "start_lost_initiation_review"
        stage0_acmg_note = (
            "Start-loss requires evaluation of alternative in-frame translation initiation sites "
            "under Abou Tayoun et al. (2018) PVS1 decision tree. "
            "This screening flag assigns no formal ACMG/AMP criterion."
        )

    # Construct mask and Zn2+ cofactor checks apply exclusively to missense substitutions.
    # Empirical P75 percentiles are computed only on full benchmark templates; 1DXX carries only
    # 36 terminal edge SNVs (Exon 1 and Exon 8, domain-swap dimer) and is excluded from P75 ranking.
    STAGE2_ELIGIBLE_TEMPLATES = {"9D58", "8YT8", "3UUN"}
    TEMPLATE_RELIABILITY = {
        "9D58": "ELIGIBLE_ABD1_TEMPLATE_9D58",
        "8YT8": "ELIGIBLE_ZZ_TEMPLATE_8YT8_HOLO_INTERFACE_CAVEAT",
        "3UUN": "LIMITED_SINGLE_PLP_TEMPLATE_3UUN",
        "1EG4": "GATED_CHANCE_LEVEL_LOW_N_1EG4",
        "9EC1": "GATED_ZERO_PLP_TEMPLATE_9EC1",
        "1DXX": "EXPLORATORY_EDGE_DOMAIN_SWAP_1DXX",
    }
    m_reason = masked_reason(pos) if is_missense else None
    pdb = str(cds["pdb"]) if is_missense and cds and cds.get("pdb") else None
    ddg = float(cds["ddg"]) if is_missense and cds and cds.get("ddg") is not None else None
    template_reliability_tier = TEMPLATE_RELIABILITY.get(pdb) if pdb else None
    ddg_pct_exact: float | None = None
    ddg_pct: float | None = None
    if pdb and pdb != "1DXX" and ddg is not None and pdb in res["pdb_ddgs"]:
        vals = res["pdb_ddgs"][pdb]
        ddg_pct_exact = 100.0 * sum(v < ddg for v in vals) / len(vals)
        ddg_pct = round(ddg_pct_exact, 1)

    zn_lig = bool(cds.get("zn_lig")) if is_missense and cds else False
    if is_missense and cds and cds.get("prot") and not zn_lig:
        m_aa = re.search(r"p\.[A-Z][a-z]{2}(\d+)", str(cds["prot"]))
        if m_aa and int(m_aa.group(1)) in ZN_LIGAND_POSITIONS and pdb == "8YT8":
            zn_lig = True

    if not cds:
        struct_status = "ABSTAIN_NON_CODING"
    elif not is_missense:
        struct_status = f"ABSTAIN_NON_MISSENSE ({csq})"
    elif m_reason:
        struct_status = f"ABSTAIN_CONSTRUCT_MASKED ({m_reason})"
    elif pdb == "1DXX" and ddg is not None:
        struct_status = f"1DXX:{ddg:+.2f} (exploratory; no P75)"
    elif pdb and ddg is not None and ddg_pct is not None:
        if pdb in STAGE2_ELIGIBLE_TEMPLATES:
            struct_status = f"{pdb}:{ddg:+.2f} (pct {ddg_pct:.1f})"
        else:
            struct_status = f"{pdb}:{ddg:+.2f} (pct {ddg_pct:.1f}; gated)"
    else:
        struct_status = "ABSTAIN_NO_EXPERIMENTAL_PDB"

    osai_hit = osai is not None and osai >= 0.20
    comp_hit = (sai_m0 is not None and sai_m0 >= 0.20) or (pan_m0 is not None and pan_m0 >= 0.20)
    models_evaluated: list[str] = []
    if osai is not None:
        models_evaluated.append("OpenSpliceAI_MANE_10kb")
    if sai_m0 is not None:
        models_evaluated.append("Illumina_SpliceAI_m0")
    if pan_m0 is not None:
        models_evaluated.append("Pangolin_m0")
    if sai_m0 is not None and pan_m0 is not None:
        cross_model_splicing_status = "CHECKED_3_MODELS" if osai is not None else "CHECKED_COMPARATORS_ONLY"
        comparator_cache_note = (
            "All three splicing models evaluated from bundled offline data (OpenSpliceAI MANE-10kb plus cached "
            "Illumina SpliceAI m0 and Pangolin m0 at +/-500 bp anchored to NM_004006.3 / ENST00000357033.9)."
        )
    elif sai_m0 is not None or pan_m0 is not None:
        cross_model_splicing_status = "PARTIAL_COMPARATORS_CHECKED"
        comparator_cache_note = (
            "Only one offline comparator score is present in the 236-variant cache; verify missing model externally "
            "(unmasked mode m0, +/-500 bp, GRCh38 NM_004006.3 / ENST00000357033.9)."
        )
    else:
        cross_model_splicing_status = "NOT_CHECKED_OFFLINE_CACHE_ABSENT"
        comparator_cache_note = (
            "Illumina SpliceAI and Pangolin scores are NOT present in the offline 236-variant cache "
            "(223/33,174 coding SNVs [0.67%] plus 13 Waldrop intronic variants). For clinical or functional follow-up, "
            "query Illumina SpliceAI (m0, +/-500 bp) and Pangolin (m0, +/-500 bp) externally anchored to GRCh38 "
            "NM_004006.3 / ENST00000357033.9 (e.g., Broad SpliceAI-Lookup or local SpliceAI/Pangolin)."
        )

    # Routing uses exact UNROUNDED ddg_pct_exact >= 75.0 only on Stage-2-eligible templates
    # (9D58, 8YT8, 3UUN); 1EG4 (chance-level 0.481, n=3 LOVD-only), 9EC1 (0 P/LP), and 1DXX
    # (36 edge SNVs on domain-swap dimer) route to Stage 3 sequence-prior review.
    concurrent_splicing_flag = bool((is_nonsense or is_stop_lost or is_start_lost) and (osai_hit or comp_hit))
    concurrent_splicing_note: str | None = None
    if concurrent_splicing_flag:
        if is_nonsense:
            concurrent_splicing_note = (
                "CONCURRENT_SPLICING_SIGNAL_CHECK_INFRAME_SKIPPING: nonsense SNV also triggers a splicing score >= 0.20 "
                f"(OpenSpliceAI={osai}, SpliceAI m0={sai_m0}, Pangolin m0={pan_m0}); evaluate possible in-frame exon-skipping "
                "rescue and PVS1 weight attenuation (Abou Tayoun et al. 2018)."
            )
        else:
            concurrent_splicing_note = (
                f"CONCURRENT_SPLICING_SIGNAL_REVIEW: {csq} SNV also triggers a splicing score >= 0.20 "
                f"(OpenSpliceAI={osai}, SpliceAI m0={sai_m0}, Pangolin m0={pan_m0}); evaluate concurrent transcript-splicing "
                "alteration alongside translational consequence review."
            )

    if is_nonsense:
        routing = "STAGE0_NONSENSE_PVS1_CANDIDATE"
        decision_basis = "Stage 0 nonsense consequence routed to PVS1 candidate review (assigns no formal ACMG/AMP criterion)."
        if concurrent_splicing_note:
            decision_basis += " " + concurrent_splicing_note
    elif is_stop_lost:
        routing = "STAGE0_STOP_LOST_PM4_REVIEW"
        decision_basis = "Stage 0 stop_lost consequence routed to protein-extension PM4 review (Richards et al. 2015; assigns no formal ACMG/AMP criterion)."
        if concurrent_splicing_note:
            decision_basis += " " + concurrent_splicing_note
    elif is_start_lost:
        routing = "STAGE0_START_LOST_INITIATION_REVIEW"
        decision_basis = "Stage 0 start_lost consequence routed to alternative translation-initiation review (Abou Tayoun et al. 2018; assigns no formal ACMG/AMP criterion)."
        if concurrent_splicing_note:
            decision_basis += " " + concurrent_splicing_note
    elif osai_hit:
        routing = "STAGE1_SPLICING_PRIORITY"
        decision_basis = f"Stage 1 OpenSpliceAI MANE-10kb score ({osai:.4f}) meets working threshold >= 0.20."
    elif comp_hit:
        routing = "STAGE1_CROSS_MODEL_SPLICING_DISCORDANCE"
        decision_basis = (
            f"Stage 1 cross-model splicing discordance: OpenSpliceAI ({osai if osai is not None else 'NA'}) < 0.20 "
            f"while cached comparator meets >= 0.20 (SpliceAI m0={sai_m0}, Pangolin m0={pan_m0})."
        )
    elif m_reason:
        routing = "STAGE2_STRUCTURAL_ABSTENTION"
        decision_basis = f"Stage 2 structural abstention at construct-masked residue ({m_reason})."
    elif zn_lig:
        routing = "STAGE2_ZN2_COFACTOR_LOSS_MECHANISM"
        decision_basis = "Stage 2 categorical ZZ-domain Zn2+-coordinating cysteine substitution on 8YT8."
    elif is_missense and pdb in STAGE2_ELIGIBLE_TEMPLATES and ddg_pct_exact is not None and ddg_pct_exact >= 75.0:
        routing = "STAGE2_PROTEIN_DESTABILIZATION_PRIORITY"
        decision_basis = (
            f"Stage 2 unrounded apo ThermoMPNN percentile ({ddg_pct_exact:.5f}%, display {ddg_pct:.1f}%) on {pdb} "
            "meets operational P75 working threshold (>= 75.0%)."
        )
        if pdb == "3UUN":
            decision_basis += " Note: 3UUN benchmark evidence rests on a single benchmark-positive allele (n = 1)."
    elif is_missense:
        routing = "STAGE3_SEQUENCE_PRIOR_REVIEW"
        if pdb == "1DXX" and ddg is not None:
            decision_basis = (
                f"Stage 3 sequence-prior review: 1DXX (ddG={ddg:+.3f} kcal/mol) is a domain-swap dimer covering only "
                "36 terminal edge SNVs in the atlas and is excluded from Stage-2 P75 prioritization."
            )
        elif pdb and pdb not in STAGE2_ELIGIBLE_TEMPLATES and ddg_pct_exact is not None:
            decision_basis = (
                f"Stage 3 sequence-prior review: {pdb} (unrounded apo ThermoMPNN percentile {ddg_pct_exact:.5f}%, "
                f"display {ddg_pct:.1f}%) is gated out of Stage-2 destabilization priority ({template_reliability_tier}); "
                "rely on canonical sequence priors and domain context."
            )
        elif ddg_pct_exact is not None and pdb:
            decision_basis = (
                f"Stage 3 sequence-prior review: unrounded apo ThermoMPNN percentile ({ddg_pct_exact:.5f}%, display {ddg_pct:.1f}%) "
                f"on {pdb} falls below operational P75 working threshold (< 75.0%)."
            )
        else:
            decision_basis = "Stage 3 sequence-prior review: missense SNV outside experimental PDB coverage with splicing < 0.20."
    else:
        routing = "STAGE4_LOW_SIGNAL_OR_NONCODING_ABSTENTION"
        decision_basis = (
            "Stage 4 low-signal or non-coding abstention: no Stage 0/1 trigger observed in bundled offline datasets."
        )

    # gnomAD v4.1 resolution across BOTH coding overlay AND non-coding high-splice (>=0.20) atlas overlay
    gnomad_af: float | None = None
    gnomad_hemi: int | None = None
    gnomad_source: str
    if gn and _clean_float(gn.get("gnomad_af")) is not None:
        gnomad_af = _clean_float(gn.get("gnomad_af"))
        gnomad_hemi = _clean_int(gn.get("gnomad_hemi"))
        gnomad_source = "gnomAD v4.1 joint coding overlay (gnomad_v4_1_dmd_cds_overlay_v4_16_CC0.tsv.gz; CC0 1.0)"
    elif hs and _clean_float(hs.get("gnomad_af")) is not None:
        gnomad_af = _clean_float(hs.get("gnomad_af"))
        gnomad_hemi = _clean_int(hs.get("gnomad_hemi"))
        gnomad_source = "gnomAD v4.1 joint high-splice >=0.20 atlas overlay (high_splice_ge0p20_v4_16_CC_BY_NC.json.gz; CC0 1.0 primary AF/XY)"
    elif s9 and _clean_float(s9.get("gnomAD_v4_1_Joint_AF")) is not None:
        gnomad_af = _clean_float(s9.get("gnomAD_v4_1_Joint_AF"))
        gnomad_hemi = _clean_int(s9.get("gnomAD_v4_1_XY_Allele_Count"))
        gnomad_source = "gnomAD v4.1 joint Table S9 curated overlay (CC0 1.0)"
    elif cds:
        gnomad_source = "Not observed in bundled gnomAD v4.1 coding overlay (local site coverage not queried; not a measured zero)"
    elif hs:
        gnomad_source = "Not observed in bundled gnomAD v4.1 high-splice >=0.20 overlay (local site coverage not queried; not a measured zero)"
    else:
        gnomad_source = "No allele-level gnomAD v4.1 overlay bundled for this <0.20 non-coding variant (not a measured zero)"

    def _clean_clnsig(v: Any) -> str | None:
        s = _clean_str(v)
        if not s or s.startswith("Not_in_ClinVar"):
            return None
        return s

    clinvar_val = (
        _clean_clnsig(s2.get("clinvar_raw") if s2 else None)
        or _clean_clnsig(cds.get("clnsig") if cds else None)
        or _clean_clnsig(hs.get("clnsig") if hs else None)
        or _clean_clnsig(s6.get("ClinVar_2026_11_22_Snapshot") if s6 else None)
        or _clean_clnsig(s9.get("ClinVar_Significance") if s9 else None)
    )
    clinvar_id = _clean_str(s9.get("ClinVar_ID") if s9 else None)
    if clinvar_id and clinvar_id.endswith(".0"):
        clinvar_id = clinvar_id[:-2]

    s9_cdna = _extract_cdna_from_note(s9.get("Biological_and_Audit_Note") if s9 else None)
    s9_intron = _clean_str(s9.get("Intron") if s9 else None)
    hgvs = (
        _clean_str(cds.get("prot") if cds else None)
        or _clean_str(s6.get("cDNA_HGVS_NM004006_3") if s6 else None)
        or (f"{s9_cdna} ({s9_intron})" if s9_cdna and s9_intron else s9_cdna)
        or s9_intron
        or _clean_str(cds.get("cdna") if cds else None)
        or f"{chrom}:{pos}:{ref}>{alt}"
    )
    cdna_val = (
        _clean_str(cds.get("cdna") if cds else None)
        or _clean_str(s6.get("cDNA_HGVS_NM004006_3") if s6 else None)
        or s9_cdna
        or None
    )
    n_indexed_pos = len(res["pos_to_ref"])
    data_available: list[str] = [
        "GRCh38 REF verified against indexed positions" if ref_checked else f"GRCh38 reference not checked (outside {n_indexed_pos:,} indexed offline positions)",
    ]
    if osai is not None:
        data_available.append(f"OpenSpliceAI MANE-10kb ({osai:.4f}; {osai_radius})")
    else:
        data_available.append("OpenSpliceAI absent from compact CLI bundle (<0.20 non-coding; use 44-shard atlas or web portal)")
    if sai_m0 is not None or pan_m0 is not None:
        data_available.append(f"Offline comparator splicing cache present (SpliceAI m0={sai_m0}, Pangolin m0={pan_m0})")
    else:
        data_available.append("Offline SpliceAI/Pangolin comparator cache absent for this variant")
    if pdb and ddg is not None and ddg_pct_exact is not None:
        data_available.append(f"Experimental PDB 3D stability ({pdb}, ddG={ddg:+.3f} kcal/mol, exact pct={ddg_pct_exact:.5f}%)")
    if cds:
        data_available.append("Coding sequence priors (AlphaMissense ENST00000357033 / ESM1b P11532) & gnomAD coding overlay")
    if gnomad_af is not None:
        data_available.append(f"gnomAD v4.1 matched allele (AF={gnomad_af:.3e}, XY={gnomad_hemi})")
    if clinvar_val is not None:
        data_available.append(f"ClinVar snapshot ({clinvar_val}" + (f"; ID {clinvar_id})" if clinvar_id else ")"))

    open_checks: list[str] = []
    if not ref_checked:
        open_checks.append(
            "Reference not checked: verify GRCh38 plus-strand reference base at this coordinate against UCSC hg38 or the 44-shard web portal."
        )
    if osai is None:
        open_checks.append(
            "Exact OpenSpliceAI score and search radius for this <0.20 non-coding site require querying the 44-shard web portal or UCSC Track Hub."
        )
    if cross_model_splicing_status != "CHECKED_3_MODELS":
        open_checks.append(
            "Cross-model splicing check open: query Illumina SpliceAI (m0, +/-500 bp) and Pangolin (m0, +/-500 bp) externally on GRCh38 NM_004006.3 / ENST00000357033.9."
        )
    if gnomad_af is None:
        open_checks.append(
            "gnomAD v4.1 allele absence is unverified for local site coverage (not a measured zero); check gnomAD v4.1 read depth before evaluating PM2."
        )
    if is_missense and not pdb and not m_reason:
        open_checks.append("No experimental PDB template covers this residue; 3D folding stability not evaluated.")
    if is_missense and pdb and pdb not in STAGE2_ELIGIBLE_TEMPLATES:
        open_checks.append(
            f"Template {pdb} is gated out of Stage-2 destabilization priority ({template_reliability_tier}); rely on canonical sequence priors and clinical context."
        )
    if concurrent_splicing_note:
        open_checks.append(concurrent_splicing_note)
    if not open_checks:
        open_checks.append("Clinical ACMG/AMP classification still requires segregation, phenotype correlation, and RNA or protein confirmation where indicated.")

    return {
        "query": f"{chrom}:{pos}:{ref}:{alt}",
        "hgvs": hgvs,
        "cdna": cdna_val,
        "reference_check_status": reference_check_status,
        "consequence": csq if csq else "non_coding_intronic_or_flank",
        "truncating_pvs1_flag": is_nonsense,
        "concurrent_splicing_flag": concurrent_splicing_flag,
        "concurrent_splicing_note": concurrent_splicing_note,
        "stage0_consequence_flag": stage0_flag,
        "stage0_acmg_note": stage0_acmg_note,
        "stage1_splicing": {
            "openspliceai_mane10kb": osai,
            "openspliceai_search_radius": osai_radius,
            "illumina_spliceai_m0_pm500_cached_nc": sai_m0,
            "pangolin_m0_pm500_cached": pan_m0,
            "models_evaluated": models_evaluated,
            "cross_model_splicing_status": cross_model_splicing_status,
            "comparator_cache_note": comparator_cache_note,
            "cache_license_notice": res["splice_license_notice"],
        },
        "stage2_structure_3d": {
            "status": struct_status,
            "pdb_template": pdb,
            "template_reliability_tier": template_reliability_tier,
            "apo_thermompnn_ddg_kcal_mol": ddg,
            "template_strict_lt_percentile": ddg_pct,
            "template_strict_lt_percentile_exact": round(ddg_pct_exact, 5) if ddg_pct_exact is not None else None,
            "working_threshold_p75": 75.0,
            "zz_zn2_ligand_site": zn_lig,
        },
        "stage3_priors_and_accessions": {
            "esm1b_p11532_llr": cds.get("esm1b_llr") if cds else None,
            "alphamissense_enst00000357033": cds.get("am") if cds else None,
            "gnomad_v4_1_af": gnomad_af,
            "gnomad_v4_1_xy_hemi": gnomad_hemi,
            "gnomad_v4_1_source": gnomad_source,
            "clinvar_2026_11_22": clinvar_val,
            "clinvar_id": clinvar_id,
            "lovd_dbid_pointer": _clean_str(s2.get("LOVD_DBID") if s2 else None),
        },
        "triage_transparency": {
            "data_available": data_available,
            "decision_basis": decision_basis,
            "open_checks": open_checks,
        },
        "routing": routing,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Offline mechanism-based DMD variant triage CLI (v4.16, MIT License).")
    ap.add_argument("variants", nargs="*", help="GRCh38 variants as chrX:pos:ref:alt, chrX-pos-ref-alt, or chrX:g.posRef>Alt")
    ap.add_argument("--demo", action="store_true", help="Run the 6 canonical DMD triage demo cases")
    ap.add_argument("--table", action="store_true", help="Print compact summary table instead of full JSON")
    args = ap.parse_args()

    if not args.demo and not args.variants:
        ap.error("Provide one or more chrX:pos:ref:alt variants, or pass --demo.")

    pub = resolve_pub_root()
    res = load_resources(pub)
    items = DEMO_CASES if args.demo else [(v, v) for v in args.variants]
    out_rows = [(lbl, triage_one(q, res)) for lbl, q in items]

    if args.table:
        print(SPLICE_CACHE_NOTICE)
        print(f"{'Label/Query':36s} | {'HGVS':20s} | {'RefChk':9s} | {'OSAI':6s} | {'SpliceChk':12s} | {'3D Status/ddG':34s} | Routing")
        print("-" * 170)
        for lbl, rec in out_rows:
            s1 = rec.get("stage1_splicing", {})
            s2 = rec.get("stage2_structure_3d", {})
            ref_st = rec.get("reference_check_status", "NA")
            ref_short = "VERIFIED" if ref_st == "VERIFIED_AGAINST_INDEXED_GRCH38_REF" else ("UNCHECKED" if "NOT_CHECKED" in ref_st else ref_st[:9])
            os_s = f"{s1['openspliceai_mane10kb']:.3f}" if s1.get("openspliceai_mane10kb") is not None else "NA"
            sp_st = s1.get("cross_model_splicing_status", "NA")
            sp_short = "3-MODEL" if sp_st == "CHECKED_3_MODELS" else ("NO-CACHE" if "ABSENT" in sp_st else sp_st[:12])
            st_s = str(s2.get("status", rec.get("status", "NA")))[:34]
            print(f"{lbl:36s} | {str(rec.get('hgvs', 'NA'))[:20]:20s} | {ref_short:9s} | {os_s:6s} | {sp_short:12s} | {st_s:34s} | {rec['routing']}")
    else:
        print(json.dumps([r for _, r in out_rows] if len(out_rows) > 1 else out_rows[0][1], indent=2))


if __name__ == "__main__":
    main()
