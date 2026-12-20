"""Canonical Zero-Blinding-Leakage Sequence, Exon, Domain, Hinge, and Repeat Map for DMD (Dp427m).

Anchored strictly on:
- GRCh38 DMD (ENSG00000198947.19, chrX:31097677-33339609, strand -1)
- MANE Select NM_004006.3 / ENST00000357033.9 (79 exons, 11,058 nt CDS)
- NP_003997.2 / UniProt P11532 (3,685 AA)
- Winder et al. 1995 / Nicolas et al. 2012 (eDystrophin S4.pdf) 24 spectrin-like repeat & 4 hinge boundaries

Used as the SINGLE SOURCE OF TRUTH across Phase 1C denominator tables, Track 1 (3D construct generation),
and Track 2 (Modell A & B sequence features) so that no coverage or hinge contradiction can ever arise.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

EXONS_CSV = Path(str(Path(__import__("os").environ.get("DMD_PROJECT_ROOT", str(Path(__file__).resolve().parents[1])))) + "/tables/DMD_Canonical_79Exons_78Introns_SpliceAI2_Windows.csv")

# Verified 1-based AA coordinates of all 24 spectrin-like repeats on human Dp427m (NP_003997.2 / P11532)
SPECTRIN_REPEATS_DP427M: list[tuple[str, int, int]] = [
    ("R1", 337, 446),
    ("R2", 447, 557),
    ("R3", 558, 668),
    ("R4", 718, 828),
    ("R5", 829, 937),
    ("R6", 938, 1046),
    ("R7", 1047, 1155),
    ("R8", 1156, 1264),
    ("R9", 1265, 1368),
    ("R10", 1369, 1460),
    ("R11", 1461, 1569),
    ("R12", 1570, 1677),
    ("R13", 1678, 1781),
    ("R14", 1782, 1875),
    ("R15", 1876, 1973),
    ("R16", 1992, 2102),
    ("R17", 2103, 2209),
    ("R18", 2210, 2319),
    ("R19", 2325, 2427),
    ("R20", 2469, 2578),
    ("R21", 2579, 2687),
    ("R22", 2688, 2803),
    ("R23", 2804, 2932),
    ("R24", 2933, 3040),
]

HINGES_DP427M: list[tuple[str, int, int]] = [
    ("Hinge_1", 247, 336),
    ("Hinge_2", 669, 717),
    ("Hinge_3", 2428, 2468),
    ("Hinge_4", 3041, 3054),
]

NON_OVERLAPPING_DOMAIN_MAP: list[tuple[int, int, str, str]] = [
    (1, 1, "N_Met1", "Terminal_Init"),
    (2, 246, "ABD1_CH1_CH2", "Globular_M_ABD1"),
    (247, 336, "Hinge_1", "Disordered_Hinge"),
    (337, 446, "R1", "Spectrin_Repeat_CoiledCoil"),
    (447, 557, "R2", "Spectrin_Repeat_CoiledCoil"),
    (558, 668, "R3", "Spectrin_Repeat_CoiledCoil"),
    (669, 717, "Hinge_2", "Disordered_Hinge"),
    (718, 828, "R4", "Spectrin_Repeat_CoiledCoil"),
    (829, 937, "R5", "Spectrin_Repeat_CoiledCoil"),
    (938, 1046, "R6", "Spectrin_Repeat_CoiledCoil"),
    (1047, 1155, "R7", "Spectrin_Repeat_CoiledCoil"),
    (1156, 1264, "R8", "Spectrin_Repeat_CoiledCoil"),
    (1265, 1368, "R9", "Spectrin_Repeat_CoiledCoil"),
    (1369, 1460, "R10", "Spectrin_Repeat_CoiledCoil"),
    (1461, 1569, "R11", "Spectrin_Repeat_CoiledCoil"),
    (1570, 1677, "R12", "Spectrin_Repeat_CoiledCoil"),
    (1678, 1781, "R13", "Spectrin_Repeat_CoiledCoil"),
    (1782, 1875, "R14", "Spectrin_Repeat_CoiledCoil"),
    (1876, 1973, "R15", "Spectrin_Repeat_CoiledCoil"),
    (1974, 1991, "InterRepeat_Loop_1974_1991", "NonHelical_Insertion"),
    (1992, 2102, "R16", "Spectrin_Repeat_CoiledCoil"),
    (2103, 2209, "R17", "Spectrin_Repeat_CoiledCoil"),
    (2210, 2319, "R18", "Spectrin_Repeat_CoiledCoil"),
    (2320, 2324, "InterRepeat_Loop_2320_2324", "NonHelical_Insertion"),
    (2325, 2427, "R19", "Spectrin_Repeat_CoiledCoil"),
    (2428, 2468, "Hinge_3", "Disordered_Hinge"),
    (2469, 2578, "R20", "Spectrin_Repeat_CoiledCoil"),
    (2579, 2687, "R21", "Spectrin_Repeat_CoiledCoil"),
    (2688, 2803, "R22", "Spectrin_Repeat_CoiledCoil"),
    (2804, 2932, "R23", "Spectrin_Repeat_CoiledCoil"),
    (2933, 3040, "R24", "Spectrin_Repeat_CoiledCoil"),
    (3041, 3054, "Hinge_4_ProRich_Linker", "Disordered_Hinge"),
    (3055, 3364, "CRD_WW_EF1_EF2_ZZ", "Globular_M_CRD_DGC"),
    (3365, 3685, "CT_Syntrophin_Dystrobrevin_Tail", "CT_Domain_Outside_4Modules"),
]

REPEAT_INDEX: dict[str, tuple[int, int, int]] = {
    name: (idx, s, e) for idx, (name, s, e) in enumerate(SPECTRIN_REPEATS_DP427M)
}


def load_canonical_exons(csv_path: Path = EXONS_CSV) -> dict[int, dict[str, Any]]:
    exons: dict[int, dict[str, Any]] = {}
    with csv_path.open(encoding="utf-8") as f:
        for r in csv.DictReader(f):
            ex = int(r["exon_number"])
            exons[ex] = {
                "exon": ex,
                "ensembl_exon_id": r["ensembl_exon_id"],
                "grch38_start": int(r["grch38_start"]),
                "grch38_end": int(r["grch38_end"]),
                "cds_start": int(r["cds_start_1based"]),
                "cds_end": int(r["cds_end_1based"]),
                "cds_len": int(r["cds_length_nt"]),
                "start_phase": int(r["start_phase"]),
                "end_phase": int(r["end_phase"]),
                "aa_start": int(r["aa_start_dp427m"]),
                "aa_end": int(r["aa_end_dp427m"]),
                "downstream_intron_bp": int(r["downstream_intron_bp"]) if r["downstream_intron_bp"] else None,
                "spliceai2_both_ends_in_65536bp_output": r["spliceai2_both_ends_in_65536bp_output"] == "True",
                "spliceai2_both_ends_in_196608bp_input": r["spliceai2_both_ends_in_196608bp_input"] == "True",
            }
    return exons


def lookup_aa_region(aa_pos: int) -> tuple[str, str]:
    for s, e, name, kind in NON_OVERLAPPING_DOMAIN_MAP:
        if s <= aa_pos <= e:
            return name, kind
    return "Unknown", "Unknown"


def classify_canonical_dna_deletion(
    ex_start: int,
    ex_end: int,
    exons: dict[int, dict[str, Any]],
) -> dict[str, Any]:
    """Deterministic classification of an internal exon deletion delEx(ex_start..ex_end).

    EXPLICIT RULE (resolved cleanly per Phase-1C Gate review):
    1. `canonical_dna_model_c_eligible` is determined SOLELY by the retained junction flanks:
       last retained amino acid of Exon (ex_start - 1) and first retained amino acid of Exon (ex_end + 1).
       Both flanks in Spectrin_Repeat_CoiledCoil (R1..R24) => Eligible_M_SR_Junctions_Pure_CoiledCoil (True).
    2. `deleted_internal_hinges` is reported in a SEPARATE column (e.g. delEx50-51 and delEx34-51 have
       retained flanks R19|R20 and R11|R20 => Eligible=True, AND Hinge_3_completely_deleted_within_span).
    3. `construct_window_left_aa` / `construct_window_right_aa` define the exact ±1 flanking spectrin repeat
       3D modeling construct bounds on NP_003997.2 for Track 1 (blinded to all outcomes).
    """
    del_nt = sum(exons[e]["cds_len"] for e in range(ex_start, ex_end + 1))
    is_internal = 1 < ex_start <= ex_end < 79
    is_dna_inframe = is_internal and (del_nt % 3 == 0)

    if not is_internal:
        return {
            "deleted_cds_nt": del_nt,
            "is_dna_inframe_nm004006_3": False,
            "aa_left_retained": None,
            "aa_right_retained": None,
            "left_structural_region": "Terminal_Deletion",
            "right_structural_region": "Terminal_Deletion",
            "canonical_dna_model_c_eligible": False,
            "canonical_dna_any_4module_eligible": False,
            "canonical_dna_model_window_class": "Excluded_Terminal_No_Internal_Fusion",
            "deleted_internal_hinges": "Not_Applicable_Terminal",
            "deleted_hinge_count": 0,
            "loses_hinge_3_within_span": False,
            "loses_r16_17_nnos": False,
            "affects_abd1": ex_start <= 8,
            "affects_crd_dgc": ex_end >= 62,
            "affects_dp140_5utr_ex45_50": not (ex_end < 45 or ex_start > 50),
            "affects_dp140_cds_from_ex51": ex_end >= 51,
            "edystrophin_rod_ex10_61_scope": False,
            "hybrid_repeat_length_aa": None,
            "hybrid_repeat_phase_class_1d": "Not_Applicable",
            "track1_construct_left_aa_start": None,
            "track1_construct_left_aa_end": None,
            "track1_construct_right_aa_start": None,
            "track1_construct_right_aa_end": None,
        }

    aa_left = exons[ex_start - 1]["aa_end"]
    aa_right = exons[ex_end + 1]["aa_start"]
    del_aa_start = aa_left + 1
    del_aa_end = aa_right - 1
    reg_l, kind_l = lookup_aa_region(aa_left)
    reg_r, kind_r = lookup_aa_region(aa_right)

    # Separate tracking of hinges lost WITHIN the deleted span (strictly distinct from flank eligibility!)
    hinge_tags: list[str] = []
    loses_h3 = False
    for hname, hs, he in HINGES_DP427M:
        ov_s = max(del_aa_start, hs)
        ov_e = min(del_aa_end, he)
        if ov_s <= ov_e:
            if ov_s == hs and ov_e == he:
                hinge_tags.append(f"{hname}_completely_deleted_within_span")
            else:
                hinge_tags.append(f"{hname}_partially_deleted_within_span")
            if hname == "Hinge_3":
                loses_h3 = True
    deleted_hinges_str = "; ".join(hinge_tags) if hinge_tags else "None"

    # Strict flank-based eligibility rule
    hybrid_len = None
    hybrid_phase_1d = "Not_SR_to_SR"
    c_l_s = c_l_e = c_r_s = c_r_e = None

    if kind_l == "Spectrin_Repeat_CoiledCoil" and kind_r == "Spectrin_Repeat_CoiledCoil":
        win_class = "Eligible_M_SR_Junctions_Pure_CoiledCoil"
        strict_sr = True
        any_4mod = True
        idx_l, ls, le = REPEAT_INDEX[reg_l]
        idx_r, rs, re_ = REPEAT_INDEX[reg_r]
        # Length of the newly formed chimeric repeat from start of left repeat to aa_left + aa_right to end of right repeat
        n_frag_l = aa_left - ls + 1
        n_frag_r = re_ - aa_right + 1
        hybrid_len = n_frag_l + n_frag_r
        # Canonical spectrin repeat length is ~109 AA (range 92-129); Nicolas 2012 distinguishes in-phase hybrid (~95-120 AA, |Δmod7|<=1) vs fractional/shortened/elongated
        if abs(hybrid_len - 109) <= 15:
            hybrid_phase_1d = "Hybrid_Repeat_Length_InRange_94_124AA"
        elif hybrid_len < 94:
            hybrid_phase_1d = "Fractional_Shortened_Repeat_lt94AA"
        else:
            hybrid_phase_1d = "Elongated_or_Double_Fragment_Repeat_gt124AA"

        # Exact ±1 flanking spectrin repeat bounds for symmetric 3D local construct in Track 1
        # Keep 1 intact N-terminal flanking repeat (or start of R1 if reg_l==R1) and 1 intact C-terminal flanking repeat (or end of R24)
        c_l_s = SPECTRIN_REPEATS_DP427M[max(0, idx_l - 1)][1]
        c_l_e = aa_left
        c_r_s = aa_right
        c_r_e = SPECTRIN_REPEATS_DP427M[min(len(SPECTRIN_REPEATS_DP427M) - 1, idx_r + 1)][2]
    elif kind_l == "Globular_M_ABD1" and kind_r == "Globular_M_ABD1":
        win_class = "Conditional_Intra_M_ABD1_Globular_Deletion"
        strict_sr = False
        any_4mod = True
    elif kind_l == "Globular_M_CRD_DGC" and kind_r == "Globular_M_CRD_DGC":
        win_class = "Conditional_Intra_M_CRD_DGC_Globular_Deletion"
        strict_sr = False
        any_4mod = True
    elif "Disordered_Hinge" in (kind_l, kind_r) or "NonHelical_Insertion" in (kind_l, kind_r):
        win_class = "Excluded_Disordered_Hinge_or_Loop_Flank"
        strict_sr = False
        any_4mod = False
    elif kind_l == "CT_Domain_Outside_4Modules" and kind_r == "CT_Domain_Outside_4Modules":
        win_class = "Excluded_CT_Tail_Outside_4Modules"
        strict_sr = False
        any_4mod = False
    else:
        win_class = "Excluded_Cross_SuperDomain_Chimera"
        strict_sr = False
        any_4mod = False

    return {
        "deleted_cds_nt": del_nt,
        "is_dna_inframe_nm004006_3": is_dna_inframe,
        "aa_left_retained": aa_left,
        "aa_right_retained": aa_right,
        "left_structural_region": reg_l,
        "right_structural_region": reg_r,
        "canonical_dna_model_c_eligible": strict_sr,
        "canonical_dna_any_4module_eligible": any_4mod,
        "canonical_dna_model_window_class": win_class,
        "deleted_internal_hinges": deleted_hinges_str,
        "deleted_hinge_count": len(hinge_tags),
        "loses_hinge_3_within_span": loses_h3,
        "loses_r16_17_nnos": (del_aa_start <= 2208 and del_aa_end >= 1992),
        "affects_abd1": (del_aa_start <= 246 and del_aa_end >= 2),
        "affects_crd_dgc": (del_aa_start <= 3364 and del_aa_end >= 3046),
        "affects_dp140_5utr_ex45_50": not (ex_end < 45 or ex_start > 50),
        "affects_dp140_cds_from_ex51": ex_end >= 51,
        "edystrophin_rod_ex10_61_scope": (10 <= ex_start and ex_end <= 61),
        "hybrid_repeat_length_aa": hybrid_len,
        "hybrid_repeat_phase_class_1d": hybrid_phase_1d,
        "track1_construct_left_aa_start": c_l_s,
        "track1_construct_left_aa_end": c_l_e,
        "track1_construct_right_aa_start": c_r_s,
        "track1_construct_right_aa_end": c_r_e,
    }


if __name__ == "__main__":
    exons = load_canonical_exons()
    for e1, e2 in [(50, 51), (34, 51), (48, 50), (45, 47), (45, 55), (14, 53), (3, 9), (51, 52)]:
        res = classify_canonical_dna_deletion(e1, e2, exons)
        print(
            f"delEx{e1}-{e2:2d}: flanks={res['left_structural_region']}|{res['right_structural_region']}, "
            f"eligible={res['canonical_dna_model_c_eligible']}, deleted_hinges={res['deleted_internal_hinges']}, "
            f"hybrid_len={res['hybrid_repeat_length_aa']}, win=({res['track1_construct_left_aa_start']}-{res['track1_construct_left_aa_end']} + {res['track1_construct_right_aa_start']}-{res['track1_construct_right_aa_end']})"
        )
