"""Track 2 (Blinded to ALL 3D coordinates and ALL clinical/WB outcomes):
Deterministic Modell A (clinical-genetic & eDystrophin) + Modell B (1D fusion junction sequence)
and SpliceAI2 window/breakpoint derivability annotator for DMD_Systematics_2026_DualTrack.

STRICT BLINDING GUARANTEE:
- Imports ZERO 3D structure coordinates, ZERO PDB/ColabFold/OpenMM/ThermoMPNN modules,
  and ZERO clinical phenotype or Western blot columns.
- Operates solely on canonical human Dp427m (NM_004006.3 / NP_003997.2 / P11532) coordinates and sequences.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__import__("os").environ.get("DMD_PROJECT_ROOT", str(Path(__file__).resolve().parents[1])))) + "/src/shared")
from dmd_canonical_domain_map import classify_canonical_dna_deletion, load_canonical_exons  # noqa: E402

# Kyte-Doolittle hydropathy scale (1982)
KD_SCALE: dict[str, float] = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5,
    "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7, "S": -0.8,
    "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
    "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

POS_AA = {"K", "R"}
NEG_AA = {"D", "E"}
HELIX_BREAKERS = {"P", "G"}

SPLICEAI2_INPUT_WINDOW_BP = 196_608
SPLICEAI2_OUTPUT_WINDOW_BP = 65_536


def _window_stats(seq: str) -> dict[str, float]:
    n = max(len(seq), 1)
    kd = sum(KD_SCALE.get(a, 0.0) for a in seq) / n
    charge = sum((1.0 if a in POS_AA else (-1.0 if a in NEG_AA else 0.0)) for a in seq)
    pg = sum(1 for a in seq if a in HELIX_BREAKERS) / n
    # Amphipathic alpha-helix hydrophobic moment (Eisenberg 1982, 100 deg per residue)
    s_sin = sum(KD_SCALE.get(a, 0.0) * math.sin(math.radians(100.0 * i)) for i, a in enumerate(seq))
    s_cos = sum(KD_SCALE.get(a, 0.0) * math.cos(math.radians(100.0 * i)) for i, a in enumerate(seq))
    mu_h = math.hypot(s_sin, s_cos) / n
    return {
        "kd_mean": round(kd, 4),
        "net_charge": round(charge, 2),
        "pro_gly_frac": round(pg, 4),
        "hydrophobic_moment_100deg": round(mu_h, 4),
    }


def compute_model_a_b_deletion_features(
    ex_start: int,
    ex_end: int,
    dp427m_seq: str,
    exons: dict[int, dict[str, Any]],
    dna_breakpoint_resolution: str = "exon_level_mlpa_only",
    window_half_aa: int = 14,
) -> dict[str, Any]:
    """Compute nested Modell A and Modell B features plus explicit DNA/SpliceAI2 derivability flags."""
    assert len(dp427m_seq) == 3685, f"Expected 3685 AA Dp427m sequence, got {len(dp427m_seq)}"
    dom = classify_canonical_dna_deletion(ex_start, ex_end, exons)
    if not dom["is_dna_inframe_nm004006_3"]:
        raise ValueError(f"delEx{ex_start}-{ex_end} is not an internal DNA-in-frame deletion on NM_004006.3")

    aa_left = int(dom["aa_left_retained"])   # 1-based last retained AA of Exon(ex_start-1)
    aa_right = int(dom["aa_right_retained"]) # 1-based first retained AA of Exon(ex_end+1)
    deleted_aa = aa_right - aa_left - 1

    # Derived chimeric protein junction window (±window_half_aa around aa_left | aa_right)
    left_seg = dp427m_seq[max(0, aa_left - window_half_aa) : aa_left]
    right_seg = dp427m_seq[aa_right - 1 : min(len(dp427m_seq), aa_right - 1 + window_half_aa)]
    chimeric_win = left_seg + right_seg

    # Native wild-type reference windows at the two original junctions for delta comparisons
    wt_left_win = dp427m_seq[max(0, aa_left - window_half_aa) : min(len(dp427m_seq), aa_left + window_half_aa)]
    wt_right_win = dp427m_seq[max(0, aa_right - 1 - window_half_aa) : min(len(dp427m_seq), aa_right - 1 + window_half_aa)]

    st_chim = _window_stats(chimeric_win)
    st_wt_l = _window_stats(wt_left_win)
    st_wt_r = _window_stats(wt_right_win)

    wt_kd_avg = 0.5 * (st_wt_l["kd_mean"] + st_wt_r["kd_mean"])
    wt_chg_avg = 0.5 * (st_wt_l["net_charge"] + st_wt_r["net_charge"])
    wt_pg_avg = 0.5 * (st_wt_l["pro_gly_frac"] + st_wt_r["pro_gly_frac"])
    wt_mu_avg = 0.5 * (st_wt_l["hydrophobic_moment_100deg"] + st_wt_r["hydrophobic_moment_100deg"])

    # Heptad register phase mismatch (coiled-coil 7-residue periodicity: 0 = in-register, max 3 = out-of-register)
    rem7 = deleted_aa % 7
    heptad_phase_offset_aa = min(rem7, 7 - rem7)

    # SpliceAI2 flanking intron window audit for Exon(ex_start-1) donor and Exon(ex_end+1) acceptor
    left_intron_bp = exons[ex_start - 1]["downstream_intron_bp"] or 0
    right_intron_bp = exons[ex_end]["downstream_intron_bp"] or 0
    has_nt_bp = dna_breakpoint_resolution == "intronic_nucleotide_breakpoint"
    # Even if intronic breakpoint were known, 2D joint junction score requires both flanking splice sites inside 65,536 bp output window
    # Without intronic breakpoint coordinates, the post-deletion chimeric intron length is unknown!
    if has_nt_bp:
        spliceai2_2d_flag = "derivable_if_chimeric_intron_le_65536bp"
        spliceai2_1d_flag = "derivable_from_sequenced_intronic_breakpoint"
    else:
        spliceai2_2d_flag = "not_derivable_from_mlpa_exon_deletion_without_intronic_breakpoint"
        spliceai2_1d_flag = "only_reference_flanking_exon_boundaries_available_intronic_breakpoint_unknown"

    return {
        # Identifiers
        "deletion_pattern_id": f"delEx{ex_start}-{ex_end}" if ex_start != ex_end else f"delEx{ex_start}",
        "first_deleted_exon": ex_start,
        "last_deleted_exon": ex_end,
        "canonical_fusion_junction": f"Ex{ex_start-1}|Ex{ex_end+1}",
        "canonical_dna_model_c_eligible": dom["canonical_dna_model_c_eligible"],
        "canonical_dna_model_window_class": dom["canonical_dna_model_window_class"],
        # --- Modell A features (clinical-genetic, domain/hinge loss, eDystrophin repeat class) ---
        "modelA_n_deleted_exons": ex_end - ex_start + 1,
        "modelA_deleted_cds_nt": dom["deleted_cds_nt"],
        "modelA_deleted_aa_count": deleted_aa,
        "modelA_rel_5p_aa_pos": round(aa_left / 3685.0, 5),
        "modelA_rel_3p_aa_pos": round(aa_right / 3685.0, 5),
        "modelA_affects_abd1": int(dom["affects_abd1"]),
        "modelA_loses_r16_17_nnos": int(dom["loses_r16_17_nnos"]),
        "modelA_affects_crd_dgc": int(dom["affects_crd_dgc"]),
        "modelA_deleted_hinge_count": dom["deleted_hinge_count"],
        "modelA_loses_hinge_3_within_span": int(dom["loses_hinge_3_within_span"]),
        "modelA_affects_dp140_5utr": int(dom["affects_dp140_5utr_ex45_50"]),
        "modelA_affects_dp140_cds": int(dom["affects_dp140_cds_from_ex51"]),
        "modelA_hybrid_repeat_length_aa": dom["hybrid_repeat_length_aa"] if dom["hybrid_repeat_length_aa"] is not None else -1,
        "modelA_edystrophin_repeat_class_1d": dom["hybrid_repeat_phase_class_1d"],
        # --- Modell B features (+ local 1D fusion junction sequence) ---
        "modelB_junction_seq_28aa": chimeric_win,
        "modelB_heptad_phase_offset_mod7": heptad_phase_offset_aa,
        "modelB_junction_kd_mean": st_chim["kd_mean"],
        "modelB_junction_kd_delta_vs_wt": round(st_chim["kd_mean"] - wt_kd_avg, 4),
        "modelB_junction_net_charge": st_chim["net_charge"],
        "modelB_junction_charge_delta_vs_wt": round(st_chim["net_charge"] - wt_chg_avg, 2),
        "modelB_junction_pro_gly_frac": st_chim["pro_gly_frac"],
        "modelB_junction_pro_gly_delta_vs_wt": round(st_chim["pro_gly_frac"] - wt_pg_avg, 4),
        "modelB_junction_hydrophobic_moment": st_chim["hydrophobic_moment_100deg"],
        "modelB_junction_hydrophobic_moment_delta": round(st_chim["hydrophobic_moment_100deg"] - wt_mu_avg, 4),
        # --- DNA Resolution & SpliceAI2 Derivability Provenance ---
        "dna_breakpoint_resolution": dna_breakpoint_resolution,
        "wt_upstream_intron_bp": left_intron_bp,
        "wt_downstream_intron_bp": right_intron_bp,
        "spliceai2_1d_derivability_status": spliceai2_1d_flag,
        "spliceai2_2d_junction_derivability_status": spliceai2_2d_flag,
        "modelA_B_features_derivable_from_observed_dna": True,
    }


def annotate_snv_spliceai2_window_eligibility(
    exon_number: int,
    exons: dict[int, dict[str, Any]],
) -> dict[str, Any]:
    """Explicitly document for each missense SNV whether its flanking upstream/downstream splice partners
    lie inside the SAME 65,536 bp SpliceAI2 central output window (required for a joint 2D junction score)
    or require overlapping 1D local donor/acceptor windows."""
    up_intron = exons[exon_number - 1]["downstream_intron_bp"] if exon_number > 1 else None
    dn_intron = exons[exon_number]["downstream_intron_bp"] if exon_number < 79 else None
    ex_len = exons[exon_number]["grch38_end"] - exons[exon_number]["grch38_start"] + 1

    # When centered on the SNV inside exon_number, output covers ±32,768 bp around the SNV.
    # For a joint 2D exon-exon junction score spanning an intron, BOTH the donor and acceptor must sit in the 65,536 bp output window.
    up_2d_ok = (up_intron is not None) and ((up_intron + ex_len) <= SPLICEAI2_OUTPUT_WINDOW_BP)
    dn_2d_ok = (dn_intron is not None) and ((dn_intron + ex_len) <= SPLICEAI2_OUTPUT_WINDOW_BP)
    # Exon-skipping 2D junction (Exon-1 donor -> Exon+1 acceptor) spans up_intron + ex_len + dn_intron
    skip_2d_ok = (
        up_intron is not None
        and dn_intron is not None
        and (up_intron + ex_len + dn_intron) <= SPLICEAI2_OUTPUT_WINDOW_BP
    )

    return {
        "upstream_intron_bp": up_intron,
        "downstream_intron_bp": dn_intron,
        "spliceai2_1d_local_donor_acceptor_derivable": True,
        "spliceai2_2d_upstream_canonical_junction_in_65kb": up_2d_ok,
        "spliceai2_2d_downstream_canonical_junction_in_65kb": dn_2d_ok,
        "spliceai2_2d_full_exon_skipping_junction_in_65kb": skip_2d_ok,
        "spliceai2_window_note": (
            "Alle 1D- und 2D-Junction-Partner (inkl. Exon-Skipping) liegen im selben 65.536-bp-Ausgabefenster"
            if (up_2d_ok and dn_2d_ok and skip_2d_ok)
            else "Lokale 1D-Donor-/Akzeptor-Scores vollständig berechenbar; 2D-Partner jenseits von 65.536 bp (z.B. Intron 43/44) werden NICHT als gemeinsamer 2D-Junction-Score gewertet"
        ),
    }
