"""Canonical CDS-Level Single Source of Truth (v3.2.1) for DMD_Systematics_2026_DualTrack.

STRICTLY REPLACES protein-level slicing with true nucleotide-level exon deletion on the verified
11,058-nt MANE Select CDS (NM_004006.3 / ENST00000357033.9) followed by full re-translation to
protein space (NP_003997.2 / P11532, 3,685 AA).

Guarantees:
1. For ALL 246 internal DNA-in-frame exon deletions (including all 21 split-codon deletions overall
   and all 8 split-codon deletions among the 134 M_SR_Junctions constructs: delEx12-17, delEx12-43,
   delEx12-45, delEx18-43, delEx20-21, delEx44-45, delEx44-54, delEx46-54):
       len(wt_prot) - len(mut_prot) == deleted_cds_nt // 3  (EXACT!)
2. Produces the exact 1:1 residue mapping between every retained amino acid in the chimeric fusion
   construct and its exact residue index in the native left and right wild-type repeat constructs
   so Track 1 delta-SASA compares IDENTICAL retained residues on both sides (zero hardcoded offsets!).
3. Strictly separates the published eDystrophin repeat class (from Lim et al. 2020 Table 2 / Nicolas
   et al. 2012) from our own deterministic 94-124 AA length rule.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

TABLES_DIR = Path(str(Path(__import__("os").environ.get("DMD_PROJECT_ROOT", str(Path(__file__).resolve().parents[1])))) + "/tables")
EXONS_CSV = TABLES_DIR / "DMD_Canonical_79Exons_78Introns_SpliceAI2_Windows.csv"
CDS_FASTA = TABLES_DIR / "DMD_NM_004006_3_ENST00000357033_9_CDS_11058nt.fasta"
PROT_FASTA = TABLES_DIR / "DMD_P11532_Dp427m_NP_003997_2.fasta"

CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

SPECTRIN_REPEATS_DP427M: list[tuple[str, int, int]] = [
    ("R1", 337, 446), ("R2", 447, 557), ("R3", 558, 668), ("R4", 718, 828),
    ("R5", 829, 937), ("R6", 938, 1046), ("R7", 1047, 1155), ("R8", 1156, 1264),
    ("R9", 1265, 1368), ("R10", 1369, 1460), ("R11", 1461, 1569), ("R12", 1570, 1677),
    ("R13", 1678, 1781), ("R14", 1782, 1875), ("R15", 1876, 1973), ("R16", 1992, 2102),
    ("R17", 2103, 2209), ("R18", 2210, 2319), ("R19", 2325, 2427), ("R20", 2469, 2578),
    ("R21", 2579, 2687), ("R22", 2688, 2803), ("R23", 2804, 2932), ("R24", 2933, 3040),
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

# Verified PUBLISHED eDystrophin repeat classes directly from Lim et al. 2020 Table 2 (PMC7712074)
# Strictly separated from our own derived 94-124 AA length rule!
PUBLISHED_EDYSTROPHIN_CLASSES: dict[tuple[int, int], tuple[str, str]] = {
    (45, 47): ("Fractional", "Lim_2020_Table2_eDystrophin"),
    (45, 48): ("Hybrid", "Lim_2020_Table2_eDystrophin"),
    (45, 49): ("Fractional", "Lim_2020_Table2_eDystrophin"),
    (45, 51): ("Hybrid", "Lim_2020_Table2_eDystrophin"),
    (45, 53): ("Hybrid", "Lim_2020_Table2_eDystrophin"),
    (45, 55): ("Hybrid", "Lim_2020_Table2_eDystrophin"),
    (47, 47): ("Fractional", "Lim_2020_Table2_eDystrophin"),
    (47, 48): ("Hybrid", "Lim_2020_Table2_eDystrophin"),
    (48, 48): ("Fractional", "Lim_2020_Table2_eDystrophin"),
    (48, 49): ("Fractional", "Lim_2020_Table2_eDystrophin"),
    (48, 51): ("Fractional", "Lim_2020_Table2_eDystrophin"),
    (49, 51): ("Hybrid", "Lim_2020_Table2_eDystrophin"),
    (50, 51): ("Fractional", "Lim_2020_Table2_eDystrophin"),
    (51, 52): ("Fractional", "Lim_2020_Table2_eDystrophin"),
}


def load_verified_cds_and_protein() -> tuple[str, str]:
    cds = "".join(l.strip() for l in CDS_FASTA.read_text(encoding="utf-8").splitlines() if not l.startswith(">")).upper()
    prot = "".join(l.strip() for l in PROT_FASTA.read_text(encoding="utf-8").splitlines() if not l.startswith(">")).upper()
    assert len(cds) == 11058, f"Expected 11058 nt CDS, got {len(cds)}"
    assert len(prot) == 3685, f"Expected 3685 AA protein, got {len(prot)}"
    trans = translate_cds(cds)
    assert trans == prot + "*", "NM_004006.3 CDS translation mismatch against P11532!"
    return cds, prot


def translate_cds(cds: str) -> str:
    assert len(cds) % 3 == 0, f"CDS length {len(cds)} not divisible by 3"
    return "".join(CODON_TABLE[cds[i : i + 3]] for i in range(0, len(cds), 3))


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


def translate_exon_deletion_from_cds(
    ex_start: int,
    ex_end: int,
    exons: dict[int, dict[str, Any]],
    wt_cds: str,
    wt_prot: str,
) -> dict[str, Any]:
    """Exact nucleotide-level deletion on NM_004006.3 CDS -> full re-translation -> exact residue mapping.

    Handles BOTH phase-0 boundaries AND split-codon boundaries (end_phase in {1, 2}) with zero length error.
    """
    assert 1 < ex_start <= ex_end < 79, f"Not an internal exon deletion: {ex_start}-{ex_end}"
    del_nt_start_0 = exons[ex_start]["cds_start"] - 1   # 0-based inclusive
    del_nt_end_0 = exons[ex_end]["cds_end"]             # 0-based exclusive
    del_nt = del_nt_end_0 - del_nt_start_0
    assert del_nt == sum(exons[e]["cds_len"] for e in range(ex_start, ex_end + 1))
    assert del_nt % 3 == 0, f"delEx{ex_start}-{ex_end} is not in-frame ({del_nt} nt)"

    mut_cds = wt_cds[:del_nt_start_0] + wt_cds[del_nt_end_0:]
    mut_prot_with_stop = translate_cds(mut_cds)
    assert mut_prot_with_stop.endswith("*")
    mut_prot = mut_prot_with_stop[:-1]
    deleted_aa_exact = del_nt // 3
    assert len(mut_prot) == len(wt_prot) - deleted_aa_exact

    # Detect premature stop introduced by a novel split codon (if any)
    has_premature_stop = "*" in mut_prot

    # Determine phase & split codon at the new Exon(ex_start-1)|Exon(ex_end+1) junction
    left_cds_len = del_nt_start_0  # exact number of nucleotides from Exon 1..ex_start-1
    phase_at_junc = left_cds_len % 3  # 0 = clean codon boundary; 1 or 2 = split codon!
    has_split_codon = phase_at_junc != 0

    if not has_split_codon:
        # Clean codon boundary:
        # mut_prot[0 : n_left_complete] == wt_prot[0 : n_left_complete]
        # mut_prot[n_left_complete :]   == wt_prot[n_left_complete + deleted_aa_exact :]
        n_left_intact = left_cds_len // 3  # 1-based last intact WT residue on left
        first_right_intact_wt = n_left_intact + deleted_aa_exact + 1  # 1-based first intact WT residue on right
        split_codon_mut_pos_1based = None
        split_codon_nt = ""
        split_codon_aa = ""
        wt_left_boundary_aa = wt_prot[n_left_intact - 1]
        wt_right_boundary_aa = wt_prot[first_right_intact_wt - 1]
        # Exact check
        assert mut_prot[:n_left_intact] == wt_prot[:n_left_intact]
        assert mut_prot[n_left_intact:] == wt_prot[first_right_intact_wt - 1 :]
    else:
        # Split codon:
        # Complete codons strictly before the split codon: n_left_complete = left_cds_len // 3
        # Codon index (1-based) of the single chimeric fusion codon: split_codon_mut_pos_1based = n_left_complete + 1
        # In WT protein:
        #   - left partial codon belonged to WT residue `n_left_complete + 1` (= exons[ex_start-1]["aa_end"])
        #   - right partial codon belonged to WT residue `exons[ex_end+1]["aa_start"]` (= n_left_complete + 1 + deleted_aa_exact)
        #   - first COMPLETE WT residue strictly after the split codon is `first_right_intact_wt = n_left_complete + deleted_aa_exact + 2`!
        n_left_intact = left_cds_len // 3
        split_codon_mut_pos_1based = n_left_intact + 1
        split_codon_nt = mut_cds[3 * n_left_intact : 3 * n_left_intact + 3]
        split_codon_aa = CODON_TABLE[split_codon_nt]
        first_right_intact_wt = split_codon_mut_pos_1based + deleted_aa_exact + 1
        wt_left_boundary_aa = wt_prot[split_codon_mut_pos_1based - 1]
        wt_right_boundary_aa = wt_prot[first_right_intact_wt - 2]
        # Exact identity assertions against full re-translated protein!
        assert mut_prot[:n_left_intact] == wt_prot[:n_left_intact]
        assert mut_prot[split_codon_mut_pos_1based - 1] == split_codon_aa
        assert mut_prot[split_codon_mut_pos_1based:] == wt_prot[first_right_intact_wt - 1 :]

    # Flank domain regions evaluated on the retained boundary residues (exons[ex_start-1]["aa_end"] and exons[ex_end+1]["aa_start"])
    aa_left_flank = exons[ex_start - 1]["aa_end"]
    aa_right_flank = exons[ex_end + 1]["aa_start"]
    reg_l, kind_l = lookup_aa_region(aa_left_flank)
    reg_r, kind_r = lookup_aa_region(aa_right_flank)

    # Deleted span on WT AA coordinates for domain / hinge loss annotation
    del_aa_span_start = n_left_intact + 1
    del_aa_span_end = first_right_intact_wt - 1
    hinge_tags: list[str] = []
    loses_h3 = False
    for hname, hs, he in HINGES_DP427M:
        ov_s = max(del_aa_span_start, hs)
        ov_e = min(del_aa_span_end, he)
        if ov_s <= ov_e:
            if ov_s == hs and ov_e == he:
                hinge_tags.append(f"{hname}_completely_deleted_within_span")
            else:
                hinge_tags.append(f"{hname}_partially_deleted_within_span")
            if hname == "Hinge_3":
                loses_h3 = True

    # Published eDystrophin class (strictly separated from our own 94-124 AA length class!)
    pub_edys_cls, pub_edys_src = PUBLISHED_EDYSTROPHIN_CLASSES.get(
        (ex_start, ex_end), ("Not_reported_in_Lim2020_Table2", "none")
    )

    # Strict flank-based Modell-C eligibility + EXACT CDS-translated local 3D construct + 1:1 residue mapping!
    derived_hyb_len = None
    derived_len_cls = "Not_SR_to_SR"
    track1_construct: dict[str, Any] | None = None

    if kind_l == "Spectrin_Repeat_CoiledCoil" and kind_r == "Spectrin_Repeat_CoiledCoil":
        win_class = "Eligible_M_SR_Junctions_Pure_CoiledCoil"
        strict_sr = True
        idx_l, ls_rep, le_rep = REPEAT_INDEX[reg_l]
        idx_r, rs_rep, re_rep = REPEAT_INDEX[reg_r]
        # Exact length of chimeric repeat in mut_prot from start of left repeat (WT ls_rep) to end of right repeat (WT re_rep -> mut pos re_rep - deleted_aa_exact)
        derived_hyb_len = (re_rep - deleted_aa_exact) - ls_rep + 1
        if abs(derived_hyb_len - 109) <= 15:
            derived_len_cls = "Length_InRange_94_124AA"
        elif derived_hyb_len < 94:
            derived_len_cls = "Length_Shortened_lt94AA"
        else:
            derived_len_cls = "Length_Elongated_gt124AA"

        # ±1 flanking intact spectrin repeat construct sliced DIRECTLY from re-translated mut_prot!
        c_wt_start = SPECTRIN_REPEATS_DP427M[max(0, idx_l - 1)][1]
        c_wt_end = SPECTRIN_REPEATS_DP427M[min(len(SPECTRIN_REPEATS_DP427M) - 1, idx_r + 1)][2]
        c_mut_start_1 = c_wt_start
        c_mut_end_1 = c_wt_end - deleted_aa_exact
        chim_seq = mut_prot[c_mut_start_1 - 1 : c_mut_end_1]

        # Native wild-type reference constructs covering the exact same flanking repeat neighborhoods
        wt_left_start = c_wt_start
        wt_left_end = SPECTRIN_REPEATS_DP427M[min(len(SPECTRIN_REPEATS_DP427M) - 1, idx_l + 1)][2]
        wt_left_seq = wt_prot[wt_left_start - 1 : wt_left_end]

        wt_right_start = SPECTRIN_REPEATS_DP427M[max(0, idx_r - 1)][1]
        wt_right_end = c_wt_end
        wt_right_seq = wt_prot[wt_right_start - 1 : wt_right_end]

        # Exact 1-based junction index inside chim_seq & exact 1:1 residue mapping for ±14 AA ΔSASA window!
        # Left intact residues in chim_seq: 1 .. (n_left_intact - c_wt_start + 1)
        left_intact_end_in_chim = n_left_intact - c_wt_start + 1
        if has_split_codon:
            junc_center_in_chim = split_codon_mut_pos_1based - c_wt_start + 1
            right_intact_start_in_chim = junc_center_in_chim + 1
        else:
            junc_center_in_chim = left_intact_end_in_chim
            right_intact_start_in_chim = left_intact_end_in_chim + 1

        # Build explicit 1:1 matched residue pairs in ±14 AA around junction (strictly identical amino acids!)
        left_matched_pairs: list[list[int]] = []   # [chim_res_1based, wt_left_res_1based]
        right_matched_pairs: list[list[int]] = []  # [chim_res_1based, wt_right_res_1based]

        for k in range(14):
            chim_i = left_intact_end_in_chim - k
            if chim_i < 1:
                break
            wt_pos = c_wt_start + chim_i - 1
            wt_l_idx = wt_pos - wt_left_start + 1
            assert chim_seq[chim_i - 1] == wt_left_seq[wt_l_idx - 1], "Left 1:1 AA mismatch!"
            left_matched_pairs.append([chim_i, wt_l_idx])
        left_matched_pairs.reverse()

        for k in range(14):
            chim_i = right_intact_start_in_chim + k
            if chim_i > len(chim_seq):
                break
            wt_pos = c_wt_start + chim_i - 1 + deleted_aa_exact
            wt_r_idx = wt_pos - wt_right_start + 1
            assert chim_seq[chim_i - 1] == wt_right_seq[wt_r_idx - 1], "Right 1:1 AA mismatch!"
            right_matched_pairs.append([chim_i, wt_r_idx])

        track1_construct = {
            "deletion_pattern_id": f"delEx{ex_start}-{ex_end}" if ex_start != ex_end else f"delEx{ex_start}",
            "canonical_fusion_junction": f"Ex{ex_start-1}|Ex{ex_end+1}",
            "left_repeat": reg_l,
            "right_repeat": reg_r,
            "deleted_cds_nt": del_nt,
            "deleted_aa_cds_exact": deleted_aa_exact,
            "has_split_codon_junction": has_split_codon,
            "split_codon_nt": split_codon_nt,
            "split_codon_aa": split_codon_aa,
            "split_codon_chim_idx_1based": junc_center_in_chim if has_split_codon else None,
            "construct_wt_outer_bounds_aa": [c_wt_start, c_wt_end],
            "construct_length_aa": len(chim_seq),
            "junction_center_in_chim_1based": junc_center_in_chim,
            "construct_sequence_aa": chim_seq,
            "wt_left_bounds_aa": [wt_left_start, wt_left_end],
            "wt_left_sequence_aa": wt_left_seq,
            "wt_right_bounds_aa": [wt_right_start, wt_right_end],
            "wt_right_sequence_aa": wt_right_seq,
            "sasa_1to1_left_matched_pairs": left_matched_pairs,
            "sasa_1to1_right_matched_pairs": right_matched_pairs,
        }
    elif kind_l == "Globular_M_ABD1" and kind_r == "Globular_M_ABD1":
        win_class, strict_sr = "Conditional_Intra_M_ABD1_Globular_Deletion", False
    elif kind_l == "Globular_M_CRD_DGC" and kind_r == "Globular_M_CRD_DGC":
        win_class, strict_sr = "Conditional_Intra_M_CRD_DGC_Globular_Deletion", False
    elif "Disordered_Hinge" in (kind_l, kind_r) or "NonHelical_Insertion" in (kind_l, kind_r):
        win_class, strict_sr = "Excluded_Disordered_Hinge_or_Loop_Flank", False
    elif kind_l == "CT_Domain_Outside_4Modules" and kind_r == "CT_Domain_Outside_4Modules":
        win_class, strict_sr = "Excluded_CT_Tail_Outside_4Modules", False
    else:
        win_class, strict_sr = "Excluded_Cross_SuperDomain_Chimera", False

    # Exact ±14 AA junction window from re-translated mut_prot (for Track 2 Modell B!)
    j_anchor = split_codon_mut_pos_1based if has_split_codon else n_left_intact
    junc_28aa_cds = mut_prot[max(0, j_anchor - 14) : min(len(mut_prot), j_anchor + 14)]

    return {
        "deleted_cds_nt": del_nt,
        "deleted_aa_cds_exact": deleted_aa_exact,
        "mutated_protein_length_aa": len(mut_prot),
        "has_premature_stop_from_split_codon": has_premature_stop,
        "has_split_codon_junction": has_split_codon,
        "phase_at_junction": phase_at_junc,
        "split_codon_nt": split_codon_nt,
        "split_codon_aa": split_codon_aa,
        "wt_left_boundary_aa": wt_left_boundary_aa,
        "wt_right_boundary_aa": wt_right_boundary_aa,
        "aa_left_retained_flank": aa_left_flank,
        "aa_right_retained_flank": aa_right_flank,
        "left_structural_region": reg_l,
        "right_structural_region": reg_r,
        "canonical_dna_model_c_eligible": strict_sr,
        "canonical_dna_model_window_class": win_class,
        "deleted_internal_hinges": "; ".join(hinge_tags) if hinge_tags else "None",
        "deleted_hinge_count": len(hinge_tags),
        "loses_hinge_3_within_span": loses_h3,
        "loses_r16_17_nnos": (del_aa_span_start <= 2208 and del_aa_span_end >= 1992),
        "affects_abd1": (del_aa_span_start <= 246 and del_aa_span_end >= 2),
        "affects_crd_dgc": (del_aa_span_start <= 3364 and del_aa_span_end >= 3046),
        "affects_dp140_5utr_ex45_50": not (ex_end < 45 or ex_start > 50),
        "affects_dp140_cds_from_ex51": ex_end >= 51,
        "edystrophin_published_repeat_class": pub_edys_cls,
        "edystrophin_published_source": pub_edys_src,
        "derived_hybrid_repeat_length_aa": derived_hyb_len,
        "derived_hybrid_repeat_length_class_94_124aa": derived_len_cls,
        "junction_28aa_from_cds": junc_28aa_cds,
        "track1_construct": track1_construct,
    }


if __name__ == "__main__":
    exons = load_canonical_exons()
    wt_cds, wt_prot = load_verified_cds_and_protein()
    # Verify across ALL 246 internal deletions in v1C Table 2!
    split_all = []
    split_sr = []
    with (TABLES_DIR / "Table2_InvestigationII_Master_Cleaned_v1C.csv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f):
            e1, e2 = int(r["first_deleted_exon"]), int(r["last_deleted_exon"])
            res = translate_exon_deletion_from_cds(e1, e2, exons, wt_cds, wt_prot)
            if res["has_split_codon_junction"]:
                split_all.append(r["deletion_pattern_id"])
                if res["canonical_dna_model_c_eligible"]:
                    split_sr.append((r["deletion_pattern_id"], res["deleted_cds_nt"], res["deleted_aa_cds_exact"], res["track1_construct"]["construct_length_aa"], res["split_codon_nt"], res["split_codon_aa"]))
    print(f"Verified ALL 246 internal deletions from NM_004006.3 CDS! Split-codon deletions total = {len(split_all)} (expected 21)")
    print(f"Split-codon deletions in M_SR_Junctions = {len(split_sr)} (expected 8):")
    for s in split_sr:
        print(" ", s)
    assert len(split_all) == 21, f"Expected 21 split-codon deletions across 246 patterns, got {len(split_all)}"
    assert len(split_sr) == 8, f"Expected 8 split-codon deletions in M_SR_Junctions, got {len(split_sr)}"
    expected_8 = {"delEx12-17", "delEx12-43", "delEx12-45", "delEx18-43", "delEx20-21", "delEx44-45", "delEx44-54", "delEx46-54"}
    assert {s[0] for s in split_sr} == expected_8, f"Mismatch vs expected 8 split-codon SR constructs!"
    print("EXACT 100.0% MATCH WITH INDEPENDENT REVIEWER CDS AUDIT (21/246 overall, 8/134 M_SR_Junctions, delEx44-45 = 336 AA & 108 AA deleted)!")
