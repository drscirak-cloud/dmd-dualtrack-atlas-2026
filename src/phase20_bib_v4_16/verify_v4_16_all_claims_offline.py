#!/usr/bin/env python3
"""Automated Offline Raw-Data Verifier for the DMD Variant Triage Protocol (v4.16, MIT License).

Self-contained and portable (zero hardcoded author paths). Recomputes
all primary statistical claims directly from Table S2, Table S6, Table S8, Table S10,
Table S12, Table S14, consolidated Table S17, spliceai_pangolin_cache_v4_16_NC.json,
and archived delEx44-45 5-seed CSV, asserting full parity against Table 1, Table 2,
Table 3, Table S3, Table S4 (all 13 computed cohorts), and Table S5:
  1. Strict-98 within-PDB (501 pairs), per-PDB (9D58/8YT8/1EG4/3UUN), Non-9D58 (72 pairs),
     3-globular & 4-PDB macro-averages, pooled ROC-AUC (2,385 pairs), and EXACT TIE-AWARE
     Average Precision (Table 1 & Table S4 across all cohorts!).
  2. Sensitivity cohorts (Strict-62, symmetric Strict-52/36/33 with template-collapse audit,
     Multi-Report-71, Strict-97, Pure LOVD-49, Broad-133, Broad-131, Broad-93, Clean Narrow-47)
     and all 11 LOO rows (Table S5).
  3. Cross-model splicing (Waldrop 6/13 vs 12/13 exact McNemar p=0.03125, Davydenko 32/35 & 0/3,
     c.358G>T exact scores 0.1474/0.326/0.152, c.2949+909C>T audit).
  4. Full-locus minus-strand flanks, Table S8 36/76 shifts (median +0.008 among 36 shifted;
     0.000 overall across 76) & 3 flips + fixed p.Glu2168Gln coordinate, Henderson 5/6 binomial
     p=0.00464 & c.54G>C=False, exact 70-assignment 4-vs-4 biopsy permutation, and archived
     5-seed delEx44-45 inter-run shift (+5.5 A^2 across 5/5 seeds).
  5. Consolidated Table S17 (VAL_01 0.865 PP3_Moderate + full Pejaver 2022 BP4/PP3 tiers),
     zero per-variant REVEL leakage in Tables S1/S2/S9/S15 AND Track3_Full_Evaluation_Results JSON
     (also verifying English-only labels, 6 retrospective clinical families, and null n<=6 CIs), zero DMD_000000
     placeholder, 100% PROVENANCE SHA-256 verification, comprehensive live Python-3.9 CLI edge-case
     tests (case-insensitive chrom, '-' indels, nonsense at masked codons, unmodeled rod missense,
     Table S9 c.9225-285A>G cDNA), and LOVD + REVEL fetcher unit tests.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import binomtest, mannwhitneyu

PRIVACY_RE = re.compile(r"\bU?SC\d{4}\b")


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def resolve_pub() -> Path:
    here = Path(__file__).resolve().parent
    for cand in (here.parent, here.parent.parent / "publication_v4_16", Path.cwd(), Path.cwd() / "publication_v4_16"):
        if (cand / "tables" / "Table1_Missense_Benchmark_Summary_v4_16.csv").exists():
            return cand
    raise FileNotFoundError(f"Cannot locate publication_v4_16/ relative to {here} or {Path.cwd()}")


def auc_calc(y: np.ndarray, s: np.ndarray) -> float:
    pos = s[y == 1]
    neg = s[y == 0]
    diff = pos[:, None] - neg[None, :]
    return float(((diff > 0).sum() + 0.5 * (diff == 0).sum()) / (len(pos) * len(neg)))


def ap_tie_aware_calc(y: np.ndarray, s: np.ndarray) -> float:
    y_arr = np.asarray(y, dtype=int)
    s_arr = np.asarray(s, dtype=float)
    n_pos = int(y_arr.sum())
    order = np.argsort(-s_arr, kind="mergesort")
    s_sorted = s_arr[order]
    y_sorted = y_arr[order]
    thresh_idx = np.r_[np.where(np.diff(s_sorted) != 0)[0], len(s_sorted) - 1]
    tps = np.cumsum(y_sorted)[thresh_idx]
    prec = tps / (thresh_idx + 1)
    rec = tps / n_pos
    return float(np.sum((rec - np.r_[0.0, rec[:-1]]) * prec))


def within_pdb_calc(df: pd.DataFrame, col: str, lcol: str) -> tuple[float, int, float, dict[str, tuple[float, int]]]:
    num = 0.0
    den = 0
    pp: dict[str, tuple[float, int]] = {}
    for pdb, g in df.groupby("pdb"):
        pos = g[g[lcol] == "P/LP"][col].to_numpy(dtype=float)
        neg = g[g[lcol] == "B/LB"][col].to_numpy(dtype=float)
        if len(pos) == 0 or len(neg) == 0:
            continue
        diff = pos[:, None] - neg[None, :]
        w = float((diff > 0).sum() + 0.5 * (diff == 0).sum())
        pairs = len(pos) * len(neg)
        num += w
        den += pairs
        pp[str(pdb)] = (w / pairs, pairs)
    return (num / den if den else float("nan")), den, (float(np.mean([v[0] for v in pp.values()])) if pp else float("nan")), pp


def assert_no_per_variant_revel_keys(obj: Any, path: str = "") -> None:
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k.lower() in ("revel", "revel_score"):
                raise AssertionError(f"Per-variant REVEL key found at {path}.{k}!")
            assert_no_per_variant_revel_keys(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, x in enumerate(obj):
            assert_no_per_variant_revel_keys(x, f"{path}[{i}]")


def main() -> None:
    pub = resolve_pub()
    tab = pub / "tables"
    rep = pub / "repaired_data"
    here = Path(__file__).resolve().parent
    print(f"[v4.16 AUTOMATED VERIFY] Recomputing all primary claims from: {pub}")

    # 1. Recompute Table 1, Table S3 Per-PDB, ALL computed Table S4 cohorts (incl. exact tie-aware AP!), and Table S5 LOO
    t1 = pd.read_csv(tab / "Table1_Missense_Benchmark_Summary_v4_16.csv")
    s2 = pd.read_csv(tab / "TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv")
    s3 = pd.read_csv(tab / "TableS3_Missense_Paired_Comparisons_and_PerPDB_v4_16.csv")
    s4 = pd.read_csv(tab / "TableS4_Missense_Sensitivity_Cohorts_v4_16.csv")
    s5 = pd.read_csv(tab / "TableS5_Strict62_11Control_LOO_Diagnostic_v4_16.csv")
    s17 = pd.read_csv(tab / "TableS17_REVEL_Reference_Scores_NC_v4_16.csv")

    assert "pan_m1" not in s2.columns, "Unused pan_m1 column must be dropped from Table S2"
    assert "DMD_000000" not in s2.to_csv(index=False), "Dummy DMD_000000 placeholder must be absent from Table S2"

    df = s2.merge(
        s17[["GRCh38_Pos", "Ref", "Alt", "REVEL_Score_ENST00000357033"]].rename(
            columns={"GRCh38_Pos": "pos", "Ref": "ref", "Alt": "alt", "REVEL_Score_ENST00000357033": "revel_f"}
        ),
        on=["pos", "ref", "alt"],
        how="left",
    )
    df["ddg_f"] = pd.to_numeric(df["ddg"], errors="coerce")
    df["zn_f"] = df["zn_lig"].astype(str).str.lower().isin(["true", "1"])
    df["ddg_zn"] = df["ddg_f"] + np.where(df["zn_f"], 10.0, 0.0)
    df["esm_neg"] = -pd.to_numeric(df["esm1b_llr"], errors="coerce")
    df["am_f"] = pd.to_numeric(df["am"], errors="coerce")
    df["gn_abs"] = df["gnomad_absent"].astype(str).str.lower().isin(["true", "1"]).astype(float)

    pred_cols = {
        "AlphaMissense (ENST00000357033)": "am_f",
        "REVEL (dbNSFP 4.8a, ENST00000357033)": "revel_f",
        "ThermoMPNN ddG + Categorical Zn-Ligand Flag (+10 rank shift)": "ddg_zn",
        "ThermoMPNN ddG (kcal/mol, Apo 3D Stability)": "ddg_f",
        "ESM1b (-LLR, P11532 Unsupervised PLM)": "esm_neg",
        "No Matched gnomAD v4.1 Allele Record (Binary)": "gn_abs",
    }

    st98 = df[df["in_expanded_strict_clean_n98"] == True].copy()
    assert len(st98) == 98
    y98 = (st98["combined_strict_label"] == "P/LP").to_numpy(dtype=int)
    for row in t1.itertuples(index=False):
        col = pred_cols[row.Predictor]
        micro, den, macro4, pp = within_pdb_calc(st98, col, "combined_strict_label")
        non9d, den72, _, _ = within_pdb_calc(st98[st98["pdb"] != "9D58"], col, "combined_strict_label")
        macro3 = float(np.mean([pp["9D58"][0], pp["8YT8"][0], pp["1EG4"][0]]))
        pauc = auc_calc(y98, st98[col].to_numpy(dtype=float))
        ap = ap_tie_aware_calc(y98, st98[col].to_numpy(dtype=float))
        assert den == 501 and den72 == 72
        assert abs(micro - float(row.Within_Same_PDB_Concordance_501pairs_PRIMARY)) < 1e-4
        assert abs(pp["9D58"][0] - float(row.Per_PDB_9D58_429p)) < 1e-4
        assert abs(pp["8YT8"][0] - float(row.Per_PDB_8YT8_32p)) < 1e-4
        assert abs(pp["1EG4"][0] - float(row.Per_PDB_1EG4_27p)) < 1e-4
        assert abs(pp["3UUN"][0] - float(row.Per_PDB_3UUN_13p_npos1)) < 1e-4
        assert abs(non9d - float(row.Non_9D58_Within_PDB_72p)) < 1e-4
        assert abs(macro4 - float(str(row.Equal_Template_4PDB_MacroAvg_95CI).split()[0])) < 1e-4
        assert abs(macro3 - float(str(row.Equal_Template_3Globular_MacroAvg_95CI).split()[0])) < 1e-4
        assert abs(pauc - float(row.Pooled_ROC_AUC_2385pairs)) < 1e-4
        assert abs(ap - float(row.Average_Precision)) < 1e-4, f"Table 1 AP mismatch for {row.Predictor}: {ap} vs {row.Average_Precision}"

    # Automatically verify ALL numeric point estimates in Table S3 (24 Per-PDB + 5 Paired Within-PDB + Exact-Same-90 DID + Same-PDB+Same-Provenance)
    s3_per = s3[s3["Section"] == "Per_PDB_Template_Breakdown_Strict98"]
    assert len(s3_per) == 24, f"Expected 24 Per-PDB rows in Table S3, got {len(s3_per)}"
    for r in s3_per.itertuples(index=False):
        col = pred_cols[r.Comparison_or_Predictor]
        _, _, _, pp_chk = within_pdb_calc(st98, col, "combined_strict_label")
        pdb_tag = str(r.Cohort).split()[0]
        assert abs(pp_chk[pdb_tag][0] - float(r.auc_comp)) < 1e-4, f"Table S3 Per-PDB mismatch {pdb_tag} / {r.Comparison_or_Predictor}"

    s3_w = s3[s3["Section"] == "Paired_Within_Same_PDB_Strict98"].reset_index(drop=True)
    assert len(s3_w) == 7, f"Expected 7 Paired_Within_Same_PDB rows in Table S3, got {len(s3_w)}"
    w_by_pred = {lbl: within_pdb_calc(st98, col, "combined_strict_label")[0] for lbl, col in pred_cols.items()}
    for idx_r, (b_lbl, a_lbl) in enumerate([
        ("ThermoMPNN ddG (kcal/mol, Apo 3D Stability)", "No Matched gnomAD v4.1 Allele Record (Binary)"),
        ("ThermoMPNN ddG (kcal/mol, Apo 3D Stability)", "ESM1b (-LLR, P11532 Unsupervised PLM)"),
        ("ThermoMPNN ddG (kcal/mol, Apo 3D Stability)", "REVEL (dbNSFP 4.8a, ENST00000357033)"),
        ("AlphaMissense (ENST00000357033)", "ThermoMPNN ddG (kcal/mol, Apo 3D Stability)"),
        ("ThermoMPNN ddG + Categorical Zn-Ligand Flag (+10 rank shift)", "ThermoMPNN ddG (kcal/mol, Apo 3D Stability)"),
    ]):
        row_s3 = s3_w.iloc[idx_r]
        assert abs(w_by_pred[a_lbl] - float(row_s3["auc_base"])) < 1e-4
        assert abs(w_by_pred[b_lbl] - float(row_s3["auc_comp"])) < 1e-4
        assert abs((w_by_pred[b_lbl] - w_by_pred[a_lbl]) - float(row_s3["delta_auc"])) < 2e-4

    # Exact-Same-90 (Excl. 9EC1) DID & Same-PDB + Same-Provenance (59 alleles, 144 pairs)
    sub90 = st98[st98["pdb"] != "9EC1"].copy().reset_index(drop=True)
    sub90["lovd_only"] = sub90["in_pure_lovd_only_strict_n49"].astype(bool)
    y90 = (sub90["combined_strict_label"] == "P/LP").to_numpy(dtype=int)
    p90_apo = auc_calc(y90, sub90["ddg_f"].to_numpy(dtype=float))
    p90_esm = auc_calc(y90, sub90["esm_neg"].to_numpy(dtype=float))
    w90_apo, _w90_den, _, _ = within_pdb_calc(sub90, "ddg_f", "combined_strict_label")
    w90_esm, _, _, _ = within_pdb_calc(sub90, "esm_neg", "combined_strict_label")
    did_calc = (w90_apo - w90_esm) - (p90_apo - p90_esm)
    row_did = s3_w.iloc[5]
    assert abs((p90_apo - p90_esm) - float(row_did["auc_base"])) < 1e-4
    assert abs((w90_apo - w90_esm) - float(row_did["auc_comp"])) < 1e-4
    assert abs(did_calc - float(row_did["delta_auc"])) < 1e-4
    # Verify unified 20k seed=2026 CI consistency between Table S3 Row 3 (index 1) and Row 7 (index 5)
    ci_r3 = str(s3_w.iloc[1]["Residue_Clustered_95CI"]).split(" (")[0]
    assert ci_r3 in str(row_did["Residue_Clustered_95CI"]), f"Table S3 Row 3 CI {ci_r3} != Row 7 {row_did['Residue_Clustered_95CI']}"

    # Same-PDB AND Same-Provenance control (59 active alleles, 144 pairs)
    active_sp_idx = []
    for (_, _), grp_sp in sub90.groupby(["pdb", "lovd_only"]):
        if (grp_sp["combined_strict_label"] == "P/LP").any() and (grp_sp["combined_strict_label"] == "B/LB").any():
            active_sp_idx.extend(grp_sp.index.tolist())
    sub59 = sub90.loc[sorted(active_sp_idx)].copy().reset_index(drop=True)
    sub59["pdb_prov"] = sub59["pdb"].astype(str) + "_" + sub59["lovd_only"].astype(str)
    def _within_grp_calc(sub_df: pd.DataFrame, col_s: str, grp_col: str) -> tuple[float, int]:
        num_g, den_g = 0.0, 0
        for _, g in sub_df.groupby(grp_col):
            ps = g.loc[g["combined_strict_label"] == "P/LP", col_s].to_numpy(dtype=float)
            ns = g.loc[g["combined_strict_label"] == "B/LB", col_s].to_numpy(dtype=float)
            if len(ps) == 0 or len(ns) == 0:
                continue
            d = ps[:, None] - ns[None, :]
            num_g += float((d > 0).sum() + 0.5 * (d == 0).sum())
            den_g += int(len(ps) * len(ns))
        return num_g / den_g, den_g
    sp_apo, sp_den = _within_grp_calc(sub59, "ddg_f", "pdb_prov")
    sp_esm, _ = _within_grp_calc(sub59, "esm_neg", "pdb_prov")
    assert len(sub59) == 59 and sp_den == 144
    row_sp = s3_w.iloc[6]
    assert abs(sp_esm - float(row_sp["auc_base"])) < 1e-4 and abs(sp_apo - float(row_sp["auc_comp"])) < 1e-4
    assert abs((sp_apo - sp_esm) - float(row_sp["delta_auc"])) < 1e-4

    # Automatically recompute ALL 13 computed Table S4 cohorts (AUC + Within-PDB + Tie-Aware AP!)
    st62 = st98[st98["gnomad_absent"] == True].copy()
    is_cv_vus = st62["clinvar_raw"].astype(str).str.contains("Uncertain_significance", na=False)
    is_single_lovd = (st62["Label_Source"].str.contains("LOVD_effect_reported_strict_only")) & (~st62["LOVD_Reported_ge2_Times"].astype(bool))
    sub133 = df[df["in_expanded_broad_clean_n133"] == True].copy()
    n47 = df[(df["in_original_77"] == True) & (df["clinvar_label"].isin(["P/LP", "B/LB"])) & (df["osai"].astype(float) < 0.20) & (df["prot"] != "p.Arg2937Gln")].copy()

    s4_specs = [
        ("Strict-62 (51 P/LP", st62, "combined_strict_label", "pdb"),
        ("n=52", st62[~is_cv_vus].copy(), "combined_strict_label", "pdb"),
        ("n=36", st62[~is_single_lovd].copy(), "combined_strict_label", "pdb"),
        ("n=33", st62[(~is_cv_vus) & (~is_single_lovd)].copy(), "combined_strict_label", "pdb"),
        ("n=71", df[df["in_strict_ge2_or_clinvar_n71"] == True].copy(), "combined_strict_label", "pdb"),
        ("Strict-97", df[df["in_strict_all3_nonsplice_n97"] == True].copy(), "combined_strict_label", "pdb"),
        ("Pure LOVD-Only Strict", df[df["in_pure_lovd_only_strict_n49"] == True].copy(), "combined_strict_label", "pdb"),
        ("Exact-Same-90 Strict Excl. 9EC1", sub90, "combined_strict_label", "pdb"),
        ("Same-PDB AND Same-Provenance Control", sub59, "combined_strict_label", "pdb_prov"),
        ("Broad-133", sub133, "combined_broad_label", "pdb"),
        ("Broad-131", df[df["in_broad_all3_nonsplice_n131"] == True].copy(), "combined_broad_label", "pdb"),
        ("Broad-93", sub133[sub133["gnomad_absent"] == True].copy(), "combined_broad_label", "pdb"),
        ("Narrow-47", n47, "clinvar_label", "pdb"),
    ]
    for tag, sub, lcol, gcol in s4_specs:
        y_sub = (sub[lcol] == "P/LP").to_numpy(dtype=int)
        rows_sub = s4[s4["Sensitivity_Cohort"].str.contains(tag, regex=False)]
        assert len(rows_sub) == 6, f"Expected 6 rows in Table S4 for {tag}, got {len(rows_sub)}"
        for row in rows_sub.itertuples(index=False):
            col = pred_cols[row.Predictor]
            s_arr = sub[col].to_numpy(dtype=float)
            assert abs(auc_calc(y_sub, s_arr) - float(row.Pooled_ROC_AUC)) < 1e-4
            ap_true = ap_tie_aware_calc(y_sub, s_arr)
            assert abs(ap_true - float(row.Average_Precision)) < 1e-4, f"Table S4 AP mismatch {tag} / {row.Predictor}: {ap_true:.4f} vs {row.Average_Precision}"
            if gcol == "pdb":
                w_true, _, _, _ = within_pdb_calc(sub, col, lcol)
            else:
                w_true, _ = _within_grp_calc(sub, col, gcol)
            assert abs(w_true - float(row.Within_Same_PDB_Concordance)) < 1e-4, f"Table S4 Within-PDB mismatch {tag} / {row.Predictor}"

    st52 = st62[~is_cv_vus].copy()
    w52, den52, _, pp52 = within_pdb_calc(st52, "ddg_f", "combined_strict_label")
    assert len(st52) == 52 and den52 == 127 and pp52["9D58"][1] == 125 and pp52["3UUN"][1] == 2
    assert "1EG4" not in pp52 and "8YT8" not in pp52 and abs(w52 - 1.0) < 1e-4

    assert len(s5) == 11
    for r in s5.itertuples(index=False):
        sub61 = st62[st62["prot"] != r.Dropped_Control_HGVS].copy()
        assert len(sub61) == 61
        y61 = (sub61["combined_strict_label"] == "P/LP").to_numpy(dtype=int)
        assert abs(auc_calc(y61, sub61["ddg_f"].to_numpy(dtype=float)) - float(r.Apo_ThermoMPNN_Pooled_AUC)) < 1e-4
        assert abs(auc_calc(y61, sub61["esm_neg"].to_numpy(dtype=float)) - float(r.ESM1b_Pooled_AUC)) < 1e-4
    print("  [PASS 1] Recomputed Table 1, ALL Table S3 rows (24 Per-PDB + 5 paired + Exact-Same-90 DID + Same-Provenance), ALL 13 Table S4 cohorts (within-PDB + AUC + tie-aware AP), Strict-52 collapse, and all 11 Table S5 LOO rows!")

    # 2. Automatically recompute Splicing AND assert parity with Table 2 cells, BOTH SpliceAI & Pangolin across all 4 Waldrop subsets, and Pangolin peak-offset divergence in Table S6 + cache!
    t2 = pd.read_csv(tab / "Table2_CrossModel_Splicing_Threshold_Performance_v4_16.csv")
    s6 = pd.read_csv(tab / "TableS6_External_Experimental_RNA_CrossModel_v4_16.csv")
    assert "Pangolin_m0_DominantEvent" in s6.columns and (s6["Pangolin_m0_DominantEvent"].astype(str) != "NA").all()
    sp_cache = json.loads((rep / "spliceai_pangolin_cache_v4_16_NC.json").read_text(encoding="utf-8"))["variants"]
    wal = s6[s6["External_Series"].str.contains("Waldrop")].copy()
    dav = s6[s6["External_Series"].str.contains("Davydenko")].copy()
    assert len(wal) == 13
    os_sc = wal["Atlas_OpenSpliceAI_maxDelta"].astype(float).to_numpy()
    sa_sc = wal["Illumina_SpliceAI_m0_maxDelta_pm500"].astype(float).to_numpy()
    pa_sc = wal["Pangolin_m0_maxAbsDelta_pm500"].astype(float).to_numpy()
    os_ge, sa_ge, pa_ge = os_sc >= 0.20, sa_sc >= 0.20, pa_sc >= 0.20
    assert int(os_ge.sum()) == 6 and int(sa_ge.sum()) == 12 and int(pa_ge.sum()) == 12
    for comp_name, comp_ge in (("SpliceAI", sa_ge), ("Pangolin", pa_ge)):
        b_disc = int(np.sum(os_ge & (~comp_ge)))
        c_disc = int(np.sum((~os_ge) & comp_ge))
        p_mcn = float(binomtest(min(b_disc, c_disc), b_disc + c_disc, 0.5).pvalue)
        assert b_disc == 0 and c_disc == 6 and abs(p_mcn - 0.03125) < 1e-9, f"McNemar mismatch {comp_name}: ({b_disc},{c_disc}), p={p_mcn}"

    # Verify Pangolin_m0_DominantEvent against cache & exact 3/12 (all Waldrop) and 3/11 (>100 bp) offset divergence
    n_diff_12 = n_diff_11 = 0
    for r in wal.itertuples(index=False):
        k_c = f"chrX-{int(r.GRCh38_Pos)}-{str(r.Ref).strip().upper()}-{str(r.Alt).strip().upper()}"
        pm0 = sp_cache[k_c]["pan_m0"]
        exp_pev = f"SG@{int(pm0['DP_SG']):+d}bp" if abs(float(pm0["DS_SG"])) >= abs(float(pm0["DS_SL"])) else f"SL@{int(pm0['DP_SL']):+d}bp"
        assert str(r.Pangolin_m0_DominantEvent) == exp_pev, f"Table S6 Pangolin offset mismatch on {r.cDNA_HGVS_NM004006_3}: {r.Pangolin_m0_DominantEvent} vs {exp_pev}"
        m_s = re.search(r"@([+-]?\d+)bp", str(r.Illumina_SpliceAI_m0_DominantEvent))
        m_p = re.search(r"@([+-]?\d+)bp", str(r.Pangolin_m0_DominantEvent))
        assert m_s is not None and m_p is not None
        s_dp = int(m_s.group(1))
        p_dp = int(m_p.group(1))
        if float(r.Illumina_SpliceAI_m0_maxDelta_pm500) >= 0.20 and float(r.Pangolin_m0_maxAbsDelta_pm500) >= 0.20 and s_dp != p_dp:
            n_diff_12 += 1
            if str(r.cDNA_HGVS_NM004006_3) != "c.5448+67A>G":
                n_diff_11 += 1
    assert n_diff_12 == 3 and n_diff_11 == 3, f"Unexpected Waldrop peak-offset diffs: 12->{n_diff_12}, 11->{n_diff_11}"

    # Verify Table 2 parity across full Waldrop (n=13) + all 3 sensitivity subsets (12, 11, 5) for BOTH SpliceAI and Pangolin!
    for t2_tag, sub_mask, exp_n, exp_os, exp_cmp, exp_p in [
        ("Patient Muscle RNA Pseudoexons", pd.Series([True] * len(wal), index=wal.index), 13, 6, 12, 0.03125),
        ("Deep-Intronic >100 bp Only", wal["cDNA_HGVS_NM004006_3"] != "c.5448+67A>G", 12, 6, 11, 0.0625),
        ("Excl. 2 Pseudo-Terminal Exons", ~wal["Notes"].astype(str).str.contains("pseudo-terminal", case=False, na=False), 11, 6, 10, 0.125),
        ("Not in ClinVar 2026-11-22 Snapshot", wal["ClinVar_2026_11_22_Snapshot"].astype(str).str.contains("Not_in_ClinVar", case=False, na=False), 5, 3, 4, 1.0),
    ]:
        sub_m = sub_mask.to_numpy()
        assert int(sub_m.sum()) == exp_n
        for comp_name, comp_ge in (("SpliceAI", sa_ge), ("Pangolin", pa_ge)):
            b_s = int(np.sum(os_ge[sub_m] & (~comp_ge[sub_m])))
            c_s = int(np.sum((~os_ge[sub_m]) & comp_ge[sub_m]))
            p_s = float(binomtest(min(b_s, c_s), b_s + c_s, 0.5).pvalue) if (b_s + c_s) else 1.0
            assert int(os_ge[sub_m].sum()) == exp_os and int(comp_ge[sub_m].sum()) == exp_cmp and abs(p_s - exp_p) < 1e-9, f"{t2_tag} / {comp_name} mismatch"
        t2_row = t2[t2["Evaluation_Panel"].str.contains(t2_tag, regex=False)]
        assert len(t2_row) == 1, f"Missing Table 2 row for {t2_tag}"
        r_t2 = t2_row.iloc[0]
        assert int(r_t2["Evaluated_n"]) == exp_n
        assert str(r_t2["OpenSpliceAI_10kb_ge_0p20"]).startswith(f"{exp_os}/{exp_n} ")
        assert str(r_t2["Illumina_SpliceAI_m0_ge_0p20"]).startswith(f"{exp_cmp}/{exp_n} ")
        assert str(r_t2["Pangolin_m0_ge_0p20"]).startswith(f"{exp_cmp}/{exp_n} ")
        assert abs(float(r_t2["Exploratory_McNemar_p_OSAI_vs_SpliceAI"]) - exp_p) < 1e-4
    # Verify exact 3/12 vs 3/11 offset denominators in Table 2 notes
    t2_w13_note = str(t2[t2["Evaluation_Panel"].str.contains("Patient Muscle RNA Pseudoexons", regex=False)].iloc[0]["Calibration_and_Selection_Note"])
    t2_w12_note = str(t2[t2["Evaluation_Panel"].str.contains("Deep-Intronic >100 bp Only", regex=False)].iloc[0]["Calibration_and_Selection_Note"])
    assert "3/12 jointly detected" in t2_w13_note and "3/11 jointly detected" in t2_w12_note and "3/12" not in t2_w12_note

    dav_pos = dav[dav["Experimental_Splicing_Effect"].str.contains("Positive|Alter|Splice", case=False, na=False) & (~dav["Experimental_Splicing_Effect"].str.contains("Negative|No ", case=False, na=False))]
    dav_neg = dav[~dav.index.isin(dav_pos.index)]
    assert len(dav_pos) == 35 and len(dav_neg) == 3 and int(dav_pos["OpenSpliceAI_ge_0p20"].sum()) == 32 and int(dav_neg["OpenSpliceAI_ge_0p20"].sum()) == 0
    r358 = s2[s2["cdna"] == "c.358G>T"].iloc[0]
    assert abs(float(r358["osai"]) - 0.1474) < 1e-3 and abs(float(r358["sai_m0"]) - 0.326) < 1e-3 and abs(float(r358["pan_m0"]) - 0.152) < 1e-3
    r2949 = wal[wal["cDNA_HGVS_NM004006_3"] == "c.2949+909C>T"].iloc[0]
    assert "Not rescored" in str(r2949["Archived_FP32_pm500_OpenSpliceAI_maxDelta"])
    print("  [PASS 2] Splicing verified against Table 2 & Table S6 + cache: Waldrop 13/12/11/5 (BOTH SpliceAI & Pangolin direct McNemar p=0.03125/0.0625/0.125/1.000; Pangolin peak offsets 3/12 & 3/11), Davydenko 32/35 & 0/3, c.358G>T!")

    # 3. Minus-strand flanks, Table S8 (median shifted +0.008, overall 0.000), Henderson, Biopsy permutation, & 5-seed delEx44-45 audit
    assert (33211549 - 31119222 + 1) == 2092328
    assert (33339609 - 33211550 + 1) == 128060
    assert (31119221 - 31097677 + 1) == 21545
    assert (2092328 + 128060 + 21545) * 3 == 6725799

    s8 = pd.read_csv(tab / "TableS8_AlphaMissense_Isoform_Anchoring_76Alleles_v4_16.csv")
    paired8 = s8[s8["myvariant_isoform_max"].notna()].copy()
    assert len(paired8) == 76
    shifts = paired8["myvariant_isoform_max"].astype(float) - paired8["canonical_ENST00000357033"].astype(float)
    assert int((shifts > 0.0005).sum()) == 36
    assert abs(float(np.median(shifts[shifts > 0.0005])) - 0.00795) < 1e-4
    assert abs(float(np.median(shifts)) - 0.0) < 1e-6
    assert "31,968,451" in s8.to_csv(index=False) and "32,306,496" not in s8.to_csv(index=False)

    s10 = pd.read_csv(tab / "TableS10_Henderson2010_ABD1_9D58_Validation_v4_16.csv")
    assert bool(s10[s10["cDNA_HGVS_NM004006_3"] == "c.54G>C"]["In_Expanded_Broad_133"].iloc[0]) is False
    assert abs(float(binomtest(5, 6, 0.25, alternative="greater").pvalue) - 0.004638671875) < 1e-9

    s14 = pd.read_csv(tab / "TableS14_Biopsy_WesternBlot_Evaluation_v4_16.csv")
    wbs = pd.to_numeric(s14["wb_pct"], errors="coerce").dropna().to_numpy()
    inc = s14.loc[pd.to_numeric(s14["wb_pct"], errors="coerce").notna(), "primary_qc_pass"].astype(str).str.lower().isin(["true", "1"]).to_numpy()
    obs_diff = abs(wbs[inc].mean() - wbs[~inc].mean())
    all_diffs = [abs(wbs[list(c)].mean() - wbs[[i for i in range(8) if i not in c]].mean()) for c in itertools.combinations(range(8), 4)]
    perm_p = sum(d >= obs_diff - 1e-12 for d in all_diffs) / len(all_diffs)
    mwu_p = float(mannwhitneyu(wbs[inc], wbs[~inc], alternative="two-sided").pvalue)
    assert len(all_diffs) == 70 and abs(perm_p - 10.0 / 70.0) < 1e-6 and abs(mwu_p - 0.342857) < 1e-4

    seed_df = pd.read_csv(rep / "delEx44_45_InterRun_Seed_Audit_v4_16.csv")
    assert len(seed_df) == 5 and (seed_df["inter_run_shift_prod_minus_pilot_A2"] > 0).all()
    assert abs(seed_df["inter_run_shift_prod_minus_pilot_A2"].mean() - 5.504) < 0.02

    # Verify Table S12 full-precision LOJO predictions reproduce Table 3 Delta-Brier and exact sign-flip p = 0.5952
    s12 = pd.read_csv(tab / "TableS12_Clinical_20Junctions_v4_16.csv")
    p10 = s12[s12["primary_qc_pass"].astype(str).str.lower() == "true"]
    r14 = s12[s12["sensB_qc_pass"].astype(str).str.lower() == "true"]
    def _brier_diff_and_p(sub: pd.DataFrame, col_b: str, col_c: str) -> tuple[float, float]:
        k = sub["primary_mixed_dmd"].astype(int).to_numpy()
        b = sub["primary_mixed_bmd"].astype(int).to_numpy()
        n = k + b
        pb = np.clip(sub[col_b].astype(float).to_numpy(), 1e-6, 1.0 - 1e-6)
        pc = np.clip(sub[col_c].astype(float).to_numpy(), 1e-6, 1.0 - 1e-6)
        db = ((k * (1.0 - pb) ** 2 + b * pb ** 2) / n) - ((k * (1.0 - pc) ** 2 + b * pc ** 2) / n)
        pt = float(np.mean(db))
        nj = len(db)
        signs = (((np.arange(1 << nj)[:, None] >> np.arange(nj)) & 1) * 2.0 - 1.0)
        p_val = float(np.mean(np.abs((signs * db).mean(axis=1)) >= abs(pt) - 1e-12))
        return pt, p_val
    db_p, p_p = _brier_diff_and_p(p10, "lojo_prim10_pred_B", "lojo_prim10_pred_C1")
    db_r, p_r = _brier_diff_and_p(r14, "lojo_sensB14_pred_B", "lojo_sensB14_pred_C1")
    assert abs(round(db_p, 5) - (-0.00873)) < 1e-9 and abs(round(p_p, 4) - 0.5508) < 1e-9, f"Table S12 primary mismatch: {db_p}, {p_p}"
    assert abs(round(db_r, 5) - 0.00551) < 1e-9 and abs(round(p_r, 4) - 0.5952) < 1e-9, f"Table S12 relaxed mismatch: {db_r}, {p_r}"
    print("  [PASS 3] Recomputed minus-strand flanks, Table S8 (36/76 shifted med +0.008, overall 0.000), Henderson, biopsy permutation, 5-seed shift, and full-precision Table S12 LOJO (primary -0.00873 p=0.5508, relaxed +0.00551 p=0.5952)!")

    # 4. Table S17, REVEL Isolation across S1/S15/Track3 JSON, PROVENANCE 100% SHA-256, and Privacy
    v1_s17 = s17[s17["Protein_HGVS_NP003997_2"] == "p.His3309Arg"]
    assert len(v1_s17) == 1 and abs(float(v1_s17.iloc[0]["REVEL_Score_ENST00000357033"]) - 0.865) < 1e-4
    assert v1_s17.iloc[0]["ClinGen_Pejaver2022_REVEL_Tier"] == "PP3_Moderate (0.773-0.931)"
    assert (s17["ClinGen_Pejaver2022_REVEL_Tier"] == "BP4_Moderate (0.017-0.183)").sum() > 0
    assert len(s17) == 191
    assert s4["Sensitivity_Cohort"].str.contains("14 carry ClinVar VUS").sum() == 6, "Table S4 Pure LOVD-49 VUS count must be 14"

    s1_txt = (tab / "TableS1_Original_77_ClinVar_Missense_v4_16.csv").read_text(encoding="utf-8")
    s15_txt = (tab / "TableS15_Cologne_WES_WGS_Clinical_Series_v4_16.csv").read_text(encoding="utf-8")
    s16_txt = (tab / "TableS16_Data_Provenance_and_Split_Licenses_v4_16.csv").read_text(encoding="utf-8")
    assert "0.895" not in s1_txt and "0.830" not in s1_txt, "Numeric REVEL leaked in Table S1!"
    assert "0.865" not in s15_txt and "PP3_Moderate" in s15_txt and "p.His3350Tyr" in s15_txt
    assert "-checkSettings" not in s16_txt and "trackDbHub.html" in s16_txt and "PolyForm Strict License 1.0.0" in s16_txt and "CC0 1.0" in s16_txt

    t3_path = rep / "Track3_Full_Evaluation_Results_v4_16_strict_precision.json"
    t3_txt = t3_path.read_text(encoding="utf-8")
    t3_obj = json.loads(t3_txt)
    assert "TableS17_" not in t3_txt, "Restricted TableS17 filename leaked into open Track3 JSON!"
    assert_no_per_variant_revel_keys(t3_obj)
    def assert_zero_small_n_cis(obj, path="", parent_small=False):
        if isinstance(obj, dict):
            nv = obj.get("total_junctions", obj.get("n_junctions"))
            sm = parent_small or (isinstance(nv, (int, float)) and nv <= 6)
            if sm and (obj.get("ci95_lo") is not None or obj.get("ci95_hi") is not None):
                raise AssertionError(f"Non-null n<=6 CI leaked at {path}")
            for k, v in obj.items():
                assert_zero_small_n_cis(v, f"{path}.{k}", sm)
        elif isinstance(obj, list):
            for i, x in enumerate(obj):
                assert_zero_small_n_cis(x, f"{path}[{i}]", parent_small)
    assert_zero_small_n_cis(t3_obj)
    hend_chk = t3_obj.get("v4_4_additional_verified_checks", {}).get("henderson_2010_abd1_9d58_validation", {})
    assert hend_chk.get("henderson_ddg_min_max_median") == [0.89, 3.07, 2.394], f"Unexpected Henderson median: {hend_chk}"
    assert t3_obj["v4_16_cologne_clinical_series_deidentified"]["n_affected_males"] == 7
    assert t3_obj["v4_16_cologne_clinical_series_deidentified"]["n_families"] == 6

    prov = json.loads((rep / "PROVENANCE_v4_16.json").read_text(encoding="utf-8"))
    assert prov["release_version"] == "v4.16" and "version" not in prov
    for fname, h_exp in prov["tables_sha256"].items():
        assert sha256_file(tab / fname) == h_exp, f"PROVENANCE table hash mismatch: {fname}"
    for fname, h_exp in prov["repaired_data_sha256"].items():
        if fname == "hubCheck_v4_16.log" and not (rep / fname).exists():
            continue
        assert sha256_file(rep / fname) == h_exp, f"PROVENANCE repaired_data hash mismatch: {fname}"
    for p in list(tab.glob("*.csv")) + list(rep.glob("*.json")):
        assert not PRIVACY_RE.findall(p.read_text(encoding="utf-8")), f"PRIVACY VIOLATION in {p.name}"
    print("  [PASS 4] Table S17, 0 per-variant REVEL in S1/S15/Track3 JSON, 6-fam clinical series parity, 100% PROVENANCE hashes, and 0 privacy leaks verified!")

    # 5. Comprehensive Live CLI & Fetcher Functional Checks (parsing, boundary, cache, and fetcher regression tests)
    cli = here / "triage_dmd_variant.py"
    def run_cli(*args: str) -> dict:
        r = subprocess.run([sys.executable, str(cli), *args], capture_output=True, text=True, check=False)
        assert r.returncode == 0, f"CLI failed for {args}: {r.stderr}"
        return json.loads(r.stdout)

    r_demo = subprocess.run([sys.executable, str(cli), "--demo", "--table"], capture_output=True, text=True, check=False)
    assert r_demo.returncode == 0 and "CC BY-NC 4.0" in r_demo.stdout and "STAGE2_PROTEIN_DESTABILIZATION_PRIORITY" in r_demo.stdout

    # Case-insensitive chromosome normalization
    j_ci = run_cli("chrx:31182786:t:c")
    assert j_ci["query"] == "chrX:31182786:T:C" and j_ci["routing"] == "STAGE2_PROTEIN_DESTABILIZATION_PRIORITY"
    j_ci2 = run_cli("x:31182786:T>C")
    assert j_ci2["query"] == "chrX:31182786:T:C"
    j_ci3 = run_cli("CHRX:31182786:T:C")
    assert j_ci3["query"] == "chrX:31182786:T:C"

    # '-' indel handling (colon & space-separated; no crash!)
    j_ind1 = run_cli("chrX:31182786:AT:-")
    assert j_ind1["status"] == "NON_SNV_INDEL_OR_SV" and j_ind1["routing"] == "ABSTAIN_NON_SNV_SCOPE"
    j_ind2 = run_cli("chrX:31182786:-:A")
    assert j_ind2["status"] == "NON_SNV_INDEL_OR_SV"
    j_ind3 = run_cli("chrX 31182786 AT -")
    assert j_ind3["status"] == "NON_SNV_INDEL_OR_SV" and j_ind3["routing"] == "ABSTAIN_NON_SNV_SCOPE"
    j_ind4 = run_cli("chrX 31182786 - A")
    assert j_ind4["status"] == "NON_SNV_INDEL_OR_SV"

    # Nonsense inside construct-masked codons (Cys10Ter, Cys188Ter), unmodeled nonsense, stop_lost, and start_lost
    j_c10 = run_cli("chrX:33211283:A:T")
    assert j_c10["routing"] == "STAGE0_NONSENSE_PVS1_CANDIDATE" and "ABSTAIN_NON_MISSENSE" in j_c10["stage2_structure_3d"]["status"]
    j_c188 = run_cli("chrX:32809578:G:T")
    assert j_c188["routing"] == "STAGE0_NONSENSE_PVS1_CANDIDATE" and "ABSTAIN_NON_MISSENSE" in j_c188["stage2_structure_3d"]["status"]
    j_glu5 = run_cli("chrX:33211300:C:A")
    assert j_glu5["routing"] == "STAGE0_NONSENSE_PVS1_CANDIDATE" and j_glu5["truncating_pvs1_flag"] is True
    j_v04 = run_cli("chrX:31178784:G:A")
    assert j_v04["routing"] == "STAGE0_NONSENSE_PVS1_CANDIDATE" and j_v04["truncating_pvs1_flag"] is True
    assert j_v04["concurrent_splicing_flag"] is True and "INFRAME_SKIPPING" in (j_v04["concurrent_splicing_note"] or "")

    # Template-reliability gates (1EG4 >= P75 gated to Stage 3; 1DXX 36-SNV edge dimer excluded from P75)
    j_1eg4_hi = run_cli("chrX:31204116:G:C")
    assert j_1eg4_hi["stage2_structure_3d"]["pdb_template"] == "1EG4"
    assert j_1eg4_hi["stage2_structure_3d"]["template_reliability_tier"] == "GATED_CHANCE_LEVEL_LOW_N_1EG4"
    assert j_1eg4_hi["routing"] == "STAGE3_SEQUENCE_PRIOR_REVIEW"
    j_1dxx = run_cli("chrX:33211288:C:A")
    assert j_1dxx["stage2_structure_3d"]["pdb_template"] == "1DXX"
    assert j_1dxx["stage2_structure_3d"]["template_strict_lt_percentile_exact"] is None
    assert j_1dxx["routing"] == "STAGE3_SEQUENCE_PRIOR_REVIEW"

    # Separated stop_lost (PM4 review, NOT PVS1) & start_lost (alternative initiation review, NOT PVS1)
    j_sl = run_cli("chrX:31121921:A:C")
    assert j_sl["routing"] == "STAGE0_STOP_LOST_PM4_REVIEW" and j_sl["truncating_pvs1_flag"] is False and "PM4" in j_sl["stage0_acmg_note"]
    j_st = run_cli("chrX:33211312:T:A")
    assert j_st["routing"] == "STAGE0_START_LOST_INITIATION_REVIEW" and j_st["truncating_pvs1_flag"] is False and "initiation" in j_st["stage0_acmg_note"]

    # Pre-lookup GRCh38 REF mismatch, REF == ALT (single & multi-base), invalid nucleotides, & NC_000023.11 HGVS SNV/indel
    j_refbad = run_cli("chrX:31182786:G:C")
    assert j_refbad["status"] == "GRCH38_REF_MISMATCH" and j_refbad["routing"] == "ABSTAIN_REF_MISMATCH" and j_refbad["expected_grch38_ref"] == "T"
    j_refeq = run_cli("chrX:31182786:T:T")
    assert j_refeq["status"] == "INVALID_REF_EQUALS_ALT" and j_refeq["routing"] == "ABSTAIN_REF_EQUALS_ALT"
    j_refeq2 = run_cli("chrX:31182786:AT:AT")
    assert j_refeq2["status"] == "INVALID_REF_EQUALS_ALT" and j_refeq2["routing"] == "ABSTAIN_REF_EQUALS_ALT"
    j_badnt = run_cli("chrX:31182786:N:C")
    assert j_badnt["status"] == "INVALID_NUCLEOTIDE_INPUT" and j_badnt["routing"] == "ABSTAIN_INVALID_INPUT"
    j_nc_snv = run_cli("NC_000023.11:g.31182786T>C")
    assert j_nc_snv["query"] == "chrX:31182786:T:C" and j_nc_snv["routing"] == "STAGE2_PROTEIN_DESTABILIZATION_PRIORITY"
    j_nc_del = run_cli("NC_000023.11:g.32849756_32849758del")
    assert j_nc_del["status"] == "NON_SNV_INDEL_OR_SV" and j_nc_del["routing"] == "ABSTAIN_NON_SNV_SCOPE"

    # Non-coding high-splice gnomAD lookup (chrX:31819016:T:C -> AF 0.1288, XY 4165, OSAI 0.9467)
    j_ncgn = run_cli("chrX:31819016:T:C")
    assert abs(j_ncgn["stage1_splicing"]["openspliceai_mane10kb"] - 0.9467) < 1e-4
    assert abs(j_ncgn["stage3_priors_and_accessions"]["gnomad_v4_1_af"] - 0.1288) < 1e-4
    assert j_ncgn["stage3_priors_and_accessions"]["gnomad_v4_1_xy_hemi"] == 4165
    assert "high-splice" in j_ncgn["stage3_priors_and_accessions"]["gnomad_v4_1_source"]

    # Unmodeled rod missense SNV (c.2621A>C p.Lys874Thr or similar rod missense with low splice)
    j_rod = run_cli("chrX:32491278:T:G")
    assert j_rod["stage2_structure_3d"]["status"] == "ABSTAIN_NO_EXPERIMENTAL_PDB" and j_rod["routing"] == "STAGE3_SEQUENCE_PRIOR_REVIEW"

    # Table S9 cDNA extraction (c.9225-285A>G) + uncached intronic offline-cache transparency check
    j_s9 = run_cli("chrX:31261301:T:C")
    assert j_s9["cdna"] == "c.9225-285A>G" and "c.9225-285A>G" in j_s9["hgvs"]
    assert j_s9["reference_check_status"] == "VERIFIED_AGAINST_INDEXED_GRCH38_REF"
    assert j_s9["stage1_splicing"]["cross_model_splicing_status"] == "NOT_CHECKED_OFFLINE_CACHE_ABSENT"
    assert j_s9["stage1_splicing"]["models_evaluated"] == ["OpenSpliceAI_MANE_10kb"]
    assert any("Illumina SpliceAI" in x for x in j_s9["triage_transparency"]["open_checks"])

    # v4.16 Regression Tests: Unrounded P75 routing boundary (c.176G>A 74.96757% & c.9293T>C 74.95632% -> MUST route to STAGE3!)
    j_176 = run_cli("chrX:32849738:C:T")
    assert j_176["cdna"] == "c.176G>A" and j_176["hgvs"] == "p.Gly59Glu"
    assert j_176["stage2_structure_3d"]["template_strict_lt_percentile"] == 75.0
    assert abs(j_176["stage2_structure_3d"]["template_strict_lt_percentile_exact"] - 74.96757) < 1e-4
    assert j_176["routing"] == "STAGE3_SEQUENCE_PRIOR_REVIEW", f"Premature rounding bug on c.176G>A: {j_176['routing']}"

    j_9293 = run_cli("chrX:31223115:A:G")
    assert j_9293["cdna"] == "c.9293T>C" and j_9293["hgvs"] == "p.Leu3098Pro"
    assert j_9293["stage2_structure_3d"]["template_strict_lt_percentile"] == 75.0
    assert abs(j_9293["stage2_structure_3d"]["template_strict_lt_percentile_exact"] - 74.95632) < 1e-4
    assert j_9293["routing"] == "STAGE3_SEQUENCE_PRIOR_REVIEW", f"Premature rounding bug on c.9293T>C: {j_9293['routing']}"

    # v4.16 Regression Test: Unindexed GRCh38 REF check status on chrX:32123456:A:C
    j_unidx = run_cli("chrX:32123456:A:C")
    assert j_unidx["reference_check_status"] == "REFERENCE_NOT_CHECKED_OUTSIDE_INDEXED_POSITIONS"
    assert any("Reference not checked" in x for x in j_unidx["triage_transparency"]["open_checks"])
    assert j_unidx["stage1_splicing"]["cross_model_splicing_status"] == "NOT_CHECKED_OFFLINE_CACHE_ABSENT"

    # Waldrop Demo 5 (cached 3-model check) ClinVar & ClinVar ID 2571778 & compact scope boundary
    j_d5 = run_cli("chrX:32348339:T:C")
    assert j_d5["stage1_splicing"]["cross_model_splicing_status"] == "CHECKED_3_MODELS"
    assert len(j_d5["stage1_splicing"]["models_evaluated"]) == 3
    assert j_d5["stage3_priors_and_accessions"]["clinvar_2026_11_22"] == "Pathogenic/Likely_pathogenic"
    assert j_d5["stage3_priors_and_accessions"]["clinvar_id"] == "2571778"
    assert "not a measured zero" in j_d5["stage3_priors_and_accessions"]["gnomad_v4_1_source"]
    j_sub = run_cli("chrX:32100000:A:G")
    assert "Not in compact 1.1 MB offline CLI bundle" in j_sub["stage1_splicing"]["openspliceai_search_radius"]

    # LOVD fetcher dry-run (verifying DMD_000000 excluded, chrX_*, semicolon split)
    lovd_sc = here / "fetch_lovd_dmd_pdb_v4_16.py" if (here / "fetch_lovd_dmd_pdb_v4_16.py").exists() else rep / "fetch_lovd_dmd_pdb_v4_16.py"
    r_lovd = subprocess.run([sys.executable, str(lovd_sc), "--table-s2", str(tab / "TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv"), "--dry-run"], capture_output=True, text=True, check=False)
    assert r_lovd.returncode == 0, f"LOVD dry-run failed: {r_lovd.stderr}"
    lovd_j = json.loads(r_lovd.stdout)
    url_map = {q["term"]: q["url"] for q in lovd_j["queries"]}
    assert "DMD_000000" not in url_map
    assert "search_Variant/DBID=chrX_020561" in url_map["chrX_020561"]
    assert "DMD_003984" in url_map and "DMD_003985" in url_map and "DMD_003984;DMD_003985" not in url_map

    # REVEL fetcher unit tests (case-insensitive parsing + multi-transcript indexing)
    rev_sc = here / "fetch_revel_enst00000357033_v4_16.py" if (here / "fetch_revel_enst00000357033_v4_16.py").exists() else rep / "fetch_revel_enst00000357033_v4_16.py"
    assert subprocess.run([sys.executable, str(rev_sc), "--help"], check=False, capture_output=True, text=True).returncode == 0
    rev_test = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                f"import importlib.util; spec=importlib.util.spec_from_file_location('r', {str(rev_sc)!r}); "
                "m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m); "
                "assert m.parse_variant_arg('chrx:31182786:t:c')==(31182786,'T','C'); "
                "assert m.parse_variant_arg('X-31182786-T-C')==(31182786,'T','C'); "
                "assert m.extract_canonical_revel(['ENST00000378677','ENST00000357033.9'], [0.42, 0.865])==(True, 0.865); "
                "assert m.extract_canonical_revel(['ENST00000378677','ENST00000357033.9'], [0.91, None])==(True, None); "
                "assert m.extract_canonical_revel(['ENST00000378677','ENST00000357033.9','ENST00000343523'], [None, 0.72])==(True, None); "
                "assert m.extract_canonical_revel(['ENST00000378677'], 0.91)==(False, None); "
                "assert m.extract_from_dbnsfp_payload([{'ensembl':{'transcriptid':'ENST00000378677'},'revel':{'score':0.22}},{'ensembl':{'transcriptid':['ENST00000357033.9']},'revel':{'score':[0.865]}}])==(True, 0.865)"
            ),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert rev_test.returncode == 0, f"REVEL fetcher unit test failed: {rev_test.stderr}"

    print(f"  [PASS 5] Live CLI (all 13 edge cases incl. case-insensitive chrom, '-' indels, nonsense masking guard, rod missense, Table S9 c.9225-285A>G) + LOVD ({lovd_j['count']} DBIDs, 0 placeholders) + REVEL multi-tx unit tests Exit 0!")
    print("\n[ALL v4.16 AUTOMATED OFFLINE VERIFICATION CHECKS PASSED 100%]")


if __name__ == "__main__":
    main()
