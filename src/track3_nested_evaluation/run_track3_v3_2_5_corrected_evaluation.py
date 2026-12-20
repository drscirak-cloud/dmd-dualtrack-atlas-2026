"""Track 3 (Protocol v3.2.5 Corrected Release): Unblinded Evaluation (Post-Unblinding Audit Release).

VERSIONED CHANGE FROM v3.2.4 (run_track3_v3_2_4_full_unblinded_evaluation.py):
1. EXACT ONE-LINE CLINICAL FEATURE FIX in build_design_matrix():
   - Replaced erroneous string comparison "Derived_94_124aa_HybridLike" (always 0 across all rows)
     with exact Track-2 column value "Length_InRange_94_124AA" (present in 57/246 deletions,
     7/10 strict primary clinical junctions, and 10/14 Option-B sensitivity clinical junctions).
   - Preserved identical frozen inputs, LOJO/GroupKFold splits, C_GRID = [0.05, 0.2, 1.0, 5.0],
     10,000 junction-cluster bootstrap draws (seed = 2026), and exact sign-flip permutation tests.
2. ADDED POST-UNBLINDING SENSITIVITY & EXACT-TEST ANALYSES (without altering primary folds):
   - Investigation II: Same-10-junction sensitivity under Option-B QC values.
   - Investigation I: Exact two-sided Spearman permutation p-values (n = 4, n = 5, n = 8,
     and n = 7 excluding Pat. 5648 delEx14-53) plus strict-included vs. strict-excluded
     median dystrophin summary (61.05% vs. 23.50%).
   - Strand 2 Missense:
     * Paired bootstrap Delta-AUC (95% CI, B = 10,000, seed = 2026) directly comparing the
       exploratory composite structure score (ThermoMPNN + Zn2+ loss flag) against canonical
       AlphaMissense and REVEL in the frozen 49-allele narrow-protein ExpPDB panel.
     * Sensitivity subset excluding DMD_MS_040 (c.1310C>G, p.Ala437Gly; n = 48: 8 P/LP + 40 B/LB).
     * Explicit ZZ-domain 8YT8 benchmark rows (n = 5: 3 P/LP + 2 B/LB), separating rank AUC
       from clinical pathogenicity threshold false positives.
     * Explicit exploratory label for the +10 additive Zn2+ rank score (qualitative ligand loss
       was specified prior to unblinding; the numerical +10 constant had no dated pre-unblinding specification).
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from scipy import stats
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import average_precision_score, log_loss, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "tables"
PROD = TABLES / "v3_2_3_production_outputs"
T3_PRIOR = TABLES / "track3_evaluation"
T3_OUT = TABLES / "track3_evaluation_v3_2_5"

EXPECTED_INPUT_SHA256 = {
    PROD / "track1_sr_junctions_3d_features_v3_2_3.csv": "27acbba9918a428f7aa522f18874053b936565c5ea72db1db81028377b00228f",
    PROD / "track1_sr_junctions_sensitivity_wt65_v3_2_4.csv": "ba3c878eef5b653c215e8859b83cf036d2616d2db5cb9817a47a2a5d6f239c0c",
    PROD / "track1_sr_junctions_per_seed_v3_2_3.csv": "816a2c0938fe74d9762f7dc67cec508c6dcf005f99fbb229ec63e0586ac6da75",
    PROD / "track1_missense_77_3d_features_v3_2_3.csv": "335ee7e6fd02ecd2848e704f265fd5c13d5b977e7969bc226229ce91ba596863",
    PROD / "track2_deletions_modelA_B_and_derivability_v3_2_3.csv": "503b1879ecd5b36e5781adbd67f3cef6140dbabf9b234ea99f73f675f933b7f6",
    PROD / "track2_missense_77_splicing_am_revel_v3_2_3.csv": "ad6d9f922000d05c4cb9d00ce0c44c97c24888d3e0a4af37184797557b2ed2a9",
    TABLES / "Table1A_Biopsy_PatientLevel_RNA_WB_IHC_Audit_v3_2_1.csv": "4e52afb394f754cde3f78df7a4724e7e55a7bedd3cd4be0024e9a06a4e0db33c",
    TABLES / "Table2_InvestigationII_Master_Cleaned_v3_2_1.csv": "e211b295fca176704a510162a862a501587a400248522899aa01eeb1f8fd2535",
    TABLES / "Table3C_77_Benchmark_Missense_Alleles_v3_2_1.csv": "e591c5660c1e11e4b1ad1c6366e7ca3228ee578ed7a3051634f487a87605c9fd",
    T3_PRIOR / "track3_missense_blinding_key_v3_2_1.csv": "8946fdb91394093a2032472b4b03d67a938ad98bf1cde47bd0eb43e9485f8358",
}

C_GRID = [0.05, 0.2, 1.0, 5.0]
N_BOOT_BRIER = 10000
N_BOOT_AUC = 10000


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def verify_all_frozen_inputs() -> dict[str, str]:
    verified = {}
    missing = [p for p in EXPECTED_INPUT_SHA256 if not p.exists()]
    if missing:
        raise FileNotFoundError(
            "Missing upstream v3.2.3 frozen input CSVs (expected in full repository checkout, not standalone peer-review ZIP). "
            "To reproduce all v4.16 bootstrap CIs and Table 3 deletion sensitivities directly from archived CSVs inside "
            "publication_v4_16/, run: python3 code_reproducibility/recompute_all_bootstraps_and_table3_v4_16.py\n"
            f"First missing path: {missing[0]}"
        )
    for p, exp in EXPECTED_INPUT_SHA256.items():
        obs = sha256(p)
        assert obs == exp, f"SHA-256 mismatch for {p.name}: {obs} != {exp}"
        verified[p.name] = obs
    print(f"[PASS] All {len(verified)}/10 frozen Phase-1C/Phase-2/v3.2.4 input SHA-256 checksums verified!")
    return verified


def exact_spearman_two_sided_p(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """Exact two-sided permutation p-value for Spearman rank correlation (n <= 9)."""
    n = len(x)
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    obs = float(np.corrcoef(rx, ry)[0, 1])
    assert n <= 9, "Exact enumeration intended for n <= 9"
    rx_c = rx - np.mean(rx)
    ry_c = ry - np.mean(ry)
    denom = float(np.sqrt(np.sum(rx_c ** 2) * np.sum(ry_c ** 2)))
    extreme = 0
    total = 0
    for perm in itertools.permutations(ry_c):
        total += 1
        r_perm = float(np.dot(rx_c, perm) / denom)
        if abs(r_perm) >= abs(obs) - 1e-12:
            extreme += 1
    return obs, float(extreme / total)


def build_design_matrix(df: pd.DataFrame, model_tier: str, include_edystrophin: bool = True) -> np.ndarray:
    """Nested feature matrices matching original protocol (post-unblinding label fix applied)."""
    # ONE-LINE CORRECTION vs v3.2.4: exact frozen Track-2 category string "Length_InRange_94_124AA"
    in_range = (df["modelA_derived_hybrid_repeat_length_class_94_124aa"].astype(str) == "Length_InRange_94_124AA").astype(float).to_numpy()
    cols_a = [
        df["modelA_rel_5p_pos"].astype(float).to_numpy(),
        df["modelA_rel_3p_pos"].astype(float).to_numpy(),
        df["modelA_deleted_aa_cds_exact"].astype(float).to_numpy(),
        df["modelA_loses_r16_17_nnos"].astype(float).to_numpy(),
        df["modelA_loses_hinge_3"].astype(float).to_numpy(),
        df["modelA_affects_dp140_5utr"].astype(float).to_numpy(),
        df["modelA_affects_dp140_cds"].astype(float).to_numpy(),
        in_range,
    ]
    if include_edystrophin:
        ed = df["modelA_edystrophin_published_repeat_class"].astype(str)
        cols_a.extend([
            (ed == "Hybrid").astype(float).to_numpy(),
            (ed == "Fractional").astype(float).to_numpy(),
            (~ed.isin(["Hybrid", "Fractional"])).astype(float).to_numpy(),
        ])

    cols_b = [
        df["modelB_deletion_length_mod7_offset"].astype(float).to_numpy(),
        df["modelB_junction_kd_delta"].astype(float).to_numpy(),
        df["modelB_junction_charge_delta"].astype(float).to_numpy(),
        df["modelB_junction_pro_gly_delta"].astype(float).to_numpy(),
        df["modelB_junction_hydrophobic_moment_delta"].astype(float).to_numpy(),
    ]

    if model_tier == "A":
        cols = cols_a
    elif model_tier == "B":
        cols = cols_a + cols_b
    elif model_tier == "C1":
        cols = cols_a + cols_b + [df["primary_delta_sasa_hydrophobic_junction_A2"].astype(float).to_numpy()]
    elif model_tier == "C_full":
        cols = cols_a + cols_b + [
            df["primary_delta_sasa_hydrophobic_junction_A2"].astype(float).to_numpy(),
            df["primary_delta_core_contacts"].astype(float).to_numpy(),
            df["primary_backbone_strain_deg"].astype(float).to_numpy(),
        ]
    elif model_tier == "A_plus_3D1":
        cols = cols_a + [df["primary_delta_sasa_hydrophobic_junction_A2"].astype(float).to_numpy()]
    elif model_tier == "3D_only_dSASA":
        cols = [df["primary_delta_sasa_hydrophobic_junction_A2"].astype(float).to_numpy()]
    else:
        raise ValueError(model_tier)
    return np.column_stack(cols)


def expand_patients(j_df: pd.DataFrame, dmd_col: str, bmd_col: str, equal_junction_weight: bool) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    ys, j_idxs, ws = [], [], []
    for idx, r in enumerate(j_df.itertuples(index=False)):
        k = int(getattr(r, dmd_col))
        b = int(getattr(r, bmd_col))
        n = k + b
        assert n > 0
        w = (1.0 / n) if equal_junction_weight else 1.0
        for _ in range(k):
            ys.append(1)
            j_idxs.append(idx)
            ws.append(w)
        for _ in range(b):
            ys.append(0)
            j_idxs.append(idx)
            ws.append(w)
    return np.asarray(ys, dtype=int), np.asarray(j_idxs, dtype=int), np.asarray(ws, dtype=float)


def fit_predict_nested_logreg(
    X_train_j: np.ndarray,
    j_df_train: pd.DataFrame,
    X_test_j: np.ndarray,
    dmd_col: str,
    bmd_col: str,
    equal_junction_weight: bool,
) -> tuple[np.ndarray, float]:
    y_tr, g_tr, w_tr = expand_patients(j_df_train, dmd_col, bmd_col, equal_junction_weight)
    X_tr_pat = X_train_j[g_tr]
    if len(np.unique(y_tr)) < 2:
        p_const = float(np.average(y_tr, weights=w_tr))
        return np.full(len(X_test_j), p_const, dtype=float), 0.0

    uniq_g = np.unique(g_tr)
    best_c, best_brier = 1.0, float("inf")
    if len(uniq_g) >= 4:
        for c_val in C_GRID:
            inner_preds = np.zeros_like(y_tr, dtype=float)
            for g_hold in uniq_g:
                m_in = (g_tr != g_hold)
                m_va = (g_tr == g_hold)
                if len(np.unique(y_tr[m_in])) < 2:
                    inner_preds[m_va] = float(np.average(y_tr[m_in], weights=w_tr[m_in]))
                    continue
                sc = StandardScaler()
                Xin = sc.fit_transform(X_tr_pat[m_in])
                Xva = sc.transform(X_tr_pat[m_va])
                clf = LogisticRegression(C=c_val, max_iter=2000, solver="lbfgs")
                clf.fit(Xin, y_tr[m_in], sample_weight=w_tr[m_in])
                inner_preds[m_va] = clf.predict_proba(Xva)[:, 1]
            brier_c = float(np.average((inner_preds - y_tr) ** 2, weights=w_tr))
            if brier_c < best_brier:
                best_brier, best_c = brier_c, c_val

    sc_f = StandardScaler()
    X_tr_sc = sc_f.fit_transform(X_tr_pat)
    X_te_sc = sc_f.transform(X_test_j)
    clf_f = LogisticRegression(C=best_c, max_iter=2000, solver="lbfgs")
    clf_f.fit(X_tr_sc, y_tr, sample_weight=w_tr)
    return clf_f.predict_proba(X_te_sc)[:, 1], best_c


def run_cv_comparison(
    j_df: pd.DataFrame,
    dmd_col: str,
    bmd_col: str,
    equal_junction_weight: bool,
    cv_mode: str = "LOJO",
    include_edystrophin: bool = True,
    models: tuple[str, ...] = ("Null", "A", "B", "C1", "C_full", "A_plus_3D1", "3D_only_dSASA"),
) -> dict[str, Any]:
    df = j_df.reset_index(drop=True)
    n_j = len(df)
    if cv_mode == "LOJO" or n_j <= 10:
        folds = [(np.array([i for i in range(n_j) if i != j]), np.array([j])) for j in range(n_j)]
    elif cv_mode == "GroupKFold10":
        gkf = GroupKFold(n_splits=10)
        rng_sh = np.random.default_rng(2026)
        perm = rng_sh.permutation(n_j)
        groups = np.arange(n_j)
        folds = [(perm[tr], perm[te]) for tr, te in gkf.split(perm, groups=groups)]
    else:
        raise ValueError(cv_mode)

    preds_j: dict[str, np.ndarray] = {m: np.zeros(n_j, dtype=float) for m in models}
    for tr_idx, te_idx in folds:
        df_tr = df.iloc[tr_idx].reset_index(drop=True)
        for m in models:
            if m == "Null":
                y_tr, _, w_tr = expand_patients(df_tr, dmd_col, bmd_col, equal_junction_weight)
                preds_j[m][te_idx] = float(np.average(y_tr, weights=w_tr))
            else:
                X_all = build_design_matrix(df, m, include_edystrophin=include_edystrophin)
                p_te, _ = fit_predict_nested_logreg(X_all[tr_idx], df_tr, X_all[te_idx], dmd_col, bmd_col, equal_junction_weight)
                preds_j[m][te_idx] = p_te

    k_arr = df[dmd_col].astype(int).to_numpy()
    b_arr = df[bmd_col].astype(int).to_numpy()
    n_arr = k_arr + b_arr
    j_weights = np.ones(n_j, dtype=float) if equal_junction_weight else n_arr.astype(float)
    j_weights_norm = j_weights / np.sum(j_weights)

    brier_per_j: dict[str, np.ndarray] = {}
    metrics_by_model: dict[str, dict[str, Any]] = {}
    y_pat, g_pat, w_pat = expand_patients(df, dmd_col, bmd_col, equal_junction_weight)

    for m in models:
        p = np.clip(preds_j[m], 1e-6, 1.0 - 1e-6)
        bj = (k_arr * (1.0 - p) ** 2 + b_arr * (p ** 2)) / n_arr
        brier_per_j[m] = bj
        p_pat = p[g_pat]
        metrics_by_model[m] = {
            "brier": round(float(np.sum(j_weights_norm * bj)), 5),
            "log_loss": round(float(log_loss(y_pat, p_pat, sample_weight=w_pat, labels=[0, 1])), 5),
            "roc_auc": round(float(roc_auc_score(y_pat, p_pat, sample_weight=w_pat)), 4) if len(np.unique(y_pat)) == 2 else None,
            "mean_pred_prob": round(float(np.sum(j_weights_norm * p)), 4),
        }

    rng = np.random.default_rng(2026)
    boot_idx = rng.integers(0, n_j, size=(N_BOOT_BRIER, n_j))
    paired: dict[str, dict[str, Any]] = {}
    pairs_to_eval = [
        ("B_minus_C1", "B", "C1"),
        ("B_minus_C_full", "B", "C_full"),
        ("A_minus_C1", "A", "C1"),
        ("A_minus_C_full", "A", "C_full"),
        ("A_minus_B", "A", "B"),
        ("A_minus_A_plus_3D1", "A", "A_plus_3D1"),
        ("Null_minus_3D_only_dSASA", "Null", "3D_only_dSASA"),
        ("Null_minus_A", "Null", "A"),
        ("Null_minus_B", "Null", "B"),
        ("Null_minus_C1", "Null", "C1"),
    ]
    for pname, m1, m2 in pairs_to_eval:
        if m1 not in brier_per_j or m2 not in brier_per_j:
            continue
        diff_j = brier_per_j[m1] - brier_per_j[m2]
        point = float(np.sum(j_weights_norm * diff_j))
        bw = j_weights[boot_idx]
        bd = diff_j[boot_idx]
        boot_est = np.sum(bw * bd, axis=1) / np.sum(bw, axis=1)
        ci_lo, ci_hi = float(np.percentile(boot_est, 2.5)), float(np.percentile(boot_est, 97.5))
        if n_j <= 15:
            signs = (((np.arange(1 << n_j)[:, None] >> np.arange(n_j)) & 1) * 2.0 - 1.0)
            perm_vals = (signs * diff_j) @ j_weights_norm
            p_perm = float(np.mean(np.abs(perm_vals) >= abs(point) - 1e-12))
        else:
            signs = rng.choice([-1.0, 1.0], size=(20000, n_j))
            perm_vals = (signs * diff_j) @ j_weights_norm
            p_perm = float((1 + np.sum(np.abs(perm_vals) >= abs(point) - 1e-12)) / (len(perm_vals) + 1))
        paired[pname] = {
            "delta_brier": round(point, 5),
            "ci95_lo": round(ci_lo, 5),
            "ci95_hi": round(ci_hi, 5),
            "p_perm_two_sided": round(p_perm, 4),
            "junctions_improved": int(np.sum(diff_j > 1e-9)),
            "junctions_worsened": int(np.sum(diff_j < -1e-9)),
            "total_junctions": n_j,
        }

    return {
        "n_junctions": n_j,
        "n_patients": int(np.sum(n_arr)),
        "n_dmd": int(np.sum(k_arr)),
        "n_bmd": int(np.sum(b_arr)),
        "n_dmd_junctions": int(np.sum(k_arr > 0)),
        "n_length_in_range_94_124aa": int((df["modelA_derived_hybrid_repeat_length_class_94_124aa"].astype(str) == "Length_InRange_94_124AA").sum()),
        "weighting": "equal_junction" if equal_junction_weight else "patient_weighted",
        "cv_mode": cv_mode,
        "metrics_by_model": metrics_by_model,
        "paired_brier_differences": paired,
        "predictions_by_junction": {m: [round(float(x), 5) for x in preds_j[m]] for m in models},
        "junction_ids": list(df["deletion_pattern_id"]),
    }


def eval_investigation_i_gherardi(
    t1_prim: pd.DataFrame,
    t1_sensb: pd.DataFrame,
    t1_sd: pd.DataFrame,
    t2_del: pd.DataFrame,
    t1a: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    gh = t1a[t1a["phase2_biochemical_role"].astype(str).str.startswith("Primaere_Zwischen_Naht_Serie_Gherardi_8_Naehte")].copy()
    assert len(gh) == 8
    gh["deletion_pattern_id"] = gh["deleted_exons"].astype(str).str.strip()
    gh["wb_pct"] = gh["frozen_blinded_wb_pct_numeric"].astype(float)

    sd_raw = t1_sd.groupby("deletion_pattern_id").agg(
        raw_all5_mean_dsasa=("delta_sasa_hydrophobic_junction_A2", lambda s: round(float(pd.to_numeric(s, errors="coerce").mean()), 2)),
        raw_all5_chim_plddt_mean=("chim_junc_mean_plddt", lambda s: round(float(pd.to_numeric(s, errors="coerce").mean()), 2)),
    ).reset_index()

    m = gh[["biopsy_audit_id", "patient_id", "deletion_pattern_id", "wb_pct", "clinical_severity_phenotype"]].merge(
        t2_del[[
            "deletion_pattern_id", "modelA_deleted_aa_cds_exact", "modelA_edystrophin_published_repeat_class",
            "modelA_derived_hybrid_repeat_length_class_94_124aa", "modelB_deletion_length_mod7_offset",
            "modelB_junction_kd_delta", "modelB_junction_hydrophobic_moment_delta",
        ]],
        on="deletion_pattern_id", how="left",
    ).merge(
        t1_prim[[
            "deletion_pattern_id", "junction_qc_pass", "n_triples_passed_qc",
            "primary_delta_sasa_hydrophobic_junction_A2", "seed_sd_delta_sasa_hydrophobic_A2",
            "primary_delta_core_contacts", "primary_backbone_strain_deg", "rank1_chim_junc_mean_plddt",
        ]].rename(columns={
            "junction_qc_pass": "primary_qc_pass",
            "n_triples_passed_qc": "primary_n_triples",
            "primary_delta_sasa_hydrophobic_junction_A2": "primary_delta_sasa_A2",
            "seed_sd_delta_sasa_hydrophobic_A2": "primary_seed_sd_A2",
            "rank1_chim_junc_mean_plddt": "primary_rank1_chim_plddt",
        }),
        on="deletion_pattern_id", how="left",
    ).merge(
        t1_sensb[[
            "deletion_pattern_id", "junction_qc_pass", "n_triples_passed_qc",
            "primary_delta_sasa_hydrophobic_junction_A2", "seed_sd_delta_sasa_hydrophobic_A2",
            "primary_delta_core_contacts", "primary_backbone_strain_deg",
        ]].rename(columns={
            "junction_qc_pass": "sensB_qc_pass",
            "n_triples_passed_qc": "sensB_n_triples",
            "primary_delta_sasa_hydrophobic_junction_A2": "sensB_delta_sasa_A2",
            "seed_sd_delta_sasa_hydrophobic_A2": "sensB_seed_sd_A2",
            "primary_delta_core_contacts": "sensB_delta_core_contacts",
            "primary_backbone_strain_deg": "sensB_backbone_strain_deg",
        }),
        on="deletion_pattern_id", how="left",
    ).merge(sd_raw, on="deletion_pattern_id", how="left")

    def summarize_wb_subset(sub: pd.DataFrame, dsasa_col: str, label: str) -> dict[str, Any]:
        y = sub["wb_pct"].astype(float).to_numpy()
        x_dsasa = sub[dsasa_col].astype(float).to_numpy()
        x_ed = (sub["modelA_edystrophin_published_repeat_class"].astype(str) == "Hybrid").astype(float).to_numpy()
        x_len = sub["modelA_deleted_aa_cds_exact"].astype(float).to_numpy()
        x_kd = sub["modelB_junction_kd_delta"].astype(float).to_numpy()
        n = len(sub)
        rho, p_rho_asymp = stats.spearmanr(x_dsasa, y)
        _, p_rho_exact = exact_spearman_two_sided_p(x_dsasa, y)
        r_p, p_r = stats.pearsonr(x_dsasa, y)

        def lojo_mae(X: np.ndarray | None) -> float:
            errs = []
            for i in range(n):
                m_tr = np.arange(n) != i
                if X is None:
                    pred = float(np.mean(y[m_tr]))
                else:
                    sc = StandardScaler()
                    Xtr = sc.fit_transform(X[m_tr])
                    Xte = sc.transform(X[i : i + 1])
                    reg = Ridge(alpha=1.0)
                    reg.fit(Xtr, y[m_tr])
                    pred = float(np.clip(reg.predict(Xte)[0], 0.0, 100.0))
                errs.append(abs(pred - y[i]))
            return round(float(np.mean(errs)), 2)

        mae_null = lojo_mae(None)
        mae_a = lojo_mae(np.column_stack([x_ed, x_len]))
        mae_b = lojo_mae(np.column_stack([x_ed, x_len, x_kd]))
        mae_c = lojo_mae(np.column_stack([x_ed, x_len, x_kd, x_dsasa]))
        mae_3d = lojo_mae(x_dsasa.reshape(-1, 1))

        loyo = []
        for i in range(n):
            mask = np.arange(n) != i
            rr, p_ex_loo = exact_spearman_two_sided_p(x_dsasa[mask], y[mask])
            rp, _ = stats.pearsonr(x_dsasa[mask], y[mask])
            loyo.append({
                "omitted_junction": str(sub.iloc[i]["deletion_pattern_id"]),
                "omitted_patient": str(sub.iloc[i]["patient_id"]),
                "spearman_rho": round(float(rr), 4),
                "spearman_p_exact_two_sided": round(float(p_ex_loo), 4),
                "pearson_r": round(float(rp), 4),
            })

        return {
            "regime": label,
            "n_junctions": n,
            "junctions": list(sub["deletion_pattern_id"]),
            "median_wb_pct": round(float(np.median(y)), 2),
            "spearman_rho_dsasa_vs_wb": round(float(rho), 4),
            "spearman_p_exact_two_sided": round(float(p_rho_exact), 4),
            "spearman_p_asymptotic_two_sided": round(float(p_rho_asymp), 4),
            "pearson_r_dsasa_vs_wb": round(float(r_p), 4),
            "pearson_p_two_sided": round(float(p_r), 4),
            "lojo_mae_pct_points": {
                "Null_mean": mae_null,
                "Model_A_eDystrophin_len": mae_a,
                "Model_B_plus_1D_kd": mae_b,
                "Model_C_plus_3D_dSASA": mae_c,
                "Univariate_3D_dSASA_only": mae_3d,
                "delta_MAE_B_minus_C_positive_favors_C": round(mae_b - mae_c, 2),
                "delta_MAE_A_minus_C_positive_favors_C": round(mae_a - mae_c, 2),
            },
            "leave_one_junction_out_influence": loyo,
        }

    sub_prim = m[m["primary_qc_pass"].astype(str) == "True"].copy().reset_index(drop=True)
    sub_prim_excl = m[m["primary_qc_pass"].astype(str) != "True"].copy().reset_index(drop=True)
    sub_sb = m[m["sensB_qc_pass"].astype(str) == "True"].copy().reset_index(drop=True)
    sub_all8 = m.copy().reset_index(drop=True)
    sub_all7_no5648 = m[m["deletion_pattern_id"] != "delEx14-53"].copy().reset_index(drop=True)

    res = {
        "primary_strict_v3_2_3_n4": summarize_wb_subset(sub_prim, "primary_delta_sasa_A2", "primary_strict_v3_2_3_n4"),
        "sensitivity_b_wt65_v3_2_4_n5": summarize_wb_subset(sub_sb, "sensB_delta_sasa_A2", "sensitivity_b_wt65_v3_2_4_n5"),
        "exploratory_all8_raw_5seed_mean_DIAGNOSTIC_ONLY": summarize_wb_subset(sub_all8, "raw_all5_mean_dsasa", "exploratory_all8_raw_5seed_mean_DIAGNOSTIC_ONLY"),
        "exploratory_all7_raw_excl_pat5648_DIAGNOSTIC_ONLY": summarize_wb_subset(sub_all7_no5648, "raw_all5_mean_dsasa", "exploratory_all7_raw_excl_pat5648_DIAGNOSTIC_ONLY"),
        "strict_qc_dystrophin_distribution_audit": {
            "median_wb_strict_included_n4_pct": round(float(np.median(sub_prim["wb_pct"])), 2),
            "median_wb_strict_excluded_n4_pct": round(float(np.median(sub_prim_excl["wb_pct"])), 2),
        },
        "fiorillo_2015_within_junction_context": "10 delEx45-47 biopsies span 8% to 63% dystrophin at identical fusion Ex44|Ex48 (55 percentage-point biological spread at fixed genotype).",
    }
    return m.sort_values("wb_pct", ascending=False).reset_index(drop=True), res


def eval_strand2_missense(
    t1_ms: pd.DataFrame,
    t2_snv: pd.DataFrame,
    t3c: pd.DataFrame,
    key_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    key_check = key_df.merge(
        t3c[["blinded_allele_id", "benchmark_group", "vcv_accession", "eligible_narrow_protein_plp_vs_blb_subset", "independent_curated_mechanism_tier"]],
        on="blinded_allele_id", how="inner",
    )
    assert len(key_check) == 77
    assert (key_check["benchmark_group_x"] == key_check["benchmark_group_y"]).all()

    df = t3c[[
        "blinded_allele_id", "benchmark_group", "vcv_accession", "local_3d_module", "exon_number",
        "cdna_hgvs_nm004006_3", "protein_hgvs_np003997_2", "aa_pos_dp427m", "clinical_significance",
        "independent_curated_mechanism_tier", "eligible_narrow_protein_plp_vs_blb_subset",
        "evaluable_experimental_pdb_thermompnn", "evaluable_zz_zn2_coordination_8yt8",
    ]].merge(
        t1_ms[[
            "blinded_allele_id", "structure_source", "thermompnn_ddg_kcal_mol",
            "thermompnn_9ec1_inv_q2937_to_r2937_kcal_mol", "n_zn_cys_ligands_present",
            "n_zn_ligands_le_2p7A", "zn_sg_3313_A", "zn_sg_3316_A", "zn_sg_3337_A", "zn_sg_3340_A",
            "mean_zn_sg_dist_A", "max_zn_sg_dist_A", "sg_zn_sg_tetrahedral_rmsd_deg",
            "zn_coordination_geometry_note", "missing_reason",
        ]].rename(columns={"missing_reason": "track1_missing_reason"}),
        on="blinded_allele_id", how="inner",
    ).merge(
        t2_snv[[
            "blinded_allele_id", "grch38_variant", "splice_summary_score",
            "donor_gain_delta_score_0", "donor_loss_delta_score_0",
            "acceptor_gain_delta_score_0", "acceptor_loss_delta_score_0",
            "alphamissense_score", "alphamissense_matched_transcript",
            "revel_score", "revel_matched_transcript", "missing_reason",
        ]].rename(columns={"missing_reason": "track2_missing_reason"}),
        on="blinded_allele_id", how="inner",
    )
    assert len(df) == 77

    for col in ("thermompnn_ddg_kcal_mol", "splice_summary_score", "alphamissense_score", "revel_score", "sg_zn_sg_tetrahedral_rmsd_deg"):
        df[col + "_num"] = pd.to_numeric(df[col], errors="coerce")

    # Exploratory composite rank score (qualitative Zn2+ ligand loss pre-specified; +10 numerical constant exploratory, dimensionless)
    zn_loss_flag = (pd.to_numeric(df["n_zn_cys_ligands_present"], errors="coerce") < 4)
    df["track1_exploratory_ddg_plus_zn_rank_score"] = df["thermompnn_ddg_kcal_mol_num"] + np.where(zn_loss_flag, 10.0, 0.0)

    def eval_ranking(sub: pd.DataFrame, score_col: str, subset_name: str, method_name: str) -> dict[str, Any]:
        s = sub[sub[score_col].notna()].copy()
        y = (s["benchmark_group"] == "P/LP").astype(int).to_numpy()
        sc = s[score_col].astype(float).to_numpy()
        n_pos = int(np.sum(y == 1))
        n_neg = int(np.sum(y == 0))
        auc = float(roc_auc_score(y, sc))
        ap = float(average_precision_score(y, sc))
        _, p_mwu = stats.mannwhitneyu(sc[y == 1], sc[y == 0], alternative="greater")
        rng = np.random.default_rng(2026)
        pos_v, neg_v = sc[y == 1], sc[y == 0]
        boot_aucs = np.empty(N_BOOT_AUC, dtype=float)
        for b in range(N_BOOT_AUC):
            bp = rng.choice(pos_v, size=n_pos, replace=True)
            bn = rng.choice(neg_v, size=n_neg, replace=True)
            diff = bp[:, None] - bn[None, :]
            boot_aucs[b] = float(np.mean(diff > 0) + 0.5 * np.mean(diff == 0))
        ci_lo, ci_hi = float(np.percentile(boot_aucs, 2.5)), float(np.percentile(boot_aucs, 97.5))
        return {
            "subset": subset_name,
            "method": method_name,
            "n_eval": len(s),
            "n_plp": n_pos,
            "n_blb": n_neg,
            "roc_auc": round(auc, 4),
            "auc_ci95_lo": round(ci_lo, 4),
            "auc_ci95_hi": round(ci_hi, 4),
            "pr_auc_ap": round(ap, 4),
            "mwu_p_one_sided": round(float(p_mwu), 6),
            "median_plp": round(float(np.median(pos_v)), 4),
            "median_blb": round(float(np.median(neg_v)), 4),
        }

    def paired_auc_diff(sub: pd.DataFrame, col1: str, col2: str) -> dict[str, Any]:
        s = sub[sub[col1].notna() & sub[col2].notna()].copy()
        y = (s["benchmark_group"] == "P/LP").astype(int).to_numpy()
        s1 = s[col1].astype(float).to_numpy()
        s2 = s[col2].astype(float).to_numpy()
        pos_idx = np.where(y == 1)[0]
        neg_idx = np.where(y == 0)[0]
        auc1 = float(roc_auc_score(y, s1))
        auc2 = float(roc_auc_score(y, s2))
        diff_obs = auc1 - auc2
        rng = np.random.default_rng(2026)
        b_diffs = np.empty(N_BOOT_AUC, dtype=float)
        for b in range(N_BOOT_AUC):
            ip = rng.choice(pos_idx, size=len(pos_idx), replace=True)
            ineg = rng.choice(neg_idx, size=len(neg_idx), replace=True)
            d1 = s1[ip][:, None] - s1[ineg][None, :]
            d2 = s2[ip][:, None] - s2[ineg][None, :]
            a1 = float(np.mean(d1 > 0) + 0.5 * np.mean(d1 == 0))
            a2 = float(np.mean(d2 > 0) + 0.5 * np.mean(d2 == 0))
            b_diffs[b] = a1 - a2
        return {
            "n_eval": len(s),
            "n_plp": len(pos_idx),
            "n_blb": len(neg_idx),
            "auc_method1": round(auc1, 4),
            "auc_method2": round(auc2, 4),
            "delta_auc_m1_minus_m2": round(diff_obs, 4),
            "ci95_lo": round(float(np.percentile(b_diffs, 2.5)), 4),
            "ci95_hi": round(float(np.percentile(b_diffs, 97.5)), 4),
        }

    sub_all77 = df
    sub_narrow_all = df[df["eligible_narrow_protein_plp_vs_blb_subset"].isin(["True", "True_Control"])]
    sub_pdb_all = df[df["evaluable_experimental_pdb_thermompnn"].astype(str) == "True"]
    sub_narrow_pdb = sub_narrow_all[sub_narrow_all["evaluable_experimental_pdb_thermompnn"].astype(str) == "True"]
    sub_narrow_pdb_no_ms040 = sub_narrow_pdb[sub_narrow_pdb["blinded_allele_id"] != "DMD_MS_040"]
    sub_zn5 = df[df["evaluable_zz_zn2_coordination_8yt8"].astype(str) == "True"]
    sub_abd1_pdb = sub_narrow_pdb[sub_narrow_pdb["local_3d_module"].str.startswith("M_ABD1")]

    bench_rows = []
    for sub_name, sub_df in [
        ("Narrow_Protein_ExpPDB_Primary_49", sub_narrow_pdb),
        ("Narrow_Protein_ExpPDB_Excl_c1310CG_48", sub_narrow_pdb_no_ms040),
        ("ZZ_Zn2_8YT8_Module_5", sub_zn5),
        ("M_ABD1_Narrow_ExpPDB_16", sub_abd1_pdb),
        ("Narrow_Protein_AllModules_73", sub_narrow_all),
        ("All_ExpPDB_51", sub_pdb_all),
        ("All_77_ClinVar_Alleles", sub_all77),
    ]:
        for mname, scol in [
            ("Track1_ThermoMPNN_ddG", "thermompnn_ddg_kcal_mol_num"),
            ("Track1_Exploratory_ThermoMPNN_plus_ZnLossFlag", "track1_exploratory_ddg_plus_zn_rank_score"),
            ("Track2_AlphaMissense_ENST00000357033", "alphamissense_score_num"),
            ("Track2_REVEL_ENST00000357033", "revel_score_num"),
            ("Track2_OpenSpliceAI_MANE10kb_maxDelta", "splice_summary_score_num"),
        ]:
            if sub_df[scol].notna().sum() > 0:
                bench_rows.append(eval_ranking(sub_df, scol, sub_name, mname))

    bench_df = pd.DataFrame(bench_rows)

    paired_comparisons = {
        "Narrow_49_Track1Expl_minus_AlphaMissense": paired_auc_diff(sub_narrow_pdb, "track1_exploratory_ddg_plus_zn_rank_score", "alphamissense_score_num"),
        "Narrow_49_Track1Expl_minus_REVEL": paired_auc_diff(sub_narrow_pdb, "track1_exploratory_ddg_plus_zn_rank_score", "revel_score_num"),
        "Narrow_49_Track1Expl_minus_ThermoMPNN": paired_auc_diff(sub_narrow_pdb, "track1_exploratory_ddg_plus_zn_rank_score", "thermompnn_ddg_kcal_mol_num"),
        "Narrow_48_Excl_c1310CG_Track1Expl_minus_AlphaMissense": paired_auc_diff(sub_narrow_pdb_no_ms040, "track1_exploratory_ddg_plus_zn_rank_score", "alphamissense_score_num"),
        "Narrow_48_Excl_c1310CG_Track1Expl_minus_REVEL": paired_auc_diff(sub_narrow_pdb_no_ms040, "track1_exploratory_ddg_plus_zn_rank_score", "revel_score_num"),
    }

    # Verify exact concordance pair gain of +10 flag vs ThermoMPNN alone (all 37 pairs from p.Cys3313Phe)
    y49 = (sub_narrow_pdb["benchmark_group"] == "P/LP").astype(int).to_numpy()
    ddg49 = sub_narrow_pdb["thermompnn_ddg_kcal_mol_num"].astype(float).to_numpy()
    comp49 = sub_narrow_pdb["track1_exploratory_ddg_plus_zn_rank_score"].astype(float).to_numpy()
    u_ddg = float(np.sum(ddg49[y49 == 1][:, None] > ddg49[y49 == 0][None, :]))
    u_comp = float(np.sum(comp49[y49 == 1][:, None] > comp49[y49 == 0][None, :]))
    assert int(u_comp - u_ddg) == 37, f"Expected 37 additional concordant pairs from C3313F, got {u_comp - u_ddg}"

    high_splice = df[(df["splice_summary_score_num"] >= 0.20) | (df["eligible_narrow_protein_plp_vs_blb_subset"] == "False")][
        ["blinded_allele_id", "benchmark_group", "vcv_accession", "exon_number", "cdna_hgvs_nm004006_3",
         "protein_hgvs_np003997_2", "independent_curated_mechanism_tier", "splice_summary_score",
         "alphamissense_score", "revel_score", "thermompnn_ddg_kcal_mol"]
    ].to_dict(orient="records")

    zn_detail = sub_zn5[[
        "blinded_allele_id", "benchmark_group", "vcv_accession", "protein_hgvs_np003997_2",
        "thermompnn_ddg_kcal_mol", "n_zn_cys_ligands_present", "n_zn_ligands_le_2p7A",
        "mean_zn_sg_dist_A", "max_zn_sg_dist_A", "sg_zn_sg_tetrahedral_rmsd_deg",
        "alphamissense_score", "revel_score", "splice_summary_score",
    ]].to_dict(orient="records")

    r2937_detail = df[df["blinded_allele_id"] == "DMD_MS_073"][[
        "blinded_allele_id", "benchmark_group", "vcv_accession", "protein_hgvs_np003997_2",
        "thermompnn_ddg_kcal_mol", "thermompnn_9ec1_inv_q2937_to_r2937_kcal_mol",
        "alphamissense_score", "revel_score", "splice_summary_score",
    ]].to_dict(orient="records")

    summary = {
        "counts": {
            "all_77": {"total": len(sub_all77), "plp": int((sub_all77["benchmark_group"] == "P/LP").sum()), "blb": int((sub_all77["benchmark_group"] == "B/LB").sum())},
            "narrow_protein_all": {"total": len(sub_narrow_all), "plp": int((sub_narrow_all["benchmark_group"] == "P/LP").sum()), "blb": int((sub_narrow_all["benchmark_group"] == "B/LB").sum())},
            "narrow_protein_exp_pdb_49": {"total": len(sub_narrow_pdb), "plp": int((sub_narrow_pdb["benchmark_group"] == "P/LP").sum()), "blb": int((sub_narrow_pdb["benchmark_group"] == "B/LB").sum())},
            "narrow_protein_exp_pdb_excl_c1310cg_48": {"total": len(sub_narrow_pdb_no_ms040), "plp": int((sub_narrow_pdb_no_ms040["benchmark_group"] == "P/LP").sum()), "blb": int((sub_narrow_pdb_no_ms040["benchmark_group"] == "B/LB").sum())},
            "all_exp_pdb_51": {"total": len(sub_pdb_all), "plp": int((sub_pdb_all["benchmark_group"] == "P/LP").sum()), "blb": int((sub_pdb_all["benchmark_group"] == "B/LB").sum())},
            "zz_zn2_8yt8_5": {"total": len(sub_zn5), "plp": int((sub_zn5["benchmark_group"] == "P/LP").sum()), "blb": int((sub_zn5["benchmark_group"] == "B/LB").sum())},
        },
        "zn_composite_single_allele_attribution": {
            "additional_concordant_pairs_vs_thermompnn_alone": int(u_comp - u_ddg),
            "sole_contributing_allele": "DMD_MS_070 (VCV000658297, p.Cys3313Phe)",
            "status_note": "Qualitative Zn2+ ligand loss was pre-specified; numerical +10 additive bonus is an exploratory dimensionless rank score.",
        },
        "paired_auc_comparisons": paired_comparisons,
        "splicing_validation_and_high_splice_alleles": high_splice,
        "zz_zn2_8yt8_5alleles": zn_detail,
        "dual_state_9ec1_r2937q": r2937_detail,
        "benchmark_rankings": bench_rows,
    }
    return df, bench_df, summary


def write_excel_workbook(sheets: dict[str, pd.DataFrame], out_xlsx: Path) -> None:
    wb = Workbook()
    wb.remove(wb.active)
    hdr_fill = PatternFill("solid", fgColor="1F4E78")
    hdr_font = Font(bold=True, color="FFFFFF", size=10)
    for title, df in sheets.items():
        ws = wb.create_sheet(title=title[:31])
        ws.append(list(df.columns))
        for cell in ws[1]:
            cell.fill = hdr_fill
            cell.font = hdr_font
            cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        for row in df.itertuples(index=False):
            ws.append([("" if (isinstance(v, float) and math.isnan(v)) else v) for v in row])
        ws.freeze_panes = "A2"
    wb.save(out_xlsx)


def main() -> None:
    verified_inputs = verify_all_frozen_inputs()

    t1_prim = pd.read_csv(PROD / "track1_sr_junctions_3d_features_v3_2_3.csv")
    t1_sensb = pd.read_csv(PROD / "track1_sr_junctions_sensitivity_wt65_v3_2_4.csv")
    t1_sd = pd.read_csv(PROD / "track1_sr_junctions_per_seed_v3_2_3.csv")
    t1_ms = pd.read_csv(PROD / "track1_missense_77_3d_features_v3_2_3.csv")
    t2_del = pd.read_csv(PROD / "track2_deletions_modelA_B_and_derivability_v3_2_3.csv")
    t2_snv = pd.read_csv(PROD / "track2_missense_77_splicing_am_revel_v3_2_3.csv")
    t1a = pd.read_csv(TABLES / "Table1A_Biopsy_PatientLevel_RNA_WB_IHC_Audit_v3_2_1.csv")
    t2_clin = pd.read_csv(TABLES / "Table2_InvestigationII_Master_Cleaned_v3_2_1.csv")
    t3c = pd.read_csv(TABLES / "Table3C_77_Benchmark_Missense_Alleles_v3_2_1.csv")
    key_df = pd.read_csv(T3_PRIOR / "track3_missense_blinding_key_v3_2_1.csv")

    assert int((t2_del["modelA_derived_hybrid_repeat_length_class_94_124aa"].astype(str) == "Length_InRange_94_124AA").sum()) == 57

    # 1. Investigation I (Gherardi)
    inv1_df, inv1_res = eval_investigation_i_gherardi(t1_prim, t1_sensb, t1_sd, t2_del, t1a)

    # 2. Investigation II (Clinical 20 junctions)
    clin20 = t2_clin[t2_clin["primary_mixed_brier_eligible_model_c"].astype(str) == "True"].copy()
    assert len(clin20) == 20
    clin_base = clin20[[
        "deletion_pattern_id", "primary_mixed_dmd", "primary_mixed_bmd", "primary_mixed_classified_n",
        "primary_mixed_severe_prop_kj_nj", "lim2020_cndr_dmd", "lim2020_cndr_bmd",
        "lee2021_korea_dmd", "lee2021_korea_bmd", "gaina2021_romania_dmd", "gaina2021_romania_bmd",
        "non_korea_primary_classified_n", "non_korea_primary_dmd_imd",
    ]].merge(t2_del, on="deletion_pattern_id", how="left")

    clin_prim_all = clin_base.merge(t1_prim[[
        "deletion_pattern_id", "junction_qc_pass", "n_triples_passed_qc",
        "primary_delta_sasa_hydrophobic_junction_A2", "seed_sd_delta_sasa_hydrophobic_A2",
        "primary_delta_core_contacts", "primary_backbone_strain_deg", "rank1_chim_junc_mean_plddt",
    ]], on="deletion_pattern_id", how="left")
    clin_sensb_all = clin_base.merge(t1_sensb[[
        "deletion_pattern_id", "junction_qc_pass", "n_triples_passed_qc",
        "primary_delta_sasa_hydrophobic_junction_A2", "seed_sd_delta_sasa_hydrophobic_A2",
        "primary_delta_core_contacts", "primary_backbone_strain_deg", "rank1_chim_junc_mean_plddt",
    ]], on="deletion_pattern_id", how="left")

    df_prim10 = clin_prim_all[clin_prim_all["junction_qc_pass"].astype(str) == "True"].copy().reset_index(drop=True)
    df_sensb14 = clin_sensb_all[clin_sensb_all["junction_qc_pass"].astype(str) == "True"].copy().reset_index(drop=True)
    df_same10_under_sensb = clin_sensb_all[clin_sensb_all["deletion_pattern_id"].isin(set(df_prim10["deletion_pattern_id"]))].copy().reset_index(drop=True)
    assert len(df_prim10) == 10 and len(df_sensb14) == 14 and len(df_same10_under_sensb) == 10

    inv2_results: dict[str, Any] = {}
    inv2_results["primary_v3_2_3_10of20_equal_junction_LOJO"] = run_cv_comparison(df_prim10, "primary_mixed_dmd", "primary_mixed_bmd", True, "LOJO")
    inv2_results["primary_v3_2_3_10of20_patient_weighted_LOJO"] = run_cv_comparison(df_prim10, "primary_mixed_dmd", "primary_mixed_bmd", False, "LOJO")
    inv2_results["sensitivityB_v3_2_4_14of20_equal_junction_LOJO"] = run_cv_comparison(df_sensb14, "primary_mixed_dmd", "primary_mixed_bmd", True, "LOJO")
    inv2_results["sensitivityB_v3_2_4_14of20_patient_weighted_LOJO"] = run_cv_comparison(df_sensb14, "primary_mixed_dmd", "primary_mixed_bmd", False, "LOJO")
    inv2_results["sensitivityB_v3_2_4_14of20_equal_junction_GroupKFold10"] = run_cv_comparison(df_sensb14, "primary_mixed_dmd", "primary_mixed_bmd", True, "GroupKFold10")
    inv2_results["same10_junctions_under_sensitivityB_qc_equal_junction_LOJO"] = run_cv_comparison(df_same10_under_sensb, "primary_mixed_dmd", "primary_mixed_bmd", True, "LOJO")

    lim_prim = df_prim10[(df_prim10["lim2020_cndr_dmd"] + df_prim10["lim2020_cndr_bmd"]) > 0].copy().reset_index(drop=True)
    lim_sb = df_sensb14[(df_sensb14["lim2020_cndr_dmd"] + df_sensb14["lim2020_cndr_bmd"]) > 0].copy().reset_index(drop=True)
    inv2_results["lim2020_cndr_primary_equal_junction_LOJO"] = run_cv_comparison(lim_prim, "lim2020_cndr_dmd", "lim2020_cndr_bmd", True, "LOJO")
    inv2_results["lim2020_cndr_sensitivityB_equal_junction_LOJO"] = run_cv_comparison(lim_sb, "lim2020_cndr_dmd", "lim2020_cndr_bmd", True, "LOJO")

    ed_prim = df_prim10[df_prim10["modelA_edystrophin_published_repeat_class"].isin(["Hybrid", "Fractional"])].copy().reset_index(drop=True)
    ed_sb = df_sensb14[df_sensb14["modelA_edystrophin_published_repeat_class"].isin(["Hybrid", "Fractional"])].copy().reset_index(drop=True)
    inv2_results["edystrophin_annotated_primary_LOJO"] = run_cv_comparison(ed_prim, "primary_mixed_dmd", "primary_mixed_bmd", True, "LOJO")
    inv2_results["edystrophin_annotated_sensitivityB_LOJO"] = run_cv_comparison(ed_sb, "primary_mixed_dmd", "primary_mixed_bmd", True, "LOJO")

    inv2_results["baseline_all_20of20_equal_junction_LOJO"] = run_cv_comparison(
        clin_base, "primary_mixed_dmd", "primary_mixed_bmd", True, "LOJO", models=("Null", "A", "B")
    )

    lee_transfer: dict[str, Any] = {}
    for rname, df_r in [("primary_v3_2_3", df_prim10), ("sensitivityB_v3_2_4", df_sensb14)]:
        df_r = df_r.copy()
        df_r["non_korea_bmd"] = df_r["non_korea_primary_classified_n"].astype(int) - df_r["non_korea_primary_dmd_imd"].astype(int)
        tr_nk = df_r[df_r["non_korea_primary_classified_n"].astype(int) > 0].reset_index(drop=True)
        te_lee = df_r[(df_r["lee2021_korea_dmd"].astype(int) + df_r["lee2021_korea_bmd"].astype(int)) > 0].reset_index(drop=True)
        res_lee = {
            "train_non_korea_junctions": len(tr_nk),
            "test_lee_junctions": len(te_lee),
            "test_lee_patients": int((te_lee["lee2021_korea_dmd"] + te_lee["lee2021_korea_bmd"]).sum()),
            "test_lee_dmd": int(te_lee["lee2021_korea_dmd"].sum()),
            "models": {},
        }
        k_l = te_lee["lee2021_korea_dmd"].astype(int).to_numpy()
        b_l = te_lee["lee2021_korea_bmd"].astype(int).to_numpy()
        n_l = k_l + b_l
        for m in ("A", "B", "C1", "C_full"):
            X_tr = build_design_matrix(tr_nk, m)
            X_te = build_design_matrix(te_lee, m)
            p_te, _ = fit_predict_nested_logreg(X_tr, tr_nk, X_te, "non_korea_primary_dmd_imd", "non_korea_bmd", True)
            bj = (k_l * (1.0 - p_te) ** 2 + b_l * p_te ** 2) / n_l
            res_lee["models"][m] = {"brier_equal_junction": round(float(np.mean(bj)), 5), "brier_patient_weighted": round(float(np.average(bj, weights=n_l)), 5)}
        res_lee["delta_brier_B_minus_C1_equal_j"] = round(res_lee["models"]["B"]["brier_equal_junction"] - res_lee["models"]["C1"]["brier_equal_junction"], 5)
        lee_transfer[rname] = res_lee
    inv2_results["geographic_transfer_leave_lee_out"] = lee_transfer

    dmd_cats = {"Descriptive_Presence_Only_DMD_or_IMD_Reported", "Descriptive_Presence_Heterogen_DMD_IMD_and_BMD"}
    bmd_cats = {"Descriptive_Presence_Only_BMD_Reported"}
    pres60 = t2_clin[
        (t2_clin["canonical_dna_model_c_eligible"].astype(str) == "True")
        & (t2_clin["descriptive_presence_only_category"].isin(dmd_cats | bmd_cats))
    ][["deletion_pattern_id", "descriptive_presence_only_category", "edystrophin_published_repeat_class"]].copy()
    assert len(pres60) == 60
    pres60 = pres60.merge(
        t1_prim[["deletion_pattern_id", "junction_qc_pass", "primary_delta_sasa_hydrophobic_junction_A2"]].rename(columns={"junction_qc_pass": "prim_qc", "primary_delta_sasa_hydrophobic_junction_A2": "prim_dsasa"}),
        on="deletion_pattern_id", how="left",
    ).merge(
        t1_sensb[["deletion_pattern_id", "junction_qc_pass", "primary_delta_sasa_hydrophobic_junction_A2"]].rename(columns={"junction_qc_pass": "sensB_qc", "primary_delta_sasa_hydrophobic_junction_A2": "sensB_dsasa"}),
        on="deletion_pattern_id", how="left",
    )
    pres_stats = {}
    for label, qcol, dcol in [("primary_strict", "prim_qc", "prim_dsasa"), ("sensitivityB_wt65", "sensB_qc", "sensB_dsasa")]:
        sub = pres60[pres60[qcol].astype(str) == "True"]
        v_dmd = sub[sub["descriptive_presence_only_category"].isin(dmd_cats)][dcol].astype(float).to_numpy()
        v_bmd = sub[sub["descriptive_presence_only_category"].isin(bmd_cats)][dcol].astype(float).to_numpy()
        _, p_two = stats.mannwhitneyu(v_dmd, v_bmd, alternative="two-sided")
        auc_p = float(roc_auc_score([1] * len(v_dmd) + [0] * len(v_bmd), np.concatenate([v_dmd, v_bmd])))
        pres_stats[label] = {
            "n_evaluable_of_60": len(sub),
            "n_dmd_imd_reported": len(v_dmd),
            "n_bmd_only_reported": len(v_bmd),
            "median_dsasa_dmd_imd": round(float(np.median(v_dmd)), 2),
            "median_dsasa_bmd_only": round(float(np.median(v_bmd)), 2),
            "roc_auc": round(auc_p, 4),
            "mwu_p_two_sided": round(float(p_two), 4),
        }
    inv2_results["descriptive_60junction_presence_rank_check"] = pres_stats

    p10_map = {pid: i for i, pid in enumerate(inv2_results["primary_v3_2_3_10of20_equal_junction_LOJO"]["junction_ids"])}
    p14_map = {pid: i for i, pid in enumerate(inv2_results["sensitivityB_v3_2_4_14of20_equal_junction_LOJO"]["junction_ids"])}
    clin_export = clin_prim_all[[
        "deletion_pattern_id", "primary_mixed_dmd", "primary_mixed_bmd", "primary_mixed_classified_n",
        "primary_mixed_severe_prop_kj_nj", "modelA_edystrophin_published_repeat_class",
        "modelA_derived_hybrid_repeat_length_class_94_124aa", "modelA_deleted_aa_cds_exact",
        "modelB_deletion_length_mod7_offset", "modelB_junction_kd_delta",
        "junction_qc_pass", "n_triples_passed_qc", "primary_delta_sasa_hydrophobic_junction_A2",
        "seed_sd_delta_sasa_hydrophobic_A2", "primary_delta_core_contacts", "primary_backbone_strain_deg",
    ]].rename(columns={
        "junction_qc_pass": "primary_qc_pass",
        "n_triples_passed_qc": "primary_n_triples",
        "primary_delta_sasa_hydrophobic_junction_A2": "primary_delta_sasa_A2",
        "seed_sd_delta_sasa_hydrophobic_A2": "primary_seed_sd_A2",
    }).merge(
        clin_sensb_all[["deletion_pattern_id", "junction_qc_pass", "n_triples_passed_qc", "primary_delta_sasa_hydrophobic_junction_A2", "seed_sd_delta_sasa_hydrophobic_A2"]].rename(columns={
            "junction_qc_pass": "sensB_qc_pass",
            "n_triples_passed_qc": "sensB_n_triples",
            "primary_delta_sasa_hydrophobic_junction_A2": "sensB_delta_sasa_A2",
            "seed_sd_delta_sasa_hydrophobic_A2": "sensB_seed_sd_A2",
        }),
        on="deletion_pattern_id", how="left",
    )
    for m in ("A", "B", "C1", "C_full"):
        clin_export[f"lojo_prim10_pred_{m}"] = [inv2_results["primary_v3_2_3_10of20_equal_junction_LOJO"]["predictions_by_junction"][m][p10_map[pid]] if pid in p10_map else "" for pid in clin_export["deletion_pattern_id"]]
        clin_export[f"lojo_sensB14_pred_{m}"] = [inv2_results["sensitivityB_v3_2_4_14of20_equal_junction_LOJO"]["predictions_by_junction"][m][p14_map[pid]] if pid in p14_map else "" for pid in clin_export["deletion_pattern_id"]]

    inv2_summary_rows = []
    for key in [
        "primary_v3_2_3_10of20_equal_junction_LOJO",
        "primary_v3_2_3_10of20_patient_weighted_LOJO",
        "sensitivityB_v3_2_4_14of20_equal_junction_LOJO",
        "sensitivityB_v3_2_4_14of20_patient_weighted_LOJO",
        "sensitivityB_v3_2_4_14of20_equal_junction_GroupKFold10",
        "same10_junctions_under_sensitivityB_qc_equal_junction_LOJO",
        "lim2020_cndr_primary_equal_junction_LOJO",
        "lim2020_cndr_sensitivityB_equal_junction_LOJO",
        "edystrophin_annotated_primary_LOJO",
        "edystrophin_annotated_sensitivityB_LOJO",
        "baseline_all_20of20_equal_junction_LOJO",
    ]:
        r = inv2_results[key]
        mm = r["metrics_by_model"]
        pd_m = r["paired_brier_differences"]
        inv2_summary_rows.append({
            "analysis": key,
            "n_junctions": r["n_junctions"],
            "n_patients": r["n_patients"],
            "n_dmd": r["n_dmd"],
            "n_bmd": r["n_bmd"],
            "n_length_in_range_94_124aa": r["n_length_in_range_94_124aa"],
            "weighting": r["weighting"],
            "cv_mode": r["cv_mode"],
            "Brier_Null": mm["Null"]["brier"],
            "Brier_A": mm["A"]["brier"],
            "Brier_B": mm["B"]["brier"],
            "Brier_C1_dSASA": mm["C1"]["brier"] if "C1" in mm else "",
            "Brier_C_full_3D": mm["C_full"]["brier"] if "C_full" in mm else "",
            "Brier_3D_only_dSASA": mm["3D_only_dSASA"]["brier"] if "3D_only_dSASA" in mm else "",
            "DeltaBrier_B_minus_C1": pd_m["B_minus_C1"]["delta_brier"] if "B_minus_C1" in pd_m else "",
            "CI95_B_minus_C1": f"[{pd_m['B_minus_C1']['ci95_lo']:+.5f}, {pd_m['B_minus_C1']['ci95_hi']:+.5f}]" if "B_minus_C1" in pd_m else "",
            "p_perm_B_minus_C1": pd_m["B_minus_C1"]["p_perm_two_sided"] if "B_minus_C1" in pd_m else "",
            "DeltaBrier_B_minus_Cfull": pd_m["B_minus_C_full"]["delta_brier"] if "B_minus_C_full" in pd_m else "",
            "CI95_B_minus_Cfull": f"[{pd_m['B_minus_C_full']['ci95_lo']:+.5f}, {pd_m['B_minus_C_full']['ci95_hi']:+.5f}]" if "B_minus_C_full" in pd_m else "",
            "DeltaBrier_A_minus_C1": pd_m["A_minus_C1"]["delta_brier"] if "A_minus_C1" in pd_m else "",
            "CI95_A_minus_C1": f"[{pd_m['A_minus_C1']['ci95_lo']:+.5f}, {pd_m['A_minus_C1']['ci95_hi']:+.5f}]" if "A_minus_C1" in pd_m else "",
            "AUC_A": mm["A"]["roc_auc"],
            "AUC_B": mm["B"]["roc_auc"],
            "AUC_C1": mm["C1"]["roc_auc"] if "C1" in mm else "",
            "AUC_C_full": mm["C_full"]["roc_auc"] if "C_full" in mm else "",
        })
    inv2_summary_df = pd.DataFrame(inv2_summary_rows)

    # 3. Strand 2 Missense
    ms_merged_df, ms_bench_df, ms_summary = eval_strand2_missense(t1_ms, t2_snv, t3c, key_df)
    paired_auc_df = pd.DataFrame([{"comparison": k, **v} for k, v in ms_summary["paired_auc_comparisons"].items()])

    T3_OUT.mkdir(parents=True, exist_ok=True)
    # Write all v3.2.5 outputs
    p_inv1_csv = T3_OUT / "Track3_InvestigationI_Gherardi_Biopsies_v3_2_5.csv"
    p_inv2_j_csv = T3_OUT / "Track3_InvestigationII_Clinical_20Junctions_Merged_v3_2_5.csv"
    p_inv2_s_csv = T3_OUT / "Track3_InvestigationII_NestedModel_Summary_v3_2_5.csv"
    p_pres60_csv = T3_OUT / "Track3_InvestigationII_Descriptive_60Junctions_Presence_v3_2_5.csv"
    p_ms_m_csv = T3_OUT / "Track3_Strand2_Missense_77_Unblinded_Merged_v3_2_5.csv"
    p_ms_b_csv = T3_OUT / "Track3_Strand2_Missense_Benchmark_Summary_v3_2_5.csv"
    p_ms_p_csv = T3_OUT / "Track3_Strand2_Missense_PairedAUC_Comparisons_v3_2_5.csv"
    p_xlsx = T3_OUT / "DMD_Track3_v3_2_5_Corrected_Results_Workbook.xlsx"
    p_json = T3_OUT / "Track3_Full_Evaluation_Results_v3_2_5.json"

    inv1_df.to_csv(p_inv1_csv, index=False)
    clin_export.to_csv(p_inv2_j_csv, index=False)
    inv2_summary_df.to_csv(p_inv2_s_csv, index=False)
    pres60.to_csv(p_pres60_csv, index=False)
    ms_merged_df.to_csv(p_ms_m_csv, index=False)
    ms_bench_df.to_csv(p_ms_b_csv, index=False)
    paired_auc_df.to_csv(p_ms_p_csv, index=False)

    write_excel_workbook({
        "InvI_Gherardi_WB": inv1_df,
        "InvII_Nested_Summary": inv2_summary_df,
        "InvII_Clinical_20J": clin_export,
        "InvII_Presence_60J": pres60,
        "Strand2_Missense_Bench": ms_bench_df,
        "Strand2_Paired_AUC": paired_auc_df,
        "Strand2_Missense_77": ms_merged_df,
    }, p_xlsx)

    now_utc = datetime.now(timezone.utc)
    full_doc = {
        "protocol_version": "v3.2.5_corrected_track3_evaluation",
        "supersedes": "v3.2.4_optionB_track3_unblinded_evaluation (preserved untouched in tables/track3_evaluation/)",
        "correction_summary": "Fixed 1-line string comparison in build_design_matrix() from 'Derived_94_124aa_HybridLike' to 'Length_InRange_94_124AA'; added exact two-sided Spearman permutation p-values, same-10 Option-B check, paired Missense Delta-AUC 95% CIs, c.1310C>G exclusion sensitivity, and explicit ZZ-module rows.",
        "modeling_parameters_verified": {
            "inner_lojo_c_grid": C_GRID,
            "brier_cluster_bootstrap_draws": N_BOOT_BRIER,
            "auc_stratified_bootstrap_draws": N_BOOT_AUC,
            "bootstrap_seed": 2026,
        },
        "evaluated_at_utc": now_utc.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "evaluated_at_local": now_utc.astimezone().isoformat(timespec="seconds"),
        "verified_frozen_input_sha256": verified_inputs,
        "investigation_i_biochemical_gherardi": inv1_res,
        "investigation_ii_clinical_nested": inv2_results,
        "strand_2_missense_77": ms_summary,
        "output_sha256": {
            p.name: sha256(p)
            for p in (p_inv1_csv, p_inv2_j_csv, p_inv2_s_csv, p_pres60_csv, p_ms_m_csv, p_ms_b_csv, p_ms_p_csv, p_xlsx)
        },
    }
    p_json.write_text(json.dumps(full_doc, indent=2, ensure_ascii=False), encoding="utf-8")

    # Summary printout of primary and sensitivity LOJO metrics
    p_lojo = inv2_results["primary_v3_2_3_10of20_equal_junction_LOJO"]
    s_lojo = inv2_results["sensitivityB_v3_2_4_14of20_equal_junction_LOJO"]
    s_gkf = inv2_results["sensitivityB_v3_2_4_14of20_equal_junction_GroupKFold10"]
    e_prim = inv2_results["edystrophin_annotated_primary_LOJO"]
    same10 = inv2_results["same10_junctions_under_sensitivityB_qc_equal_junction_LOJO"]
    p_pw = inv2_results["primary_v3_2_3_10of20_patient_weighted_LOJO"]
    s_pw = inv2_results["sensitivityB_v3_2_4_14of20_patient_weighted_LOJO"]

    print("\n================ TRACK 3 v3.2.5 CORRECTED VERIFICATION ================")
    print("Primary LOJO (n=10):     Brier_B=", p_lojo["metrics_by_model"]["B"]["brier"], "Brier_C1=", p_lojo["metrics_by_model"]["C1"]["brier"], "Delta=", p_lojo["paired_brier_differences"]["B_minus_C1"])
    print("SensB LOJO (n=14):       Brier_B=", s_lojo["metrics_by_model"]["B"]["brier"], "Brier_C1=", s_lojo["metrics_by_model"]["C1"]["brier"], "Delta=", s_lojo["paired_brier_differences"]["B_minus_C1"])
    print("SensB GKF10 (n=14):      Delta=", s_gkf["paired_brier_differences"]["B_minus_C1"])
    print("eDystrophin Prim (n=6):  Delta=", e_prim["paired_brier_differences"]["B_minus_C1"])
    print("Same10 SensB QC (n=10):  Delta=", same10["paired_brier_differences"]["B_minus_C1"])
    print("Primary PW (n=10):       Delta=", p_pw["paired_brier_differences"]["B_minus_C1"])
    print("SensB PW (n=14):         Delta=", s_pw["paired_brier_differences"]["B_minus_C1"])
    print("\nGherardi Exact Spearman:")
    for k in ("primary_strict_v3_2_3_n4", "sensitivity_b_wt65_v3_2_4_n5", "exploratory_all8_raw_5seed_mean_DIAGNOSTIC_ONLY", "exploratory_all7_raw_excl_pat5648_DIAGNOSTIC_ONLY"):
        d = inv1_res[k]
        print(f"  {k}: rho={d['spearman_rho_dsasa_vs_wb']}, p_exact={d['spearman_p_exact_two_sided']}, p_asymp={d['spearman_p_asymptotic_two_sided']}")
    print("  Strict WB medians:", inv1_res["strict_qc_dystrophin_distribution_audit"])
    print("\nMissense Paired Delta-AUC:")
    print(paired_auc_df.to_string(index=False))
    print("\nMissense Key Subsets (49 / 48 excl c.1310C>G / ZZ 5):")
    print(ms_bench_df[ms_bench_df["subset"].isin(["Narrow_Protein_ExpPDB_Primary_49", "Narrow_Protein_ExpPDB_Excl_c1310CG_48", "ZZ_Zn2_8YT8_Module_5"])][["subset", "method", "n_eval", "roc_auc", "pr_auc_ap", "mwu_p_one_sided"]].to_string(index=False))


if __name__ == "__main__":
    main()
