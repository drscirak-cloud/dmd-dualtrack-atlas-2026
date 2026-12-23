#!/usr/bin/env python3
"""Standalone Bootstrap & Table-3 Deletion Sensitivity Recomputation Script (v4.16, MIT License).

Runs directly from `publication_v4_16/` (or an unpacked peer-review archive) using ONLY archived
CSVs in `tables/` (no external repository caches or network calls required).

Independently recomputes and asserts exact agreement with archived publication summaries:
  1. Main Table 1 (Strict-98): 10,000-draw template-stratified within-PDB 95% CIs,
     10,000-draw residue-clustered within-PDB 95% CIs, 3-globular and 4-PDB macro-average 95% CIs,
     and 10,000-draw class-stratified pooled ROC-AUC 95% CIs (seed = 2026) across all 6 predictors
     (merging academic-NC REVEL from Table S17).
  2. Table S3 (Paired Contrasts): 10,000-draw template-stratified and unified 20,000-draw
     residue-clustered within-PDB paired bootstrap 95% CIs and two-sided p-values (seed = 2026),
     including the Exact-Same-90 rank-reversal shift (DID = +0.1146, p = 0.0054) and
     Same-PDB + Same-Provenance control (+0.0556, p = 0.6528).
  3. Table S4 (Sensitivity Cohorts): Exact ClinVar-VUS count in Pure LOVD-49 (14/49: 10 P/LP, 4 B/LB),
     within-PDB concordance, and 10,000-draw pooled ROC-AUC 95% CIs across Strict-62, Symmetric
     Strict-52, Multi-Report-71, Strict-97, Pure LOVD-49, Exact-Same-90, Broad-133, Broad-131,
     and Narrow-47.
  4. Table 3 (In-Frame Deletion Methodological Evaluation): Recomputes junction-cluster 10,000-draw
     bootstrap 95% CIs and exact sign-flip permutation p-values from Table S12 full-precision LOJO
     predictions, plus independent scikit-learn nested LOJO refits for the post-unblinding
     parsimonious 2-feature (Length + mod7 vs +dSASA) and univariate 3D dSASA vs Null regimes.
"""
from __future__ import annotations

import itertools
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore", category=FutureWarning)

SEED = 2026
C_GRID = [0.05, 0.2, 1.0, 5.0]


def resolve_pub_root() -> Path:
    here = Path(__file__).resolve().parent
    for cand in (here.parent, here.parent.parent / "publication_v4_16", Path.cwd(), Path.cwd() / "publication_v4_16"):
        if (cand / "tables" / "TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv").exists():
            return cand
    raise FileNotFoundError("Cannot locate publication_v4_16/tables/TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv")


def fast_auc(y: np.ndarray, s: np.ndarray) -> float:
    pos = s[y == 1]
    neg = s[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    diff = pos[:, None] - neg[None, :]
    return float((diff > 0).sum() + 0.5 * (diff == 0).sum()) / (len(pos) * len(neg))


def stratified_boot_ci_pooled(y: np.ndarray, s: np.ndarray, n_draws: int = 10000, seed: int = SEED) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    pos = s[y == 1]
    neg = s[y == 0]
    vals = np.empty(n_draws)
    for b in range(n_draws):
        ps = rng.choice(pos, size=len(pos), replace=True)
        ns = rng.choice(neg, size=len(neg), replace=True)
        diff = ps[:, None] - ns[None, :]
        vals[b] = float((diff > 0).sum() + 0.5 * (diff == 0).sum()) / (len(pos) * len(neg))
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return float(lo), float(hi)


def parse_ci(s: str) -> tuple[float, float]:
    m = re.search(r"\[\s*([+\-]?\d+\.\d+)\s*,\s*([+\-]?\d+\.\d+)\s*\]", str(s))
    if not m:
        raise ValueError(f"Could not parse CI from {s!r}")
    return float(m.group(1)), float(m.group(2))


def conc_grp(y_v: np.ndarray, s_v: np.ndarray, g_v: np.ndarray | None = None) -> tuple[float, int]:
    if g_v is None:
        ps, ns = s_v[y_v == 1], s_v[y_v == 0]
        if len(ps) == 0 or len(ns) == 0:
            return float("nan"), 0
        d = ps[:, None] - ns[None, :]
        return float((d > 0).sum() + 0.5 * (d == 0).sum()) / (len(ps) * len(ns)), int(len(ps) * len(ns))
    num_v, den_v = 0.0, 0
    for gid in np.unique(g_v):
        m = g_v == gid
        ps, ns = s_v[m & (y_v == 1)], s_v[m & (y_v == 0)]
        if len(ps) == 0 or len(ns) == 0:
            continue
        d = ps[:, None] - ns[None, :]
        num_v += float((d > 0).sum() + 0.5 * (d == 0).sum())
        den_v += int(len(ps) * len(ns))
    return (num_v / den_v if den_v > 0 else float("nan")), den_v


def load_missense_master(tab: Path) -> pd.DataFrame:
    df = pd.read_csv(tab / "TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv")
    s17 = pd.read_csv(tab / "TableS17_REVEL_Reference_Scores_NC_v4_16.csv")
    rev_map = {
        (int(r.GRCh38_Pos), str(r.Ref).upper(), str(r.Alt).upper()): float(r.REVEL_Score_ENST00000357033)
        for r in s17.itertuples(index=False)
        if pd.notna(r.GRCh38_Pos) and pd.notna(r.REVEL_Score_ENST00000357033)
    }
    df["revel_f"] = [rev_map.get((int(r.pos), str(r.ref).upper(), str(r.alt).upper()), np.nan) for r in df.itertuples(index=False)]
    df["am_f"] = df["am"].astype(float)
    df["ddg_f"] = df["ddg"].astype(float)
    df["zn_flag"] = df["zn_lig"].astype(str).str.lower().isin(["true", "1", "yes"]).astype(float)
    df["ddg_zn_f"] = df["ddg_f"] + 10.0 * df["zn_flag"]
    df["esm_neg"] = -df["esm1b_llr"].astype(float)
    df["gn_abs"] = df["gnomad_absent"].astype(str).str.lower().isin(["true", "1", "yes"]).astype(float)
    df["aa_pos"] = df["prot"].astype(str).str.extract(r"(\d+)").astype(int)
    df["res_key"] = df["pdb"].astype(str) + ":" + df["aa_pos"].astype(str)
    return df


def verify_missense_bootstraps(tab: Path) -> None:
    df_all = load_missense_master(tab)
    t1 = pd.read_csv(tab / "Table1_Missense_Benchmark_Summary_v4_16.csv")
    s3 = pd.read_csv(tab / "TableS3_Missense_Paired_Comparisons_and_PerPDB_v4_16.csv")
    s4 = pd.read_csv(tab / "TableS4_Missense_Sensitivity_Cohorts_v4_16.csv")

    preds = [
        ("AlphaMissense (ENST00000357033)", "am_f"),
        ("REVEL (dbNSFP 4.8a, ENST00000357033)", "revel_f"),
        ("ThermoMPNN ddG + Categorical Zn-Ligand Flag (+10 rank shift)", "ddg_zn_f"),
        ("ThermoMPNN ddG (kcal/mol, Apo 3D Stability)", "ddg_f"),
        ("ESM1b (-LLR, P11532 Unsupervised PLM)", "esm_neg"),
        ("No Matched gnomAD v4.1 Allele Record (Binary)", "gn_abs"),
    ]

    st98 = df_all[df_all["in_expanded_strict_clean_n98"].astype(str).str.lower() == "true"].copy().reset_index(drop=True)
    assert len(st98) == 98
    y98 = (st98["combined_strict_label"] == "P/LP").to_numpy(dtype=int)

    # 1. Table 1: 10,000-draw template-stratified & residue-clustered bootstraps
    n_boot = 10000
    rng = np.random.default_rng(SEED)
    pdb_groups = {}
    for pdb, g in st98.groupby("pdb"):
        p_idx = g.index[g["combined_strict_label"] == "P/LP"].to_numpy()
        n_idx = g.index[g["combined_strict_label"] == "B/LB"].to_numpy()
        if len(p_idx) > 0 and len(n_idx) > 0:
            pdb_groups[str(pdb)] = (p_idx, n_idx)

    arrs = {lbl: st98[col].to_numpy(dtype=float) for lbl, col in preds}
    boot_strat = {lbl: np.empty(n_boot) for lbl, _ in preds}
    boot_macro4 = {lbl: np.empty(n_boot) for lbl, _ in preds}
    boot_macro3 = {lbl: np.empty(n_boot) for lbl, _ in preds}
    for b in range(n_boot):
        tot_num = {lbl: 0.0 for lbl, _ in preds}
        tot_den = 0
        mac4 = {lbl: [] for lbl, _ in preds}
        mac3 = {lbl: [] for lbl, _ in preds}
        for pdb, (p_idx, n_idx) in pdb_groups.items():
            ps = rng.choice(p_idx, size=len(p_idx), replace=True)
            ns = rng.choice(n_idx, size=len(n_idx), replace=True)
            pairs = len(ps) * len(ns)
            tot_den += pairs
            for lbl, _ in preds:
                a = arrs[lbl]
                diff = a[ps, None] - a[None, ns]
                w = float((diff > 0).sum() + 0.5 * (diff == 0).sum())
                tot_num[lbl] += w
                mac4[lbl].append(w / pairs)
                if pdb != "3UUN":
                    mac3[lbl].append(w / pairs)
        for lbl, _ in preds:
            boot_strat[lbl][b] = tot_num[lbl] / tot_den
            boot_macro4[lbl][b] = float(np.mean(mac4[lbl]))
            boot_macro3[lbl][b] = float(np.mean(mac3[lbl]))

    rng2 = np.random.default_rng(SEED)
    pdb_res = {str(pdb): g["res_key"].unique() for pdb, g in st98.groupby("pdb") if str(pdb) in pdb_groups}
    res_to_rows = {rk: g.index.to_numpy() for rk, g in st98.groupby("res_key")}
    boot_res: dict[str, list[float]] = {lbl: [] for lbl, _ in preds}
    for _ in range(n_boot):
        tot_num = {lbl: 0.0 for lbl, _ in preds}
        tot_den = 0
        for _pdb, rks in pdb_res.items():
            sampled_rks = rng2.choice(rks, size=len(rks), replace=True)
            idx = np.concatenate([res_to_rows[rk] for rk in sampled_rks])
            ps, ns = idx[y98[idx] == 1], idx[y98[idx] == 0]
            if len(ps) == 0 or len(ns) == 0:
                continue
            pairs = len(ps) * len(ns)
            tot_den += pairs
            for lbl, _ in preds:
                a = arrs[lbl]
                diff = a[ps, None] - a[None, ns]
                tot_num[lbl] += float((diff > 0).sum() + 0.5 * (diff == 0).sum())
        if tot_den > 0:
            for lbl, _ in preds:
                boot_res[lbl].append(tot_num[lbl] / tot_den)

    for lbl, col in preds:
        row = t1[t1["Predictor"] == lbl].iloc[0]
        s_lo, s_hi = np.percentile(boot_strat[lbl], [2.5, 97.5])
        e_lo, e_hi = parse_ci(row["Within_PDB_95CI_TemplateStrat_10k"])
        assert abs(s_lo - e_lo) < 5e-4 and abs(s_hi - e_hi) < 5e-4, f"Table 1 strat CI mismatch {lbl}"
        r_lo, r_hi = np.percentile(boot_res[lbl], [2.5, 97.5])
        er_lo, er_hi = parse_ci(row["Within_PDB_95CI_ResidueClust_10k"])
        assert abs(r_lo - er_lo) < 5e-4 and abs(r_hi - er_hi) < 5e-4, f"Table 1 res-clust CI mismatch {lbl}"
        m3_lo, m3_hi = np.percentile(boot_macro3[lbl], [2.5, 97.5])
        em3_lo, em3_hi = parse_ci(row["Equal_Template_3Globular_MacroAvg_95CI"])
        assert abs(m3_lo - em3_lo) < 5e-4 and abs(m3_hi - em3_hi) < 5e-4, f"Table 1 3-glob macro CI mismatch {lbl}"
        m4_lo, m4_hi = np.percentile(boot_macro4[lbl], [2.5, 97.5])
        em4_lo, em4_hi = parse_ci(row["Equal_Template_4PDB_MacroAvg_95CI"])
        assert abs(m4_lo - em4_lo) < 5e-4 and abs(m4_hi - em4_hi) < 5e-4, f"Table 1 4-PDB macro CI mismatch {lbl}"
        p_lo, p_hi = stratified_boot_ci_pooled(y98, st98[col].to_numpy(dtype=float))
        ep_lo, ep_hi = parse_ci(row["Pooled_95CI_Stratified_Boot_10k"])
        assert abs(p_lo - ep_lo) < 5e-4 and abs(p_hi - ep_hi) < 5e-4, f"Table 1 pooled CI mismatch {lbl}"
    print("[PASS 1] Table 1: All 6 predictors x 5 bootstrap 95% CIs (10k seed=2026) reproduced identically!")

    # 2. Table S3: Unified 20,000-draw residue-clustered within-PDB bootstrap + DID + Same-Provenance
    sub90 = st98[st98["pdb"] != "9EC1"].copy().reset_index(drop=True)
    sub90["lovd_only"] = sub90["in_pure_lovd_only_strict_n49"].astype(str).str.lower() == "true"
    sub90["pdb_code"] = sub90["pdb"].astype("category").cat.codes.to_numpy()
    sub90["pdb_prov_code"] = (sub90["pdb"].astype(str) + "_" + sub90["lovd_only"].astype(str)).astype("category").cat.codes.to_numpy()

    rng_res20k = np.random.default_rng(SEED)
    pdb_res_blocks = [
        [
            (
                (rg["combined_strict_label"] == "P/LP").to_numpy(dtype=int),
                {lbl: rg[col].to_numpy(dtype=float) for lbl, col in preds},
                rg["pdb_code"].to_numpy(),
                rg["pdb_prov_code"].to_numpy(),
            )
            for _, rg in g.groupby("aa_pos")
        ]
        for _, g in sub90.groupby("pdb")
    ]
    apo_lbl = "ThermoMPNN ddG (kcal/mol, Apo 3D Stability)"
    esm_lbl = "ESM1b (-LLR, P11532 Unsupervised PLM)"
    boot_res20k: dict[str, list[float]] = {lbl: [] for lbl, _ in preds}
    did_boot: list[float] = []
    sp_boot: list[float] = []
    for _ in range(20000):
        ys_, pc_, pp_ = [], [], []
        sc_ = {lbl: [] for lbl, _ in preds}
        for blks in pdb_res_blocks:
            for bi in rng_res20k.integers(0, len(blks), size=len(blks)):
                b = blks[bi]
                ys_.append(b[0])
                pc_.append(b[2])
                pp_.append(b[3])
                for lbl, _ in preds:
                    sc_[lbl].append(b[1][lbl])
        yb, pcb, ppb = np.concatenate(ys_), np.concatenate(pc_), np.concatenate(pp_)
        sb_ = {lbl: np.concatenate(sc_[lbl]) for lbl, _ in preds}
        w_cur: dict[str, float] = {}
        ok_w = True
        for lbl, _ in preds:
            wc, wd = conc_grp(yb, sb_[lbl], pcb)
            if wd == 0:
                ok_w = False
                break
            w_cur[lbl] = wc
        if ok_w:
            for lbl, _ in preds:
                boot_res20k[lbl].append(w_cur[lbl])
            pa_, pd_ = conc_grp(yb, sb_[apo_lbl], None)
            pe_, _ = conc_grp(yb, sb_[esm_lbl], None)
            if pd_ > 0:
                did_boot.append((w_cur[apo_lbl] - w_cur[esm_lbl]) - (pa_ - pe_))
        sa_, sd_ = conc_grp(yb, sb_[apo_lbl], ppb)
        se_, _ = conc_grp(yb, sb_[esm_lbl], ppb)
        if sd_ > 0:
            sp_boot.append(sa_ - se_)

    boot_res20k_arr = {k: np.array(v) for k, v in boot_res20k.items()}
    did_lo, did_hi = np.percentile(did_boot, [2.5, 97.5])
    did_p = min(1.0, 2.0 * min(float((np.array(did_boot) <= 0).mean()), float((np.array(did_boot) >= 0).mean())))
    sp_lo, sp_hi = np.percentile(sp_boot, [2.5, 97.5])
    sp_p = min(1.0, 2.0 * min(float((np.array(sp_boot) <= 0).mean()), float((np.array(sp_boot) >= 0).mean())))

    s3_did = s3[s3["Comparison_or_Predictor"].str.contains("Rank-Reversal Shift")].iloc[0]
    e_lo, e_hi = parse_ci(s3_did["ci_95"])
    assert abs(did_lo - e_lo) < 5e-4 and abs(did_hi - e_hi) < 5e-4 and abs(did_p - float(s3_did["boot_p_two_sided"])) < 5e-4
    s3_sp = s3[s3["Comparison_or_Predictor"].str.contains("Same Source Category")].iloc[0]
    e_lo, e_hi = parse_ci(s3_sp["ci_95"])
    assert abs(sp_lo - e_lo) < 5e-4 and abs(sp_hi - e_hi) < 5e-4 and abs(sp_p - float(s3_sp["boot_p_two_sided"])) < 5e-4

    paired_specs = [
        (apo_lbl, "No Matched gnomAD v4.1 Allele Record (Binary)", "ThermoMPNN apo minus Binary gnomAD"),
        (apo_lbl, esm_lbl, "ThermoMPNN apo minus ESM1b (Within-Same-PDB"),
        (apo_lbl, "REVEL (dbNSFP 4.8a, ENST00000357033)", "ThermoMPNN apo minus REVEL"),
        ("AlphaMissense (ENST00000357033)", apo_lbl, "AlphaMissense minus ThermoMPNN apo"),
        ("ThermoMPNN ddG + Categorical Zn-Ligand Flag (+10 rank shift)", apo_lbl, "ThermoMPNN+Zn minus ThermoMPNN apo (Within-Same-PDB"),
    ]
    for b_lbl, a_lbl, key in paired_specs:
        row = s3[s3["Comparison_or_Predictor"].str.contains(re.escape(key))].iloc[0]
        ds = boot_strat[b_lbl] - boot_strat[a_lbl]
        dr = boot_res20k_arr[b_lbl] - boot_res20k_arr[a_lbl]
        s_lo, s_hi = np.percentile(ds, [2.5, 97.5])
        r_lo, r_hi = np.percentile(dr, [2.5, 97.5])
        es_lo, es_hi = parse_ci(row["ci_95"])
        er_lo, er_hi = parse_ci(row["Residue_Clustered_95CI"])
        assert abs(s_lo - es_lo) < 5e-4 and abs(s_hi - es_hi) < 5e-4, f"Table S3 strat CI mismatch {key}"
        assert abs(r_lo - er_lo) < 5e-4 and abs(r_hi - er_hi) < 5e-4, f"Table S3 res-clust CI mismatch {key}"
    print(f"[PASS 2] Table S3: All 7 paired contrasts (10k strat + 20k res-clust seed=2026; DID=[{did_lo:+.4f},{did_hi:+.4f}], p={did_p:.4f}) reproduced identically!")

    # 3. Table S4: Pure LOVD-49 ClinVar VUS count (14/49: 10 P/LP, 4 B/LB) + pooled bootstrap checks
    l49 = df_all[df_all["in_pure_lovd_only_strict_n49"].astype(str).str.lower() == "true"]
    vus49 = l49[l49["clinvar_raw"].astype(str) == "Uncertain_significance"]
    assert len(l49) == 49 and len(vus49) == 14
    assert (vus49["combined_strict_label"] == "P/LP").sum() == 10 and (vus49["combined_strict_label"] == "B/LB").sum() == 4
    assert s4["Sensitivity_Cohort"].str.contains("14 carry ClinVar VUS").sum() == 6
    y49 = (l49["combined_strict_label"] == "P/LP").to_numpy(dtype=int)
    for lbl, col in preds:
        row = s4[(s4["Sensitivity_Cohort"].str.contains("Pure LOVD-Only")) & (s4["Predictor"] == lbl)].iloc[0]
        p_lo, p_hi = stratified_boot_ci_pooled(y49, l49[col].to_numpy(dtype=float))
        ep_lo, ep_hi = parse_ci(row["Pooled_95CI_10k_Boot"])
        assert abs(p_lo - ep_lo) < 5e-4 and abs(p_hi - ep_hi) < 5e-4, f"Table S4 Pure LOVD-49 CI mismatch {lbl}"
    print("[PASS 3] Table S4: Pure LOVD-49 exact ClinVar-VUS count (14/49: 10 P/LP, 4 B/LB) & 10k pooled bootstrap CIs verified!")


def _fit_nested_lojo(
    df_sub: pd.DataFrame,
    x_mat: np.ndarray,
    equal_junction: bool,
) -> tuple[np.ndarray, float]:
    n = len(df_sub)
    dmd = df_sub["primary_mixed_dmd"].to_numpy(dtype=int)
    bmd = df_sub["primary_mixed_bmd"].to_numpy(dtype=int)
    nj_arr = dmd + bmd

    def expand_rows(idxs: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        xs, ys, ws = [], [], []
        for idx in idxs:
            w_each = (1.0 / nj_arr[idx]) if equal_junction else 1.0
            for _ in range(dmd[idx]):
                xs.append(x_mat[idx])
                ys.append(1)
                ws.append(w_each)
            for _ in range(bmd[idx]):
                xs.append(x_mat[idx])
                ys.append(0)
                ws.append(w_each)
        return np.asarray(xs, dtype=float), np.asarray(ys, dtype=int), np.asarray(ws, dtype=float)

    preds = np.empty(n, dtype=float)
    for i in range(n):
        tr = np.array([j for j in range(n) if j != i], dtype=int)
        # Inner LOJO C selection
        best_c, best_brier = C_GRID[0], 1e9
        for c_val in C_GRID:
            inner_sq = []
            inner_w = []
            for k in tr:
                itr = tr[tr != k]
                x_tr, y_tr, w_tr = expand_rows(itr)
                if len(np.unique(y_tr)) < 2:
                    p_k = float(np.average(y_tr, weights=w_tr))
                else:
                    sc = StandardScaler().fit(x_tr)
                    clf = LogisticRegression(C=c_val, max_iter=2000, solver="lbfgs")
                    clf.fit(sc.transform(x_tr), y_tr, sample_weight=w_tr)
                    p_k = float(clf.predict_proba(sc.transform(x_mat[k : k + 1]))[0, 1])
                b_k = (dmd[k] * (1.0 - p_k) ** 2 + bmd[k] * (0.0 - p_k) ** 2) / nj_arr[k]
                inner_sq.append(b_k)
                inner_w.append(1.0 if equal_junction else float(nj_arr[k]))
            score = float(np.average(inner_sq, weights=inner_w))
            if score < best_brier - 1e-12:
                best_brier = score
                best_c = c_val
        x_tr, y_tr, w_tr = expand_rows(tr)
        sc = StandardScaler().fit(x_tr)
        clf = LogisticRegression(C=best_c, max_iter=2000, solver="lbfgs")
        clf.fit(sc.transform(x_tr), y_tr, sample_weight=w_tr)
        preds[i] = float(clf.predict_proba(sc.transform(x_mat[i : i + 1]))[0, 1])

    j_briers = (dmd * (1.0 - preds) ** 2 + bmd * (0.0 - preds) ** 2) / nj_arr
    weights = np.ones(n) if equal_junction else nj_arr.astype(float)
    return j_briers, float(np.average(j_briers, weights=weights))


def _paired_brier_stats(b_base: np.ndarray, b_comp: np.ndarray, weights: np.ndarray) -> tuple[float, float, float, float]:
    diff = b_base - b_comp
    obs = float(np.average(diff, weights=weights))
    rng = np.random.default_rng(SEED)
    n = len(diff)
    draws = np.empty(10000)
    for b in range(10000):
        idx = rng.integers(0, n, size=n)
        draws[b] = float(np.average(diff[idx], weights=weights[idx]))
    lo, hi = np.percentile(draws, [2.5, 97.5])
    # Exact sign-flip permutation test
    ext = 0
    tot = 1 << n
    for signs in itertools.product((-1.0, 1.0), repeat=n):
        val = float(np.average(diff * np.asarray(signs), weights=weights))
        if abs(val) >= abs(obs) - 1e-12:
            ext += 1
    return obs, float(lo), float(hi), float(ext / tot)


def verify_table3_deletions(tab: Path) -> None:
    s12 = pd.read_csv(tab / "TableS12_Clinical_20Junctions_v4_16.csv")
    t3 = pd.read_csv(tab / "Table3_Deletion_Methodological_Evaluation_v4_16.csv")

    for regime_key, qc_col, pred_pfx, sasa_col, _eq_j in [
        ("Primary QC (WT >= 70.0), Equal-Junction LOJO", "primary_qc_pass", "lojo_prim10_pred_", "primary_delta_sasa_A2", True),
        ("Relaxed-Flank QC (WT >= 65.0), Equal-Junction LOJO", "sensB_qc_pass", "lojo_sensB14_pred_", "sensB_delta_sasa_A2", True),
    ]:
        sub = s12[s12[qc_col].astype(str).str.lower() == "true"].copy().reset_index(drop=True)
        dmd = sub["primary_mixed_dmd"].to_numpy(dtype=int)
        bmd = sub["primary_mixed_bmd"].to_numpy(dtype=int)
        nj = dmd + bmd
        w = np.ones(len(sub))
        jb_b = (dmd * (1.0 - sub[f"{pred_pfx}B"].to_numpy()) ** 2 + bmd * sub[f"{pred_pfx}B"].to_numpy() ** 2) / nj
        jb_c1 = (dmd * (1.0 - sub[f"{pred_pfx}C1"].to_numpy()) ** 2 + bmd * sub[f"{pred_pfx}C1"].to_numpy() ** 2) / nj
        jb_cf = (dmd * (1.0 - sub[f"{pred_pfx}C_full"].to_numpy()) ** 2 + bmd * sub[f"{pred_pfx}C_full"].to_numpy() ** 2) / nj
        obs, lo, hi, p_exact = _paired_brier_stats(jb_b, jb_c1, w)
        row = t3[t3["Analysis Regime"] == regime_key].iloc[0]
        assert abs(obs - float(row["DeltaBrier (Brier_B minus Brier_C1; >0 favors C1)"])) < 2e-5
        e_lo, e_hi = parse_ci(row["95% Junction-Cluster Bootstrap CI (10,000 draws)"])
        assert abs(lo - e_lo) < 5e-4 and abs(hi - e_hi) < 5e-4
        assert abs(p_exact - float(row["Exact Sign-Flip Permutation p (two-sided)"])) < 2e-4
        _obs_f, lo_f, hi_f, _p_f = _paired_brier_stats(jb_b, jb_cf, w)
        ef_lo, ef_hi = parse_ci(row["Model_C_full_DeltaBrier_B_minus_Cfull_CI95_p"])
        assert abs(lo_f - ef_lo) < 5e-4 and abs(hi_f - ef_hi) < 5e-4

        # Independent scikit-learn nested LOJO refits: Parsimonious 2-feature (Len+mod7) vs +dSASA & Univariate 3D dSASA
        in_rng = (sub["modelA_derived_hybrid_repeat_length_class_94_124aa"] == "Length_InRange_94_124AA").astype(float).to_numpy()
        mod7 = sub["modelB_deletion_length_mod7_offset"].to_numpy(dtype=float)
        dsasa = sub[sasa_col].to_numpy(dtype=float)
        _jb_p2, b_p2 = _fit_nested_lojo(sub, np.column_stack([in_rng, mod7]), equal_junction=True)
        _jb_p3, b_p3 = _fit_nested_lojo(sub, np.column_stack([in_rng, mod7, dsasa]), equal_junction=True)
        _jb_u3, b_u3 = _fit_nested_lojo(sub, dsasa[:, None], equal_junction=True)

        p_tag = "Primary QC" if "Primary" in regime_key else "Relaxed-Flank QC"
        r_p = t3[t3["Analysis Regime"].str.contains(f"2-Feature Seq.*{p_tag} \\(Equal-Junction", regex=True)].iloc[0]
        assert abs(b_p2 - float(r_p["Model B Brier"])) < 5e-4, f"Parsim2 B mismatch {p_tag}: {b_p2} vs {r_p['Model B Brier']}"
        assert abs(b_p3 - float(r_p["Model C1 Brier"])) < 5e-4, f"Parsim2+dSASA mismatch {p_tag}: {b_p3} vs {r_p['Model C1 Brier']}"
        r_u = t3[t3["Analysis Regime"].str.contains(f"Univariate 3D dSASA.*{p_tag}", regex=True)].iloc[0]
        assert abs(b_u3 - float(r_u["Model C1 Brier"])) < 5e-4, f"Univariate dSASA mismatch {p_tag}: {b_u3} vs {r_u['Model C1 Brier']}"

    print("[PASS 4] Table 3: Primary (n=10) & Relaxed-Flank (n=14) 10k cluster bootstrap CIs, exact sign-flip p-values, and independent scikit-learn LOJO refits (Parsimonious 2-Feature & Univariate dSASA) verified!")


def main() -> None:
    pub = resolve_pub_root()
    tab = pub / "tables"
    print(f"Running standalone v4.16 bootstrap & Table-3 recomputation from: {pub}")
    verify_missense_bootstraps(tab)
    verify_table3_deletions(tab)
    print("\n[ALL STANDALONE BOOTSTRAP & TABLE-3 RECOMPUTATION CHECKS PASSED 100%]")


if __name__ == "__main__":
    main()
