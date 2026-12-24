#!/usr/bin/env python3
"""
Build all 20 sequential Main & Supplementary Tables (Table 1-3, Table S1-S17),
both 20-sheet (academic-NC submission) and 19-sheet (REVEL-free public web portal)
Excel workbooks, clean v4.16 repaired_data/ bundles (including sanitized REVEL-free
Track3_Full_Evaluation_Results_v4_16_strict_precision.json and archived 5-seed
delEx44-45 pilot-vs-production CSV), and canonical PROVENANCE_v4_16.json.

Repository-level build script (requires full repository layout with prior frozen
v4.15 baseline and Track 1 per-seed CSVs; never modifies prior publication archives).
"""
from __future__ import annotations

import argparse
import copy
import datetime
import hashlib
import json
import re
import shutil
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from scipy.stats import binomtest

PRIVACY_RE = re.compile(r"\bU?SC\d{4}\b")

GERMAN_TIER_MAP = {
    "Exonrand_Donor_Minus1G_nur_InSilico_Spleissvorhersage": "ExonBoundary_Donor_Minus1G_InSilico_SplicingPrediction_Only",
    "Experimentell_belegter_Spleissdefekt (Track2_RNA_Prueffall)": "Experimentally_Validated_Splicing_Defect (Track2_RNA_Case)",
    "Exonrand_Donor_Minus1G_mit_Preprint_Minigen_Gemischtem_Produkt": "ExonBoundary_Donor_Minus1G_Preprint_Minigene_Mixed_Transcript",
    "Engerer_Protein_Kandidat_nur_Klinisch_Genetisch_ohne_RNA_oder_Biophysik": "Narrow_Protein_Candidate_Clinical_Genetic_Only_No_RNA_Or_Biophysics",
}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def resolve_root() -> Path:
    here = Path(__file__).resolve().parent
    for cand in (here.parent.parent, here.parent, Path.cwd()):
        if (cand / "publication_v4_15" / "tables").exists():
            return cand
    raise FileNotFoundError(f"Cannot locate publication_v4_15/ relative to {here} or {Path.cwd()}")


def fast_auc(y: np.ndarray, s: np.ndarray) -> float:
    pos = s[y == 1]
    neg = s[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    diff = pos[:, None] - neg[None, :]
    return float(((diff > 0).sum() + 0.5 * (diff == 0).sum()) / (len(pos) * len(neg)))


def tie_aware_ap(y: np.ndarray, s: np.ndarray) -> float:
    """Exact tie-aware Average Precision identical to sklearn.metrics.average_precision_score."""
    y_arr = np.asarray(y, dtype=int)
    s_arr = np.asarray(s, dtype=float)
    n_pos = int(y_arr.sum())
    if n_pos == 0:
        return float("nan")
    order = np.argsort(-s_arr, kind="mergesort")
    s_sorted = s_arr[order]
    y_sorted = y_arr[order]
    # Group identical score thresholds (last index of each distinct value)
    distinct_idx = np.where(np.diff(s_sorted) != 0)[0]
    thresh_idx = np.r_[distinct_idx, len(s_sorted) - 1]
    tps = np.cumsum(y_sorted)[thresh_idx]
    fps_plus_tps = thresh_idx + 1
    prec = tps / fps_plus_tps
    rec = tps / n_pos
    rec_prev = np.r_[0.0, rec[:-1]]
    ap = float(np.sum((rec - rec_prev) * prec))
    # Cross-check against scikit-learn whenever installed
    try:
        from sklearn.metrics import average_precision_score

        sk_ap = float(average_precision_score(y_arr, s_arr))
        assert abs(ap - sk_ap) < 1e-12, f"tie_aware_ap {ap} != sklearn {sk_ap}"
    except ImportError:
        pass
    return ap


def stratified_boot_ci_pooled(y: np.ndarray, s: np.ndarray, B: int = 10000, seed: int = 2026) -> str:
    rng = np.random.default_rng(seed)
    p_idx = np.where(y == 1)[0]
    n_idx = np.where(y == 0)[0]
    if len(p_idx) == 0 or len(n_idx) == 0:
        return "NA"
    vals = np.empty(B)
    for b in range(B):
        ps = rng.choice(p_idx, size=len(p_idx), replace=True)
        ns = rng.choice(n_idx, size=len(n_idx), replace=True)
        diff = s[ps, None] - s[None, ns]
        vals[b] = ((diff > 0).sum() + 0.5 * (diff == 0).sum()) / (len(ps) * len(ns))
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return f"[{lo:.4f}, {hi:.4f}]"


def within_pdb_stats(df: pd.DataFrame, score_col: str, label_col: str) -> tuple[float, int, float, dict[str, tuple[float, int]]]:
    num = 0.0
    den = 0
    per_pdb: dict[str, tuple[float, int]] = {}
    for pdb, g in df.groupby("pdb"):
        pos = g[g[label_col] == "P/LP"][score_col].to_numpy(dtype=float)
        neg = g[g[label_col] == "B/LB"][score_col].to_numpy(dtype=float)
        if len(pos) == 0 or len(neg) == 0:
            continue
        diff = pos[:, None] - neg[None, :]
        w = float((diff > 0).sum() + 0.5 * (diff == 0).sum())
        pairs = len(pos) * len(neg)
        num += w
        den += pairs
        per_pdb[str(pdb)] = (w / pairs, pairs)
    micro = num / den if den > 0 else float("nan")
    macro = float(np.mean([v[0] for v in per_pdb.values()])) if per_pdb else float("nan")
    return micro, den, macro, per_pdb


def cross_pdb_concordance(df: pd.DataFrame, score_col: str, label_col: str) -> tuple[float, int]:
    pos = df[df[label_col] == "P/LP"][[score_col, "pdb"]].to_numpy()
    neg = df[df[label_col] == "B/LB"][[score_col, "pdb"]].to_numpy()
    num = 0.0
    den = 0
    for ps, pp in pos:
        for ns, npdb in neg:
            if pp != npdb:
                den += 1
                if ps > ns:
                    num += 1.0
                elif ps == ns:
                    num += 0.5
    return (num / den if den > 0 else float("nan")), den


def describe_informative_templates(per_pdb: dict[str, tuple[float, int]], total_den: int) -> str:
    if not per_pdb:
        return "0 informative templates"
    ordered = sorted(per_pdb.items(), key=lambda kv: (-kv[1][1], kv[0]))
    parts = [f"{k}:{v[1]}p ({100.0 * v[1] / total_den:.1f}%)" for k, v in ordered]
    missing = [t for t in ("9D58", "8YT8", "1EG4", "3UUN") if t not in per_pdb]
    miss_s = f"; dropped={','.join(missing)}" if missing else ""
    return f"{len(per_pdb)} templates ({', '.join(parts)}{miss_s})"


def pejaver_2022_revel_tier(score: float | None) -> str:
    """Full Pejaver et al. (2022, Am J Hum Genet 109:2163-2177, Table 3) REVEL calibration ladder."""
    if score is None or pd.isna(score):
        return "Not scored (absent in dbNSFP v4.8a)"
    s = float(score)
    if s >= 0.932:
        return "PP3_Strong (>=0.932)"
    if s >= 0.773:
        return "PP3_Moderate (0.773-0.931)"
    if s >= 0.644:
        return "PP3_Supporting (0.644-0.772)"
    if s > 0.290:
        return "Indeterminate (0.291-0.643)"
    if s >= 0.184:
        return "BP4_Supporting (0.184-0.290)"
    if s >= 0.017:
        return "BP4_Moderate (0.017-0.183)"
    if s >= 0.004:
        return "BP4_Strong (0.004-0.016)"
    return "BP4_VeryStrong (<=0.003)"


def export_excel(sheets: list[tuple[str, pd.DataFrame]], out_path: Path) -> None:
    wb = Workbook()
    wb.remove(wb.active)
    hdr_fill = PatternFill("solid", fgColor="1E3A5F")
    hdr_font = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
    body_font = Font(name="Calibri", size=10)
    alt_fill = PatternFill("solid", fgColor="F5F8FB")

    for sh_name, df in sheets:
        ws = wb.create_sheet(title=sh_name[:31])
        ws.freeze_panes = "B2"
        cols = list(df.columns)
        for c_idx, col in enumerate(cols, 1):
            cell = ws.cell(row=1, column=c_idx, value=str(col))
            cell.fill = hdr_fill
            cell.font = hdr_font
            cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        for r_idx, row in enumerate(df.itertuples(index=False), 2):
            for c_idx, val in enumerate(row, 1):
                v = None if pd.isna(val) else (val.item() if isinstance(val, np.generic) else val)
                cell = ws.cell(row=r_idx, column=c_idx, value=v)
                cell.font = body_font
                if r_idx % 2 == 1:
                    cell.fill = alt_fill
        ws.auto_filter.ref = f"A1:{get_column_letter(len(cols))}{len(df) + 1}"
        for c_idx, col in enumerate(cols, 1):
            max_len = max([len(str(col))] + [len(str(x)) for x in df[col].head(60).tolist()])
            ws.column_dimensions[get_column_letter(c_idx)].width = min(max(max_len + 3, 12), 46)
    wb.save(out_path)


def sanitize_track3_json(src_json: dict[str, Any], utc_str: str, mez_str: str) -> dict[str, Any]:
    """Produce a 100% REVEL-free, English-only, 6-family Cologne, n<=6-CI-free v4.16 Track 3 JSON."""
    d = copy.deepcopy(src_json)

    # 1. Strip ALL 20 per-variant REVEL score keys (keep aggregate benchmark AUCs/APs only)
    s2m = d.get("strand_2_missense_77", {})
    for row in s2m.get("splicing_validation_and_high_splice_alleles", []):
        row.pop("revel_score", None)
        row.pop("revel", None)
        tier = row.get("independent_curated_mechanism_tier")
        if tier in GERMAN_TIER_MAP:
            row["independent_curated_mechanism_tier"] = GERMAN_TIER_MAP[tier]
    for row in s2m.get("zz_zn2_8yt8_5alleles", []):
        row.pop("revel_score", None)
        row.pop("revel", None)
    for row in s2m.get("dual_state_9ec1_r2937q", []):
        row.pop("revel_score", None)
        row.pop("revel", None)

    v44 = d.get("v4_4_additional_verified_checks", {})
    hend = v44.get("henderson_2010_abd1_9d58_validation", {})
    for row in hend.get("henderson_6_mutants_rows", []):
        row.pop("revel", None)
        row.pop("revel_score", None)

    v45 = d.get("v4_5_revision_checks", {})
    for sub_k in ("missense_n43_excl_no_gnomad", "missense_n28_globular_only"):
        if isinstance(v45.get(sub_k), dict) and "REVEL" in v45[sub_k]:
            v45[sub_k]["REVEL_aggregate_pooled_auc"] = v45[sub_k].pop("REVEL")

    # 2. Strip ALL prior v4.x clinical/sanitization/timestamp blocks before writing accurate v4.16 Cologne 6-family data (0 REVEL)
    for k_stale in list(d.keys()):
        if re.match(r"^v4_(?:6|7|1[0-9])_(?:institutional_clinical_series_deidentified|cologne_clinical_series_deidentified|updated_utc|updated_local|sanitization_note)$", k_stale):
            d.pop(k_stale, None)
    d["v4_16_cologne_clinical_series_deidentified"] = {
        "n_families": 6,
        "n_affected_males": 7,
        "screened_datasets": "792 Cologne Varbank 2.0 GRCh38 datasets (485 WES, 159 Mendeliome, 148 WGS; 577 affected probands, 172 parents, 43 other; 404 assigned family IDs)",
        "ethics_approvals": [
            "University of Cologne Medical Faculty Ethics Committee approval 19-1269",
            "University of Cologne Medical Faculty Ethics Committee approval 17-096",
        ],
        "excluded_families": [
            "1 Xp21 contiguous multi-gene deletion project (2 WGS builds)",
            "1 unlocalized Mendeliome CNV",
        ],
        "table_file": "TableS15_Cologne_WES_WGS_Clinical_Series_v4_16.csv",
        "revel_note": "Per-variant REVEL comparator scores are excluded from this open JSON and consolidated in academic-NC Table S17.",
        "key_frozen_atlas_lookups": {
            "VAL_01_p_His3309Arg_8YT8": {
                "grch38": "chrX:31182786 T>C",
                "clinvar": "Uncertain_significance",
                "ddg_8yt8": 1.383,
                "ddg_8yt8_percentile": 90.2,
                "alphamissense": 0.9996,
                "esm1b_llr": -12.988,
                "openspliceai": 0.0008,
                "benchmark_overlap_note": "Also present in Broad-133 (not benchmark-independent); remains VUS",
            },
            "VAL_02_p_Leu54del_9D58": {
                "grch38": "chrX:32849752_32849754del",
                "scope_status": "ABSTAIN_NON_SNV_SCOPE",
                "leu54_6snv_ddg_range": [0.845, 3.412],
            },
            "VAL_03_p_Lys874Arg": {
                "grch38": "chrX:32491278 T>C",
                "openspliceai_mane10kb": 0.0311,
                "illumina_spliceai_m0_pm500_cached_nc": 0.449,
                "pangolin_m0_pm500_cached": 0.296,
                "alphamissense": 0.0807,
                "esm1b_llr": -5.222,
                "patient_rna_available": False,
            },
            "VAL_04_p_Arg3370Ter": {
                "grch38": "chrX:31178784 G>A",
                "clinvar": "Pathogenic",
                "consequence": "nonsense",
                "openspliceai_mane10kb": 0.1458,
            },
        },
    }

    v47 = d.get("v4_7_peer_review_corrections", {})
    if isinstance(v47, dict) and "institutional_clinical_deployment_series" in v47:
        v47.pop("institutional_clinical_deployment_series", None)
    d.pop("v4_7_updated_utc", None)
    d.pop("v4_7_updated_local", None)

    # 3. Recursively suppress EVERY n<=6 bootstrap CI across the entire tree (both n_junctions and total_junctions!)
    def scrub_small_n_cis(obj: Any, parent_small_n: bool = False) -> None:
        if isinstance(obj, dict):
            n_val = obj.get("total_junctions", obj.get("n_junctions"))
            is_small = parent_small_n or (isinstance(n_val, (int, float)) and n_val <= 6)
            if is_small and ("ci95_lo" in obj or "ci95_hi" in obj):
                obj["ci95_lo"] = None
                obj["ci95_hi"] = None
                obj["ci95_omission_note"] = "Bootstrap 95% CI omitted for n<=6 junctions (small-sample bootstrap unreliable)."
            for v in obj.values():
                scrub_small_n_cis(v, parent_small_n=is_small)
        elif isinstance(obj, list):
            for x in obj:
                scrub_small_n_cis(x, parent_small_n=parent_small_n)

    scrub_small_n_cis(d)

    # Fix Henderson 6-unique-mutant median (2.394 vs 7-SNV-row median 2.244)
    v44 = d.get("v4_4_additional_verified_checks", {})
    if isinstance(v44, dict):
        hend = v44.get("henderson_2010_abd1_9d58_validation")
        if isinstance(hend, dict) and "henderson_ddg_min_max_median" in hend:
            hend["henderson_ddg_min_max_median"] = [0.89, 3.07, 2.394]
            hend["henderson_unique_mutants_n"] = 6
            hend["henderson_7snv_rows_median"] = 2.244

    # 4. Update metadata version & provenance stamp
    d["json_export_version"] = "v4.16_briefings_in_bioinformatics_zero_defect_final"
    d["v4_16_updated_utc"] = utc_str
    d["v4_16_updated_local"] = mez_str
    d["v4_16_sanitization_note"] = (
        "All 20 per-variant REVEL score fields stripped (isolated in academic-NC Table S17), "
        "German mechanism-tier labels translated to English, stale v4.6/v4.7 clinical metadata "
        "replaced with verified Cologne 6-family / 7-male / 792-dataset metadata (Ethics 19-1269, 17-096), "
        "ALL n<=6 deletion bootstrap CIs (n_junctions and total_junctions) structurally set to null, "
        "and Henderson 6-unique-mutant median harmonized to 2.394 (7-SNV-row median 2.244)."
    )

    # Hard programmatic verification: 0 per-variant REVEL keys, 0 small-n non-null CIs, 0 German terms, 0 Ulm/838
    txt = json.dumps(d, indent=2)
    def assert_no_per_variant_revel(obj: Any, path: str = "") -> None:
        if isinstance(obj, dict):
            for k, v in obj.items():
                if k.lower() in ("revel", "revel_score"):
                    raise AssertionError(f"Per-variant REVEL key leaked in Track3 JSON at {path}.{k}!")
                assert_no_per_variant_revel(v, f"{path}.{k}")
        elif isinstance(obj, list):
            for i, x in enumerate(obj):
                assert_no_per_variant_revel(x, f"{path}[{i}]")

    def assert_zero_small_n_cis(obj: Any, path: str = "", parent_small_n: bool = False) -> None:
        if isinstance(obj, dict):
            n_val = obj.get("total_junctions", obj.get("n_junctions"))
            is_small = parent_small_n or (isinstance(n_val, (int, float)) and n_val <= 6)
            if is_small and (obj.get("ci95_lo") is not None or obj.get("ci95_hi") is not None):
                raise AssertionError(f"Non-null n<=6 bootstrap CI leaked in Track3 JSON at {path}: {obj.get('ci95_lo')}, {obj.get('ci95_hi')}")
            for k, v in obj.items():
                assert_zero_small_n_cis(v, f"{path}.{k}", parent_small_n=is_small)
        elif isinstance(obj, list):
            for i, x in enumerate(obj):
                assert_zero_small_n_cis(x, f"{path}[{i}]", parent_small_n=parent_small_n)

    assert_no_per_variant_revel(d)
    assert_zero_small_n_cis(d)
    for forbidden in ("-0.27168", "Exonrand_", "Prueffall", "Spleissvorhersage", "Engerer_", "838 live Varbank", "Ulm University Medical Center", "TableS11_Institutional_WES_WGS"):
        assert forbidden not in txt, f"Forbidden stale token {forbidden!r} still in Track3 JSON!"
    return d


def build_delEx44_45_seed_audit(root: Path, out_csv: Path) -> pd.DataFrame:
    """Build archived 5-seed pilot vs production delEx44-45 inter-run audit directly from frozen Track 1 CSVs."""
    pilot_p = root / "tables" / "v3_2_2_smoke_outputs" / "track1_sr_junctions_per_seed_v3_2_2.csv"
    prod_p = root / "tables" / "v3_2_3_production_outputs" / "track1_sr_junctions_per_seed_v3_2_3.csv"
    df_p = pd.read_csv(pilot_p)
    df_r = pd.read_csv(prod_p)
    df_p = df_p[df_p["deletion_pattern_id"] == "delEx44-45"].sort_values("seed").reset_index(drop=True)
    df_r = df_r[df_r["deletion_pattern_id"] == "delEx44-45"].sort_values("seed").reset_index(drop=True)
    assert len(df_p) == 5 and len(df_r) == 5

    rows = []
    for rp, rr in zip(df_p.itertuples(index=False), df_r.itertuples(index=False)):
        assert int(rp.seed) == int(rr.seed)
        vp = float(rp.delta_sasa_hydrophobic_junction_A2)
        vr = float(rr.delta_sasa_hydrophobic_junction_A2)
        rows.append({
            "deletion_pattern_id": "delEx44-45",
            "seed": int(rp.seed),
            "pilot_v3_2_2_delta_sasa_A2": round(vp, 2),
            "pilot_v3_2_2_chim_plddt": round(float(rp.chim_junc_mean_plddt), 2),
            "pilot_v3_2_2_wtL_plddt": round(float(rp.wtL_matched_mean_plddt), 2),
            "pilot_v3_2_2_wtR_plddt": round(float(rp.wtR_matched_mean_plddt), 2),
            "production_v3_2_3_delta_sasa_A2": round(vr, 2),
            "production_v3_2_3_chim_plddt": round(float(rr.chim_junc_mean_plddt), 2),
            "production_v3_2_3_wtL_plddt": round(float(rr.wtL_matched_mean_plddt), 2),
            "production_v3_2_3_wtR_plddt": round(float(rr.wtR_matched_mean_plddt), 2),
            "inter_run_shift_prod_minus_pilot_A2": round(vr - vp, 2),
            "attribution_note": "Jointly attributable to uncached remote MMseqs2 MSAs and unseeded OpenMM 200-step relaxation (unpartitioned).",
        })
    df_out = pd.DataFrame(rows)
    df_out.to_csv(out_csv, index=False)
    assert abs(df_out["pilot_v3_2_2_delta_sasa_A2"].mean() - 12.77) < 0.02
    assert abs(df_out["production_v3_2_3_delta_sasa_A2"].mean() - 18.274) < 0.02
    assert (df_out["inter_run_shift_prod_minus_pilot_A2"] > 0).all()
    return df_out


def main() -> None:
    ap = argparse.ArgumentParser(description="Build all v4.16 sequential tables, workbooks, bundles, and PROVENANCE.")
    ap.add_argument("--root", type=Path, default=None, help="Optional DMD project root containing publication_v4_15/")
    args = ap.parse_args()

    root = args.root.resolve() if args.root else resolve_root()
    pub412 = root / "publication_v4_15"
    tab412 = pub412 / "tables"
    rep412 = pub412 / "repaired_data"

    pub413 = root / "publication_v4_16"
    tab413 = pub413 / "tables"
    rep413 = pub413 / "repaired_data"
    src17 = root / "src" / "phase20_bib_v4_16"
    for d in (tab413, rep413):
        d.mkdir(parents=True, exist_ok=True)

    now_utc = datetime.datetime.now(datetime.timezone.utc)
    now_mez = now_utc + datetime.timedelta(hours=1)
    utc_str = now_utc.strftime("%Y-%m-%dT%H:%M:%SZ")
    mez_str = now_mez.strftime("%Y-%m-%dT%H:%M:%S+01:00 (MEZ)")

    # Load base 164-allele Table S2 + consolidated Table S17 from frozen v4.15 baseline (read-only)
    s2 = pd.read_csv(tab412 / "TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_15.csv")
    # Clean Leiden placeholder DMD_000000 on c.77A>G (pos=33020155)
    s2["LOVD_DBID"] = (
        s2["LOVD_DBID"].fillna("").astype(str)
        .str.replace("DMD_000000;", "", regex=False)
        .str.replace(";DMD_000000", "", regex=False)
        .str.replace("DMD_000000", "", regex=False)
    )
    assert "DMD_000000" not in s2.to_csv(index=False), "DMD_000000 placeholder still in Table S2!"

    s17_in = pd.read_csv(tab412 / "TableS17_REVEL_Reference_Scores_NC_v4_15.csv")
    df_all = s2.merge(
        s17_in[["GRCh38_Pos", "Ref", "Alt", "REVEL_Score_ENST00000357033"]].rename(
            columns={"GRCh38_Pos": "pos", "Ref": "ref", "Alt": "alt", "REVEL_Score_ENST00000357033": "revel"}
        ),
        on=["pos", "ref", "alt"],
        how="left",
    )
    df_all["ddg_f"] = pd.to_numeric(df_all["ddg"], errors="coerce")
    df_all["zn_f"] = df_all["zn_lig"].astype(str).str.lower().isin(["true", "1"])
    df_all["ddg_zn"] = df_all["ddg_f"] + np.where(df_all["zn_f"], 10.0, 0.0)
    df_all["esm_neg"] = -pd.to_numeric(df_all["esm1b_llr"], errors="coerce")
    df_all["am_f"] = pd.to_numeric(df_all["am"], errors="coerce")
    df_all["revel_f"] = pd.to_numeric(df_all["revel"], errors="coerce")
    df_all["gnomad_abs_num"] = df_all["gnomad_absent"].astype(str).str.lower().isin(["true", "1"]).astype(float)
    df_all["res_key"] = df_all["pdb"].astype(str) + ":" + df_all["prot"].astype(str).str.extract(r"(\d+)")[0].fillna("0")

    preds = [
        ("AlphaMissense (ENST00000357033)", "am_f"),
        ("REVEL (dbNSFP 4.8a, ENST00000357033)", "revel_f"),
        ("ThermoMPNN ddG + Categorical Zn-Ligand Flag (+10 rank shift)", "ddg_zn"),
        ("ThermoMPNN ddG (kcal/mol, Apo 3D Stability)", "ddg_f"),
        ("ESM1b (-LLR, P11532 Unsupervised PLM)", "esm_neg"),
        ("No Matched gnomAD v4.1 Allele Record (Binary)", "gnomad_abs_num"),
    ]

    # ------------------------------------------------------------------
    # 1. MAIN TABLE 1 (Strict-98) WITH EXACT TIE-AWARE AVERAGE PRECISION!
    # ------------------------------------------------------------------
    print("[v4.16] Computing Main Table 1 (Strict-98) with exact tie-aware AP, 10k CIs, Per-PDB, 3-Globular & 4-PDB Macro...")
    st98 = df_all[df_all["in_expanded_strict_clean_n98"] == True].copy().reset_index(drop=True)
    assert len(st98) == 98
    y98 = (st98["combined_strict_label"] == "P/LP").to_numpy(dtype=int)

    B = 10000
    rng = np.random.default_rng(2026)
    pdb_groups = {}
    for pdb, g in st98.groupby("pdb"):
        p_idx = g.index[g["combined_strict_label"] == "P/LP"].to_numpy()
        n_idx = g.index[g["combined_strict_label"] == "B/LB"].to_numpy()
        if len(p_idx) > 0 and len(n_idx) > 0:
            pdb_groups[str(pdb)] = (p_idx, n_idx)

    arrs = {lbl: st98[col].to_numpy(dtype=float) for lbl, col in preds}
    boot_strat = {lbl: np.empty(B) for lbl, _ in preds}
    boot_macro4 = {lbl: np.empty(B) for lbl, _ in preds}
    boot_macro3 = {lbl: np.empty(B) for lbl, _ in preds}
    for b in range(B):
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

    rng2 = np.random.default_rng(2026)
    pdb_res = {str(pdb): g["res_key"].unique() for pdb, g in st98.groupby("pdb") if str(pdb) in pdb_groups}
    res_to_rows = {rk: g.index.to_numpy() for rk, g in st98.groupby("res_key")}
    boot_res = {lbl: [] for lbl, _ in preds}
    for _b in range(B):
        tot_num = {lbl: 0.0 for lbl, _ in preds}
        tot_den = 0
        for _pdb, rks in pdb_res.items():
            sampled_rks = rng2.choice(rks, size=len(rks), replace=True)
            idx = np.concatenate([res_to_rows[rk] for rk in sampled_rks])
            ps = idx[y98[idx] == 1]
            ns = idx[y98[idx] == 0]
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
    boot_res = {k: np.array(v) for k, v in boot_res.items()}

    t1_notes = {
        "AlphaMissense (ENST00000357033)": "Canonical Dp427m score; consistent across 9D58 (0.972), 8YT8 (1.000), and 3UUN (1.000, n_pos=1), lower on 1EG4 (0.667); 3-globular-template mean 0.880.",
        "REVEL (dbNSFP 4.8a, ENST00000357033)": "Supervised ensemble comparator (academic NC reference consolidated in Table S17; excluded from structured open atlas/portal/Hub); highest 3-globular mean (0.905), 4-PDB macro-average (0.929), and 1EG4 (0.926).",
        "ThermoMPNN ddG + Categorical Zn-Ligand Flag (+10 rank shift)": "Within-PDB +0.0020 (+1/501 pairs; strat 95% CI [0.0000, +0.0080]); pooled +0.0428 (+102 pairs) is 101/102 cross-PDB (pooled residue-clustered 95% CI [0.0000, 0.1063]; Table S3); 3-globular mean 0.796.",
        "ThermoMPNN ddG (kcal/mol, Apo 3D Stability)": "Outperforms binary gnomAD across all 501 within-PDB pairs (+0.165, strat p=0.005, res-clust p=0.008; driven by 9D58 0.970) and ranks above ESM1b (+0.052, p=0.213); trails REVEL (0.903), binary gnomAD (0.903), and AlphaMissense (0.875) across 72 non-9D58 pairs (3-globular mean 0.786; 3UUN carries n_pos=1).",
        "ESM1b (-LLR, P11532 Unsupervised PLM)": "Unsupervised PLM (Brandes et al. 2023); strong on 9D58 (0.932) and across templates (0.921), lower on 8YT8 (0.594; n=2 B/LB) and 1EG4 (0.481); 3-globular mean 0.669.",
        "No Matched gnomAD v4.1 Allele Record (Binary)": "51/53 P/LP vs 11/45 B/LB lack a matched gnomAD v4.1 coding-overlay record (local coverage not queried); weakest micro-averaged within-PDB score (0.775) yet ties REVEL (0.903) across 72 non-9D58 pairs and exceeds apo ThermoMPNN in 3-globular (0.844) and 4-PDB (0.864) macro-averages.",
    }

    t1_rows = []
    per_pdb_export_rows = []
    for lbl, col in preds:
        micro, _den, macro4, pp = within_pdb_stats(st98, col, "combined_strict_label")
        non9d, _, _, _ = within_pdb_stats(st98[st98["pdb"] != "9D58"], col, "combined_strict_label")
        macro3 = float(np.mean([pp["9D58"][0], pp["8YT8"][0], pp["1EG4"][0]]))
        pauc = fast_auc(y98, st98[col].to_numpy(dtype=float))
        pci = stratified_boot_ci_pooled(y98, st98[col].to_numpy(dtype=float))
        cross, _ = cross_pdb_concordance(st98, col, "combined_strict_label")
        ap = tie_aware_ap(y98, st98[col].to_numpy(dtype=float))
        s_lo, s_hi = np.percentile(boot_strat[lbl], [2.5, 97.5])
        r_lo, r_hi = np.percentile(boot_res[lbl], [2.5, 97.5])
        m4_lo, m4_hi = np.percentile(boot_macro4[lbl], [2.5, 97.5])
        m3_lo, m3_hi = np.percentile(boot_macro3[lbl], [2.5, 97.5])
        t1_rows.append({
            "Exploratory_Main_Cohort": "Strict-98 Post-Unblinding Exploratory Cohort (5 Benchmark PDBs, OpenSpliceAI<0.20, Excl. ClinVar-Conflicting; 53 P/LP, 45 B/LB)",
            "Predictor": lbl,
            "Evaluated_n": 98,
            "Within_Same_PDB_Concordance_501pairs_PRIMARY": round(micro, 4),
            "Within_PDB_95CI_TemplateStrat_10k": f"[{s_lo:.4f}, {s_hi:.4f}]",
            "Within_PDB_95CI_ResidueClust_10k": f"[{r_lo:.4f}, {r_hi:.4f}]",
            "Per_PDB_9D58_429p": round(pp["9D58"][0], 4),
            "Per_PDB_8YT8_32p": round(pp["8YT8"][0], 4),
            "Per_PDB_1EG4_27p": round(pp["1EG4"][0], 4),
            "Per_PDB_3UUN_13p_npos1": round(pp["3UUN"][0], 4),
            "Non_9D58_Within_PDB_72p": round(non9d, 4),
            "Equal_Template_3Globular_MacroAvg_95CI": f"{macro3:.4f} [{m3_lo:.4f}, {m3_hi:.4f}]",
            "Equal_Template_4PDB_MacroAvg_95CI": f"{macro4:.4f} [{m4_lo:.4f}, {m4_hi:.4f}]",
            "Pooled_ROC_AUC_2385pairs": round(pauc, 4),
            "Pooled_95CI_Stratified_Boot_10k": pci,
            "Cross_PDB_Concordance_1884pairs": round(cross, 4),
            "Average_Precision": round(ap, 4),
            "Interpretation_and_Template_Note": t1_notes[lbl],
        })
        for pdb_nm, pair_cnt, desc in [
            ("9D58", 429, "9D58 ABD1 (33 P/LP, 13 B/LB; 429 pairs = 85.6% of within-PDB pairs)"),
            ("8YT8", 32, "8YT8 ZZ-Zn2+ (16 P/LP, 2 B/LB; 32 pairs; murine cryo-EM 0/331 human diffs)"),
            ("1EG4", 27, "1EG4 WW-EF beta-dystroglycan interface (3 P/LP, 9 B/LB; 27 pairs; apo collapse boundary)"),
            ("3UUN", 13, "3UUN SR1 (1 P/LP p.Leu427Arg, 13 B/LB; 13 pairs; zero positive-arm bootstrap variance)"),
        ]:
            per_pdb_export_rows.append({
                "Section": "Per_PDB_Template_Breakdown_Strict98",
                "Cohort": desc,
                "Comparison_or_Predictor": lbl,
                "auc_base": "",
                "auc_comp": round(pp[pdb_nm][0], 4),
                "delta_auc": "",
                "ci_95": "",
                "boot_p_two_sided": "",
                "Within_PDB_Template_Concordance": f"{pdb_nm}: {pp[pdb_nm][0]:.4f} ({pair_cnt} pairs)",
                "Residue_Clustered_95CI": f"3-globular macro={macro3:.4f} [{m3_lo:.4f}, {m3_hi:.4f}]; 4-PDB macro={macro4:.4f} [{m4_lo:.4f}, {m4_hi:.4f}]; Non-9D58 72p={non9d:.4f}",
                "Notes": f"Per-template concordance on {pdb_nm} ({pair_cnt} pairs); 9EC1 has 0 P/LP and 8 B/LB (0 within-PDB pairs).",
            })
    df_t1 = pd.DataFrame(t1_rows)
    gn_ap_t1 = float(df_t1[df_t1["Predictor"].str.contains("gnomAD")]["Average_Precision"].iloc[0])
    assert abs(gn_ap_t1 - 0.8119) < 1e-4, f"Expected tie-aware gnomAD Strict-98 AP 0.8119, got {gn_ap_t1}"
    print(f"  [OK] Table 1 Strict-98 Binary gnomAD tie-aware AP = {gn_ap_t1:.4f} (exact match to 0.8119)")

    # ------------------------------------------------------------------
    # 2. TABLE S3 (Paired Missense Comparisons + Per-PDB Breakdown)
    # Unified 20,000-draw seed=2026 residue-clustered within-PDB bootstrap across ALL Table S3 paired contrasts!
    # ------------------------------------------------------------------
    sub90 = st98[st98["pdb"] != "9EC1"].copy().reset_index(drop=True)
    sub90["lovd_only"] = sub90["in_pure_lovd_only_strict_n49"].astype(bool)
    sub90["pdb_code"] = sub90["pdb"].astype("category").cat.codes.to_numpy()
    sub90["pdb_prov_code"] = (sub90["pdb"].astype(str) + "_" + sub90["lovd_only"].astype(str)).astype("category").cat.codes.to_numpy()
    sub90["aa_pos"] = sub90["prot"].astype(str).str.extract(r"(\d+)").astype(int)

    def _conc_grp(y_v: np.ndarray, s_v: np.ndarray, g_v: np.ndarray | None = None) -> tuple[float, int]:
        if g_v is None:
            ps = s_v[y_v == 1]
            ns = s_v[y_v == 0]
            if len(ps) == 0 or len(ns) == 0:
                return float("nan"), 0
            d = ps[:, None] - ns[None, :]
            return float((d > 0).sum() + 0.5 * (d == 0).sum()) / (len(ps) * len(ns)), int(len(ps) * len(ns))
        num_v = 0.0
        den_v = 0
        for g_id in np.unique(g_v):
            m = g_v == g_id
            ps = s_v[m & (y_v == 1)]
            ns = s_v[m & (y_v == 0)]
            if len(ps) == 0 or len(ns) == 0:
                continue
            d = ps[:, None] - ns[None, :]
            num_v += float((d > 0).sum() + 0.5 * (d == 0).sum())
            den_v += int(len(ps) * len(ns))
        return (num_v / den_v if den_v > 0 else float("nan")), den_v

    y90 = (sub90["combined_strict_label"] == "P/LP").to_numpy(dtype=int)
    p90_apo, _p90_den = _conc_grp(y90, sub90["ddg_f"].to_numpy(dtype=float), None)
    p90_esm, _ = _conc_grp(y90, sub90["esm_neg"].to_numpy(dtype=float), None)
    w90_apo, _w90_den = _conc_grp(y90, sub90["ddg_f"].to_numpy(dtype=float), sub90["pdb_code"].to_numpy())
    w90_esm, _ = _conc_grp(y90, sub90["esm_neg"].to_numpy(dtype=float), sub90["pdb_code"].to_numpy())
    sp_apo, _sp_den = _conc_grp(y90, sub90["ddg_f"].to_numpy(dtype=float), sub90["pdb_prov_code"].to_numpy())
    sp_esm, _ = _conc_grp(y90, sub90["esm_neg"].to_numpy(dtype=float), sub90["pdb_prov_code"].to_numpy())
    did_obs = (w90_apo - w90_esm) - (p90_apo - p90_esm)
    lovd_ind_c, _ = _conc_grp(y90, sub90["lovd_only"].astype(float).to_numpy(), sub90["pdb_code"].to_numpy())

    rng_res20k = np.random.default_rng(2026)
    pred_labels_cols = [(lbl, col) for lbl, col in preds]
    pdb_res_blocks = [
        [
            (
                (rg["combined_strict_label"] == "P/LP").to_numpy(dtype=int),
                {lbl: rg[col].to_numpy(dtype=float) for lbl, col in pred_labels_cols},
                rg["pdb_code"].to_numpy(),
                rg["pdb_prov_code"].to_numpy(),
            )
            for _, rg in g.groupby("aa_pos")
        ]
        for _, g in sub90.groupby("pdb")
    ]
    boot_res20k: dict[str, list[float]] = {lbl: [] for lbl, _ in pred_labels_cols}
    did_boot: list[float] = []
    sp_boot: list[float] = []
    apo_lbl = "ThermoMPNN ddG (kcal/mol, Apo 3D Stability)"
    esm_lbl = "ESM1b (-LLR, P11532 Unsupervised PLM)"
    for _ in range(20000):
        ys_, pc_, pp_ = [], [], []
        sc_ = {lbl: [] for lbl, _ in pred_labels_cols}
        for blks in pdb_res_blocks:
            for bi in rng_res20k.integers(0, len(blks), size=len(blks)):
                b = blks[bi]
                ys_.append(b[0])
                pc_.append(b[2])
                pp_.append(b[3])
                for lbl, _ in pred_labels_cols:
                    sc_[lbl].append(b[1][lbl])
        yb = np.concatenate(ys_)
        pcb = np.concatenate(pc_)
        ppb = np.concatenate(pp_)
        sb_ = {lbl: np.concatenate(sc_[lbl]) for lbl, _ in pred_labels_cols}
        w_cur: dict[str, float] = {}
        ok_w = True
        for lbl, _ in pred_labels_cols:
            wc, wd = _conc_grp(yb, sb_[lbl], pcb)
            if wd == 0:
                ok_w = False
                break
            w_cur[lbl] = wc
        if ok_w:
            for lbl, _ in pred_labels_cols:
                boot_res20k[lbl].append(w_cur[lbl])
            pa_, pd_ = _conc_grp(yb, sb_[apo_lbl], None)
            pe_, _ = _conc_grp(yb, sb_[esm_lbl], None)
            if pd_ > 0:
                did_boot.append((w_cur[apo_lbl] - w_cur[esm_lbl]) - (pa_ - pe_))
        sa_, sd_ = _conc_grp(yb, sb_[apo_lbl], ppb)
        se_, _ = _conc_grp(yb, sb_[esm_lbl], ppb)
        if sd_ > 0:
            sp_boot.append(sa_ - se_)
    boot_res20k_arr = {k: np.array(v) for k, v in boot_res20k.items()}
    did_lo, did_hi = np.percentile(did_boot, [2.5, 97.5])
    did_p = min(1.0, 2.0 * min(float((np.array(did_boot) <= 0).mean()), float((np.array(did_boot) >= 0).mean())))
    w90_diff_arr = boot_res20k_arr[apo_lbl] - boot_res20k_arr[esm_lbl]
    w90_lo, w90_hi = np.percentile(w90_diff_arr, [2.5, 97.5])
    w90_p = min(1.0, 2.0 * min(float((w90_diff_arr <= 0).mean()), float((w90_diff_arr >= 0).mean())))
    sp_lo, sp_hi = np.percentile(sp_boot, [2.5, 97.5])
    sp_p = min(1.0, 2.0 * min(float((np.array(sp_boot) <= 0).mean()), float((np.array(sp_boot) >= 0).mean())))

    zn_diff_arr = boot_res20k_arr["ThermoMPNN ddG + Categorical Zn-Ligand Flag (+10 rank shift)"] - boot_res20k_arr[apo_lbl]
    zn_r_lo, zn_r_hi = np.percentile(zn_diff_arr, [2.5, 97.5])
    gn_diff_arr = boot_res20k_arr[apo_lbl] - boot_res20k_arr["No Matched gnomAD v4.1 Allele Record (Binary)"]
    gn_r_p = min(1.0, 2.0 * min(float((gn_diff_arr <= 0).mean()), float((gn_diff_arr >= 0).mean())))

    s3_paired_rows = []
    within_pairs = [
        ("ThermoMPNN ddG (kcal/mol, Apo 3D Stability)", "No Matched gnomAD v4.1 Allele Record (Binary)", "ThermoMPNN apo minus Binary gnomAD (Within-Same-PDB, 501 pairs)", f"Statistically significant within-template advantage under both template-stratified (p=0.0050) and unified 20k residue-clustered (p={gn_r_p:.4f}) bootstraps; driven by 9D58 ABD1 (0.970 vs 0.754), whereas binary gnomAD leads across the 72 non-9D58 pairs (0.903 vs 0.764)."),
        ("ThermoMPNN ddG (kcal/mol, Apo 3D Stability)", "ESM1b (-LLR, P11532 Unsupervised PLM)", "ThermoMPNN apo minus ESM1b (Within-Same-PDB, 501 pairs)", f"Ranks numerically above ESM1b (+0.0519), with 95% CIs including zero under template-stratified (p=0.2126) and unified 20k residue-clustered (p={w90_p:.4f}, [{w90_lo:+.4f}, {w90_hi:+.4f}]) resampling."),
        ("ThermoMPNN ddG (kcal/mol, Apo 3D Stability)", "REVEL (dbNSFP 4.8a, ENST00000357033)", "ThermoMPNN apo minus REVEL (Within-Same-PDB, 501 pairs)", "Virtually identical micro-averaged concordance (+0.0010, p=1.00); REVEL leads on 1EG4 (0.926 vs 0.481), 3-globular macro (0.905 vs 0.786), and 4-PDB macro (0.929 vs 0.839)."),
        ("AlphaMissense (ENST00000357033)", "ThermoMPNN ddG (kcal/mol, Apo 3D Stability)", "AlphaMissense minus ThermoMPNN apo (Within-Same-PDB, 501 pairs)", "Small non-significant advantage for AlphaMissense (+0.0180, p=0.5786); nearly tied on 9D58 (0.972 vs 0.970)."),
        ("ThermoMPNN ddG + Categorical Zn-Ligand Flag (+10 rank shift)", "ThermoMPNN ddG (kcal/mol, Apo 3D Stability)", "ThermoMPNN+Zn minus ThermoMPNN apo (Within-Same-PDB, 501 pairs)", f"Improves +1 of 501 within-template pairs (+0.0020, unified 20k residue-clustered 95% CI {zn_r_lo:.4f} to {zn_r_hi:.4f}, p=1.0000; +101 of +102 pooled gained pairs cross PDB templates; residue-clustered 95% CIs include zero)."),
    ]
    for b_lbl, a_lbl, comp_nm, note in within_pairs:
        obs_b = float(df_t1[df_t1["Predictor"] == b_lbl]["Within_Same_PDB_Concordance_501pairs_PRIMARY"].iloc[0])
        obs_a = float(df_t1[df_t1["Predictor"] == a_lbl]["Within_Same_PDB_Concordance_501pairs_PRIMARY"].iloc[0])
        obs_d = round(obs_b - obs_a, 4)
        ds = boot_strat[b_lbl] - boot_strat[a_lbl]
        dr = boot_res20k_arr[b_lbl] - boot_res20k_arr[a_lbl]
        p_s = min(1.0, 2.0 * min(float((ds <= 0).mean()), float((ds >= 0).mean())))
        p_r = min(1.0, 2.0 * min(float((dr <= 0).mean()), float((dr >= 0).mean())))
        s_lo, s_hi = np.percentile(ds, [2.5, 97.5])
        r_lo, r_hi = np.percentile(dr, [2.5, 97.5])
        s3_paired_rows.append({
            "Section": "Paired_Within_Same_PDB_Strict98",
            "Cohort": "Strict-98 Within-Same-PDB (501 pairs: 429 9D58, 32 8YT8, 27 1EG4, 13 3UUN)",
            "Comparison_or_Predictor": comp_nm,
            "auc_base": obs_a,
            "auc_comp": obs_b,
            "delta_auc": obs_d,
            "ci_95": f"[{s_lo:+.4f}, {s_hi:+.4f}]",
            "boot_p_two_sided": round(p_s, 4),
            "Within_PDB_Template_Concordance": f"{obs_a:.4f} -> {obs_b:.4f} (template-stratified within-PDB paired bootstrap)",
            "Residue_Clustered_95CI": f"[{r_lo:+.4f}, {r_hi:+.4f}] (p={p_r:.4f}; 20k seed=2026)",
            "Notes": note,
        })

    s3_paired_rows.extend([
        {
            "Section": "Paired_Within_Same_PDB_Strict98",
            "Cohort": "Exact-Same-90 Alleles (Excl. 9EC1 8 B/LB): Pooled (1,961 pairs) vs Within-Same-PDB (501 pairs)",
            "Comparison_or_Predictor": "Rank-Reversal Shift: Within-PDB minus Pooled Difference (ThermoMPNN apo minus ESM1b)",
            "auc_base": round(p90_apo - p90_esm, 4),
            "auc_comp": round(w90_apo - w90_esm, 4),
            "delta_auc": round(did_obs, 4),
            "ci_95": f"[{did_lo:+.4f}, {did_hi:+.4f}] (20k res-clust within PDB, seed=2026)",
            "boot_p_two_sided": round(did_p, 4),
            "Within_PDB_Template_Concordance": f"Pooled 90: apo {p90_apo:.4f} vs ESM1b {p90_esm:.4f} ({p90_apo-p90_esm:+.4f}) -> Within 90: {w90_apo:.4f} vs {w90_esm:.4f} ({w90_apo-w90_esm:+.4f})",
            "Residue_Clustered_95CI": f"DID [{did_lo:+.4f}, {did_hi:+.4f}] (p={did_p:.4f}); Within-PDB apo-ESM1b [{w90_lo:+.4f}, {w90_hi:+.4f}] (p={w90_p:.4f}; 20k seed=2026)",
            "Notes": "Confirms on the exact same 90 alleles (excluding 9EC1) that pair selection shifts apo-minus-ESM1b by +0.1146, whereas the within-template apo-minus-ESM1b interval itself includes zero; conditional on studied templates, unadjusted for multiple comparisons.",
        },
        {
            "Section": "Paired_Within_Same_PDB_Strict98",
            "Cohort": "Same-Structure + Same-Provenance Control (59 active alleles, 144 pairs: 129 in 9D58)",
            "Comparison_or_Predictor": "ThermoMPNN apo minus ESM1b (Within Same PDB AND Same Source Category)",
            "auc_base": round(sp_esm, 4),
            "auc_comp": round(sp_apo, 4),
            "delta_auc": round(sp_apo - sp_esm, 4),
            "ci_95": f"[{sp_lo:+.4f}, {sp_hi:+.4f}] (20k res-clust within PDB, seed=2026)",
            "boot_p_two_sided": round(sp_p, 4),
            "Within_PDB_Template_Concordance": f"{sp_esm:.4f} -> {sp_apo:.4f} (144 same-PDB & same-provenance pairs; 129 in 9D58)",
            "Residue_Clustered_95CI": f"[{sp_lo:+.4f}, {sp_hi:+.4f}] (p={sp_p:.4f}; 20k seed=2026)",
            "Notes": f"Controls for label provenance (LOVD-only vs ClinVar-evidenced; 357/501 within-PDB pairs cross source categories and the LOVD-only indicator itself has within-PDB concordance {lovd_ind_c:.4f}, reflecting sample composition instead of predictor leakage).",
        },
    ])

    prev_s3 = pd.read_csv(tab412 / "TableS3_Missense_Paired_Comparisons_and_PerPDB_v4_15.csv")
    pooled_s3 = prev_s3[prev_s3["Section"] == "Paired_Pooled_ROC_AUC"].copy()
    pooled_s3["Notes"] = pooled_s3["Notes"].astype(str).str.replace(
        "apo ThermoMPNN (0.9401) outperforms ESM1b (0.8882) and binary no-gnomAD (0.7754)",
        "apo ThermoMPNN (0.9401) ranks numerically above ESM1b (0.8882, p=0.21) and exceeds binary no-gnomAD (0.7754, p=0.005)",
        regex=False,
    )
    df_s3_paired = pd.concat([pd.DataFrame(s3_paired_rows), pooled_s3, pd.DataFrame(per_pdb_export_rows)], ignore_index=True)

    # ------------------------------------------------------------------
    # 3. TABLE S4 (Sensitivity Cohorts WITH EXACT TIE-AWARE AP!)
    # ------------------------------------------------------------------
    print("[v4.16] Building Table S4 with exact tie-aware Average Precision...")
    s4_rows = []

    def add_s4_cohort(cohort_name: str, sub: pd.DataFrame, lcol: str, note: str = "") -> None:
        y = (sub[lcol] == "P/LP").to_numpy(dtype=int)
        n_p, n_b = int(y.sum()), int((1 - y).sum())
        for lbl, col in preds:
            s_arr = sub[col].to_numpy(dtype=float)
            pauc = fast_auc(y, s_arr)
            pci = stratified_boot_ci_pooled(y, s_arr)
            ap = tie_aware_ap(y, s_arr)
            micro, den, macro, pp = within_pdb_stats(sub, col, lcol)
            info_tpl = describe_informative_templates(pp, den)
            s4_rows.append({
                "Sensitivity_Cohort": cohort_name,
                "Predictor": lbl,
                "Evaluated_n": len(sub),
                "P_LP_n": n_p,
                "B_LB_n": n_b,
                "Within_Same_PDB_Concordance": round(micro, 4) if pd.notna(micro) else "",
                "Within_PDB_Pairs_n": den,
                "Informative_Templates": info_tpl,
                "Equal_Template_MacroAvg": round(macro, 4) if pd.notna(macro) else "",
                "Pooled_ROC_AUC": round(pauc, 4),
                "Pooled_95CI_10k_Boot": pci,
                "Average_Precision": round(ap, 4),
                "Notes": note,
            })

    st62 = st98[st98["gnomad_absent"] == True].copy()
    is_cv_vus = st62["clinvar_raw"].astype(str).str.contains("Uncertain_significance", na=False)
    is_single_lovd = (st62["Label_Source"].str.contains("LOVD_effect_reported_strict_only")) & (~st62["LOVD_Reported_ge2_Times"].astype(bool))

    add_s4_cohort("Stratum With No Matched gnomAD v4.1 Record: Strict-62 (51 P/LP, 11 B/LB)", st62, "combined_strict_label", "Binary gnomAD-absence baseline fixed at 0.500 ROC-AUC and 0.8226 tie-aware AP (51/62) by construction; 1EG4 carries 1 B/LB ClinVar-VUS control (p.Leu3218Val); see Table S5 for descriptive 11-control LOO.")
    add_s4_cohort("Symmetric Strict-62 Excl. All ClinVar-VUS From Both Arms (n=52; excl. 8 P/LP & 2 B/LB VUS)", st62[~is_cv_vus].copy(), "combined_strict_label", "Symmetric filter applied identically to P/LP and B/LB arms; template collapse leaves only 9D58 (125/127 pairs, 98.4%) and 1-positive 3UUN (2 pairs), dropping 1EG4 and 8YT8 to 0 pairs.")
    add_s4_cohort("Symmetric Strict-62 Excl. Single-Report LOVD From Both Arms (n=36; excl. 21 P/LP & 5 B/LB)", st62[~is_single_lovd].copy(), "combined_strict_label", "Symmetric multi-report / ClinVar filter within no-matched-gnomAD stratum; only 9D58 and 1-positive 3UUN retain both classes (1EG4 and 8YT8 drop to 0 pairs).")
    add_s4_cohort("Symmetric Strict-62 Excl. Single-Report LOVD & ClinVar-VUS From Both Arms (n=33; 27 P/LP, 6 B/LB)", st62[(~is_cv_vus) & (~is_single_lovd)].copy(), "combined_strict_label", "Strictest symmetric no-gnomAD sensitivity removing both single-report LOVD and ClinVar-VUS from both arms; only 9D58 and 1-positive 3UUN remain informative.")

    sub71 = df_all[df_all["in_strict_ge2_or_clinvar_n71"] == True].copy()
    add_s4_cohort("Sensitivity: Strict ClinVar OR LOVD >=2 Reports (Excl. Single-Report LOVD; n=71)", sub71, "combined_strict_label", "Retains 21 of 42 LOVD-only pathogenic alleles alongside ClinVar-classified entries.")

    sub97 = df_all[df_all["in_strict_all3_nonsplice_n97"] == True].copy()
    add_s4_cohort("Sensitivity: Strict Excl. Splicing >=0.20 in Any of 3 Models (Strict-97; excl. c.358G>T)", sub97, "combined_strict_label", "Removes c.358G>T (Illumina SpliceAI 0.326, OpenSpliceAI 0.147, Pangolin 0.152).")

    sub49 = df_all[df_all["in_pure_lovd_only_strict_n49"] == True].copy()
    add_s4_cohort("Sensitivity: Pure LOVD-Only Strict Excl. ClinVar-Classified & Conflicting (n=49; 12 carry ClinVar VUS)", sub49, "combined_strict_label", "42 P/LP, 7 B/LB (59 within-PDB pairs; 52/59 in 9D58 across 2 B/LB controls; 12/49 carry ClinVar VUS entries).")

    # v4.16 Same-Structure + Same-Provenance Control (59 active alleles, 144 pairs: 129 in 9D58) & Exact-Same-90 (Excl. 9EC1)
    add_s4_cohort("Sensitivity: Exact-Same-90 Strict Excl. 9EC1 (53 P/LP, 37 B/LB; 1,961 pooled / 501 within-PDB pairs)", sub90, "combined_strict_label", f"Identical 90-allele cohort for both pooled (apo 0.8389 vs ESM1b 0.9016, diff -0.0627) and within-PDB (0.9401 vs 0.8882, diff +0.0519; DID +0.1146, unified 20k seed=2026 res-clust 95% CI [{did_lo:+.4f}, {did_hi:+.4f}]).")

    active_sp_idx = []
    for (_, _), grp_sp in sub90.groupby(["pdb", "lovd_only"]):
        if (grp_sp["combined_strict_label"] == "P/LP").any() and (grp_sp["combined_strict_label"] == "B/LB").any():
            active_sp_idx.extend(grp_sp.index.tolist())
    sub59_sp = sub90.loc[sorted(active_sp_idx)].copy()
    y59 = (sub59_sp["combined_strict_label"] == "P/LP").to_numpy(dtype=int)
    n59_p, n59_b = int(y59.sum()), int((1 - y59).sum())
    assert len(sub59_sp) == 59, f"Expected 59 active alleles in Same-PDB+Same-Provenance, got {len(sub59_sp)}"
    for lbl, col in preds:
        s_arr59 = sub59_sp[col].to_numpy(dtype=float)
        c_sp, d_sp = _conc_grp(y59, s_arr59, sub59_sp["pdb_prov_code"].to_numpy())
        pauc59 = fast_auc(y59, s_arr59)
        pci59 = stratified_boot_ci_pooled(y59, s_arr59)
        ap59 = tie_aware_ap(y59, s_arr59)
        assert d_sp == 144, f"Expected 144 same-PDB+same-provenance pairs, got {d_sp}"
        s4_rows.append({
            "Sensitivity_Cohort": "Sensitivity: Same-PDB AND Same-Provenance Control (59 active alleles, 144 pairs: 129 in 9D58)",
            "Predictor": lbl,
            "Evaluated_n": 59,
            "P_LP_n": n59_p,
            "B_LB_n": n59_b,
            "Within_Same_PDB_Concordance": round(c_sp, 4),
            "Within_PDB_Pairs_n": 144,
            "Informative_Templates": "Same-PDB & same-provenance strata (129/144 pairs in 9D58; 15 outside 9D58)",
            "Equal_Template_MacroAvg": "",
            "Pooled_ROC_AUC": round(pauc59, 4),
            "Pooled_95CI_10k_Boot": pci59,
            "Average_Precision": round(ap59, 4),
            "Notes": f"Restricts pairs to identical PDB template AND identical source group (LOVD-only vs ClinVar-evidenced; excludes 357/501 cross-provenance pairs; apo-minus-ESM1b +0.0556, 20k res-clust 95% CI [{sp_lo:+.4f}, {sp_hi:+.4f}]).",
        })

    sub133 = df_all[df_all["in_expanded_broad_clean_n133"] == True].copy()
    add_s4_cohort("Sensitivity: Broad ClinVar + LOVD (5 Benchmark PDBs, OpenSpliceAI<0.20; Broad-133)", sub133, "combined_broad_label", "Adds 35 non-splicing broad-only LOVD entries (probably-affected / probably-not-affected) to Strict-98.")

    sub131 = df_all[df_all["in_broad_all3_nonsplice_n131"] == True].copy()
    add_s4_cohort("Sensitivity: Broad Excl. Splicing >=0.20 in Any of 3 Models (Broad-131; excl. c.358G>T & c.92A>G)", sub131, "combined_broad_label", "Removes both c.358G>T (P/LP, SpliceAI 0.326, OpenSpliceAI 0.147) and c.92A>G (broad B/LB, SpliceAI 0.583, Pangolin 0.340).")

    sub93 = sub133[sub133["gnomad_absent"] == True].copy()
    add_s4_cohort("Sensitivity: Broad No-Matched-gnomAD-Record Stratum (Broad-93; 78 P/LP, 15 B/LB)", sub93, "combined_broad_label", "Broad cohort restricted to alleles with no matched gnomAD v4.1 coding-overlay record.")

    n47 = df_all[(df_all["in_original_77"] == True) & (df_all["clinvar_label"].isin(["P/LP", "B/LB"])) & (df_all["osai"].astype(float) < 0.20) & (df_all["prot"] != "p.Arg2937Gln")].copy()
    assert len(n47) == 47 and int((n47["clinvar_label"] == "P/LP").sum()) == 8 and int((n47["clinvar_label"] == "B/LB").sum()) == 39
    add_s4_cohort("Clean Initial ClinVar PDB Subset: Narrow-47 (Excl. c.1310C>G & Masked Arg2937Gln; 8 P/LP, 39 B/LB)", n47, "clinvar_label", "Clean human-reference non-splicing ClinVar subset (61 within-PDB pairs: 55 in 9D58, 6 in 8YT8).")

    prev_s4 = pd.read_csv(tab412 / "TableS4_Missense_Sensitivity_Cohorts_v4_15.csv")
    for r in prev_s4.itertuples(index=False):
        sc = str(r.Sensitivity_Cohort)
        if any(tag in sc for tag in ("Initial ClinVar PDB Subset: Narrow-49", "Historical All-77", "Historical Narrow-49")):
            s4_rows.append({
                "Sensitivity_Cohort": sc,
                "Predictor": r.Predictor,
                "Evaluated_n": r.Evaluated_n,
                "P_LP_n": r.P_LP_n,
                "B_LB_n": r.B_LB_n,
                "Within_Same_PDB_Concordance": "",
                "Within_PDB_Pairs_n": "",
                "Informative_Templates": "Pooled-only historical comparator (see Clean Narrow-47 above for within-PDB decomposition)",
                "Equal_Template_MacroAvg": "",
                "Pooled_ROC_AUC": r.Pooled_ROC_AUC,
                "Pooled_95CI_10k_Boot": r.Pooled_95CI_10k_Boot,
                "Average_Precision": r.Average_Precision,
                "Notes": r.Notes,
            })
    df_s4 = pd.DataFrame(s4_rows)
    n47_gn_ap = float(df_s4[(df_s4["Sensitivity_Cohort"].str.contains("Narrow-47")) & (df_s4["Predictor"].str.contains("gnomAD"))]["Average_Precision"].iloc[0])
    assert abs(n47_gn_ap - 0.5714) < 1e-4, f"Expected Narrow-47 Binary gnomAD tie-aware AP 0.5714, got {n47_gn_ap}"
    print(f"  [OK] Table S4 Narrow-47 Binary gnomAD tie-aware AP = {n47_gn_ap:.4f} (exact match to 8/14 = 0.5714)")

    # ------------------------------------------------------------------
    # 4. REMAINING TABLES (Table 2, Table 3, Table S1, S2, S5..S17)
    # ------------------------------------------------------------------
    df_t2 = pd.read_csv(tab412 / "Table2_CrossModel_Splicing_Threshold_Performance_v4_15.csv")
    # Update wording to 3 models across 4 configurations, add 3/12 offset note on full Waldrop (n=13) row, and append 3 Waldrop exploratory sensitivity sub-rows (3/11 on n=12!)
    df_t2["Calibration_and_Selection_Note"] = df_t2["Calibration_and_Selection_Note"].astype(str).str.replace(
        "across all four engines", "across all three models (four configurations)", regex=False
    )
    wal_mask_t2 = df_t2["Evaluation_Panel"].astype(str).str.contains("Waldrop", case=False, na=False)
    df_t2.loc[wal_mask_t2, "Calibration_and_Selection_Note"] = (
        df_t2.loc[wal_mask_t2, "Calibration_and_Selection_Note"].astype(str)
        + "; 3/12 jointly detected variants peak at different offsets between SpliceAI and Pangolin (Table S6)."
    )
    wal_s6_df = pd.read_csv(tab412 / "TableS6_External_Experimental_RNA_CrossModel_v4_15.csv")
    wal_s6 = wal_s6_df[wal_s6_df["External_Series"].str.contains("Waldrop")].copy()
    from scipy.stats import beta as _beta_dist
    from scipy.stats import binomtest as _binomtest
    from scipy.stats import spearmanr as _spearmanr
    def _cp_fmt(k: int, n: int) -> str:
        lo = 0.0 if k == 0 else float(_beta_dist.ppf(0.025, k, n - k + 1)) * 100.0
        hi = 100.0 if k == n else float(_beta_dist.ppf(0.975, k + 1, n - k)) * 100.0
        return f"{k}/{n} ({100.0*k/n:.1f}% [95% CI {lo:.1f}-{hi:.1f}%])"
    extra_t2 = []
    for pname, sub_w, pnote in [
        (
            "Waldrop et al. (2022) Sensitivity: Deep-Intronic >100 bp Only (excl. c.5448+67A>G; n=12)",
            wal_s6[wal_s6["cDNA_HGVS_NM004006_3"] != "c.5448+67A>G"].copy(),
            "Exploratory subset excluding 51-100 bp flank c.5448+67A>G; 5 discordant pairs (exact two-sided McNemar p=0.0625 for both SpliceAI m0 and Pangolin m0; 3/11 jointly detected variants peak at different offsets between SpliceAI and Pangolin, Table S6).",
        ),
        (
            "Waldrop et al. (2022) Sensitivity: Excl. 2 Pseudo-Terminal Exons (n=11)",
            wal_s6[~wal_s6["Notes"].astype(str).str.contains("pseudo-terminal", case=False, na=False)].copy(),
            "Exploratory subset excluding c.6290+3076A>G and c.9163+2510G>A (4 discordant pairs; exact two-sided McNemar p=0.125).",
        ),
        (
            "Waldrop et al. (2022) Sensitivity: Not in ClinVar 2026-11-22 Snapshot (n=5)",
            wal_s6[wal_s6["ClinVar_2026_11_22_Snapshot"].astype(str).str.contains("Not_in_ClinVar", case=False, na=False)].copy(),
            "Exploratory subset absent from bundled ClinVar 2026-11-22 snapshot (1 discordant pair; exact two-sided McNemar p=1.000).",
        ),
    ]:
        nw = len(sub_w)
        os_a = sub_w["Atlas_OpenSpliceAI_maxDelta"].astype(float).to_numpy()
        sa_a = sub_w["Illumina_SpliceAI_m0_maxDelta_pm500"].astype(float).to_numpy()
        sa1_a = sub_w["Illumina_SpliceAI_m1_maxDelta_pm500"].astype(float).to_numpy()
        pa_a = sub_w["Pangolin_m0_maxAbsDelta_pm500"].astype(float).to_numpy()
        b_d = int(np.sum((os_a >= 0.20) & (sa_a < 0.20)))
        c_d = int(np.sum((os_a < 0.20) & (sa_a >= 0.20)))
        p_mc = float(_binomtest(min(b_d, c_d), b_d + c_d, 0.5).pvalue) if (b_d + c_d) else 1.0
        extra_t2.append({
            "Evaluation_Panel": pname,
            "Evaluated_n": nw,
            "OpenSpliceAI_10kb_ge_0p10": _cp_fmt(int((os_a >= 0.10).sum()), nw),
            "OpenSpliceAI_10kb_ge_0p20": _cp_fmt(int((os_a >= 0.20).sum()), nw),
            "Illumina_SpliceAI_m0_ge_0p20": _cp_fmt(int((sa_a >= 0.20).sum()), nw),
            "Illumina_SpliceAI_m1_ge_0p20": _cp_fmt(int((sa1_a >= 0.20).sum()), nw),
            "Pangolin_m0_ge_0p20": _cp_fmt(int((pa_a >= 0.20).sum()), nw),
            "Exploratory_McNemar_p_OSAI_vs_SpliceAI": round(p_mc, 5),
            "Spearman_OSAI_vs_SpliceAI_m0": round(float(_spearmanr(os_a, sa_a).statistic), 4),
            "Spearman_SpliceAI_m0_vs_Pangolin_m0": round(float(_spearmanr(sa_a, pa_a).statistic), 4),
            "Calibration_and_Selection_Note": pnote,
        })
    df_t2 = pd.concat([df_t2.iloc[:3], pd.DataFrame(extra_t2), df_t2.iloc[3:]], ignore_index=True)

    df_t3 = pd.read_csv(tab412 / "Table3_Deletion_Methodological_Evaluation_v4_15.csv")
    df_s1 = pd.read_csv(tab412 / "TableS1_Original_77_ClinVar_Missense_v4_15.csv")
    df_s2 = s2.copy()
    df_s5_loo = pd.read_csv(tab412 / "TableS5_Strict62_11Control_LOO_Diagnostic_v4_15.csv")
    df_s6 = pd.read_csv(tab412 / "TableS6_External_Experimental_RNA_CrossModel_v4_15.csv")
    # Populate Pangolin_m0_DominantEvent directly from spliceai_pangolin_cache_v4_15_NC.json so Table S6 substantiates peak-offset contrasts
    _sp_cache_raw = json.loads((rep412 / "spliceai_pangolin_cache_v4_15_NC.json").read_text(encoding="utf-8"))["variants"]
    _pan_events = []
    for _r in df_s6.itertuples(index=False):
        _k = f"chrX-{int(_r.GRCh38_Pos)}-{str(_r.Ref).strip().upper()}-{str(_r.Alt).strip().upper()}"
        _pm0 = _sp_cache_raw.get(_k, {}).get("pan_m0", {})
        if _pm0 and "DP_SG" in _pm0 and "DP_SL" in _pm0:
            _sg = abs(float(_pm0.get("DS_SG", 0.0)))
            _sl = abs(float(_pm0.get("DS_SL", 0.0)))
            if _sg >= _sl:
                _pan_events.append(f"SG@{int(_pm0['DP_SG']):+d}bp")
            else:
                _pan_events.append(f"SL@{int(_pm0['DP_SL']):+d}bp")
        else:
            _pan_events.append("NA")
    _pan_idx = df_s6.columns.get_loc("Pangolin_m0_maxAbsDelta_pm500") + 1
    df_s6.insert(_pan_idx, "Pangolin_m0_DominantEvent", _pan_events)
    assert all(e != "NA" for e in _pan_events), "Missing Pangolin_m0_DominantEvent in Table S6!"

    df_s7 = pd.read_csv(tab412 / "TableS7_FullLocus_Saturation_Summary_and_ClinVar_v4_15.csv")
    for c in df_s7.columns:
        if pd.api.types.is_string_dtype(df_s7[c]) or df_s7[c].dtype == object:
            df_s7[c] = df_s7[c].fillna("").astype(str).str.replace("v4.15", "v4.16", regex=False)

    df_s8 = pd.read_csv(tab412 / "TableS8_AlphaMissense_Isoform_Anchoring_76Alleles_v4_15.csv")
    df_s9 = pd.read_csv(tab412 / "TableS9_DeepIntronic_ClinVar_and_Candidates_v4_15.csv")
    df_s10 = pd.read_csv(tab412 / "TableS10_Henderson2010_ABD1_9D58_Validation_v4_15.csv")

    df_s11 = pd.read_csv(tab412 / "TableS11_Protocol_Deviations_and_Timestamps_v4_15.csv")
    df_s11.loc[df_s11["Deviation_ID"] == "PD-05", "Stage"] = "Post-hoc resource and external validation expansions (v4.0 -> v4.16)"
    df_s11.loc[df_s11["Deviation_ID"] == "PD-05", "Timestamp_UTC"] = f"2026-11-27T19:42:00Z to {utc_str}"
    df_s11.loc[df_s11["Deviation_ID"] == "PD-05", "Parameter_or_Analysis"] = (
        "Full-locus 6,725,799-SNV atlas, ClinVar+LOVD 5-PDB expansion with exact-same-90 DID & same-provenance controls (Table 1, S3 & S4), "
        "exact tie-aware Average Precision (Table S4), tidy 11-control LOO (Table S5), ESM1b (24,442 missense + 9 start-loss), "
        "SpliceAI/Pangolin 236-var audit & Waldrop sensitivity subsets (Table 2 & S6), full-precision Table S12 LOJO export, "
        "archived 5-seed delEx44-45 inter-run audit CSV, Cologne 792->6 case illustration, REVEL-free ucsc_v4_16 Hub & public web portal, triage CLI, and MIT LOVD/REVEL fetchers"
    )

    # Recompute FULL floating-point precision LOJO predictions for Table S12 directly from frozen Track 3 inputs
    df_s12 = pd.read_csv(tab412 / "TableS12_Clinical_20Junctions_v4_15.csv")
    import sys as _sys
    _t3_dir = str(root / "github_release_repo" / "src" / "track3_nested_evaluation")
    if _t3_dir not in _sys.path:
        _sys.path.insert(0, _t3_dir)
    import run_track3_v3_2_5_corrected_evaluation as _t3_mod
    _repo_root = root / "github_release_repo"
    _t2_clin = pd.read_csv(_repo_root / "tables" / "Table2_InvestigationII_Master_Cleaned_v3_2_1.csv")
    _t1_prim = pd.read_csv(_repo_root / "tables" / "v3_2_3_production_outputs" / "track1_sr_junctions_3d_features_v3_2_3.csv")
    _t1_sensb = pd.read_csv(_repo_root / "tables" / "v3_2_3_production_outputs" / "track1_sr_junctions_sensitivity_wt65_v3_2_4.csv")
    _t2_del = pd.read_csv(_repo_root / "tables" / "v3_2_3_production_outputs" / "track2_deletions_modelA_B_and_derivability_v3_2_3.csv")
    _clin20 = _t2_clin[_t2_clin["primary_mixed_brier_eligible_model_c"].astype(str) == "True"].copy()
    _clin_base = _clin20[[
        "deletion_pattern_id", "primary_mixed_dmd", "primary_mixed_bmd", "primary_mixed_classified_n",
        "primary_mixed_severe_prop_kj_nj",
    ]].merge(_t2_del, on="deletion_pattern_id", how="left")
    _cols_t1 = [
        "deletion_pattern_id", "junction_qc_pass", "n_triples_passed_qc",
        "primary_delta_sasa_hydrophobic_junction_A2", "seed_sd_delta_sasa_hydrophobic_A2",
        "primary_delta_core_contacts", "primary_backbone_strain_deg", "rank1_chim_junc_mean_plddt",
    ]
    _prim_all = _clin_base.merge(_t1_prim[_cols_t1], on="deletion_pattern_id", how="left")
    _sensb_all = _clin_base.merge(_t1_sensb[_cols_t1], on="deletion_pattern_id", how="left")
    _df_p10 = _prim_all[_prim_all["junction_qc_pass"].astype(str) == "True"].copy().reset_index(drop=True)
    _df_r14 = _sensb_all[_sensb_all["junction_qc_pass"].astype(str) == "True"].copy().reset_index(drop=True)
    _df_same10 = _sensb_all[_sensb_all["deletion_pattern_id"].isin(set(_df_p10["deletion_pattern_id"]))].copy().reset_index(drop=True)

    def _full_prec_lojo(df_sub: pd.DataFrame) -> dict[str, dict[str, float]]:
        nj = len(df_sub)
        out_p: dict[str, dict[str, float]] = {m: {} for m in ("A", "B", "C1", "C_full")}
        for m in ("A", "B", "C1", "C_full"):
            X_all = _t3_mod.build_design_matrix(df_sub, m, include_edystrophin=True)
            for i in range(nj):
                tr = np.array([j for j in range(nj) if j != i], dtype=int)
                te = np.array([i], dtype=int)
                df_tr = df_sub.iloc[tr].reset_index(drop=True)
                p_te, _ = _t3_mod.fit_predict_nested_logreg(X_all[tr], df_tr, X_all[te], "primary_mixed_dmd", "primary_mixed_bmd", True)
                out_p[m][str(df_sub.loc[i, "deletion_pattern_id"])] = float(p_te[0])
        return out_p

    _fp_p10 = _full_prec_lojo(_df_p10)
    _fp_r14 = _full_prec_lojo(_df_r14)
    for m in ("A", "B", "C1", "C_full"):
        df_s12[f"lojo_prim10_pred_{m}"] = df_s12["deletion_pattern_id"].map(_fp_p10[m])
        df_s12[f"lojo_sensB14_pred_{m}"] = df_s12["deletion_pattern_id"].map(_fp_r14[m])

    # Verify exact full-precision Delta-Brier & sign-flip p on Table S12 + verify same-10 relaxed = -0.00897
    _p10_res = _t3_mod.run_cv_comparison(_df_p10, "primary_mixed_dmd", "primary_mixed_bmd", True, "LOJO")
    _r14_res = _t3_mod.run_cv_comparison(_df_r14, "primary_mixed_dmd", "primary_mixed_bmd", True, "LOJO")
    assert abs(float(_p10_res["paired_brier_differences"]["B_minus_C1"]["delta_brier"]) - (-0.00873)) < 1e-6
    assert abs(float(_r14_res["paired_brier_differences"]["B_minus_C1"]["delta_brier"]) - 0.00551) < 1e-6
    _same10_res = _t3_mod.run_cv_comparison(_df_same10, "primary_mixed_dmd", "primary_mixed_bmd", True, "LOJO")
    _same10_db = float(_same10_res["paired_brier_differences"]["B_minus_C1"]["delta_brier"])
    assert abs(_same10_db - (-0.00897)) < 1e-4, f"Expected same-10 relaxed Delta-Brier -0.00897, got {_same10_db}"
    print(f"  [OK] Table S12 full-precision LOJO predictions exported (include_edystrophin=True); primary=-0.00873, relaxed=+0.00551, same-10 relaxed={_same10_db:+.5f}")

    df_s13 = pd.read_csv(tab412 / "TableS13_Literature_60Junctions_Presence_v4_15.csv")
    df_s14 = pd.read_csv(tab412 / "TableS14_Biopsy_WesternBlot_Evaluation_v4_15.csv")

    # Table S15: Remove premature PM2_Supporting where local gnomAD coverage is undocumented; apply ClinGen PVS1(RNA) wording on VAL_03; frame 2 ZZ benign controls as observation
    df_s15 = pd.read_csv(tab412 / "TableS15_Cologne_WES_WGS_Clinical_Series_v4_15.csv")
    df_s15.loc[df_s15["Study_ID"] == "VAL_01", "Diagnostic_and_Mechanistic_Summary"] = (
        "ClinVar VUS (also listed as LOVD probably-affected in Broad-133; not in Strict-98 or ClinVar-77). Receives concordant protein-level support: percentile 90.2 destabilization in murine 8YT8 (+1.383 kcal/mol, above pathogenic ZZ controls p.Pro3320Leu [79.9] and p.Pro3320Thr [82.7]), ESM1b -12.988, AlphaMissense 0.9996, and negative splicing across OpenSpliceAI (0.0008), SpliceAI (0.002), and Pangolin (0.006). Any link between ZZ/Dp71 disruption and focal cortical dysplasia remains a hypothesis."
    )
    df_s15.loc[df_s15["Study_ID"] == "VAL_01", "Benchmark_Overlap_Status"] = (
        "In Broad-133 (Table S2: LOVD probably-affected); not in Strict-98 or ClinVar-77"
    )
    df_s15.loc[df_s15["Study_ID"] == "VAL_01", "Provisional_ACMG_AMP_Criteria"] = (
        "Provisional PP3_Moderate (genome-wide Pejaver et al. 2022 canonical ENST00000357033 REVEL calibration, score isolated in academic NC Table S17; two-control observation: both ClinVar Likely benign 8YT8 ZZ controls p.His3350Tyr and p.Tyr3354Cys also fall in genome-wide PP3_Moderate in Table S17, so ZZ-domain specificity cannot be reliably estimated from two controls). PM2_Supporting withheld pending allele-specific local gnomAD v4.1 read-depth verification; orthogonal AlphaMissense 0.9996, ESM1b -12.99, and 8YT8 percentile 90.2 noted qualitatively without double-counting. Remains VUS pending segregation/protein confirmation; NOT benchmark-independent (included in Broad-133)."
    )
    df_s15.loc[df_s15["Study_ID"] == "VAL_02", "Provisional_ACMG_AMP_Criteria"] = (
        "PM4 candidate (3-bp in-frame ABD1 deletion p.Leu54del); outside gnomAD v4.1 SNV overlay (PM2_Supporting withheld pending allele-specific indel coverage verification); SNV-only ThermoMPNN abstains (residue context only, not deletion validation)."
    )
    df_s15.loc[df_s15["Study_ID"] == "VAL_03", "Diagnostic_and_Mechanistic_Summary"] = (
        "Cross-model splicing prediction discordance without patient RNA confirmation: Illumina SpliceAI (DS_DG 0.449 at +19 bp, m0 and m1) and Pangolin (DS_SG +0.296 at +19 bp) predict an exonic cryptic donor 20 nt upstream of the canonical Exon 20 donor, whereas OpenSpliceAI MANE-10kb scores 0.0311 alongside AlphaMissense 0.0807 and ESM1b -5.222. No experimental PDB covers rod SR5 (explicit structural abstention). RNA analysis in an informative tissue (e.g., skeletal muscle or myogenic cells) is required to resolve splicing impact."
    )
    df_s15.loc[df_s15["Study_ID"] == "VAL_03", "Provisional_ACMG_AMP_Criteria"] = (
        "Splicing predictions for c.2621A>G were discordant (SpliceAI 0.449 and Pangolin 0.296 vs OpenSpliceAI 0.031). Given this discordance, PP3 was withheld in this case; PM2_Supporting withheld pending local gnomAD v4.1 coverage verification. RNA analysis in an informative tissue could establish the transcript consequence and guide assessment under the ClinGen PVS1(RNA) framework (Walker et al., 2023)."
    )
    df_s15.loc[df_s15["Study_ID"] == "VAL_04", "Provisional_ACMG_AMP_Criteria"] = (
        "PVS1_VeryStrong (hemizygous nonsense Exon 70 p.Arg3370Ter; Pathogenic; PM2_Supporting withheld pending allele-specific local gnomAD v4.1 coverage verification)."
    )
    assert "0.865" not in df_s15.to_csv(index=False), "Numeric REVEL still in Table S15!"
    assert "PM2_Supporting (" not in df_s15.to_csv(index=False) and "PM2_Supporting /" not in df_s15.to_csv(index=False) and "+ PM2_Supporting" not in df_s15.to_csv(index=False), "Premature PM2_Supporting still in Table S15!"

    # Table S16: Precise scope statement for REVEL exclusion (structured open portal/Hub/Tables S1-S16/Fig. 5A vs CC-BY-NC Table S17 & 2 manuscript prose citations)
    df_s16 = pd.DataFrame([
        {
            "Resource_Layer": "Original Source Code, Triage CLI, Verification, Figure & Fetcher Scripts (src/, code_reproducibility/, triage_dmd_variant.py, fetch_revel_enst00000357033_v4_16.py, fetch_lovd_dmd_pdb_v4_16.py)",
            "Version_or_Snapshot": "v4.16 (2026-12-06)",
            "Upstream_Source": "Sebahattin Cirak, MD (Ulm University Medical Center)",
            "Component_License": "MIT License",
            "Redistribution_and_Separation_Scope": "OSI-approved open-source license covering all original scripts; zero GPL-3.0 or PolyForm source code redistributed.",
            "URL_or_Identifier": "https://github.com/drscirak-cloud/dmd-dualtrack-atlas-2026",
        },
        {
            "Resource_Layer": "Original Derived Atlas Outputs, Figures, Manuscript, Public Web Portal & REVEL-Free UCSC Track Hub (cds_33174_original_v4_16_CC_BY_NC.json.gz, ucsc_v4_16/, 19-sheet Open Excel)",
            "Version_or_Snapshot": "v4.16 / ucsc_v4_16 (2026-12-06)",
            "Upstream_Source": "Sebahattin Cirak, MD",
            "Component_License": "CC-BY-NC-4.0 (original derived outputs)",
            "Redistribution_and_Separation_Scope": "Non-commercial academic reuse with attribution. All structured open portal datasets (index.js, cds_33174.json.gz, Track3_Full_Evaluation_Results_v4_16_strict_precision.json, 19-sheet Open Excel), all 6 figures (incl. Fig. 5A), Tables S1-S16, and all ucsc_v4_16 Track Hub binaries (both coding and high-splice bigBeds recompiled via native bedToBigBed) exclude per-variant REVEL scores completely (0 numeric per-variant REVEL entries). Track Hub passes native hubCheck ucsc_v4_16/hub.txt (exit 0, zero stderr) plus 17/17 trackDb.txt setting keys verified against live UCSC trackDbHub.html (logged in hubCheck_v4_16.log).",
            "URL_or_Identifier": "https://creativecommons.org/licenses/by-nc/4.0/",
        },
        {
            "Resource_Layer": "gnomAD v4.1 Primary Exome & Genome Allele Frequencies and XY Counts (gnomad_v4_1_dmd_cds_overlay_v4_16_CC0.tsv.gz, high_splice_ge0p20_v4_16_CC_BY_NC.json.gz, portal/UCSC overlays & Tables S1, S2, S9, S15)",
            "Version_or_Snapshot": "gnomAD v4.1 (730,947 exomes + 76,215 genomes; joint chrX VCF)",
            "Upstream_Source": "Broad Institute / gnomAD Consortium",
            "Component_License": "CC0 1.0 Public Domain Dedication (official current gnomAD terms.md; transitioned from legacy ODbL)",
            "Redistribution_and_Separation_Scope": "Verified live against broadinstitute/gnomad-browser/main/browser/about/policies/terms.md: 'The primary data from the gnomAD exomes and genomes are available free of restrictions under the Creative Commons Zero Public Domain Dedication' (subject to no-re-identification policy).",
            "URL_or_Identifier": "https://raw.githubusercontent.com/broadinstitute/gnomad-browser/main/browser/about/policies/terms.md",
        },
        {
            "Resource_Layer": "Illumina SpliceAI (Upstream Software, Models & CLI Splicing Cache spliceai_pangolin_cache_v4_16_NC.json)",
            "Version_or_Snapshot": "GRCh38 distance=500 (Jaganathan et al. 2019; Broad SpliceAI-Lookup)",
            "Upstream_Source": "Illumina, Inc. / Broad Institute SpliceAI-Lookup",
            "Component_License": "PolyForm Strict License 1.0.0 (source code); CC BY-NC 4.0 (trained models & precomputed annotations; Academic / Non-Commercial Only)",
            "Redistribution_and_Separation_Scope": "Upstream code not redistributed. Bundled 236-variant CLI cache (spliceai_pangolin_cache_v4_16_NC.json) contains derived SpliceAI scores originating from CC BY-NC 4.0 models and is restricted exclusively to academic/non-commercial use.",
            "URL_or_Identifier": "https://github.com/Illumina/SpliceAI",
        },
        {
            "Resource_Layer": "OpenSpliceAI MANE-10kb & Pangolin (Upstream Splicing Software)",
            "Version_or_Snapshot": "OpenSpliceAI MANE-10kb (Chao et al. 2025, eLife); Pangolin (Zeng & Li 2022, Genome Biol)",
            "Upstream_Source": "Johns Hopkins University (Kuanhao-Chao/OpenSpliceAI); tkzeng/Pangolin",
            "Component_License": "GPL-3.0 (upstream source code repositories)",
            "Redistribution_and_Separation_Scope": "Upstream GPL-3.0 source code is NOT redistributed inside this MIT code repository; only precomputed numerical variant scores are archived.",
            "URL_or_Identifier": "https://github.com/Kuanhao-Chao/OpenSpliceAI ; https://github.com/tkzeng/Pangolin",
        },
        {
            "Resource_Layer": "Leiden LOVD v3 DMD Variant Database (Accessions & On-Demand API Script)",
            "Version_or_Snapshot": "REST API snapshot 2026-12-04 (curator: Prof. Johan T. den Dunnen, LUMC)",
            "Upstream_Source": "Leiden Open Variation Database (Fokkema et al. 2021)",
            "Component_License": "Copyright (c) the curators of the database; no blanket redistribution license without written curator permission",
            "Redistribution_and_Separation_Scope": "Bulk LOVD cache (lovd_pdb_missense_cache.json) and raw third-party LOVD metadata columns are omitted from public redistribution pending written curator consent. Table S2 retains verified LOVD_DBID accessions (placeholder DMD_000000 removed) and study cohort flags; live metadata is reproducible via MIT script fetch_lovd_dmd_pdb_v4_16.py.",
            "URL_or_Identifier": "https://databases.lovd.nl/shared/genes/DMD",
        },
        {
            "Resource_Layer": "ESM1b Human Isoform Missense LLR Matrix (P11532, 3,685 residues)",
            "Version_or_Snapshot": "Brandes et al. 2023 (Nat Genet)",
            "Upstream_Source": "Ntranos Lab (github.com/ntranoslab/esm-variants & HuggingFace esm_variants)",
            "Component_License": "MIT License (repository code); precomputed score dataset license not separately specified in upstream repository",
            "Redistribution_and_Separation_Scope": "Used for non-commercial academic research with full citation to Brandes et al. (2023); bundled in CC-BY-NC-4.0 derived atlas and ucsc_v4_16 coding bigBed.",
            "URL_or_Identifier": "https://github.com/ntranoslab/esm-variants",
        },
        {
            "Resource_Layer": "REVEL Canonical ENST00000357033 Comparator (Consolidated Table S17, Frozen Track 2 Input & MIT Fetcher)",
            "Version_or_Snapshot": "dbNSFP v4.8a (Ioannidis et al. 2016; Liu et al. 2020)",
            "Upstream_Source": "REVEL / dbNSFP",
            "Component_License": "Academic / Non-Commercial Use Only",
            "Redistribution_and_Separation_Scope": "Excluded completely from structured open portal datasets (index.js, cds_33174.json.gz, Track3_Full_Evaluation_Results_v4_16_strict_precision.json, 19-sheet Open Excel), all 6 figures, Tables S1-S16, and all ucsc_v4_16 Hub binaries. Per-variant academic reference scores are isolated in consolidated TableS17_REVEL_Reference_Scores_NC_v4_16.csv (191 unique alleles with full Pejaver 2022 BP4/PP3 tiers; the single-variant illustrative score cited in the CC-BY-NC-4.0 manuscript text (VAL_01, REVEL 0.865) cross-references Table S17) and the legacy frozen 77-allele Track 2 CSV, and reproducible via MIT script fetch_revel_enst00000357033_v4_16.py.",
            "URL_or_Identifier": "https://www.dbnsfp.org/license/",
        },
        {
            "Resource_Layer": "ThermoMPNN, ColabFold / AlphaFold2, AlphaMissense, ClinVar, phyloP100way, RCSB PDB (9D58, 1DXX, 1EG4, 8YT8, 3UUN, 9EC1)",
            "Version_or_Snapshot": "ThermoMPNN v1.0; ColabFold 1.6.3; AlphaMissense GRCh38; ClinVar 2026-11-22; hg38.phyloP100way",
            "Upstream_Source": "Kuhlman Lab; Google DeepMind; NCBI; UCSC; wwPDB",
            "Component_License": "MIT (ThermoMPNN); MIT/Apache-2.0 (ColabFold/AF2); CC-BY-4.0 (AF2 weights, AlphaMissense); Public Domain / CC0 1.0 (ClinVar, phyloP100way, PDB)",
            "Redistribution_and_Separation_Scope": "Permissive academic reuse with attribution. Verified RCSB mmCIF auth_residue_number mappings: 9D58 Chain A (+2 offset, starts at human Tyr11 c.31/Ex 1-Ex 2, carries C188S at auth 190); 1DXX Chain A (0 offset, carries both C10S at auth 10 and C188S at auth 188); 3UUN Chain A (0 offset); 9EC1 Chain A (-2929 offset, carries major allele Gln2937 at auth 8); 1EG4 Chain A (-3000 offset); murine 8YT8 Chain E (-7 offset, 0/331 human sequence differences across AA 3072-3402 and 0/58 across ZZ AA 3307-3364). Atlas spans 6 PDBs (782 human residues); 1DXX contributes 2 ClinVar-conflicting alleles to Table S2 and 0 to Strict-98/Broad-133.",
            "URL_or_Identifier": "https://www.rcsb.org/",
        },
    ])

    df_s17 = s17_in.copy()

    # Save all 20 sequential CSVs + BOTH 20-sheet (academic-NC) AND 19-sheet (REVEL-free Open) workbooks
    out_tables: list[tuple[str, str, pd.DataFrame]] = [
        ("Table1_Strict98_Main", "Table1_Missense_Benchmark_Summary_v4_16.csv", df_t1),
        ("Table2_Splice_Threshold", "Table2_CrossModel_Splicing_Threshold_Performance_v4_16.csv", df_t2),
        ("Table3_Deletion_Eval", "Table3_Deletion_Methodological_Evaluation_v4_16.csv", df_t3),
        ("TableS1_Orig77_ClinVar", "TableS1_Original_77_ClinVar_Missense_v4_16.csv", df_s1),
        ("TableS2_ExpPDB_164", "TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv", df_s2),
        ("TableS3_Paired_PerPDB", "TableS3_Missense_Paired_Comparisons_and_PerPDB_v4_16.csv", df_s3_paired),
        ("TableS4_Sensitivity_Cohorts", "TableS4_Missense_Sensitivity_Cohorts_v4_16.csv", df_s4),
        ("TableS5_Strict62_LOO_11", "TableS5_Strict62_11Control_LOO_Diagnostic_v4_16.csv", df_s5_loo),
        ("TableS6_ExtRNA_51", "TableS6_External_Experimental_RNA_CrossModel_v4_16.csv", df_s6),
        ("TableS7_Atlas_Summary", "TableS7_FullLocus_Saturation_Summary_and_ClinVar_v4_16.csv", df_s7),
        ("TableS8_Isoform_Audit_76", "TableS8_AlphaMissense_Isoform_Anchoring_76Alleles_v4_16.csv", df_s8),
        ("TableS9_DeepIntronic", "TableS9_DeepIntronic_ClinVar_and_Candidates_v4_16.csv", df_s9),
        ("TableS10_Henderson2010", "TableS10_Henderson2010_ABD1_9D58_Validation_v4_16.csv", df_s10),
        ("TableS11_Protocol_Audit", "TableS11_Protocol_Deviations_and_Timestamps_v4_16.csv", df_s11),
        ("TableS12_Clin_20Junc", "TableS12_Clinical_20Junctions_v4_16.csv", df_s12),
        ("TableS13_Lit_60Junc", "TableS13_Literature_60Junctions_Presence_v4_16.csv", df_s13),
        ("TableS14_Biopsy_8", "TableS14_Biopsy_WesternBlot_Evaluation_v4_16.csv", df_s14),
        ("TableS15_Cologne_6Fam", "TableS15_Cologne_WES_WGS_Clinical_Series_v4_16.csv", df_s15),
        ("TableS16_Licenses", "TableS16_Data_Provenance_and_Split_Licenses_v4_16.csv", df_s16),
        ("TableS17_REVEL_NC_Ref", "TableS17_REVEL_Reference_Scores_NC_v4_16.csv", df_s17),
    ]

    for _, fname, df_out in out_tables:
        p = tab413 / fname
        df_out.to_csv(p, index=False)
        txt = p.read_text(encoding="utf-8")
        assert not PRIVACY_RE.findall(txt), f"PRIVACY VIOLATION in {fname}!"
        assert "—" not in txt and "–" not in txt, f"EM/EN DASH in {fname}!"
        assert "90.2th" not in txt and "57.2th" not in txt, f"BANNED ORDINAL in {fname}!"
        assert "MIT ESM1b" not in txt and "MIT-licensed ESM1b" not in txt, f"STALE ESM1b LICENSE in {fname}!"
        assert "-checkSettings" not in txt, f"FALSE -checkSettings CLAIM in {fname}!"
        if "Protocol_Deviations" not in fname:
            assert "v4_15" not in txt and "v4_14" not in txt and "v4_13" not in txt and "v4_12" not in txt and "v4_11" not in txt, f"STALE VERSION in {fname}!"
        if fname.startswith(("TableS1_", "TableS2_", "TableS9_", "TableS15_")):
            assert not any("revel" in c.lower() for c in df_out.columns), f"REVEL column leaked into {fname}!"

    export_excel([(sh, df_out) for sh, _, df_out in out_tables], tab413 / "DMD_DualTrack_v4_16_Main_and_Supplementary_Tables.xlsx")
    export_excel([(sh, df_out) for sh, _, df_out in out_tables if sh != "TableS17_REVEL_NC_Ref"], tab413 / "DMD_DualTrack_v4_16_Main_and_Supplementary_Tables_Open.xlsx")

    # ------------------------------------------------------------------
    # 5. REPAIRED_DATA BUNDLES (Sanitized Track3 JSON + Archived 5-seed CSV!)
    # ------------------------------------------------------------------
    rep_copies = [
        ("cds_33174_original_v4_15_CC_BY_NC.json.gz", "cds_33174_original_v4_16_CC_BY_NC.json.gz"),
        ("gnomad_v4_1_dmd_cds_overlay_v4_15_CC0.tsv.gz", "gnomad_v4_1_dmd_cds_overlay_v4_16_CC0.tsv.gz"),
        ("high_splice_ge0p20_v4_15_CC_BY_NC.json.gz", "high_splice_ge0p20_v4_16_CC_BY_NC.json.gz"),
    ]
    for src_n, dst_n in rep_copies:
        shutil.copy2(rep412 / src_n, rep413 / dst_n)

    # Update splice cache license notice to v4_16
    sp_j = json.loads((rep412 / "spliceai_pangolin_cache_v4_15_NC.json").read_text(encoding="utf-8"))
    if isinstance(sp_j, dict) and "_license_notice" in sp_j:
        sp_j["_license_notice"] = str(sp_j["_license_notice"]).replace("v4_15", "v4_16").replace("v4.15", "v4.16").replace("v4_14", "v4_16").replace("v4.14", "v4.16")
    (rep413 / "spliceai_pangolin_cache_v4_16_NC.json").write_text(json.dumps(sp_j, indent=2) + "\n", encoding="utf-8")

    # Sanitize Track3_Full_Evaluation_Results JSON completely (0 per-variant REVEL, English-only, Cologne 6-fam, null n<=6 CIs)
    t3_raw = json.loads((rep412 / "Track3_Full_Evaluation_Results_v4_15_strict_precision.json").read_text(encoding="utf-8"))
    t3_clean = sanitize_track3_json(t3_raw, utc_str, mez_str)
    (rep413 / "Track3_Full_Evaluation_Results_v4_16_strict_precision.json").write_text(
        json.dumps(t3_clean, indent=2) + "\n", encoding="utf-8"
    )
    print("  [OK] Sanitized Track3_Full_Evaluation_Results_v4_16_strict_precision.json (0 per-variant REVEL, English-only, Cologne 6-fam, null n<=6 CIs)")

    # Build archived 5-seed delEx44-45 inter-run audit CSV directly from frozen Track 1 per-seed files!
    build_delEx44_45_seed_audit(root, rep413 / "delEx44_45_InterRun_Seed_Audit_v4_16.csv")
    print("  [OK] Archived delEx44_45_InterRun_Seed_Audit_v4_16.csv directly from frozen Track 1 pilot & production CSVs")

    # Update Cologne summary JSON cleanly to v4_16
    col_j = json.loads((rep412 / "Cologne_Varbank_Aggregated_Query_Summary_v4_15.json").read_text(encoding="utf-8"))
    col_j["schema"] = "Cologne_Varbank2_Aggregated_Screening_Log_v4_16"
    (rep413 / "Cologne_Varbank_Aggregated_Query_Summary_v4_16.json").write_text(json.dumps(col_j, indent=2) + "\n", encoding="utf-8")

    # Copy Python-3.9+ MIT fetchers
    shutil.copy2(src17 / "fetch_revel_enst00000357033_v4_16.py", rep413 / "fetch_revel_enst00000357033_v4_16.py")
    shutil.copy2(src17 / "fetch_lovd_dmd_pdb_v4_16.py", rep413 / "fetch_lovd_dmd_pdb_v4_16.py")

    # ------------------------------------------------------------------
    # 6. CANONICAL PROVENANCE_v4_16.json
    # ------------------------------------------------------------------
    tables_sha = {p.name: sha256_file(p) for p in sorted(tab413.iterdir()) if p.is_file() and p.name != ".DS_Store"}
    rep_sha = {p.name: sha256_file(p) for p in sorted(rep413.iterdir()) if p.is_file() and p.name not in (".DS_Store", "PROVENANCE_v4_16.json", "manifest_v4_16.json")}

    prov = {
        "release_version": "v4.16",
        "generated_utc": utc_str,
        "generated_mez": mez_str,
        "corresponding_author": "Sebahattin Cirak, MD",
        "authors": [
            {"name": "Sebahattin Cirak, MD", "orcid": "0009-0001-1011-2618"},
            {"name": "Uğur Akpulat, PhD", "orcid": "0000-0001-8126-8209"},
            {"name": "Özkan Özdemir, PhD", "orcid": "0000-0002-2647-6416"},
            {"name": "Daniel Bamborschke, MD", "orcid": "0000-0002-9868-0184"},
            {"name": "Uluç Yiş, MD", "orcid": "0000-0001-8355-1411"},
            {"name": "Slavica Ostojić, MD, PhD", "orcid": "0000-0002-8979-0445"},
            {"name": "Holger Thiele, MD", "orcid": "0000-0003-4495-4597"},
            {"name": "Susanne Motameny, PhD", "orcid": "0000-0003-1186-1108"},
        ],
        "orcid": "0009-0001-1011-2618",
        "email": "sebahattin.cirak@uni-ulm.de",
        "funding": "German Federal Ministry of Education and Research (BMBF), grant 01GL2407A, German Center for Child and Adolescent Health (DZKJ), Partner Site Ulm; Deutsche Forschungsgemeinschaft (DFG) Emmy Noether Programme (CI 218/1-1), sequencing grant CI 218/5-1, and West German Genome Center (WGGC, project number 407493903)",
        "ethics": "University of Cologne Medical Faculty Ethics Committee approvals 19-1269 and 17-096 (792 Cologne Varbank 2.0 datasets -> 6 included families, 7 affected males)",
        "locus_minus_strand_geometry": {
            "total_locus_span": "chrX:31,097,677-33,339,609 (2,241,933 bp; 6,725,799 SNVs; minus strand)",
            "mane_select_span": "chrX:31,119,222-33,211,549 (2,092,328 bp; 6,276,984 SNVs)",
            "upstream_5prime_flank": "chrX:33,211,550-33,339,609 (128,060 bp; 384,180 SNVs)",
            "downstream_3prime_flank": "chrX:31,097,677-31,119,221 (21,545 bp; 64,635 SNVs)",
        },
        "pdb_residue_offset_and_construct_audit": {
            "9D58_ChainA": "auth_residue_number = human + 2 (starts at human Tyr11 c.31/Ex 1-Ex 2 = auth 13; carries C188S at auth 190)",
            "1DXX_ChainA": "auth_residue_number = human + 0 (carries both C10S at auth 10 and C188S at auth 188)",
            "3UUN_ChainA": "auth_residue_number = human + 0",
            "9EC1_ChainA": "auth_residue_number = human - 2929 (major allele Gln2937 at auth 8, gnomAD AF 0.923)",
            "1EG4_ChainA": "auth_residue_number = human - 3000",
            "8YT8_ChainE": "auth_residue_number = human - 7 (murine cryo-EM; 0/331 human sequence differences across AA 3072-3402, 0/58 across ZZ AA 3307-3364)",
        },
        "license_architecture": {
            "source_code": "MIT License",
            "original_atlas_figures_manuscript_portal_ucsc_hub": "CC-BY-NC-4.0 (REVEL-free structured open portal, figures, ucsc_v4_16 & 19-sheet Open Excel)",
            "gnomad_v4_1_primary_exome_genome": "CC0 1.0 Public Domain Dedication (verified live against broadinstitute/gnomad-browser/main/browser/about/policies/terms.md)",
            "illumina_spliceai": "PolyForm Strict License 1.0.0 (source code); CC BY-NC 4.0 (trained models & cached scores in spliceai_pangolin_cache_v4_16_NC.json)",
            "openspliceai_and_pangolin": "GPL-3.0 upstream repositories (not redistributed)",
            "leiden_lovd_v3": "Curator copyright (Prof. Johan T. den Dunnen, LUMC); bulk cache omitted; live API reproducible via MIT fetch_lovd_dmd_pdb_v4_16.py",
            "esm1b_brandes_2023": "MIT repository code; precomputed score dataset license unspecified upstream (academic non-commercial use with citation)",
            "revel_dbnsfp_4_8a": "Academic / Non-Commercial Only; excluded from structured open portal datasets, figures, Tables S1-S16, 19-sheet Open Excel, and ucsc_v4_16; consolidated strictly in TableS17_REVEL_Reference_Scores_NC_v4_16.csv & legacy frozen Track 2 CSV",
        },
        "key_v4_16_verified_metrics": {
            "strict98_within_same_pdb_501pairs": {
                r["Predictor"]: {
                    "within_pdb": r["Within_Same_PDB_Concordance_501pairs_PRIMARY"],
                    "strat_95ci": r["Within_PDB_95CI_TemplateStrat_10k"],
                    "res_clust_95ci": r["Within_PDB_95CI_ResidueClust_10k"],
                    "per_pdb_9D58_429p": r["Per_PDB_9D58_429p"],
                    "per_pdb_8YT8_32p": r["Per_PDB_8YT8_32p"],
                    "per_pdb_1EG4_27p": r["Per_PDB_1EG4_27p"],
                    "per_pdb_3UUN_13p_npos1": r["Per_PDB_3UUN_13p_npos1"],
                    "non_9D58_72p": r["Non_9D58_Within_PDB_72p"],
                    "macro_3globular": r["Equal_Template_3Globular_MacroAvg_95CI"],
                    "macro_4pdb": r["Equal_Template_4PDB_MacroAvg_95CI"],
                    "pooled_auc": r["Pooled_ROC_AUC_2385pairs"],
                    "tie_aware_ap": r["Average_Precision"],
                }
                for r in t1_rows
            },
            "strict98_paired_within_pdb": {
                r["Comparison_or_Predictor"]: {
                    "delta": r["delta_auc"],
                    "strat_95ci": r["ci_95"],
                    "strat_p": r["boot_p_two_sided"],
                    "res_clust": r["Residue_Clustered_95CI"],
                }
                for r in s3_paired_rows
            },
            "waldrop_13_mcnemar_exact_p": float(binomtest(0, 6, 0.5).pvalue),
            "henderson_5of6_binomial_p": float(binomtest(5, 6, 0.25, alternative="greater").pvalue),
            "table_s17_unique_alleles": len(df_s17),
        },
        "tables_sha256": tables_sha,
        "repaired_data_sha256": rep_sha,
    }
    (rep413 / "PROVENANCE_v4_16.json").write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")
    print("[PASS] Built all 20 sequential v4.16 CSVs, 20-sheet & 19-sheet Open XLSX workbooks, sanitized repaired_data/, and canonical PROVENANCE_v4_16.json!")


if __name__ == "__main__":
    main()
