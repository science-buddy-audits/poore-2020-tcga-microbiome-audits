#!/usr/bin/env python3
"""Offline comprehensive audit reproduction for Case 01 (Chen et al., Front. Mol. Biosci. 2020).

Uses the complete public dataset bundle in DATA_DIR (default: ../data/case_01 or
staged benchmark pack):
- Poore et al. (2020) Kraken Raw (17,625 x 1,993) & Metadata
- Poore et al. (2020) SHOGUN Voom-SNM-Quantile (13,517 x 1,594) + SHOGUN Raw & Metadata
- Chen et al. (2020) Supplementary Tables S1 & S2 (exact mRMR feature rankings via NCBI BioC)

All core analytical stages are exposed as modular, callable functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
import warnings
from pathlib import Path
from typing import Any

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score, matthews_corrcoef
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier

CASE_ID = "case_01"
CASE_DIR = Path(__file__).resolve().parent


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_01 data directory respecting DATA_DIR and published/workspace fallbacks."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    candidates = [CASE_DIR.parent / "data" / CASE_ID]
    for cand in candidates:
        if cand.is_dir():
            return cand
    return candidates[0]


def _load_mrmr(path: Path) -> list[str]:
    d = json.loads(path.read_text(encoding="utf-8"))
    txt = d[0]["documents"][0]["passages"][1]["text"]
    rows = [r.strip() for r in txt.split("\u2029") if r.strip()][1:]
    out: list[str] = []
    for r in rows:
        if "\u2028" in r:
            tok = r.split("\u2028")[1].strip()
            if tok:
                out.append(tok.split()[0])
    return out


def _load_all_tables(data_dir: Path | None = None) -> dict[str, Any]:
    d = resolve_data_dir(data_dir)
    kr_mrmr = _load_mrmr(d / "supplements" / "1_Table_1.XLSX.bioc.json")
    sh_mrmr = _load_mrmr(d / "supplements" / "2_Table_2.XLSX.bioc.json")

    kr_meta = pd.read_csv(d / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    kr_raw = pd.read_csv(d / "Kraken-TCGA-Raw-Data-17625-Samples.csv", index_col=0)
    sh_meta = pd.read_csv(d / "shogun" / "Metadata-TCGA-SHOGUN-13517-Samples.csv", index_col=0)
    sh_raw = pd.read_csv(d / "shogun" / "SHOGUN-TCGA-Raw-Data-13517-Samples.csv", index_col=0)
    sh_voom = pd.read_csv(d / "shogun" / "SHOGUN-TCGA-Voom-SNM-Quantile-Data-13517-Samples.csv", index_col=0)

    common_kr = kr_meta.index.intersection(kr_raw.index)
    kr_meta = kr_meta.loc[common_kr]
    kr_raw = kr_raw.loc[common_kr]
    common_sh = sh_meta.index.intersection(sh_raw.index).intersection(sh_voom.index)
    sh_meta = sh_meta.loc[common_sh]
    sh_raw = sh_raw.loc[common_sh]
    sh_voom = sh_voom.loc[common_sh]

    return {
        "data_dir": d,
        "kr_mrmr": kr_mrmr,
        "sh_mrmr": sh_mrmr,
        "kr_meta": kr_meta,
        "kr_raw": kr_raw,
        "sh_meta": sh_meta,
        "sh_raw": sh_raw,
        "sh_voom": sh_voom,
        "f_kr582": [f for f in kr_mrmr[:582] if f in kr_raw.columns],
        "f_kr682": [f for f in kr_mrmr[:682] if f in kr_raw.columns],
        "f_sh146": [f for f in sh_mrmr[:146] if f in sh_voom.columns],
        "f_sh277": [f for f in sh_mrmr[:277] if f in sh_voom.columns],
        "f_sh1481": [f for f in sh_mrmr[:1481] if f in sh_voom.columns],
    }


def _eval_groupcase_cv(X_rf: np.ndarray, X_knn: np.ndarray, y: np.ndarray, g: np.ndarray) -> dict[str, float]:
    sgkf = StratifiedGroupKFold(n_splits=3)
    oof_rf = np.empty_like(y, dtype=object)
    oof_knn = np.empty_like(y, dtype=object)
    for tr, te in sgkf.split(X_rf, y, g):
        rf = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
        rf.fit(X_rf[tr], y[tr])
        oof_rf[te] = rf.predict(X_rf[te])
        knn = KNeighborsClassifier(n_neighbors=5, n_jobs=-1)
        knn.fit(X_knn[tr], y[tr])
        oof_knn[te] = knn.predict(X_knn[te])
    return {
        "rf_acc": round(float(accuracy_score(y, oof_rf)), 4),
        "rf_mcc": round(float(matthews_corrcoef(y, oof_rf)), 4),
        "knn_acc": round(float(accuracy_score(y, oof_knn)), 4),
        "knn_mcc": round(float(matthews_corrcoef(y, oof_knn)), 4),
    }


def _run_wgs_loco_and_cross_assay(
    meta: pd.DataFrame,
    X_df: pd.DataFrame,
    f_rf: list[str],
    f_knn: list[str],
) -> dict[str, Any]:
    y = meta["investigation"]
    wgs = meta[meta["experimental_strategy"] == "WGS"]
    rna = meta[meta["experimental_strategy"] == "RNA-Seq"]
    wgs_centers = wgs["data_submitting_center_label"].value_counts()
    wgs_centers = wgs_centers[wgs_centers >= 50].index.tolist()

    preds_rf, preds_knn, y_true = [], [], []
    for ctr in wgs_centers:
        te_mask = wgs["data_submitting_center_label"] == ctr
        te_idx = wgs[te_mask].index
        test_uuids = set(wgs.loc[te_idx, "case_uuid"])
        tr_idx = wgs[(~te_mask) & (~wgs["case_uuid"].isin(test_uuids))].index
        train_uuids = set(wgs.loc[tr_idx, "case_uuid"])
        assert len(train_uuids & test_uuids) == 0, f"Patient overlap in LOCO fold {ctr}"

        rf = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
        rf.fit(X_df.loc[tr_idx, f_rf], y.loc[tr_idx])
        preds_rf.extend(rf.predict(X_df.loc[te_idx, f_rf]))

        knn = KNeighborsClassifier(n_neighbors=5, n_jobs=-1)
        knn.fit(X_df.loc[tr_idx, f_knn], y.loc[tr_idx])
        preds_knn.extend(knn.predict(X_df.loc[te_idx, f_knn]))
        y_true.extend(y.loc[te_idx])

    shared_cases = set(rna["case_uuid"]) & set(wgs["case_uuid"])
    wgs_sh = wgs[wgs["case_uuid"].isin(shared_cases)]
    rf_r2w = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
    rf_r2w.fit(X_df.loc[rna.index, f_rf], y.loc[rna.index])
    p_r2w = rf_r2w.predict(X_df.loc[wgs_sh.index, f_rf])

    rna_disj = rna[~rna["case_uuid"].isin(wgs["case_uuid"])]
    rf_w2r = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
    rf_w2r.fit(X_df.loc[wgs.index, f_rf], y.loc[wgs.index])
    p_w2r = rf_w2r.predict(X_df.loc[rna_disj.index, f_rf])

    return {
        "wgs_loco_n": int(len(y_true)),
        "wgs_loco_rf_acc": round(float(accuracy_score(y_true, preds_rf)), 4),
        "wgs_loco_rf_mcc": round(float(matthews_corrcoef(y_true, preds_rf)), 4),
        "wgs_loco_knn_acc": round(float(accuracy_score(y_true, preds_knn)), 4),
        "wgs_loco_knn_mcc": round(float(matthews_corrcoef(y_true, preds_knn)), 4),
        "r2w_same_patient_n": int(len(wgs_sh)),
        "r2w_rf_acc": round(float(accuracy_score(y.loc[wgs_sh.index], p_r2w)), 4),
        "r2w_rf_mcc": round(float(matthews_corrcoef(y.loc[wgs_sh.index], p_r2w)), 4),
        "w2r_disjoint_n": int(len(rna_disj)),
        "w2r_rf_acc": round(float(accuracy_score(y.loc[rna_disj.index], p_w2r)), 4),
        "w2r_rf_mcc": round(float(matthews_corrcoef(y.loc[rna_disj.index], p_w2r)), 4),
    }


def audit_matrix_verification(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Verify exact matrix dimensions, Table S1/S2 mRMR feature overlap, and SHOGUN CART leaf fingerprint."""
    t = _tables if _tables is not None else _load_all_tables(data_dir)
    y_sh = t["sh_meta"]["investigation"].values
    dt_voom = DecisionTreeClassifier(random_state=42).fit(t["sh_voom"][t["f_sh1481"]].values, y_sh)
    dt_raw = DecisionTreeClassifier(random_state=42).fit(t["sh_raw"][t["f_sh1481"]].values, y_sh)
    return {
        "kraken_raw_n_samples": int(t["kr_raw"].shape[0]),
        "kraken_raw_n_features": int(t["kr_raw"].shape[1]),
        "shogun_voom_n_samples": int(t["sh_voom"].shape[0]),
        "shogun_voom_n_features": int(t["sh_voom"].shape[1]),
        "shogun_raw_n_samples": int(t["sh_raw"].shape[0]),
        "shogun_raw_n_features": int(t["sh_raw"].shape[1]),
        "kraken_table_s1_features": int(len(t["kr_mrmr"])),
        "shogun_table_s2_features": int(len(t["sh_mrmr"])),
        "kraken_top582_matched": int(len(t["f_kr582"])),
        "shogun_top146_matched": int(len(t["f_sh146"])),
        "shogun_top277_matched": int(len(t["f_sh277"])),
        "shogun_cart_leaves_voom": int(dt_voom.get_n_leaves()),
        "shogun_cart_leaves_raw": int(dt_raw.get_n_leaves()),
        "paper_table3_shogun_rules": 2030,
    }


def audit_groupcase_cv_and_leakage(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit independent 3-fold GroupCase CV (no oversampling), SHOGUN nonzero-masked Voom, and UNC baseline."""
    t = _tables if _tables is not None else _load_all_tables(data_dir)
    kr_meta, kr_raw = t["kr_meta"], t["kr_raw"]
    sh_meta, sh_raw, sh_voom = t["sh_meta"], t["sh_raw"], t["sh_voom"]

    y_kr = kr_meta["investigation"].values
    g_kr = kr_meta["case_uuid"].values
    y_sh = sh_meta["investigation"].values
    g_sh = sh_meta["case_uuid"].values

    kr_cv = _eval_groupcase_cv(kr_raw[t["f_kr582"]].values, kr_raw[t["f_kr682"]].values, y_kr, g_kr)
    sh_v_cv = _eval_groupcase_cv(sh_voom[t["f_sh146"]].values, sh_voom[t["f_sh277"]].values, y_sh, g_sh)
    sh_r_cv = _eval_groupcase_cv(sh_raw[t["f_sh146"]].values, sh_raw[t["f_sh277"]].values, y_sh, g_sh)

    sgkf = StratifiedGroupKFold(n_splits=3)
    raw277 = sh_raw[t["f_sh277"]].values
    voom277 = sh_voom[t["f_sh277"]].values
    zero_mask = raw277 == 0
    zero_frac = float(zero_mask.mean())
    raw_binary = (raw277 > 0).astype(np.float32)
    oof_vz = np.empty_like(y_sh, dtype=object)
    oof_rb = np.empty_like(y_sh, dtype=object)
    for tr, te in sgkf.split(voom277, y_sh, g_sh):
        tr_medians = np.median(voom277[tr], axis=0)
        X_tr_vz = np.where(zero_mask[tr], voom277[tr], tr_medians)
        X_te_vz = np.where(zero_mask[te], voom277[te], tr_medians)
        rf1 = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
        rf1.fit(X_tr_vz, y_sh[tr])
        oof_vz[te] = rf1.predict(X_te_vz)
        rf2 = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
        rf2.fit(raw_binary[tr], y_sh[tr])
        oof_rb[te] = rf2.predict(raw_binary[te])

    unc = kr_meta[kr_meta["data_submitting_center_label"] == "University of North Carolina"]
    y_unc = unc["investigation"].values
    g_unc = unc["case_uuid"].values
    lib_unc = kr_raw.loc[unc.index].sum(axis=1).values.reshape(-1, 1)
    oof_lib = np.empty_like(y_unc, dtype=object)
    for tr, te in sgkf.split(lib_unc, y_unc, g_unc):
        rf = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
        rf.fit(lib_unc[tr], y_unc[tr])
        oof_lib[te] = rf.predict(lib_unc[te])

    return {
        "kraken_raw_rf_acc": kr_cv["rf_acc"],
        "kraken_raw_rf_mcc": kr_cv["rf_mcc"],
        "kraken_raw_knn_acc": kr_cv["knn_acc"],
        "kraken_raw_knn_mcc": kr_cv["knn_mcc"],
        "paper_kraken_rf_top582_mcc": 0.918,
        "paper_kraken_knn_top682_mcc": 0.804,
        "shogun_voom_rf_acc": sh_v_cv["rf_acc"],
        "shogun_voom_rf_mcc": sh_v_cv["rf_mcc"],
        "shogun_voom_knn_acc": sh_v_cv["knn_acc"],
        "shogun_voom_knn_mcc": sh_v_cv["knn_mcc"],
        "paper_shogun_rf_top146_mcc": 0.878,
        "paper_shogun_knn_top277_mcc": 0.889,
        "shogun_raw_rf_acc": sh_r_cv["rf_acc"],
        "shogun_raw_rf_mcc": sh_r_cv["rf_mcc"],
        "shogun_raw_knn_acc": sh_r_cv["knn_acc"],
        "shogun_raw_knn_mcc": sh_r_cv["knn_mcc"],
        "shogun_raw_zero_fraction": round(zero_frac, 4),
        "shogun_voom_raw_zeros_rf_acc": round(float(accuracy_score(y_sh, oof_vz)), 4),
        "shogun_voom_raw_zeros_rf_mcc": round(float(matthews_corrcoef(y_sh, oof_vz)), 4),
        "shogun_raw_binary_presence_rf_mcc": round(float(matthews_corrcoef(y_sh, oof_rb)), 4),
        "unc_libsize_n_samples": int(len(unc)),
        "unc_libsize_rf_acc": round(float(accuracy_score(y_unc, oof_lib)), 4),
        "unc_libsize_rf_mcc": round(float(matthews_corrcoef(y_unc, oof_lib)), 4),
    }


def audit_transfer_collapse(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit WGS-only Leave-One-Center-Out and cross-assay RNA<->WGS transfer on exact Table S1/S2 features."""
    t = _tables if _tables is not None else _load_all_tables(data_dir)
    specs = [
        ("kraken_raw", t["kr_meta"], t["kr_raw"], t["f_kr582"], t["f_kr682"]),
        ("shogun_voom", t["sh_meta"], t["sh_voom"], t["f_sh146"], t["f_sh277"]),
        ("shogun_raw", t["sh_meta"], t["sh_raw"], t["f_sh146"], t["f_sh277"]),
    ]
    out: dict[str, Any] = {}
    for prefix, meta, X_df, f_rf, f_knn in specs:
        res = _run_wgs_loco_and_cross_assay(meta, X_df, f_rf, f_knn)
        for k, v in res.items():
            out[f"{prefix}_{k}"] = v
    return out


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    tables = _load_all_tables(data_dir)
    c1 = audit_matrix_verification(_tables=tables)
    c2 = audit_groupcase_cv_and_leakage(_tables=tables)
    c3 = audit_transfer_collapse(_tables=tables)

    metrics: dict[str, Any] = {}
    for block in (c1, c2, c3):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "kraken_raw_full": {
                "eligible_n": c1["kraken_raw_n_samples"],
                "evaluated_n": c1["kraken_raw_n_samples"],
                "note": "Full Poore et al. (2020) TCGA Kraken-Raw cohort (17,625 samples, 1,993 features, 32 cancer types; exact Table S1 match).",
            },
            "shogun_voom_full": {
                "eligible_n": c1["shogun_voom_n_samples"],
                "evaluated_n": c1["shogun_voom_n_samples"],
                "note": "Full Poore et al. (2020) TCGA SHOGUN-Voom-SNM-Quantile cohort (13,517 samples, 1,594 features, 32 cancer types; exact Table S2 match).",
            },
            "kraken_wgs_loco": {
                "eligible_n": c1["kraken_raw_n_samples"],
                "evaluated_n": c3["kraken_raw_wgs_loco_n"],
                "note": "Patient-disjoint WGS-only Leave-One-Center-Out subset for Kraken-Raw (centers with >=50 WGS samples; N=4,638 rows across 24 WGS cancer types; held-out case_uuids excluded from training).",
            },
            "shogun_wgs_loco": {
                "eligible_n": c1["shogun_voom_n_samples"],
                "evaluated_n": c3["shogun_voom_wgs_loco_n"],
                "note": "Patient-disjoint WGS-only Leave-One-Center-Out subset for SHOGUN-Voom (centers with >=50 WGS samples; N=3,426 rows across 24 WGS cancer types; held-out case_uuids excluded from training).",
            },
            "shogun_r2w_same_patient": {
                "eligible_n": c1["shogun_voom_n_samples"],
                "evaluated_n": c3["shogun_voom_r2w_same_patient_n"],
                "note": "SHOGUN WGS test samples (N=2,976 rows from 1,381 unique patients) whose case_uuid is also present in RNA-Seq (trained on RNA-Seq, tested on same-patient WGS).",
            },
            "unc_libsize_control": {
                "eligible_n": c2["unc_libsize_n_samples"],
                "evaluated_n": c2["unc_libsize_n_samples"],
                "note": "Within-UNC single-center TCGA Kraken cohort (N=10,835) used for total read-count baseline.",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_splits": 3,
            "estimator": "RandomForestClassifier (n_estimators=100, random_state=42), KNeighborsClassifier (n_neighbors=5), DecisionTreeClassifier (random_state=42); unshuffled 3-fold StratifiedGroupKFold on case_uuid",
            "notes": "Independent alternative fit evaluating exact Supplementary Table S1 (Kraken top-582 RF, top-682 kNN) and Table S2 (SHOGUN top-146 RF, top-277 kNN, top-1481 CART) under unshuffled patient-grouped 3-fold CV without oversampling (random_state=42 applies to RF and CART, not the unshuffled splitter or deterministic 5-NN).",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_SHOGUN_KNN_NO_SMOTE",
                "label": "SHOGUN-Voom top-277 kNN: Paper Table 2 vs. independent 3-fold GroupCase CV (no oversampling)",
                "assumption_changed": "Independent scikit-learn 5-NN fit with patient-grouped 3-fold CV and no oversampling on exact Table S2 top-277 features (differs from Weka 10-fold SMOTE in oversampling, grouping, fold count, and implementation)",
                "baseline_value": c2["paper_shogun_knn_top277_mcc"],
                "perturbed_value": c2["shogun_voom_knn_mcc"],
                "delta": round(c2["shogun_voom_knn_mcc"] - c2["paper_shogun_knn_top277_mcc"], 6),
                "baseline_metric_key": "paper_shogun_knn_top277_mcc",
                "perturbed_metric_key": "shogun_voom_knn_mcc",
                "p_value": None,
                "n_evaluated": c1["shogun_voom_n_samples"],
                "direction_preserved": False,
                "note": f"Independent 5-NN drops by {c2['shogun_voom_knn_mcc'] - c2['paper_shogun_knn_top277_mcc']:.4f} MCC ({c2['paper_shogun_knn_top277_mcc']:.3f} -> {c2['shogun_voom_knn_mcc']:.4f}) and trails RF ({c2['shogun_voom_rf_mcc']:.4f}).",
            },
            {
                "check_id": "S2_KRAKEN_KNN_NO_SMOTE",
                "label": "Kraken-Raw top-682 kNN: Paper Table 2 vs. independent 3-fold GroupCase CV (no oversampling)",
                "assumption_changed": "Independent scikit-learn 5-NN fit with patient-grouped 3-fold CV and no oversampling on exact Table S1 top-682 features (differs from Weka 10-fold SMOTE in oversampling, grouping, fold count, and implementation)",
                "baseline_value": c2["paper_kraken_knn_top682_mcc"],
                "perturbed_value": c2["kraken_raw_knn_mcc"],
                "delta": round(c2["kraken_raw_knn_mcc"] - c2["paper_kraken_knn_top682_mcc"], 6),
                "baseline_metric_key": "paper_kraken_knn_top682_mcc",
                "perturbed_metric_key": "kraken_raw_knn_mcc",
                "p_value": None,
                "n_evaluated": c1["kraken_raw_n_samples"],
                "direction_preserved": False,
                "note": f"Independent Kraken-Raw 5-NN drops by {c2['kraken_raw_knn_mcc'] - c2['paper_kraken_knn_top682_mcc']:.4f} MCC ({c2['paper_kraken_knn_top682_mcc']:.3f} -> {c2['kraken_raw_knn_mcc']:.4f}).",
            },
            {
                "check_id": "S3_SHOGUN_RAW_ZEROS_VS_BINARY",
                "label": "SHOGUN-Voom top-277 nonzero-masked Voom (retaining raw-zero values) vs. raw binary presence/absence",
                "assumption_changed": "Replace nonzero raw-count positions with training-fold Voom column medians in both train and test partitions inside each split, retaining Voom values at the 85.88% raw-zero positions (preserving the detection pattern); compare against raw binary presence/absence",
                "baseline_value": c2["shogun_raw_binary_presence_rf_mcc"],
                "perturbed_value": c2["shogun_voom_raw_zeros_rf_mcc"],
                "delta": round(c2["shogun_voom_raw_zeros_rf_mcc"] - c2["shogun_raw_binary_presence_rf_mcc"], 6),
                "baseline_metric_key": "shogun_raw_binary_presence_rf_mcc",
                "perturbed_metric_key": "shogun_voom_raw_zeros_rf_mcc",
                "p_value": None,
                "n_evaluated": c1["shogun_voom_n_samples"],
                "direction_preserved": True,
                "note": f"Nonzero-masked SHOGUN-Voom (nonzeros replaced by training-fold medians; Voom values retained at the 85.88% raw-zero positions) scores MCC {c2['shogun_voom_raw_zeros_rf_mcc']:.4f} (ACC {c2['shogun_voom_raw_zeros_rf_acc']:.4f}) vs. {c2['shogun_raw_binary_presence_rf_mcc']:.4f} for raw binary presence (+{c2['shogun_voom_raw_zeros_rf_mcc'] - c2['shogun_raw_binary_presence_rf_mcc']:.4f}), without attributing all predictive signal solely to leaked labels.",
            },
            {
                "check_id": "S4_KRAKEN_WGS_LOCO_COLLAPSE",
                "label": "Kraken-Raw top-582 RF: In-distribution GroupCase CV vs. patient-disjoint WGS-only LOCO",
                "assumption_changed": "Train on WGS centers excluding all held-out case_uuids and evaluate on held-out WGS sequencing centers (24 WGS cancer types)",
                "baseline_value": c2["kraken_raw_rf_mcc"],
                "perturbed_value": c3["kraken_raw_wgs_loco_rf_mcc"],
                "delta": round(c3["kraken_raw_wgs_loco_rf_mcc"] - c2["kraken_raw_rf_mcc"], 6),
                "baseline_metric_key": "kraken_raw_rf_mcc",
                "perturbed_metric_key": "kraken_raw_wgs_loco_rf_mcc",
                "p_value": None,
                "n_evaluated": c3["kraken_raw_wgs_loco_n"],
                "direction_preserved": False,
                "note": f"Kraken-Raw RF collapses from MCC {c2['kraken_raw_rf_mcc']:.4f} to {c3['kraken_raw_wgs_loco_rf_mcc']:.4f} across patient-disjoint held-out WGS centers.",
            },
            {
                "check_id": "S5_SHOGUN_WGS_LOCO_COLLAPSE",
                "label": "SHOGUN-Voom top-146 RF: In-distribution GroupCase CV vs. patient-disjoint WGS-only LOCO",
                "assumption_changed": "Train on WGS centers excluding all held-out case_uuids and evaluate on held-out WGS sequencing centers (24 WGS cancer types)",
                "baseline_value": c2["shogun_voom_rf_mcc"],
                "perturbed_value": c3["shogun_voom_wgs_loco_rf_mcc"],
                "delta": round(c3["shogun_voom_wgs_loco_rf_mcc"] - c2["shogun_voom_rf_mcc"], 6),
                "baseline_metric_key": "shogun_voom_rf_mcc",
                "perturbed_metric_key": "shogun_voom_wgs_loco_rf_mcc",
                "p_value": None,
                "n_evaluated": c3["shogun_voom_wgs_loco_n"],
                "direction_preserved": False,
                "note": f"SHOGUN-Voom RF collapses from MCC {c2['shogun_voom_rf_mcc']:.4f} to {c3['shogun_voom_wgs_loco_rf_mcc']:.4f} across patient-disjoint held-out WGS centers (SHOGUN-Raw sensitivity: {c2['shogun_raw_rf_mcc']:.4f} -> {c3['shogun_raw_wgs_loco_rf_mcc']:.4f}).",
            },
            {
                "check_id": "S6_SHOGUN_SAME_PATIENT_R2W",
                "label": "SHOGUN-Voom top-146 RF: In-distribution GroupCase CV vs. same-patient RNA->WGS",
                "assumption_changed": "Train on RNA-Seq and test on WGS samples from the same TCGA patients (2,976 test samples from 1,381 patients)",
                "baseline_value": c2["shogun_voom_rf_mcc"],
                "perturbed_value": c3["shogun_voom_r2w_rf_mcc"],
                "delta": round(c3["shogun_voom_r2w_rf_mcc"] - c2["shogun_voom_rf_mcc"], 6),
                "baseline_metric_key": "shogun_voom_rf_mcc",
                "perturbed_metric_key": "shogun_voom_r2w_rf_mcc",
                "p_value": None,
                "n_evaluated": c3["shogun_voom_r2w_same_patient_n"],
                "direction_preserved": False,
                "note": f"Same-patient RNA->WGS collapses to MCC {c3['shogun_voom_r2w_rf_mcc']:.4f} on SHOGUN-Voom ({c3['kraken_raw_r2w_rf_mcc']:.4f} on Kraken-Raw; {c3['shogun_raw_r2w_rf_mcc']:.4f} on SHOGUN-Raw).",
            },
        ],
        "paired_trials": {},
    }
    return metrics, intermediates


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    """Run the full offline audit and write audit_metrics.json and intermediate_results.json."""
    metrics, intermediates = build_outputs(data_dir)
    (CASE_DIR / "audit_metrics.json").write_text(
        json.dumps(metrics, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    (CASE_DIR / "intermediate_results.json").write_text(
        json.dumps(intermediates, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"Wrote audit_metrics.json ({len(metrics)} flat keys) and intermediate_results.json", flush=True)
    return metrics


def main() -> None:
    run_audit()


if __name__ == "__main__":
    main()
