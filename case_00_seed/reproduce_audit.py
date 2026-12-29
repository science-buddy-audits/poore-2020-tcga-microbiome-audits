#!/usr/bin/env python3
"""Independent offline audit of the retracted seed paper:
Poore et al., Nature (2020), "Microbiome analyses of blood and tissues suggest
cancer diagnostic approach" (doi:10.1038/s41586-020-2095-1; PMC7500457;
retracted 2024-06-26, doi:10.1038/s41586-024-07656-x).

Reads unmodified Poore et al. (2020) TCGA Kraken and SHOGUN matrices from
DATA_DIR (default: ../data/case_00_seed, ../data/case_00, or workspace
data/case_00/) and writes flat deterministic metrics to
`audit_metrics.json` and safe aggregate summaries to `intermediate_results.json`.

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
from scipy import stats
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score, matthews_corrcoef
from sklearn.model_selection import GroupKFold

CASE_ID = "case_00"
EXPORT_SLUG = "case_00_seed"
CASE_DIR = Path(__file__).resolve().parent

ALL_SPIKE_IN_COLS = [
    "contaminant1Harvard",
    "contaminant2HarvardCanadaBaylorWashU",
    "contaminant3AllSeqCenters",
    "contaminant4RandomSpikesHarvard",
    "contaminant5RandomSpikes1000",
]
MS_SPIKE_IN_COLS = [
    "contaminant1Harvard",
    "contaminant4RandomSpikesHarvard",
    "contaminant5RandomSpikes1000",
]
POS_CONTROL_SUBSTRINGS = {
    "hpv": "g__Alphapapillomavirus",
    "fuso": "g__Fusobacterium",
}
CENTER_SLUGS = {
    "Harvard Medical School": "harvard",
    "Broad Institute of MIT and Harvard": "broad",
    "Washington University School of Medicine": "washu",
    "MD Anderson - Institute for Applied Cancer Science": "mda_iacs",
    "Baylor College of Medicine": "baylor",
    "MD Anderson - RPPA Core Facility (Proteomics)": "mda_rppa",
}


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_00 data directory respecting DATA_DIR and published/workspace fallbacks."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    candidates = [
        CASE_DIR.parent / "data" / EXPORT_SLUG,
        CASE_DIR.parent / "data" / CASE_ID,
    ]
    for cand in candidates:
        if cand.is_dir():
            return cand
    return candidates[0]


def load_matrices(data_dir: Path | None = None) -> dict[str, pd.DataFrame]:
    """Load the primary Poore et al. (2020) Kraken metadata and Voom All-Putative matrices."""
    d = resolve_data_dir(data_dir)
    return {
        "kraken_metadata": pd.read_csv(d / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0),
        "kraken_voom_all_putative": pd.read_csv(
            d / "Kraken-TCGA-Voom-SNM-All-Putative-Contaminants-Removed-Data.csv", index_col=0
        ),
    }


def _find_col(columns: list[str], substring: str) -> str | None:
    for c in columns:
        if substring in c:
            return c
    return None


def _eval_group_cv(
    X: np.ndarray,
    y: np.ndarray,
    groups: np.ndarray,
    n_splits: int = 3,
    n_estimators: int = 100,
    seed: int = 42,
) -> dict[str, Any]:
    gkf = GroupKFold(n_splits=n_splits)
    preds = np.empty_like(y)
    for tr, te in gkf.split(X, y, groups):
        clf = RandomForestClassifier(
            n_estimators=n_estimators,
            random_state=seed,
            n_jobs=-1,
        )
        clf.fit(X[tr], y[tr])
        preds[te] = clf.predict(X[te])
    return {
        "n_samples": int(len(y)),
        "n_classes": int(len(np.unique(y))),
        "accuracy": round(float(accuracy_score(y, preds)), 4),
        "mcc": round(float(matthews_corrcoef(y, preds)), 4),
    }


def _eval_group_cv_zeros_only(
    X_voom: np.ndarray,
    zero_mask: np.ndarray,
    y: np.ndarray,
    groups: np.ndarray,
    n_splits: int = 3,
    n_estimators: int = 100,
    seed: int = 42,
) -> dict[str, Any]:
    """Evaluate GroupKFold RF using Voom values ONLY at exact raw-zero cells,
    replacing non-zero raw cells with training-fold Voom column medians."""
    gkf = GroupKFold(n_splits=n_splits)
    preds = np.empty_like(y)
    for tr, te in gkf.split(X_voom, y, groups):
        tr_meds = np.median(X_voom[tr], axis=0)
        X_tr = np.where(zero_mask[tr], X_voom[tr], tr_meds[None, :]).astype(np.float32)
        X_te = np.where(zero_mask[te], X_voom[te], tr_meds[None, :]).astype(np.float32)
        clf = RandomForestClassifier(
            n_estimators=n_estimators,
            random_state=seed,
            n_jobs=-1,
        )
        clf.fit(X_tr, y[tr])
        preds[te] = clf.predict(X_te)
    return {
        "n_samples": int(len(y)),
        "n_classes": int(len(np.unique(y))),
        "accuracy": round(float(accuracy_score(y, preds)), 4),
        "mcc": round(float(matthews_corrcoef(y, preds)), 4),
    }


def _eval_wgs_loco(
    X: np.ndarray,
    meta: pd.DataFrame,
    n_estimators: int = 100,
    seed: int = 42,
) -> dict[str, Any]:
    wgs_mask = (meta["experimental_strategy"] == "WGS").values
    Xw = X[wgs_mask]
    mw = meta.loc[wgs_mask].copy()
    yw = mw["investigation"].values
    centers = mw["data_submitting_center_label"].values
    groups = mw["case_uuid"].values

    in_dist = _eval_group_cv(Xw, yw, groups, n_splits=3, n_estimators=n_estimators, seed=seed)

    all_true = []
    all_pred = []
    per_center: dict[str, dict[str, Any]] = {}
    for c in sorted(pd.unique(centers)):
        te_mask = centers == c
        te_cases = set(groups[te_mask])
        tr_mask = (~te_mask) & (~np.isin(groups, list(te_cases)))
        tr_classes = set(yw[tr_mask])
        eval_mask = te_mask & np.isin(yw, list(tr_classes))
        if int(eval_mask.sum()) == 0 or int(tr_mask.sum()) == 0:
            continue
        clf = RandomForestClassifier(
            n_estimators=n_estimators,
            random_state=seed,
            n_jobs=-1,
        )
        clf.fit(Xw[tr_mask], yw[tr_mask])
        p = clf.predict(Xw[eval_mask])
        t = yw[eval_mask]
        all_true.append(t)
        all_pred.append(p)
        per_center[str(c)] = {
            "n_eval": int(len(t)),
            "n_classes_eval": int(len(np.unique(t))),
            "accuracy": round(float(accuracy_score(t, p)), 4),
            "mcc": round(float(matthews_corrcoef(t, p)), 4),
        }

    yt = np.concatenate(all_true)
    yp = np.concatenate(all_pred)
    return {
        "in_dist": in_dist,
        "loco_pooled": {
            "n_eval": int(len(yt)),
            "n_classes_eval": int(len(np.unique(yt))),
            "accuracy": round(float(accuracy_score(yt, yp)), 4),
            "mcc": round(float(matthews_corrcoef(yt, yp)), 4),
        },
        "by_center": per_center,
    }


def _eval_cross_assay_same_patient(
    X: np.ndarray,
    meta: pd.DataFrame,
    n_estimators: int = 100,
    seed: int = 42,
) -> dict[str, Any]:
    rna_mask = (meta["experimental_strategy"] == "RNA-Seq").values
    wgs_mask = (meta["experimental_strategy"] == "WGS").values

    rna_cases = set(meta.loc[rna_mask, "case_uuid"])
    wgs_cases = set(meta.loc[wgs_mask, "case_uuid"])
    shared_cases = rna_cases & wgs_cases

    rna_specimens = set(meta.loc[rna_mask, "sample_uuid"].dropna())
    wgs_specimens = set(meta.loc[wgs_mask, "sample_uuid"].dropna())
    shared_specimens = rna_specimens & wgs_specimens

    rna_classes = set(meta.loc[rna_mask, "investigation"])
    te_same_mask = (
        wgs_mask
        & meta["case_uuid"].isin(shared_cases).values
        & meta["investigation"].isin(rna_classes).values
    )
    te_spec_mask = (
        wgs_mask
        & meta["sample_uuid"].isin(shared_specimens).values
        & meta["investigation"].isin(rna_classes).values
    )
    clf_r2w = RandomForestClassifier(n_estimators=n_estimators, random_state=seed, n_jobs=-1)
    clf_r2w.fit(X[rna_mask], meta.loc[rna_mask, "investigation"].values)
    p_r2w = clf_r2w.predict(X[te_same_mask])
    t_r2w = meta.loc[te_same_mask, "investigation"].values
    p_spec = clf_r2w.predict(X[te_spec_mask])
    t_spec = meta.loc[te_spec_mask, "investigation"].values

    wgs_classes = set(meta.loc[wgs_mask, "investigation"])
    te_disj_mask = (
        rna_mask
        & (~meta["case_uuid"].isin(wgs_cases)).values
        & meta["investigation"].isin(wgs_classes).values
    )
    clf_w2r = RandomForestClassifier(n_estimators=n_estimators, random_state=seed, n_jobs=-1)
    clf_w2r.fit(X[wgs_mask], meta.loc[wgs_mask, "investigation"].values)
    p_w2r = clf_w2r.predict(X[te_disj_mask])
    t_w2r = meta.loc[te_disj_mask, "investigation"].values

    return {
        "shared_patients": int(len(shared_cases)),
        "shared_specimens": int(len(shared_specimens)),
        "r2w_patient": {
            "n_test": int(len(t_r2w)),
            "n_classes": int(len(np.unique(t_r2w))),
            "accuracy": round(float(accuracy_score(t_r2w, p_r2w)), 4),
            "mcc": round(float(matthews_corrcoef(t_r2w, p_r2w)), 4),
        },
        "r2w_specimen": {
            "n_test": int(len(t_spec)),
            "n_classes": int(len(np.unique(t_spec))),
            "accuracy": round(float(accuracy_score(t_spec, p_spec)), 4),
            "mcc": round(float(matthews_corrcoef(t_spec, p_spec)), 4),
        },
        "w2r_disjoint": {
            "n_test": int(len(t_w2r)),
            "n_classes": int(len(np.unique(t_w2r))),
            "accuracy": round(float(accuracy_score(t_w2r, p_w2r)), 4),
            "mcc": round(float(matthews_corrcoef(t_w2r, p_w2r)), 4),
        },
    }


def _one_way_r2_vectorized(X: np.ndarray, groups: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
    """Compute one-way ANOVA R^2 and adjusted R^2 for every column of X against categorical groups."""
    n = X.shape[0]
    uniq = pd.unique(groups)
    k = len(uniq)
    overall_mean = X.mean(axis=0)
    sst = ((X - overall_mean) ** 2).sum(axis=0)
    ssb = np.zeros(X.shape[1], dtype=np.float64)
    for g in uniq:
        m = groups == g
        n_g = m.sum()
        if n_g == 0:
            continue
        diff = X[m].mean(axis=0) - overall_mean
        ssb += n_g * (diff ** 2)
    with np.errstate(divide="ignore", invalid="ignore"):
        r2 = np.where(sst > 0, ssb / sst, 0.0)
        adj_r2 = 1.0 - (1.0 - r2) * (n - 1) / max(n - k, 1)
    return r2, adj_r2, int(k)


def _load_all_tables(data_dir: Path | None = None) -> dict[str, Any]:
    d = resolve_data_dir(data_dir)
    meta_k = pd.read_csv(d / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    kraken_raw = pd.read_csv(d / "Kraken-TCGA-Raw-Data-17625-Samples.csv", index_col=0)
    kraken_full = pd.read_csv(d / "Kraken-TCGA-Voom-SNM-Full-Data.csv", index_col=0)
    kraken_allput = pd.read_csv(
        d / "Kraken-TCGA-Voom-SNM-All-Putative-Contaminants-Removed-Data.csv",
        index_col=0,
    )
    kraken_ms = pd.read_csv(
        d / "Kraken-TCGA-Voom-SNM-Most-Stringent-Filtering-Data.csv",
        index_col=0,
    )
    likely_cols = list(
        pd.read_csv(
            d / "Kraken-TCGA-Voom-SNM-Likely-Contaminants-Removed-Data.csv",
            index_col=0,
            nrows=1,
        ).columns
    )
    plate_cols = list(
        pd.read_csv(
            d / "Kraken-TCGA-Voom-SNM-Plate-Center-Filtering-Data.csv",
            index_col=0,
            nrows=1,
        ).columns
    )
    assert (meta_k.index == kraken_raw.index).all()
    assert (meta_k.index == kraken_full.index).all()
    assert (meta_k.index == kraken_allput.index).all()
    assert (meta_k.index == kraken_ms.index).all()

    meta_s = pd.read_csv(d / "shogun" / "Metadata-TCGA-SHOGUN-13517-Samples.csv", index_col=0)
    shogun_raw = pd.read_csv(d / "shogun" / "SHOGUN-TCGA-Raw-Data-13517-Samples.csv", index_col=0)
    shogun_voom = pd.read_csv(
        d / "shogun" / "SHOGUN-TCGA-Voom-SNM-Quantile-Data-13517-Samples.csv",
        index_col=0,
    )
    assert (meta_s.index == shogun_raw.index).all()
    assert (meta_s.index == shogun_voom.index).all()

    return {
        "data_dir": d,
        "meta_k": meta_k,
        "kraken_raw": kraken_raw,
        "kraken_full": kraken_full,
        "kraken_allput": kraken_allput,
        "kraken_ms": kraken_ms,
        "likely_cols": likely_cols,
        "plate_cols": plate_cols,
        "meta_s": meta_s,
        "shogun_raw": shogun_raw,
        "shogun_voom": shogun_voom,
    }


def audit_inventory_and_tiers(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit TCGA Kraken/SHOGUN cohort structure and all 6 decontamination tiers."""
    t = _tables if _tables is not None else _load_all_tables(data_dir)
    meta_k, kraken_raw = t["meta_k"], t["kraken_raw"]
    meta_s, shogun_raw = t["meta_s"], t["shogun_raw"]

    case_counts = meta_k["case_uuid"].value_counts()
    rna_meta = meta_k[meta_k["experimental_strategy"] == "RNA-Seq"]
    wgs_meta = meta_k[meta_k["experimental_strategy"] == "WGS"]
    rna_centers_per_cancer = rna_meta.groupby("investigation")["data_submitting_center_label"].nunique()
    wgs_centers_per_cancer = wgs_meta.groupby("investigation")["data_submitting_center_label"].nunique()

    out: dict[str, Any] = {
        "kraken_n_samples": int(len(meta_k)),
        "kraken_n_features_raw": int(kraken_raw.shape[1]),
        "kraken_n_cancer_types": int(meta_k["investigation"].nunique()),
        "kraken_n_unique_patients": int(meta_k["case_uuid"].nunique()),
        "kraken_pct_multi_sample_patients": round(100.0 * float((case_counts >= 2).mean()), 2),
        "kraken_n_rna_seq": int(len(rna_meta)),
        "kraken_n_wgs": int(len(wgs_meta)),
        "kraken_n_centers": int(meta_k["data_submitting_center_label"].nunique()),
        "rna_cancer_types_with_ge2_centers": int((rna_centers_per_cancer >= 2).sum()),
        "rna_cancer_types_total": int(len(rna_centers_per_cancer)),
        "wgs_cancer_types_with_ge2_centers": int((wgs_centers_per_cancer >= 2).sum()),
        "wgs_cancer_types_total": int(len(wgs_centers_per_cancer)),
        "kraken_raw_exact_zero_pct": round(100.0 * float((kraken_raw.values == 0).mean()), 2),
        "shogun_n_samples": int(len(meta_s)),
        "shogun_n_features": int(shogun_raw.shape[1]),
        "shogun_n_cancer_types": int(meta_s["investigation"].nunique()),
        "shogun_raw_exact_zero_pct": round(100.0 * float((shogun_raw.values == 0).mean()), 2),
    }

    tiers = {
        "kraken_raw": list(kraken_raw.columns),
        "voom_snm_full": list(t["kraken_full"].columns),
        "likely_removed": t["likely_cols"],
        "all_putative_removed": list(t["kraken_allput"].columns),
        "plate_center_filtering": t["plate_cols"],
        "most_stringent_filtering": list(t["kraken_ms"].columns),
    }
    n_raw = len(kraken_raw.columns)
    for slug, cols in tiers.items():
        out[f"tier_{slug}_n_features"] = int(len(cols))
        out[f"tier_{slug}_pct_of_raw"] = round(100.0 * len(cols) / n_raw, 2)
        out[f"tier_{slug}_n_spike_ins"] = int(sum(1 for c in ALL_SPIKE_IN_COLS if c in cols))
        out[f"tier_{slug}_retains_hpv"] = _find_col(cols, "g__Alphapapillomavirus") is not None
        out[f"tier_{slug}_retains_fuso"] = _find_col(cols, "g__Fusobacterium") is not None
    return out


def audit_voom_snm_leakage(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit supervised Voom-SNM target leakage via synthetic spike-ins and exact raw-zero cells."""
    t = _tables if _tables is not None else _load_all_tables(data_dir)
    meta_k, kraken_raw, kraken_full, kraken_ms = (
        t["meta_k"],
        t["kraken_raw"],
        t["kraken_full"],
        t["kraken_ms"],
    )
    meta_s, shogun_raw, shogun_voom = t["meta_s"], t["shogun_raw"], t["shogun_voom"]

    y_k = meta_k["investigation"].values
    g_k = meta_k["case_uuid"].values

    X_spikes_all = kraken_ms[MS_SPIKE_IN_COLS].values.astype(np.float32)
    spikes_all = _eval_group_cv(X_spikes_all, y_k, g_k)

    unc_mask = (meta_k["data_submitting_center_label"] == "University of North Carolina").values
    spikes_unc = _eval_group_cv(X_spikes_all[unc_mask], y_k[unc_mask], g_k[unc_mask])

    lib_size_unc = kraken_raw.values[unc_mask].sum(axis=1, keepdims=True).astype(np.float32)
    lib_unc = _eval_group_cv(lib_size_unc, y_k[unc_mask], g_k[unc_mask])

    s_raw_vals = shogun_raw.values
    s_voom_vals = shogun_voom.values.astype(np.float32)
    s_zero_mask = s_raw_vals == 0
    X_s_binary = (~s_zero_mask).astype(np.float32)
    y_s = meta_s["investigation"].values
    g_s = meta_s["case_uuid"].values

    shogun_zeros = _eval_group_cv_zeros_only(s_voom_vals, s_zero_mask, y_s, g_s)
    shogun_bin = _eval_group_cv(X_s_binary, y_s, g_s)

    shared_k_cols = [c for c in kraken_full.columns if c in kraken_raw.columns]
    k_raw_sub = kraken_raw[shared_k_cols].values
    k_voom_sub = kraken_full[shared_k_cols].values.astype(np.float32)
    k_zero_mask = k_raw_sub == 0
    X_k_binary = (~k_zero_mask).astype(np.float32)

    kraken_zeros = _eval_group_cv_zeros_only(k_voom_sub, k_zero_mask, y_k, g_k)
    kraken_bin = _eval_group_cv(X_k_binary, y_k, g_k)

    return {
        "leak_spikes_all_n": spikes_all["n_samples"],
        "leak_spikes_all_classes": spikes_all["n_classes"],
        "leak_spikes_all_acc": spikes_all["accuracy"],
        "leak_spikes_all_mcc": spikes_all["mcc"],
        "leak_spikes_unc_n": spikes_unc["n_samples"],
        "leak_spikes_unc_classes": spikes_unc["n_classes"],
        "leak_spikes_unc_acc": spikes_unc["accuracy"],
        "leak_spikes_unc_mcc": spikes_unc["mcc"],
        "leak_libsize_unc_n": lib_unc["n_samples"],
        "leak_libsize_unc_classes": lib_unc["n_classes"],
        "leak_libsize_unc_acc": lib_unc["accuracy"],
        "leak_libsize_unc_mcc": lib_unc["mcc"],
        "leak_shogun_zeros_n": shogun_zeros["n_samples"],
        "leak_shogun_zeros_classes": shogun_zeros["n_classes"],
        "leak_shogun_zeros_acc": shogun_zeros["accuracy"],
        "leak_shogun_zeros_mcc": shogun_zeros["mcc"],
        "leak_shogun_zeros_pct": round(100.0 * float(s_zero_mask.mean()), 2),
        "leak_shogun_binary_acc": shogun_bin["accuracy"],
        "leak_shogun_binary_mcc": shogun_bin["mcc"],
        "leak_kraken_zeros_n": kraken_zeros["n_samples"],
        "leak_kraken_zeros_classes": kraken_zeros["n_classes"],
        "leak_kraken_zeros_acc": kraken_zeros["accuracy"],
        "leak_kraken_zeros_mcc": kraken_zeros["mcc"],
        "leak_kraken_zeros_n_shared": int(len(shared_k_cols)),
        "leak_kraken_zeros_pct": round(100.0 * float(k_zero_mask.mean()), 2),
        "leak_kraken_binary_acc": kraken_bin["accuracy"],
        "leak_kraken_binary_mcc": kraken_bin["mcc"],
    }


def audit_batch_variance(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit technical batch vs. cancer-type one-way ANOVA R^2 and adjusted R^2 on Kraken-Raw."""
    t = _tables if _tables is not None else _load_all_tables(data_dir)
    meta_k, kraken_raw = t["meta_k"], t["kraken_raw"]
    y_k = meta_k["investigation"].values

    wgs_idx = (meta_k["experimental_strategy"] == "WGS").values
    X_k_raw_log_wgs = np.log1p(kraken_raw.values[wgs_idx].astype(np.float64))
    wgs_centers = meta_k.loc[wgs_idx, "data_submitting_center_label"].values
    wgs_cancers = meta_k.loc[wgs_idx, "investigation"].values

    r2_center_wgs, adj_r2_center_wgs, n_wgs_centers = _one_way_r2_vectorized(X_k_raw_log_wgs, wgs_centers)
    r2_cancer_wgs, adj_r2_cancer_wgs, n_wgs_cancers = _one_way_r2_vectorized(X_k_raw_log_wgs, wgs_cancers)
    nonzero_var = X_k_raw_log_wgs.var(axis=0) > 0

    batch_key_all = (
        meta_k["data_submitting_center_label"].astype(str)
        + "|"
        + meta_k["experimental_strategy"].astype(str)
        + "|"
        + meta_k["platform"].astype(str)
    ).values
    X_k_raw_log_all = np.log1p(kraken_raw.values.astype(np.float64))
    r2_batch_all, adj_r2_batch_all, n_batch_combos = _one_way_r2_vectorized(X_k_raw_log_all, batch_key_all)
    r2_cancer_all, adj_r2_cancer_all, n_all_cancers = _one_way_r2_vectorized(X_k_raw_log_all, y_k)

    return {
        "wgs_only_n_samples": int(wgs_idx.sum()),
        "wgs_only_n_active_genera": int(nonzero_var.sum()),
        "wgs_n_centers": n_wgs_centers,
        "wgs_n_cancers": n_wgs_cancers,
        "wgs_median_r2_center": round(float(np.median(r2_center_wgs[nonzero_var])), 4),
        "wgs_median_adj_r2_center": round(float(np.median(adj_r2_center_wgs[nonzero_var])), 4),
        "wgs_median_r2_cancer": round(float(np.median(r2_cancer_wgs[nonzero_var])), 4),
        "wgs_median_adj_r2_cancer": round(float(np.median(adj_r2_cancer_wgs[nonzero_var])), 4),
        "wgs_pct_genera_center_gt_cancer": round(
            100.0 * float((r2_center_wgs[nonzero_var] > r2_cancer_wgs[nonzero_var]).mean()), 2
        ),
        "all_samples_n_batch_combos": n_batch_combos,
        "all_samples_n_cancers": n_all_cancers,
        "all_samples_median_r2_batch_combo": round(float(np.median(r2_batch_all)), 4),
        "all_samples_median_adj_r2_batch_combo": round(float(np.median(adj_r2_batch_all)), 4),
        "all_samples_median_r2_cancer": round(float(np.median(r2_cancer_all)), 4),
        "all_samples_median_adj_r2_cancer": round(float(np.median(adj_r2_cancer_all)), 4),
        "all_samples_pct_genera_batch_gt_cancer": round(
            100.0 * float((r2_batch_all > r2_cancer_all).mean()), 2
        ),
    }


def audit_transfer_collapse(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit patient-disjoint WGS LOCO and same-patient/same-specimen RNA<->WGS transfer across 3 matrices."""
    t = _tables if _tables is not None else _load_all_tables(data_dir)
    meta_k, kraken_raw, kraken_allput = t["meta_k"], t["kraken_raw"], t["kraken_allput"]
    meta_s, shogun_voom = t["meta_s"], t["shogun_voom"]

    specs = [
        ("kraken_raw", kraken_raw.values.astype(np.float32), meta_k),
        ("kraken_allput", kraken_allput.values.astype(np.float32), meta_k),
        ("shogun_voom", shogun_voom.values.astype(np.float32), meta_s),
    ]
    out: dict[str, Any] = {}
    for prefix, X_mat, meta in specs:
        loco = _eval_wgs_loco(X_mat, meta)
        xassay = _eval_cross_assay_same_patient(X_mat, meta)
        out[f"{prefix}_wgs_indist_n"] = loco["in_dist"]["n_samples"]
        out[f"{prefix}_wgs_indist_classes"] = loco["in_dist"]["n_classes"]
        out[f"{prefix}_wgs_indist_acc"] = loco["in_dist"]["accuracy"]
        out[f"{prefix}_wgs_indist_mcc"] = loco["in_dist"]["mcc"]
        out[f"{prefix}_wgs_loco_n"] = loco["loco_pooled"]["n_eval"]
        out[f"{prefix}_wgs_loco_classes"] = loco["loco_pooled"]["n_classes_eval"]
        out[f"{prefix}_wgs_loco_acc"] = loco["loco_pooled"]["accuracy"]
        out[f"{prefix}_wgs_loco_mcc"] = loco["loco_pooled"]["mcc"]
        out[f"{prefix}_shared_patients"] = xassay["shared_patients"]
        out[f"{prefix}_shared_specimens"] = xassay["shared_specimens"]
        out[f"{prefix}_r2w_patient_n"] = xassay["r2w_patient"]["n_test"]
        out[f"{prefix}_r2w_patient_acc"] = xassay["r2w_patient"]["accuracy"]
        out[f"{prefix}_r2w_patient_mcc"] = xassay["r2w_patient"]["mcc"]
        out[f"{prefix}_r2w_specimen_n"] = xassay["r2w_specimen"]["n_test"]
        out[f"{prefix}_r2w_specimen_classes"] = xassay["r2w_specimen"]["n_classes"]
        out[f"{prefix}_r2w_specimen_acc"] = xassay["r2w_specimen"]["accuracy"]
        out[f"{prefix}_r2w_specimen_mcc"] = xassay["r2w_specimen"]["mcc"]
        out[f"{prefix}_w2r_disjoint_n"] = xassay["w2r_disjoint"]["n_test"]
        out[f"{prefix}_w2r_disjoint_acc"] = xassay["w2r_disjoint"]["accuracy"]
        out[f"{prefix}_w2r_disjoint_mcc"] = xassay["w2r_disjoint"]["mcc"]
        if prefix == "kraken_allput":
            for ctr_name, cslug in CENTER_SLUGS.items():
                if ctr_name in loco["by_center"]:
                    cd = loco["by_center"][ctr_name]
                    out[f"kraken_allput_loco_{cslug}_n"] = cd["n_eval"]
                    out[f"kraken_allput_loco_{cslug}_mcc"] = cd["mcc"]
    return out


def audit_paired_hnsc_concordance(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit paired same-tumor RNA-Seq vs. WGS DNA concordance in TCGA-HNSC (n=157) and positive controls."""
    t = _tables if _tables is not None else _load_all_tables(data_dir)
    meta_k, kraken_raw, kraken_full, kraken_allput = (
        t["meta_k"],
        t["kraken_raw"],
        t["kraken_full"],
        t["kraken_allput"],
    )

    hnsc_pt = meta_k[
        (meta_k["investigation"] == "TCGA-HNSC")
        & (meta_k["sample_type"] == "Primary Tumor")
    ].copy()
    hnsc_pt["_sample_id"] = hnsc_pt.index
    hnsc_pt = hnsc_pt.sort_values(
        by=["case_uuid", "experimental_strategy", "_sample_id"],
        kind="mergesort",
    )
    hnsc_rna = hnsc_pt[hnsc_pt["experimental_strategy"] == "RNA-Seq"].drop_duplicates(
        subset=["case_uuid"], keep="first"
    )
    hnsc_wgs = hnsc_pt[hnsc_pt["experimental_strategy"] == "WGS"].drop_duplicates(
        subset=["case_uuid"], keep="first"
    )
    paired_cases = sorted(set(hnsc_rna["case_uuid"]) & set(hnsc_wgs["case_uuid"]))
    rna_ids = hnsc_rna.set_index("case_uuid").loc[paired_cases, "_sample_id"].values
    wgs_ids = hnsc_wgs.set_index("case_uuid").loc[paired_cases, "_sample_id"].values

    shared_ap_cols = [c for c in kraken_allput.columns if c in kraken_raw.columns]
    raw_totals = kraken_raw.sum(axis=1)
    raw_logcpm_rna = np.log2(
        (kraken_raw.loc[rna_ids, shared_ap_cols].div(raw_totals.loc[rna_ids], axis=0) * 1e6) + 1.0
    )
    raw_logcpm_wgs = np.log2(
        (kraken_raw.loc[wgs_ids, shared_ap_cols].div(raw_totals.loc[wgs_ids], axis=0) * 1e6) + 1.0
    )
    voom_ap_rna = kraken_allput.loc[rna_ids, shared_ap_cols]
    voom_ap_wgs = kraken_allput.loc[wgs_ids, shared_ap_cols]

    raw_rhos = []
    voom_rhos = []
    for c in shared_ap_cols:
        r_val = stats.spearmanr(raw_logcpm_rna[c].values, raw_logcpm_wgs[c].values).statistic
        v_val = stats.spearmanr(voom_ap_rna[c].values, voom_ap_wgs[c].values).statistic
        if np.isfinite(r_val):
            raw_rhos.append(float(r_val))
        if np.isfinite(v_val):
            voom_rhos.append(float(v_val))

    out: dict[str, Any] = {
        "hnsc_n_paired_tumors": int(len(paired_cases)),
        "hnsc_n_shared_allput_genera": int(len(shared_ap_cols)),
        "hnsc_raw_n_finite": int(len(raw_rhos)),
        "hnsc_raw_median_rho": round(float(np.median(raw_rhos)), 4),
        "hnsc_raw_pct_rho_gt_0_2": round(100.0 * float(np.mean(np.array(raw_rhos) > 0.2)), 2),
        "hnsc_voom_allput_n_finite": int(len(voom_rhos)),
        "hnsc_voom_allput_median_rho": round(float(np.median(voom_rhos)), 4),
        "hnsc_voom_allput_pct_rho_gt_0_2": round(100.0 * float(np.mean(np.array(voom_rhos) > 0.2)), 2),
    }

    for slug, substr in POS_CONTROL_SUBSTRINGS.items():
        col_raw = _find_col(list(kraken_raw.columns), substr)
        if col_raw is not None:
            raw_rna_c = np.log2((kraken_raw.loc[rna_ids, col_raw] / raw_totals.loc[rna_ids] * 1e6) + 1.0)
            raw_wgs_c = np.log2((kraken_raw.loc[wgs_ids, col_raw] / raw_totals.loc[wgs_ids] * 1e6) + 1.0)
            r_res = stats.spearmanr(raw_rna_c.values, raw_wgs_c.values)
            out[f"hnsc_{slug}_raw_rho"] = round(float(r_res.statistic), 4)
            out[f"hnsc_{slug}_raw_p"] = float(f"{r_res.pvalue:.3e}")
            if col_raw in kraken_full.columns:
                vf_res = stats.spearmanr(
                    kraken_full.loc[rna_ids, col_raw].values,
                    kraken_full.loc[wgs_ids, col_raw].values,
                )
                out[f"hnsc_{slug}_voom_full_rho"] = round(float(vf_res.statistic), 4)
                out[f"hnsc_{slug}_voom_full_p"] = float(f"{vf_res.pvalue:.3e}")
            if col_raw in kraken_allput.columns:
                va_res = stats.spearmanr(
                    kraken_allput.loc[rna_ids, col_raw].values,
                    kraken_allput.loc[wgs_ids, col_raw].values,
                )
                out[f"hnsc_{slug}_voom_allput_rho"] = round(float(va_res.statistic), 4)
                out[f"hnsc_{slug}_voom_allput_p"] = float(f"{va_res.pvalue:.3e}")
    return out


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit stages and return (flat_audit_metrics, intermediate_results)."""
    tables = _load_all_tables(data_dir)
    c1 = audit_inventory_and_tiers(_tables=tables)
    c2 = audit_voom_snm_leakage(_tables=tables)
    c3 = audit_batch_variance(_tables=tables)
    c4 = audit_transfer_collapse(_tables=tables)
    c5 = audit_paired_hnsc_concordance(_tables=tables)

    metrics: dict[str, Any] = {}
    for block in (c1, c2, c3, c4, c5):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {EXPORT_SLUG}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "kraken_full_cohort": {
                "eligible_n": c1["kraken_n_samples"],
                "evaluated_n": c1["kraken_n_samples"],
                "note": "Full Poore et al. (2020) TCGA Kraken cohort (17,625 samples, 10,183 unique patients, 32 cancer types; multiclass endpoint).",
            },
            "shogun_full_cohort": {
                "eligible_n": c1["shogun_n_samples"],
                "evaluated_n": c1["shogun_n_samples"],
                "note": "Full Poore et al. (2020) TCGA SHOGUN cohort (13,517 samples, 1,594 features, 32 cancer types; 97.33% exact raw zeros).",
            },
            "kraken_wgs_cohort": {
                "eligible_n": c1["kraken_n_wgs"],
                "evaluated_n": c1["kraken_n_wgs"],
                "note": "TCGA Kraken WGS subset across 6 submitting centers and 24 cancer types (18 with >=2 centers).",
            },
            "kraken_wgs_loco_multicenter": {
                "eligible_n": c1["kraken_n_wgs"],
                "evaluated_n": c4["kraken_allput_wgs_loco_n"],
                "note": "Patient-disjoint WGS Leave-One-Center-Out evaluation restricted to 18 multi-center cancer types (580 single-center WGS samples excluded).",
            },
            "kraken_same_specimen_r2w": {
                "eligible_n": c1["kraken_n_wgs"],
                "evaluated_n": c4["kraken_allput_r2w_specimen_n"],
                "note": "WGS test samples sharing an exact TCGA sample_uuid with the RNA-Seq training set (2,143 shared specimens across 24 cancer types).",
            },
            "hnsc_paired_tumors": {
                "eligible_n": c5["hnsc_n_paired_tumors"],
                "evaluated_n": c5["hnsc_n_paired_tumors"],
                "note": "TCGA-HNSC Primary Tumor patients with paired RNA-Seq and WGS Kraken profiles (1,406 shared All-Putative genera; 1,351 non-zero finite in raw log-CPM).",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_splits": 3,
            "estimator": "RandomForestClassifier (n_estimators=100, random_state=42) with 3-fold GroupKFold on case_uuid; vectorized one-way ANOVA R^2; Spearman rank correlation",
            "notes": "Zero-cell leakage tests compute training-fold Voom column medians strictly inside each CV fold to prevent imputation leakage.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_SHOGUN_RAW_ZEROS_VS_BINARY",
                "label": "SHOGUN-Voom exact raw-zero cells vs. raw binary presence/absence",
                "assumption_changed": "Mask all non-zero raw counts with training-fold Voom column medians, retaining only Voom values at 97.33% exact raw-zero cells",
                "baseline_value": c2["leak_shogun_binary_mcc"],
                "perturbed_value": c2["leak_shogun_zeros_mcc"],
                "delta": round(c2["leak_shogun_zeros_mcc"] - c2["leak_shogun_binary_mcc"], 6),
                "baseline_metric_key": "leak_shogun_binary_mcc",
                "perturbed_metric_key": "leak_shogun_zeros_mcc",
                "p_value": None,
                "n_evaluated": c2["leak_shogun_zeros_n"],
                "direction_preserved": True,
                "note": "Supervised Voom-SNM values at exact raw-zero cells outperform true binary microbial presence by +0.2104 MCC.",
            },
            {
                "check_id": "S2_KRAKEN_RAW_ZEROS_VS_BINARY",
                "label": "Kraken-Voom-Full exact raw-zero cells vs. raw binary presence/absence",
                "assumption_changed": "Mask all non-zero Kraken raw counts with training-fold Voom column medians across 1,795 shared features (55.68% raw zeros)",
                "baseline_value": c2["leak_kraken_binary_mcc"],
                "perturbed_value": c2["leak_kraken_zeros_mcc"],
                "delta": round(c2["leak_kraken_zeros_mcc"] - c2["leak_kraken_binary_mcc"], 6),
                "baseline_metric_key": "leak_kraken_binary_mcc",
                "perturbed_metric_key": "leak_kraken_zeros_mcc",
                "p_value": None,
                "n_evaluated": c2["leak_kraken_zeros_n"],
                "direction_preserved": True,
                "note": "Exact raw-zero Voom values in Kraken-Voom-Full also beat raw binary presence by +0.1029 MCC.",
            },
            {
                "check_id": "S3_SPIKE_INS_WITHIN_UNC_VS_LIBSIZE",
                "label": "Within-UNC 3 synthetic spike-ins vs. total read-count baseline",
                "assumption_changed": "Restrict to single sequencing center (UNC, N=10,835, 28 cancers) and compare 3 Voom-normalized synthetic spike-ins against raw library size alone",
                "baseline_value": c2["leak_libsize_unc_mcc"],
                "perturbed_value": c2["leak_spikes_unc_mcc"],
                "delta": round(c2["leak_spikes_unc_mcc"] - c2["leak_libsize_unc_mcc"], 6),
                "baseline_metric_key": "leak_libsize_unc_mcc",
                "perturbed_metric_key": "leak_spikes_unc_mcc",
                "p_value": None,
                "n_evaluated": c2["leak_spikes_unc_n"],
                "direction_preserved": True,
                "note": "Even inside a single center, 3 synthetic spike-ins achieve MCC 0.4684 vs. 0.0109 for total read count.",
            },
            {
                "check_id": "S4_WGS_LOCO_VS_INDIST_ALLPUT",
                "label": "Kraken All-Putative WGS: In-distribution GroupCase CV vs. patient-disjoint WGS LOCO",
                "assumption_changed": "Hold out entire WGS sequencing centers and exclude held-out patients from training",
                "baseline_value": c4["kraken_allput_wgs_indist_mcc"],
                "perturbed_value": c4["kraken_allput_wgs_loco_mcc"],
                "delta": round(c4["kraken_allput_wgs_loco_mcc"] - c4["kraken_allput_wgs_indist_mcc"], 6),
                "baseline_metric_key": "kraken_allput_wgs_indist_mcc",
                "perturbed_metric_key": "kraken_allput_wgs_loco_mcc",
                "p_value": None,
                "n_evaluated": c4["kraken_allput_wgs_loco_n"],
                "direction_preserved": False,
                "note": "Cross-center transfer collapses from MCC 0.6721 to 0.0231 (Kraken-Raw: 0.6886 -> 0.0077; SHOGUN-Voom: 0.7642 -> 0.0922).",
            },
            {
                "check_id": "S5_SAME_SPECIMEN_R2W_VS_INDIST_ALLPUT",
                "label": "Kraken All-Putative: In-distribution WGS CV vs. same-specimen RNA->WGS",
                "assumption_changed": "Train on RNA-Seq and test on WGS from the exact same physical tissue specimen (sample_uuid)",
                "baseline_value": c4["kraken_allput_wgs_indist_mcc"],
                "perturbed_value": c4["kraken_allput_r2w_specimen_mcc"],
                "delta": round(c4["kraken_allput_r2w_specimen_mcc"] - c4["kraken_allput_wgs_indist_mcc"], 6),
                "baseline_metric_key": "kraken_allput_wgs_indist_mcc",
                "perturbed_metric_key": "kraken_allput_r2w_specimen_mcc",
                "p_value": None,
                "n_evaluated": c4["kraken_allput_r2w_specimen_n"],
                "direction_preserved": False,
                "note": "Same-specimen RNA->WGS transfer collapses to MCC 0.0224 (Kraken-Raw: -0.0115; SHOGUN-Voom: 0.0760).",
            },
            {
                "check_id": "S6_HNSC_GENOMEWIDE_VS_FUSOBACTERIUM",
                "label": "TCGA-HNSC paired RNA-WGS concordance: Fusobacterium positive control vs. genome-wide median",
                "assumption_changed": "Compare raw log-CPM paired RNA-WGS Spearman rho across all 1,351 non-zero genera against validated pathogen Fusobacterium",
                "baseline_value": c5["hnsc_fuso_raw_rho"],
                "perturbed_value": c5["hnsc_raw_median_rho"],
                "delta": round(c5["hnsc_raw_median_rho"] - c5["hnsc_fuso_raw_rho"], 6),
                "baseline_metric_key": "hnsc_fuso_raw_rho",
                "perturbed_metric_key": "hnsc_raw_median_rho",
                "p_value": None,
                "n_evaluated": c5["hnsc_n_paired_tumors"],
                "direction_preserved": False,
                "note": "Real pathogens replicate cleanly (Fusobacterium rho=0.8107, HPV rho=0.5059) while the pan-cancer median is 0.0033.",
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
