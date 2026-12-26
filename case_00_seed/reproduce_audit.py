#!/usr/bin/env python3
"""
Independent offline audit of the retracted seed paper:
Poore et al., Nature (2020), "Microbiome analyses of blood and tissues suggest
cancer diagnostic approach" (doi:10.1038/s41586-020-2095-1; PMC7500457;
retracted 2024-06-26, doi:10.1038/s41586-024-07656-x).

Runs directly on the unmodified Poore et al. (2020) TCGA Kraken and SHOGUN
matrices in data/case_00/ (or DATA_DIR) and writes deterministic results to
case_00_seed/audit_metrics.json.
"""

from __future__ import annotations

import json
import os
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score, matthews_corrcoef
from sklearn.model_selection import GroupKFold

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = Path(os.environ.get("DATA_DIR", str(Path(__file__).resolve().parent.parent / "data" / "case_00")))
OUT_JSON = Path(__file__).resolve().parent / "audit_metrics.json"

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
    "Alphapapillomavirus": "g__Alphapapillomavirus",
    "Fusobacterium": "g__Fusobacterium",
}


def load_matrices(data_dir: Path | None = None) -> dict[str, pd.DataFrame]:
    """Load the primary Poore et al. (2020) Kraken metadata and Voom All-Putative matrices."""
    d = Path(data_dir) if data_dir is not None else DATA_DIR
    return {
        "kraken_metadata": pd.read_csv(d / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0),
        "kraken_voom_all_putative": pd.read_csv(
            d / "Kraken-TCGA-Voom-SNM-All-Putative-Contaminants-Removed-Data.csv", index_col=0
        ),
    }


def find_col(columns: list[str], substring: str) -> str | None:
    for c in columns:
        if substring in c:
            return c
    return None


def eval_group_cv(
    X: np.ndarray,
    y: np.ndarray,
    groups: np.ndarray,
    n_splits: int = 3,
    n_estimators: int = 100,
    seed: int = 42,
) -> dict[str, float]:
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


def eval_group_cv_zeros_only(
    X_voom: np.ndarray,
    zero_mask: np.ndarray,
    y: np.ndarray,
    groups: np.ndarray,
    n_splits: int = 3,
    n_estimators: int = 100,
    seed: int = 42,
) -> dict[str, float]:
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


def eval_wgs_loco(
    X: np.ndarray,
    meta: pd.DataFrame,
    n_estimators: int = 100,
    seed: int = 42,
) -> dict[str, object]:
    wgs_mask = (meta["experimental_strategy"] == "WGS").values
    Xw = X[wgs_mask]
    mw = meta.loc[wgs_mask].copy()
    yw = mw["investigation"].values
    centers = mw["data_submitting_center_label"].values
    groups = mw["case_uuid"].values

    # In-distribution WGS baseline (3-fold GroupCase CV)
    in_dist = eval_group_cv(Xw, yw, groups, n_splits=3, n_estimators=n_estimators, seed=seed)

    # Leave-One-Center-Out (excluding held-out center patients from training to prevent patient leakage)
    all_true = []
    all_pred = []
    per_center = {}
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
        "wgs_in_dist_groupcase_cv": in_dist,
        "wgs_loco_pooled": {
            "n_eval": int(len(yt)),
            "n_classes_eval": int(len(np.unique(yt))),
            "accuracy": round(float(accuracy_score(yt, yp)), 4),
            "mcc": round(float(matthews_corrcoef(yt, yp)), 4),
        },
        "wgs_loco_by_center": per_center,
    }


def eval_cross_assay_same_patient(
    X: np.ndarray,
    meta: pd.DataFrame,
    n_estimators: int = 100,
    seed: int = 42,
) -> dict[str, object]:
    rna_mask = (meta["experimental_strategy"] == "RNA-Seq").values
    wgs_mask = (meta["experimental_strategy"] == "WGS").values

    rna_cases = set(meta.loc[rna_mask, "case_uuid"])
    wgs_cases = set(meta.loc[wgs_mask, "case_uuid"])
    shared_cases = rna_cases & wgs_cases

    rna_specimens = set(meta.loc[rna_mask, "sample_uuid"].dropna())
    wgs_specimens = set(meta.loc[wgs_mask, "sample_uuid"].dropna())
    shared_specimens = rna_specimens & wgs_specimens

    # RNA -> WGS (same patient, case_uuid)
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

    # Disjoint WGS -> RNA (test restricted to RNA-Seq samples from patients NOT in WGS, and classes in WGS)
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
        "rna_to_wgs_same_patient": {
            "n_train_rna": int(rna_mask.sum()),
            "n_test_wgs": int(len(t_r2w)),
            "n_classes_test": int(len(np.unique(t_r2w))),
            "accuracy": round(float(accuracy_score(t_r2w, p_r2w)), 4),
            "mcc": round(float(matthews_corrcoef(t_r2w, p_r2w)), 4),
        },
        "rna_to_wgs_same_specimen": {
            "n_train_rna": int(rna_mask.sum()),
            "n_test_wgs": int(len(t_spec)),
            "n_classes_test": int(len(np.unique(t_spec))),
            "accuracy": round(float(accuracy_score(t_spec, p_spec)), 4),
            "mcc": round(float(matthews_corrcoef(t_spec, p_spec)), 4),
        },
        "wgs_to_rna_disjoint_patient": {
            "n_train_wgs": int(wgs_mask.sum()),
            "n_test_rna": int(len(t_w2r)),
            "n_classes_test": int(len(np.unique(t_w2r))),
            "accuracy": round(float(accuracy_score(t_w2r, p_w2r)), 4),
            "mcc": round(float(matthews_corrcoef(t_w2r, p_w2r)), 4),
        },
    }


def one_way_r2_vectorized(X: np.ndarray, groups: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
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


def main() -> None:
    print("Loading Poore et al. (2020) TCGA Kraken metadata & matrices...")
    meta_k = pd.read_csv(DATA_DIR / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    kraken_raw = pd.read_csv(DATA_DIR / "Kraken-TCGA-Raw-Data-17625-Samples.csv", index_col=0)
    kraken_full = pd.read_csv(DATA_DIR / "Kraken-TCGA-Voom-SNM-Full-Data.csv", index_col=0)
    kraken_allput = pd.read_csv(
        DATA_DIR / "Kraken-TCGA-Voom-SNM-All-Putative-Contaminants-Removed-Data.csv",
        index_col=0,
    )
    kraken_ms = pd.read_csv(
        DATA_DIR / "Kraken-TCGA-Voom-SNM-Most-Stringent-Filtering-Data.csv",
        index_col=0,
    )
    likely_cols = list(
        pd.read_csv(
            DATA_DIR / "Kraken-TCGA-Voom-SNM-Likely-Contaminants-Removed-Data.csv",
            index_col=0,
            nrows=1,
        ).columns
    )
    plate_cols = list(
        pd.read_csv(
            DATA_DIR / "Kraken-TCGA-Voom-SNM-Plate-Center-Filtering-Data.csv",
            index_col=0,
            nrows=1,
        ).columns
    )

    assert (meta_k.index == kraken_raw.index).all()
    assert (meta_k.index == kraken_full.index).all()
    assert (meta_k.index == kraken_allput.index).all()
    assert (meta_k.index == kraken_ms.index).all()

    print("Loading Poore et al. (2020) TCGA SHOGUN metadata & matrices...")
    meta_s = pd.read_csv(DATA_DIR / "shogun" / "Metadata-TCGA-SHOGUN-13517-Samples.csv", index_col=0)
    shogun_raw = pd.read_csv(DATA_DIR / "shogun" / "SHOGUN-TCGA-Raw-Data-13517-Samples.csv", index_col=0)
    shogun_voom = pd.read_csv(
        DATA_DIR / "shogun" / "SHOGUN-TCGA-Voom-SNM-Quantile-Data-13517-Samples.csv",
        index_col=0,
    )
    assert (meta_s.index == shogun_raw.index).all()
    assert (meta_s.index == shogun_voom.index).all()

    # 1. Cohort & Decontamination Tier Inventory
    case_counts = meta_k["case_uuid"].value_counts()
    rna_meta = meta_k[meta_k["experimental_strategy"] == "RNA-Seq"]
    wgs_meta = meta_k[meta_k["experimental_strategy"] == "WGS"]
    rna_centers_per_cancer = rna_meta.groupby("investigation")["data_submitting_center_label"].nunique()
    wgs_centers_per_cancer = wgs_meta.groupby("investigation")["data_submitting_center_label"].nunique()

    tiers = {
        "Kraken-Raw": list(kraken_raw.columns),
        "Voom-SNM-Full": list(kraken_full.columns),
        "Likely-Contaminants-Removed": likely_cols,
        "All-Putative-Contaminants-Removed": list(kraken_allput.columns),
        "Plate-Center-Filtering": plate_cols,
        "Most-Stringent-Filtering": list(kraken_ms.columns),
    }
    tier_inventory = {}
    for name, cols in tiers.items():
        tier_inventory[name] = {
            "n_features": len(cols),
            "pct_of_raw": round(100.0 * len(cols) / len(kraken_raw.columns), 2),
            "n_synthetic_spike_ins": sum(1 for c in ALL_SPIKE_IN_COLS if c in cols),
            "retains_Alphapapillomavirus": find_col(cols, "g__Alphapapillomavirus") is not None,
            "retains_Fusobacterium": find_col(cols, "g__Fusobacterium") is not None,
        }

    inventory = {
        "kraken_n_samples": int(len(meta_k)),
        "kraken_n_features_raw": int(kraken_raw.shape[1]),
        "kraken_n_cancer_types": int(meta_k["investigation"].nunique()),
        "kraken_n_unique_patients": int(meta_k["case_uuid"].nunique()),
        "kraken_pct_multi_sample_patients": round(
            100.0 * float((case_counts >= 2).mean()), 2
        ),
        "kraken_n_rna_seq": int(len(rna_meta)),
        "kraken_n_wgs": int(len(wgs_meta)),
        "kraken_n_centers": int(meta_k["data_submitting_center_label"].nunique()),
        "rna_cancer_types_with_ge2_centers": int((rna_centers_per_cancer >= 2).sum()),
        "rna_cancer_types_total": int(len(rna_centers_per_cancer)),
        "wgs_cancer_types_with_ge2_centers": int((wgs_centers_per_cancer >= 2).sum()),
        "wgs_cancer_types_total": int(len(wgs_centers_per_cancer)),
        "kraken_raw_exact_zero_pct": round(
            100.0 * float((kraken_raw.values == 0).mean()), 2
        ),
        "shogun_n_samples": int(len(meta_s)),
        "shogun_n_features": int(shogun_raw.shape[1]),
        "shogun_n_cancer_types": int(meta_s["investigation"].nunique()),
        "shogun_raw_exact_zero_pct": round(
            100.0 * float((shogun_raw.values == 0).mean()), 2
        ),
        "decontamination_tiers": tier_inventory,
    }

    # 2. Test 1: Supervised Voom-SNM Target Leakage
    print("Running Test 1: Supervised Voom-SNM leakage (spike-ins & exact raw zeros)...")
    y_k = meta_k["investigation"].values
    g_k = meta_k["case_uuid"].values

    X_spikes_all = kraken_ms[MS_SPIKE_IN_COLS].values.astype(np.float32)
    spikes_all_res = eval_group_cv(X_spikes_all, y_k, g_k)

    unc_mask = (meta_k["data_submitting_center_label"] == "University of North Carolina").values
    spikes_unc_res = eval_group_cv(X_spikes_all[unc_mask], y_k[unc_mask], g_k[unc_mask])

    lib_size_unc = kraken_raw.values[unc_mask].sum(axis=1, keepdims=True).astype(np.float32)
    lib_size_unc_res = eval_group_cv(lib_size_unc, y_k[unc_mask], g_k[unc_mask])

    # Exact-raw-zeros leakage in SHOGUN-Voom-SNM-Quantile (all 1,594 features; medians computed inside folds)
    s_raw_vals = shogun_raw.values
    s_voom_vals = shogun_voom.values.astype(np.float32)
    s_zero_mask = s_raw_vals == 0
    X_s_binary = (~s_zero_mask).astype(np.float32)
    y_s = meta_s["investigation"].values
    g_s = meta_s["case_uuid"].values

    shogun_zeros_only_res = eval_group_cv_zeros_only(s_voom_vals, s_zero_mask, y_s, g_s)
    shogun_raw_binary_res = eval_group_cv(X_s_binary, y_s, g_s)

    # Exact-raw-zeros leakage in Kraken-Voom-SNM-Full (all 1,795 shared features; medians computed inside folds)
    shared_k_cols = [c for c in kraken_full.columns if c in kraken_raw.columns]
    k_raw_sub = kraken_raw[shared_k_cols].values
    k_voom_sub = kraken_full[shared_k_cols].values.astype(np.float32)
    k_zero_mask = k_raw_sub == 0
    X_k_binary = (~k_zero_mask).astype(np.float32)

    kraken_zeros_only_res = eval_group_cv_zeros_only(k_voom_sub, k_zero_mask, y_k, g_k)
    kraken_raw_binary_res = eval_group_cv(X_k_binary, y_k, g_k)

    voom_snm_leakage = {
        "spike_ins_only_all_samples_groupcase_cv": spikes_all_res,
        "spike_ins_only_within_unc_groupcase_cv": spikes_unc_res,
        "within_unc_library_size_only_groupcase_cv": lib_size_unc_res,
        "shogun_voom_all_1594_exact_raw_zeros_only": {
            **shogun_zeros_only_res,
            "exact_zero_cell_pct": inventory["shogun_raw_exact_zero_pct"],
        },
        "shogun_raw_all_1594_binary_presence": shogun_raw_binary_res,
        "kraken_voom_full_exact_raw_zeros_only": {
            **kraken_zeros_only_res,
            "n_shared_features": len(shared_k_cols),
            "exact_zero_cell_pct": round(100.0 * float(k_zero_mask.mean()), 2),
        },
        "kraken_raw_full_binary_presence": kraken_raw_binary_res,
    }

    # 3. Test 2: Batch Confounding vs. Disease Variance (WGS-only where centers & cancers overlap)
    print("Running Test 2: Batch vs. disease R^2 within WGS...")
    wgs_idx = (meta_k["experimental_strategy"] == "WGS").values
    X_k_raw_log_wgs = np.log1p(kraken_raw.values[wgs_idx].astype(np.float64))
    wgs_centers = meta_k.loc[wgs_idx, "data_submitting_center_label"].values
    wgs_cancers = meta_k.loc[wgs_idx, "investigation"].values

    r2_center_wgs, adj_r2_center_wgs, n_wgs_centers = one_way_r2_vectorized(X_k_raw_log_wgs, wgs_centers)
    r2_cancer_wgs, adj_r2_cancer_wgs, n_wgs_cancers = one_way_r2_vectorized(X_k_raw_log_wgs, wgs_cancers)
    nonzero_var = (X_k_raw_log_wgs.var(axis=0) > 0)

    # Also full-cohort batch (center|strategy|platform) vs cancer type on Kraken-Raw log1p
    batch_key_all = (
        meta_k["data_submitting_center_label"].astype(str)
        + "|"
        + meta_k["experimental_strategy"].astype(str)
        + "|"
        + meta_k["platform"].astype(str)
    ).values
    X_k_raw_log_all = np.log1p(kraken_raw.values.astype(np.float64))
    r2_batch_all, adj_r2_batch_all, n_batch_combos = one_way_r2_vectorized(X_k_raw_log_all, batch_key_all)
    r2_cancer_all, adj_r2_cancer_all, n_all_cancers = one_way_r2_vectorized(X_k_raw_log_all, y_k)

    batch_variance = {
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

    # 4. Test 3: Assay-Matched WGS-Only LOCO & Same-Patient Cross-Assay Transfer
    print("Running Test 3: WGS-only LOCO & Same-patient RNA<->WGS transfer...")
    X_k_raw_f = kraken_raw.values.astype(np.float32)
    X_k_allput_f = kraken_allput.values.astype(np.float32)

    transfer_tests = {
        "kraken_raw": {
            "wgs_loco": eval_wgs_loco(X_k_raw_f, meta_k),
            "cross_assay": eval_cross_assay_same_patient(X_k_raw_f, meta_k),
        },
        "kraken_voom_snm_all_putative": {
            "wgs_loco": eval_wgs_loco(X_k_allput_f, meta_k),
            "cross_assay": eval_cross_assay_same_patient(X_k_allput_f, meta_k),
        },
        "shogun_voom_snm_quantile": {
            "wgs_loco": eval_wgs_loco(s_voom_vals, meta_s),
            "cross_assay": eval_cross_assay_same_patient(s_voom_vals, meta_s),
        },
    }

    # 5. Test 4: Paired Same-Tumor RNA-Seq vs. WGS DNA Concordance (TCGA-HNSC)
    print("Running Test 4: Paired same-tumor RNA-Seq vs. WGS DNA concordance (TCGA-HNSC)...")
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

    pos_controls = {}
    for label, substr in POS_CONTROL_SUBSTRINGS.items():
        col_raw = find_col(list(kraken_raw.columns), substr)
        if col_raw is not None:
            raw_rna_c = np.log2(
                (kraken_raw.loc[rna_ids, col_raw] / raw_totals.loc[rna_ids] * 1e6) + 1.0
            )
            raw_wgs_c = np.log2(
                (kraken_raw.loc[wgs_ids, col_raw] / raw_totals.loc[wgs_ids] * 1e6) + 1.0
            )
            r_res = stats.spearmanr(raw_rna_c.values, raw_wgs_c.values)
            entry = {
                "column": col_raw,
                "raw_logcpm_rho": round(float(r_res.statistic), 4),
                "raw_logcpm_p": float(f"{r_res.pvalue:.3e}"),
                "retained_in_all_putative": col_raw in kraken_allput.columns,
                "retained_in_most_stringent": find_col(list(kraken_ms.columns), substr) is not None,
            }
            if col_raw in kraken_full.columns:
                vf_res = stats.spearmanr(
                    kraken_full.loc[rna_ids, col_raw].values,
                    kraken_full.loc[wgs_ids, col_raw].values,
                )
                entry["voom_full_rho"] = round(float(vf_res.statistic), 4)
                entry["voom_full_p"] = float(f"{vf_res.pvalue:.3e}")
            if col_raw in kraken_allput.columns:
                va_res = stats.spearmanr(
                    kraken_allput.loc[rna_ids, col_raw].values,
                    kraken_allput.loc[wgs_ids, col_raw].values,
                )
                entry["voom_allput_rho"] = round(float(va_res.statistic), 4)
                entry["voom_allput_p"] = float(f"{va_res.pvalue:.3e}")
            pos_controls[label] = entry

    paired_hnsc_concordance = {
        "n_paired_primary_tumors": int(len(paired_cases)),
        "n_shared_all_putative_genera": int(len(shared_ap_cols)),
        "raw_logcpm_n_finite": int(len(raw_rhos)),
        "raw_logcpm_median_rho": round(float(np.median(raw_rhos)), 4),
        "raw_logcpm_pct_rho_gt_0_2": round(
            100.0 * float(np.mean(np.array(raw_rhos) > 0.2)), 2
        ),
        "voom_allput_n_finite": int(len(voom_rhos)),
        "voom_allput_median_rho": round(float(np.median(voom_rhos)), 4),
        "voom_allput_pct_rho_gt_0_2": round(
            100.0 * float(np.mean(np.array(voom_rhos) > 0.2)), 2
        ),
        "positive_controls": pos_controls,
    }

    metrics = {
        "seed_paper": {
            "title": "Microbiome analyses of blood and tissues suggest cancer diagnostic approach",
            "authors": "Poore et al.",
            "journal": "Nature",
            "pub_year": 2020,
            "pub_date": "2020-03-11",
            "doi": "10.1038/s41586-020-2095-1",
            "pmcid": "PMC7500457",
            "pmid": "32214244",
            "retracted": True,
            "retraction_date": "2024-06-26",
            "retraction_doi": "10.1038/s41586-024-07656-x",
        },
        "inventory": inventory,
        "voom_snm_leakage": voom_snm_leakage,
        "batch_variance": batch_variance,
        "transfer_tests": transfer_tests,
        "paired_hnsc_concordance": paired_hnsc_concordance,
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote deterministic audit metrics to {OUT_JSON}")
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
