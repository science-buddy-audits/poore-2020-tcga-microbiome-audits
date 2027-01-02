#!/usr/bin/env python3
"""Independent offline audit reproduction script for Case 11 (PMC8528855, ISME J 2021).

Audits Zhu et al., Compositional and genetic alterations in Graves' disease gut microbiome
reveal specific diagnostic biomarkers (The ISME Journal, 2021). Reads the authors'
`zhjch321123/Graves_Disease_Microbiome` release from DATA_DIR and writes flat deterministic
metrics to `audit_metrics.json` and aggregate summaries to `intermediate_results.json`.

All core analytical stages are exposed as modular, callable functions so `analysis.ipynb`
and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import rdata
from rdata.conversion import DEFAULT_CLASS_MAP
from scipy import stats
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

CASE_ID = "case_11"
CASE_DIR = Path(__file__).resolve().parent


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_11 data directory respecting DATA_DIR and published/workspace fallbacks."""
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


def _r6(v: float | int) -> float | int:
    if isinstance(v, (np.integer, int)):
        return int(v)
    return round(float(v), 6)


def _clean_id(s: object) -> str:
    return str(s).strip().strip('"').strip("'")


def _perm_r2(D: np.ndarray, X: np.ndarray, n_perm: int = 399, seed: int = 42) -> tuple[float, float]:
    D = np.asarray(D, dtype=float)
    n = D.shape[0]
    H = np.eye(n) - np.ones((n, n)) / n
    G = H @ (-0.5 * D**2) @ H
    sst = np.trace(G)

    def _calc(Xm: np.ndarray) -> float:
        return float(np.trace((Xm @ np.linalg.pinv(Xm)) @ G) / sst)

    r2 = _calc(X)
    rng = np.random.default_rng(seed)
    cnt = sum(1 for _ in range(n_perm) if _calc(X[rng.permutation(n)]) >= r2)
    return r2, (cnt + 1) / (n_perm + 1)


def _perm_partial(
    D: np.ndarray, X_red: np.ndarray, X_add: np.ndarray, n_perm: int = 399, seed: int = 42
) -> tuple[float, float]:
    D = np.asarray(D, dtype=float)
    n = D.shape[0]
    H = np.eye(n) - np.ones((n, n)) / n
    G = H @ (-0.5 * D**2) @ H
    sst = np.trace(G)
    ss_r = float(np.trace((X_red @ np.linalg.pinv(X_red)) @ G))

    def _calc_add(Xa: np.ndarray) -> float:
        Xf = np.column_stack([X_red, Xa])
        return float((np.trace((Xf @ np.linalg.pinv(Xf)) @ G) - ss_r) / sst)

    r2_a = _calc_add(X_add)
    rng = np.random.default_rng(seed)
    cnt = sum(1 for _ in range(n_perm) if _calc_add(X_add[rng.permutation(n)]) >= r2_a)
    return r2_a, (cnt + 1) / (n_perm + 1)


def _load_info(base: Path) -> pd.DataFrame:
    info_raw = pd.read_excel(base / "Part_01" / "Grave_patients_Infro.xlsx", sheet_name="TEST_GROUP")
    info = info_raw.iloc[1:].copy().reset_index(drop=True)
    info.columns = [
        str(info_raw.iloc[0, i]).strip() if pd.notna(info_raw.iloc[0, i]) else str(info_raw.columns[i]).strip()
        for i in range(info_raw.shape[1])
    ]
    for c in ["Age", "BMI", "FT3 (pmol/l)", "FT4 (pmol/l)", "TSH (mlU/L)", "TPO-Ab ( lU/ml)", "TRAb ( lU/ml)"]:
        info[c] = pd.to_numeric(
            info[c].astype(str).str.replace("<", "", regex=False).str.replace(">", "", regex=False),
            errors="coerce",
        )
    info["old_s"] = info["old Sample ID"].map(_clean_id)
    info["grp_s"] = info["GROUP_ID"].map(_clean_id)
    return info


def audit_cohort_and_diversity(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit Hainan cohort counts, covariate balance, Shannon diversity, and marginal/partial PERMANOVA."""
    warnings.filterwarnings("ignore")
    base = resolve_data_dir(data_dir) / "Graves_Disease_Microbiome"
    info = _load_info(base)

    cohort_counts = {str(k): int(v) for k, v in info["Degree"].value_counts().items()}
    p_age = float(stats.kruskal(*[d["Age"].dropna() for _, d in info.groupby("Degree")]).pvalue)
    p_bmi = float(stats.kruskal(*[d["BMI"].dropna() for _, d in info.groupby("Degree")]).pvalue)
    p_sex = float(stats.chi2_contingency(pd.crosstab(info["Degree"], info["Gender"]))[1])

    shan = pd.read_csv(base / "Part_02" / "shannon.csv")
    shan.columns = ["Sample", "shannon"]
    shan["Sample"] = shan["Sample"].map(_clean_id)
    shan["grp"] = shan["Sample"].str.extract(r"^([A-Za-z]+)")
    p_shan_co_gr = float(
        stats.mannwhitneyu(shan.loc[shan["grp"] == "CO", "shannon"], shan.loc[shan["grp"] == "GR", "shannon"]).pvalue
    )
    p_shan_gs_gr = float(
        stats.mannwhitneyu(shan.loc[shan["grp"] == "GS", "shannon"], shan.loc[shan["grp"] == "GR", "shannon"]).pvalue
    )

    df_ait = pd.read_csv(base / "Part_02" / "Aitchison_distance.txt", sep="\t", index_col=0)
    df_ait.index = [_clean_id(i) for i in df_ait.index]
    df_ait.columns = [_clean_id(c) for c in df_ait.columns]
    meta_g = info.set_index("grp_s").loc[df_ait.index]
    X_dis = pd.get_dummies(meta_g["Degree"], drop_first=False).values.astype(float)
    r2_ait, p_ait = _perm_r2(df_ait.values, X_dis, n_perm=399, seed=42)

    meta_c = meta_g.dropna(subset=["Age", "BMI", "Gender", "Degree"])
    D_c = df_ait.loc[meta_c.index, meta_c.index].values
    X_cov = np.column_stack(
        [
            np.ones(len(meta_c)),
            meta_c["Age"].values,
            meta_c["BMI"].values,
            (meta_c["Gender"] == "F").astype(float).values,
        ]
    )
    X_add = pd.get_dummies(meta_c["Degree"], drop_first=True).values.astype(float)
    r2_ait_adj, p_ait_adj = _perm_partial(D_c, X_cov, X_add, n_perm=399, seed=42)

    df_bc = pd.read_csv(base / "Part_02" / "tax_bray.dist.txt", sep="\t", index_col=0)
    df_bc.index = [_clean_id(i) for i in df_bc.index]
    df_bc.columns = [_clean_id(c) for c in df_bc.columns]
    r2_bc, p_bc = _perm_r2(df_bc.loc[meta_g.index, meta_g.index].values, X_dis, n_perm=399, seed=42)

    return {
        "n_total": int(len(info)),
        "n_ph1_mild_gd": int(cohort_counts.get("Ph1", 0)),
        "n_health": int(cohort_counts.get("Health", 0)),
        "n_ph2_severe_gd": int(cohort_counts.get("Ph2", 0)),
        "age_kw_p": _r6(p_age),
        "bmi_kw_p": _r6(p_bmi),
        "sex_chi2_p": _r6(p_sex),
        "aitchison_permanova_r2": _r6(r2_ait),
        "aitchison_permanova_p": _r6(p_ait),
        "aitchison_permanova_adj_r2": _r6(r2_ait_adj),
        "aitchison_permanova_adj_p": _r6(p_ait_adj),
        "bray_curtis_permanova_r2": _r6(r2_bc),
        "bray_curtis_permanova_p": _r6(p_bc),
        "shannon_co_vs_gr_mw_p": _r6(p_shan_co_gr),
        "shannon_gs_vs_gr_mw_p": _r6(p_shan_gs_gr),
    }


def audit_saved_rdata_models(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit all 5 authors' saved .RData Random Forest classifiers in Part_04."""
    warnings.filterwarnings("ignore")
    base = resolve_data_dir(data_dir) / "Graves_Disease_Microbiome"
    cmap = dict(DEFAULT_CLASS_MAP)
    for k in [
        "parseData",
        "srcfile",
        "srcfilecopy",
        "srcref",
        "ranger",
        "ranger.forest",
        "roc",
        "table",
        "POSIXct",
        "POSIXt",
        "confusionMatrix",
    ]:
        cmap[k] = lambda obj, attrs: {"_rclass": attrs.get("class", None), "obj": obj}

    out: dict[str, Any] = {}
    specs = [
        ("combined", "All_all_rf_clf_res.2foldcv.RData"),
        ("bins_mags", "bins_rf_clf_res.RData"),
        ("species", "species_rf_clf_res.RData"),
        ("genes", "genes_rf_clf_res.RData"),
        ("snps", "snp_rf_clf_res.RData"),
    ]
    for slug, fn in specs:
        parsed = rdata.parser.parse_file(base / "Part_04" / fn)
        cur = parsed.object
        objs = {}
        while cur is not None and cur.value is not None:
            objs[cur.tag.value.value.decode("utf-8", "replace")] = rdata.conversion.convert(
                cur.value[0], constructor_dict=cmap
            )
            cur = cur.value[1] if len(cur.value) > 1 else None
        rf = objs["rf_clf_model"]
        y = np.asarray(rf["y"], dtype=str)
        prob_da = rf["probabilities"]
        probs = np.asarray(prob_da.values, dtype=float)
        cls = [str(c) for c in prob_da.coords[prob_da.dims[1]].values]
        pdf = pd.DataFrame(probs, columns=cls)
        acc = float((np.asarray(rf["predicted"], dtype=str) == y).mean())
        m_gr = np.isin(y, ["Health", "GR"])
        m_gs = np.isin(y, ["Health", "GS"])
        auc_gr = float(roc_auc_score((y[m_gr] == "GR").astype(int), pdf.loc[m_gr, "GR"]))
        auc_gs = float(roc_auc_score((y[m_gs] == "GS").astype(int), pdf.loc[m_gs, "GS"]))
        y_idx = np.array([cls.index(v) for v in y])
        auc_ovr = float(roc_auc_score(y_idx, probs, multi_class="ovr", average="macro"))

        out[f"saved_{slug}_n"] = int(len(y))
        out[f"saved_{slug}_n_health_vs_gr"] = int(m_gr.sum())
        out[f"saved_{slug}_cv_folds"] = int(rf["nfolds"][0])
        out[f"saved_{slug}_n_features"] = int(rf["importances"].shape[0])
        out[f"saved_{slug}_accuracy"] = _r6(acc)
        out[f"saved_{slug}_health_vs_gr_auc"] = _r6(auc_gr)
        out[f"saved_{slug}_health_vs_gs_auc"] = _r6(auc_gs)
        out[f"saved_{slug}_ovr_3class_auc"] = _r6(auc_ovr)
    return out


def audit_within_hainan_nested_cv(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit leak-free within-Hainan 5x3 nested CV on Part_02 Species and MAG CLR matrices (GR vs CO)."""
    warnings.filterwarnings("ignore")
    base = resolve_data_dir(data_dir) / "Graves_Disease_Microbiome"

    def _nested(fn: str) -> tuple[int, float, float]:
        df = pd.read_csv(base / "Part_02" / fn, sep="\t", index_col=0).T
        df.index = [_clean_id(i) for i in df.index]
        pref = pd.Series(df.index, index=df.index).str.extract(r"^([A-Za-z]+)")[0]
        mk = pref.isin(["GR", "CO"]).values
        Xm = df.loc[mk].apply(pd.to_numeric, errors="coerce").fillna(0).values.astype(np.float32)
        yb = (pref.loc[mk] == "GR").astype(int).values
        rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=3, random_state=42)
        a_full, a_top = [], []
        for tr, te in rskf.split(Xm, yb):
            rf1 = RandomForestClassifier(n_estimators=200, random_state=42, n_jobs=1).fit(Xm[tr], yb[tr])
            a_full.append(roc_auc_score(yb[te], rf1.predict_proba(Xm[te])[:, 1]))
            idx = np.argsort(rf1.feature_importances_)[-min(32, Xm.shape[1]) :]
            rf2 = RandomForestClassifier(n_estimators=200, random_state=42, n_jobs=1).fit(Xm[tr][:, idx], yb[tr])
            a_top.append(roc_auc_score(yb[te], rf2.predict_proba(Xm[te][:, idx])[:, 1]))
        return int(len(yb)), float(_r6(np.mean(a_full))), float(_r6(np.mean(a_top)))

    sp_n, sp_full, sp_top = _nested("tax_clr_ab.txt")
    mag_n, mag_full, mag_top = _nested("mag_clr.txt")
    return {
        "nested_species_n": sp_n,
        "nested_species_full_auc": sp_full,
        "nested_species_top32_infold_auc": sp_top,
        "nested_mags_n": mag_n,
        "nested_mags_full_auc": mag_full,
        "nested_mags_top32_infold_auc": mag_top,
    }


def audit_cross_disease_5mag_batch(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit Part_04 5-MAG cross-disease negative controls (Healthy vs External) and raw scale ratio."""
    warnings.filterwarnings("ignore")
    base = resolve_data_dir(data_dir) / "Graves_Disease_Microbiome"

    xl_dm = pd.ExcelFile(base / "Part_04" / "Disease_meta_analysis.xlsx")
    gdf = xl_dm.parse("GROUP")
    gdf["Sample"] = gdf["Sample"].map(_clean_id)
    gmap = gdf.set_index("Sample")["Model"]
    mag_sh = xl_dm.parse("MAG")
    mag_sh.columns = [_clean_id(c) for c in mag_sh.columns]
    scols = [c for c in mag_sh.columns if c in gmap.index]
    num_m = mag_sh[scols].apply(pd.to_numeric, errors="coerce")
    is_raw = (num_m.min(axis=1) >= 0) & (num_m.max(axis=1) <= 10.0) & num_m.notna().all(axis=1)
    raw_df = num_m[is_raw].copy()
    raw_df.index = mag_sh.loc[is_raw, "BIN_ID"].map(_clean_id)
    coh_means = raw_df.sum(axis=0).groupby(gmap.loc[scols]).mean()
    scale_ratio = float(coh_means.max() / coh_means.min())
    gd_gr_count = int(sum(s[:2] == "GR" for s in gmap[gmap == "GD"].index))

    five = ["BIN0001", "BIN0002", "BIN0019", "BIN0049", "BIN0065"]
    raw5 = raw_df.loc[five].T
    y_raw = gmap.loc[raw5.index]
    y_raw_pd = y_raw.replace({"PA": "PD", "PB": "PD"})

    auc_sh = xl_dm.parse("AUC")
    auc_sh.columns = [_clean_id(c) for c in auc_sh.columns]
    auc_samps = [c for c in auc_sh.columns[9:] if c in gmap.index]
    auc5 = (
        auc_sh[auc_sh["MAG"].map(_clean_id).isin(five)]
        .set_index("MAG")[auc_samps]
        .T.apply(pd.to_numeric, errors="coerce")
        .fillna(0)
    )
    y_auc = gmap.loc[auc_samps]
    y_auc_pd = y_auc.replace({"PA": "PD", "PB": "PD"})

    def _cv_pair(X: pd.DataFrame, y: pd.Series, g1: str, g2: str) -> tuple[int, float, float]:
        mk = y.isin([g1, g2])
        Xp = X.loc[mk].values
        yp = (y.loc[mk] == g1).astype(int).values
        rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=5, random_state=42)
        ar, al = [], []
        for tr, te in rskf.split(Xp, yp):
            ar.append(
                roc_auc_score(
                    yp[te],
                    RandomForestClassifier(n_estimators=200, random_state=42, n_jobs=1)
                    .fit(Xp[tr], yp[tr])
                    .predict_proba(Xp[te])[:, 1],
                )
            )
            al.append(
                roc_auc_score(
                    yp[te],
                    make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000))
                    .fit(Xp[tr], yp[tr])
                    .predict_proba(Xp[te])[:, 1],
                )
            )
        return int(len(yp)), float(_r6(np.mean(ar))), float(_r6(np.mean(al)))

    out: dict[str, Any] = {
        "meta_n_samples": int(len(scols)),
        "raw_mag_cohort_scale_ratio_max_to_min": round(scale_ratio, 2),
        "meta_gd_gr_count": gd_gr_count,
    }
    pairs = [
        ("clr_gd_vs_pd", auc5, y_auc_pd, "GD", "PD"),
        ("clr_neg_hainan_co_vs_pd", auc5, y_auc_pd, "CO", "PD"),
        ("clr_neg_hainan_co_vs_ext_hb", auc5, y_auc, "CO", "HB"),
        ("clr_within_hainan_gd_vs_co", auc5, y_auc, "GD", "CO"),
        ("raw_gd_vs_pd", raw5, y_raw_pd, "GD", "PD"),
        ("raw_neg_hainan_co_vs_pd", raw5, y_raw_pd, "CO", "PD"),
        ("raw_neg_hainan_co_vs_ext_hb", raw5, y_raw, "CO", "HB"),
        ("raw_within_hainan_gd_vs_co", raw5, y_raw, "GD", "CO"),
    ]
    for slug, Xmat, yser, g1, g2 in pairs:
        n_p, rf_a, lr_a = _cv_pair(Xmat, yser, g1, g2)
        out[f"{slug}_n"] = n_p
        out[f"{slug}_rf_auc"] = rf_a
        out[f"{slug}_lr_auc"] = lr_a
    return out


def audit_snp_zero_inflation(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit Part_03 SNP_profile.xlsx zero-inflation and monotonic BH-FDR tests."""
    warnings.filterwarnings("ignore")
    base = resolve_data_dir(data_dir) / "Graves_Disease_Microbiome"
    info = _load_info(base)
    snp_df = pd.read_excel(base / "Part_03" / "SNP_profile.xlsx")
    old_to_deg = dict(zip(info["old_s"], info["Degree"]))
    snp_cols = [c for c in snp_df.columns if _clean_id(c) in old_to_deg]
    V = snp_df[snp_cols].apply(pd.to_numeric, errors="coerce").values
    snp_zero_frac = float((V == 0).mean())
    s_deg = np.array([old_to_deg[_clean_id(c)] for c in snp_cols])
    ih, ip1, ip2 = np.where(s_deg == "Health")[0], np.where(s_deg == "Ph1")[0], np.where(s_deg == "Ph2")[0]
    p_h_p2 = np.nan_to_num(stats.mannwhitneyu(V[:, ih], V[:, ip2], axis=1, method="asymptotic").pvalue, nan=1.0)
    p_p1_p2 = np.nan_to_num(stats.mannwhitneyu(V[:, ip1], V[:, ip2], axis=1, method="asymptotic").pvalue, nan=1.0)
    q_h_p2 = multipletests(p_h_p2, method="fdr_bh")[1]
    q_p1_p2 = multipletests(p_p1_p2, method="fdr_bh")[1]
    mh, mp1, mp2 = V[:, ih].mean(axis=1), V[:, ip1].mean(axis=1), V[:, ip2].mean(axis=1)
    mono = ((mh > mp1) & (mp1 > mp2)) | ((mh < mp1) & (mp1 < mp2))
    snp_fdr_mono = int(((q_h_p2 < 0.05) & (q_p1_p2 < 0.05) & mono).sum())

    return {
        "snp_n_sites": int(V.shape[0]),
        "snp_n_samples": int(V.shape[1]),
        "snp_exact_zero_fraction": _r6(snp_zero_frac),
        "snp_fdr_monotonic_sites": snp_fdr_mono,
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    c_div = audit_cohort_and_diversity(data_dir)
    c_rf = audit_saved_rdata_models(data_dir)
    c_nest = audit_within_hainan_nested_cv(data_dir)
    c_cd = audit_cross_disease_5mag_batch(data_dir)
    c_snp = audit_snp_zero_inflation(data_dir)

    metrics: dict[str, Any] = {}
    for block in (c_div, c_rf, c_nest, c_cd, c_snp):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "hainan_test_group": {
                "eligible_n": c_div["n_total"],
                "evaluated_n": c_div["n_total"],
                "events": c_div["n_ph1_mild_gd"] + c_div["n_ph2_severe_gd"],
                "non_events": c_div["n_health"],
                "note": "Hainan discovery cohort (N=162: 64 Ph1 mild GD I, 36 Ph2 severe GD II, 62 Health; Results prose swaps 36 and 64).",
            },
            "hainan_severe_gd_vs_health": {
                "eligible_n": c_nest["nested_species_n"],
                "evaluated_n": c_nest["nested_species_n"],
                "events": c_div["n_ph2_severe_gd"],
                "non_events": c_div["n_health"],
                "note": "Severe GD (GR, n=36) vs Healthy controls (CO, n=62) in Hainan cohort (N=98).",
            },
            "saved_rdata_single_modality": {
                "eligible_n": c_div["n_total"],
                "evaluated_n": c_rf["saved_bins_mags_n"],
                "note": "Authors' saved single-modality .RData models evaluate N=140 (5-fold CV) vs N=162 (2-fold CV) for combined.",
            },
            "cross_disease_meta_hainan_co_vs_ext_hb": {
                "eligible_n": c_cd["clr_neg_hainan_co_vs_ext_hb_n"],
                "evaluated_n": c_cd["clr_neg_hainan_co_vs_ext_hb_n"],
                "events": c_div["n_health"],
                "non_events": c_cd["clr_neg_hainan_co_vs_ext_hb_n"] - c_div["n_health"],
                "note": "Negative control: Hainan healthy controls (CO, n=62) vs external healthy controls (HB, n=30) in Disease_meta_analysis.xlsx.",
            },
            "cross_disease_meta_gd_vs_pd": {
                "eligible_n": c_cd["clr_gd_vs_pd_n"],
                "evaluated_n": c_cd["clr_gd_vs_pd_n"],
                "events": c_cd["meta_gd_gr_count"],
                "non_events": c_cd["clr_gd_vs_pd_n"] - c_cd["meta_gd_gr_count"],
                "note": "Cross-cohort 5-MAG GD (36 severe GR only) vs external Parkinson's disease (PD, n=63).",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_permutations": 399,
            "n_splits": 5,
            "alpha": 0.05,
            "estimator": "Saved RData RF rescoring + 5x3 nested RF (200 trees) + 5x5 CV RF/LR + 399-perm PERMANOVA",
            "notes": "All random seeds fixed at 42; pure-Python rdata parsing of Part_04 .RData objects.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_SAVED_COMBINED_VS_MAGS_GR_AUC",
                "label": "Saved .RData severe GD vs Health AUC: Single-modality MAGs vs 4-modality Combined",
                "assumption_changed": "Compare authors' saved combined .RData (N=162, 2-fold CV) against single-modality MAGs .RData (N=140, 5-fold CV)",
                "baseline_value": float(c_rf["saved_bins_mags_health_vs_gr_auc"]),
                "perturbed_value": float(c_rf["saved_combined_health_vs_gr_auc"]),
                "delta": round(float(c_rf["saved_combined_health_vs_gr_auc"]) - float(c_rf["saved_bins_mags_health_vs_gr_auc"]), 6),
                "baseline_metric_key": "saved_bins_mags_health_vs_gr_auc",
                "perturbed_metric_key": "saved_combined_health_vs_gr_auc",
                "p_value": None,
                "n_evaluated": c_rf["saved_combined_n_health_vs_gr"],
                "direction_preserved": False,
                "note": "Saved 8,044-feature 2-fold combined model (0.9261, N=162) trails saved 181-feature 5-fold MAG-only model (0.9474, N=140) under unequal designs; the claimed 32-marker 0.9808 model is undeposited.",
            },
            {
                "check_id": "S2_CROSS_COHORT_GD_VS_PD_NEG_CONTROL",
                "label": "5-MAG CLR RF AUC: GD vs PD claim vs Healthy Hainan CO vs PD negative control",
                "assumption_changed": "Replace Graves' disease patients (GR) with Healthy Hainan controls (CO) against external PD",
                "baseline_value": float(c_cd["clr_gd_vs_pd_rf_auc"]),
                "perturbed_value": float(c_cd["clr_neg_hainan_co_vs_pd_rf_auc"]),
                "delta": round(float(c_cd["clr_neg_hainan_co_vs_pd_rf_auc"]) - float(c_cd["clr_gd_vs_pd_rf_auc"]), 6),
                "baseline_metric_key": "clr_gd_vs_pd_rf_auc",
                "perturbed_metric_key": "clr_neg_hainan_co_vs_pd_rf_auc",
                "p_value": None,
                "n_evaluated": c_cd["clr_neg_hainan_co_vs_pd_n"],
                "direction_preserved": False,
                "note": "Healthy Hainan controls separate PD even better in CLR space (0.9992) than GD does (0.9948), undermining cross-cohort disease specificity.",
            },
            {
                "check_id": "S3_CROSS_COHORT_HEALTHY_VS_HEALTHY",
                "label": "5-MAG CLR RF AUC: Within-Hainan GD vs CO vs Hainan Healthy vs External Healthy (HB)",
                "assumption_changed": "Compare healthy controls across two different cohorts (CO vs HB) using the 5 GD MAGs",
                "baseline_value": float(c_cd["clr_within_hainan_gd_vs_co_rf_auc"]),
                "perturbed_value": float(c_cd["clr_neg_hainan_co_vs_ext_hb_rf_auc"]),
                "delta": round(float(c_cd["clr_neg_hainan_co_vs_ext_hb_rf_auc"]) - float(c_cd["clr_within_hainan_gd_vs_co_rf_auc"]), 6),
                "baseline_metric_key": "clr_within_hainan_gd_vs_co_rf_auc",
                "perturbed_metric_key": "clr_neg_hainan_co_vs_ext_hb_rf_auc",
                "p_value": None,
                "n_evaluated": c_cd["clr_neg_hainan_co_vs_ext_hb_n"],
                "direction_preserved": False,
                "note": "Healthy vs Healthy separation (0.9990) exceeds within-cohort disease separation (0.9275).",
            },
            {
                "check_id": "S4_PERMANOVA_COVARIATE_ADJUSTMENT",
                "label": "Aitchison PERMANOVA R2: Unadjusted vs partial adjusted for Age + BMI + Sex",
                "assumption_changed": "Condition PERMANOVA on Age, BMI, and Sex covariates",
                "baseline_value": float(c_div["aitchison_permanova_r2"]),
                "perturbed_value": float(c_div["aitchison_permanova_adj_r2"]),
                "delta": round(float(c_div["aitchison_permanova_adj_r2"]) - float(c_div["aitchison_permanova_r2"]), 6),
                "baseline_metric_key": "aitchison_permanova_r2",
                "perturbed_metric_key": "aitchison_permanova_adj_r2",
                "p_value": c_div["aitchison_permanova_adj_p"],
                "p_value_metric_key": "aitchison_permanova_adj_p",
                "n_evaluated": c_div["n_total"],
                "direction_preserved": True,
                "note": "Within-cohort community shift survives covariate adjustment (R2=0.0625, p=0.0025).",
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
    print(f"[{CASE_ID}] Wrote audit_metrics.json ({len(metrics)} flat keys) and intermediate_results.json", flush=True)
    return metrics


if __name__ == "__main__":
    run_audit()
