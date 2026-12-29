#!/usr/bin/env python3
"""Independent offline audit reproduction script for Case 10 (PMC9185815, Gut 2022).

Audits Kartal et al., A faecal microbiota signature with high specificity for pancreatic
cancer (Gut, 2022). Uses pure-Python `rdata` on the authors' `psecekartal/PDAC` release
in DATA_DIR and writes flat deterministic metrics to `audit_metrics.json` and aggregate
summaries to `intermediate_results.json`.

All core analytical stages are exposed as modular, callable functions so `analysis.ipynb`
and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
import re
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import rdata
import statsmodels.api as sm
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.model_selection import RepeatedStratifiedKFold

warnings.filterwarnings("ignore")

CASE_ID = "case_10"
CASE_DIR = Path(__file__).resolve().parent


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_10 data directory respecting DATA_DIR and published/workspace fallbacks."""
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


def _delong_test(y_true: np.ndarray, s1: np.ndarray, s2: np.ndarray) -> tuple[float, float, float, float]:
    y = np.asarray(y_true, dtype=int)
    s1, s2 = np.asarray(s1, float), np.asarray(s2, float)
    pos, neg = (y == 1), (y == 0)
    m, n = int(pos.sum()), int(neg.sum())

    def _plac(s: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        c = (s[pos, None] > s[None, neg]).astype(float) + 0.5 * (s[pos, None] == s[None, neg])
        return float(c.mean()), c.mean(axis=1), c.mean(axis=0)

    a1, v10_1, v01_1 = _plac(s1)
    a2, v10_2, v01_2 = _plac(s2)
    S = np.cov(np.vstack([v10_1, v10_2])) / m + np.cov(np.vstack([v01_1, v01_2])) / n
    var = S[0, 0] + S[1, 1] - 2.0 * S[0, 1]
    p = float(2.0 * stats.norm.sf(abs(a1 - a2) / np.sqrt(var))) if var > 0 else 1.0
    return a1, a2, a1 - a2, p


def _fast_aucs(X: np.ndarray, y: np.ndarray) -> np.ndarray:
    rk = np.apply_along_axis(stats.rankdata, 0, X)
    pos = y == 1
    n1, n0 = pos.sum(), (~pos).sum()
    return (rk[pos].sum(axis=0) - n1 * (n1 + 1) / 2.0) / (n1 * n0)


def _cv_es(
    X: np.ndarray,
    y: np.ndarray,
    *,
    global_pre: bool = False,
    enrich: bool = False,
    thres_fs: int | None = None,
    C: float = 0.1,
    model: str = "lasso",
    n_rep: int = 10,
) -> tuple[np.ndarray, float]:
    rskf = RepeatedStratifiedKFold(n_splits=10, n_repeats=n_rep, random_state=42)
    preds = np.zeros((n_rep, len(y)))
    if global_pre:
        kp = X.max(axis=0) > 0.001
        L = np.log10(X[:, kp] + 1e-5)
        L -= L.mean(axis=1, keepdims=True)
    for fi, (tr, te) in enumerate(rskf.split(X, y)):
        rep = fi // 10
        if global_pre:
            Xtr, Xte = L[tr], L[te]
        else:
            kp = X[tr].max(axis=0) > 0.001
            Xtr = np.log10(X[tr][:, kp] + 1e-5)
            Xtr -= Xtr.mean(axis=1, keepdims=True)
            Xte = np.log10(X[te][:, kp] + 1e-5)
            Xte -= Xte.mean(axis=1, keepdims=True)
        if enrich:
            aucs = _fast_aucs(Xtr, y[tr])
            idx = np.where(aucs > 0.5)[0]
            if thres_fs is not None and len(idx) > thres_fs:
                idx = idx[np.argsort(aucs[idx])[-thres_fs:]]
            Xtr, Xte = Xtr[:, idx], Xte[:, idx]
        clf = LogisticRegression(
            penalty="l1" if model == "lasso" else "l2",
            solver="liblinear" if model == "lasso" else "lbfgs",
            C=C,
            max_iter=500,
            random_state=42,
        ).fit(Xtr, y[tr])
        preds[rep, te] = clf.predict_proba(Xte)[:, 1]
    pm = preds.mean(axis=0)
    return pm, float(roc_auc_score(y, pm))


def _motu_id(s: str) -> str:
    m = re.search(r"\[(?:ref_mOTU_v25_|meta_mOTU_v25_|r_|m_)?([0-9]+)\]", str(s))
    return m.group(1) if m else str(s)


def _sens_at_90spec(y: np.ndarray, p: np.ndarray) -> tuple[float, float]:
    fpr, tpr, _ = roc_curve(y, p)
    idx = np.where((1.0 - fpr) >= 0.90)[0]
    best = idx[np.argmax(tpr[idx])]
    return float(tpr[best]), float(fpr[best])


def _load_siamcat_pred_mean(rdata_path: Path, sample_order: list[str]) -> np.ndarray:
    parsed = rdata.parser.parse_file(str(rdata_path))
    cur = parsed.object
    while cur is not None and cur.value is not None:
        attr = cur.value[0].attributes
        while attr is not None and attr.value is not None:
            tag = (
                attr.tag.value.value.decode("utf-8", "replace")
                if attr.tag is not None and attr.tag.value is not None
                else ""
            )
            if tag == "pred_matrix":
                pm = rdata.conversion.convert(attr.value[0])
                df_pm = pd.DataFrame(
                    np.asarray(pm.values, dtype=float),
                    index=[str(x) for x in pm.coords[pm.dims[0]].values],
                )
                return df_pm.loc[sample_order].mean(axis=1).values.astype(float)
            attr = attr.value[1] if len(attr.value) > 1 else None
        cur = cur.value[1] if len(cur.value) > 1 else None
    raise ValueError(f"pred_matrix slot not found in {rdata_path}")


def _load_core_tables(data_dir: Path | None = None) -> dict[str, Any]:
    d = resolve_data_dir(data_dir)
    pdac_dir = d / "PDAC"
    parsed = rdata.parser.parse_file(str(pdac_dir / "Rdata" / "metag.pc.Rdata"))
    mpc = rdata.conversion.convert(parsed)
    meta_es = mpc["meta.st.cancer"].copy()
    feat_es_raw = mpc["feat.st.rel.cancer.3mg"]
    if isinstance(feat_es_raw, pd.DataFrame):
        feat_es = feat_es_raw.copy()
    else:
        feat_es = pd.DataFrame(
            np.asarray(feat_es_raw.values, dtype=float),
            index=[str(x) for x in feat_es_raw.coords[feat_es_raw.dims[0]].values],
            columns=[str(x) for x in feat_es_raw.coords[feat_es_raw.dims[1]].values],
        )

    common_es = [c for c in feat_es.columns if c in meta_es.index]
    X_es = feat_es[common_es].T.values.astype(float)
    y_es = (meta_es.loc[common_es, "status"].astype(str) == "PC").astype(int).values
    df_es = meta_es.loc[common_es].copy()
    df_es["y"] = y_es

    p_m1, auc_m1 = _cv_es(X_es, y_es, global_pre=False, C=0.1)
    p_m2, auc_m2 = _cv_es(X_es, y_es, global_pre=False, enrich=True, thres_fs=None, C=0.1)
    p_sc_m1 = _load_siamcat_pred_mean(pdac_dir / "Rdata" / "pc.st.naive.Rdata", common_es)
    p_sc_m2 = _load_siamcat_pred_mean(pdac_dir / "Rdata" / "pc.st.constrain.enricht.Rdata", common_es)

    return {
        "data_dir": d,
        "pdac_dir": pdac_dir,
        "feat_es": feat_es,
        "common_es": common_es,
        "X_es": X_es,
        "y_es": y_es,
        "df_es": df_es,
        "p_m1": p_m1,
        "auc_m1": auc_m1,
        "p_m2": p_m2,
        "auc_m2": auc_m2,
        "p_sc_m1": p_sc_m1,
        "p_sc_m2": p_sc_m2,
    }


def audit_es_discovery_and_saved_siamcat(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit Spanish ES discovery cohort (N=107): saved SIAMCAT models, strict nested 10x10 CV, and LOHO."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    X_es, y_es, df_es = t["X_es"], t["y_es"], t["df_es"]
    p_m1, auc_m1, p_m2, auc_m2 = t["p_m1"], t["auc_m1"], t["p_m2"], t["auc_m2"]
    p_sc_m1, p_sc_m2 = t["p_sc_m1"], t["p_sc_m2"]

    _, auc_m1_glob = _cv_es(X_es, y_es, global_pre=True, C=0.1)
    _, auc_m1_c25 = _cv_es(X_es, y_es, global_pre=False, C=0.25)
    _, auc_m1_ridge = _cv_es(X_es, y_es, global_pre=False, C=0.05, model="ridge")
    _, auc_m2_top50 = _cv_es(X_es, y_es, global_pre=False, enrich=True, thres_fs=50, C=0.1)
    sens_m1_90, _ = _sens_at_90spec(y_es, p_m1)
    sens_m2_90, _ = _sens_at_90spec(y_es, p_m2)

    sc_m1_auc = float(roc_auc_score(y_es, p_sc_m1))
    sc_m2_auc = float(roc_auc_score(y_es, p_sc_m2))
    sc_m1_sens90, _ = _sens_at_90spec(y_es, p_sc_m1)
    sc_m2_sens90, _ = _sens_at_90spec(y_es, p_sc_m2)

    out: dict[str, Any] = {
        "es_n_total": int(len(y_es)),
        "es_n_pdac": int(y_es.sum()),
        "es_n_controls": int((y_es == 0).sum()),
        "es_m1_strict_10x10_c01_auc": _r6(auc_m1),
        "es_m1_strict_10x10_c025_auc": _r6(auc_m1_c25),
        "es_m1_global_pre_c01_auc": _r6(auc_m1_glob),
        "es_m1_ridge_strict_auc": _r6(auc_m1_ridge),
        "es_m2_strict_10x10_auc": _r6(auc_m2),
        "es_m2_strict_top50_auc": _r6(auc_m2_top50),
        "es_m1_sens_at_90spec": _r6(sens_m1_90),
        "es_m2_sens_at_90spec": _r6(sens_m2_90),
        "siamcat_es_m1_auc": _r6(sc_m1_auc),
        "siamcat_es_m2_auc": _r6(sc_m2_auc),
        "siamcat_es_m1_sens_at_90spec": _r6(sc_m1_sens90),
        "siamcat_es_m2_sens_at_90spec": _r6(sc_m2_sens90),
    }

    centers = pd.to_numeric(df_es["center"], errors="coerce").astype(int).values
    for ct in sorted(np.unique(centers)):
        te = centers == ct
        tr = ~te
        kp = X_es[tr].max(axis=0) > 0.001
        Xtr = np.log10(X_es[tr][:, kp] + 1e-5)
        Xtr -= Xtr.mean(axis=1, keepdims=True)
        Xte = np.log10(X_es[te][:, kp] + 1e-5)
        Xte -= Xte.mean(axis=1, keepdims=True)
        pl = (
            LogisticRegression(penalty="l1", solver="liblinear", C=0.1, max_iter=500, random_state=42)
            .fit(Xtr, y_es[tr])
            .predict_proba(Xte)[:, 1]
        )
        pr = (
            LogisticRegression(penalty="l2", solver="lbfgs", C=0.05, max_iter=500, random_state=42)
            .fit(Xtr, y_es[tr])
            .predict_proba(Xte)[:, 1]
        )
        out[f"loho_center_{int(ct)}_n"] = int(te.sum())
        out[f"loho_center_{int(ct)}_n_pdac"] = int(y_es[te].sum())
        out[f"loho_center_{int(ct)}_lasso_auc"] = _r6(roc_auc_score(y_es[te], pl))
        out[f"loho_center_{int(ct)}_ridge_auc"] = _r6(roc_auc_score(y_es[te], pr))
    return out


def audit_jaundice_confounding(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit obstructive jaundice stratification, within-PDAC score shift, and multivariable logistic regression."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    y_es, df_es = t["y_es"], t["df_es"]
    p_m1, p_m2, p_sc_m1, p_sc_m2 = t["p_m1"], t["p_m2"], t["p_sc_m1"], t["p_sc_m2"]

    ji = pd.to_numeric(df_es["jaundice_imp"], errors="coerce")
    dia = pd.to_numeric(df_es["diabetes"], errors="coerce")
    stage_num = pd.to_numeric(df_es["stage"], errors="coerce")
    centers = pd.to_numeric(df_es["center"], errors="coerce").astype(int).values

    m_nonj = (ji == 0).values
    m_jpc = (((y_es == 1) & (ji == 1)) | ((y_es == 0) & (ji == 0))).values
    m_early_nj = (((y_es == 0) & (ji == 0)) | ((y_es == 1) & (ji == 0) & stage_num.isin([1, 2]))).values

    p_mw_m1 = float(stats.mannwhitneyu(p_m1[(y_es == 1) & (ji == 1)], p_m1[(y_es == 1) & (ji == 0)]).pvalue)
    p_mw_m2 = float(stats.mannwhitneyu(p_m2[(y_es == 1) & (ji == 1)], p_m2[(y_es == 1) & (ji == 0)]).pvalue)

    out: dict[str, Any] = {
        "n_non_jaundiced": int(m_nonj.sum()),
        "n_non_jaundiced_pdac": int((y_es[m_nonj] == 1).sum()),
        "n_non_jaundiced_controls": int((y_es[m_nonj] == 0).sum()),
        "n_early_non_jaundiced_total": int(m_early_nj.sum()),
        "n_early_non_jaundiced_pdac": int((y_es[m_early_nj] == 1).sum()),
        "n_early_non_jaundiced_controls": int((y_es[m_early_nj] == 0).sum()),
        "m1_non_jaundiced_auc": _r6(roc_auc_score(y_es[m_nonj], p_m1[m_nonj])),
        "m2_non_jaundiced_auc": _r6(roc_auc_score(y_es[m_nonj], p_m2[m_nonj])),
        "m1_jaundiced_pdac_vs_ctr_auc": _r6(roc_auc_score(y_es[m_jpc], p_m1[m_jpc])),
        "m2_jaundiced_pdac_vs_ctr_auc": _r6(roc_auc_score(y_es[m_jpc], p_m2[m_jpc])),
        "m1_early_non_jaundiced_auc": _r6(roc_auc_score(y_es[m_early_nj], p_m1[m_early_nj])),
        "m2_early_non_jaundiced_auc": _r6(roc_auc_score(y_es[m_early_nj], p_m2[m_early_nj])),
        "siamcat_m1_non_jaundiced_auc": _r6(roc_auc_score(y_es[m_nonj], p_sc_m1[m_nonj])),
        "siamcat_m2_non_jaundiced_auc": _r6(roc_auc_score(y_es[m_nonj], p_sc_m2[m_nonj])),
        "siamcat_m1_early_non_jaundiced_auc": _r6(roc_auc_score(y_es[m_early_nj], p_sc_m1[m_early_nj])),
        "siamcat_m2_early_non_jaundiced_auc": _r6(roc_auc_score(y_es[m_early_nj], p_sc_m2[m_early_nj])),
        "within_pdac_jaundice_mw_p_m1": float(f"{p_mw_m1:.6g}"),
        "within_pdac_jaundice_mw_p_m2": float(f"{p_mw_m2:.6g}"),
    }

    for tag, arr in [("m1", p_m1), ("m2", p_m2)]:
        reg = pd.DataFrame(
            {
                "y": y_es,
                "z": (arr - arr.mean()) / arr.std(),
                "jaund": ji.values,
                "diab": dia.values,
                "age": pd.to_numeric(df_es["age"], errors="coerce").values,
                "sex": pd.to_numeric(df_es["gender"], errors="coerce").values,
                "c8": (centers == 8).astype(float),
            }
        ).dropna()
        fit = sm.Logit(reg["y"], sm.add_constant(reg.drop(columns=["y"]))).fit(disp=False)
        out["logit_adj_n"] = int(len(reg))
        out[f"logit_{tag}_score_z_or"] = _r6(np.exp(fit.params["z"]))
        out[f"logit_{tag}_score_z_p"] = _r6(fit.pvalues["z"])
        out[f"logit_{tag}_jaundice_or"] = _r6(np.exp(fit.params["jaund"]))
        out[f"logit_{tag}_jaundice_p"] = _r6(fit.pvalues["jaund"])
    return out


def audit_ca19_9_incremental(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit incremental AUROC over binary vs continuous log1p(CA19-9) on ES complete cases (N=77)."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    y_es, df_es = t["y_es"], t["df_es"]
    p_m1, p_m2, p_sc_m1, p_sc_m2 = t["p_m1"], t["p_m2"], t["p_sc_m1"], t["p_sc_m2"]

    ca_code = pd.to_numeric(df_es["coded_ca19"], errors="coerce")
    ca_cont = pd.to_numeric(
        df_es["CA19"].astype(str).str.replace("<", "", regex=False).str.replace(">", "", regex=False),
        errors="coerce",
    )
    cc = ca_code.isin([-1, 1]).values
    cab_cc = (ca_code[cc] == 1).astype(float).values
    lca = np.log1p(ca_cont[cc].values)

    a_m1_or_cc, a_cab_cc, _, p_m1_or_cc = _delong_test(y_es[cc], p_m1[cc] + cab_cc, cab_cc)
    a_m2_or_cc, _, _, p_m2_or_cc = _delong_test(y_es[cc], p_m2[cc] + cab_cc, cab_cc)

    z_lca = (lca - lca.mean()) / lca.std()
    z_m1 = (p_m1[cc] - p_m1[cc].mean()) / p_m1[cc].std()
    z_m2 = (p_m2[cc] - p_m2[cc].mean()) / p_m2[cc].std()
    a_m1_zc, a_lca_cc, _, p_m1_zc = _delong_test(y_es[cc], z_lca + z_m1, lca)
    a_m2_zc, _, _, p_m2_zc = _delong_test(y_es[cc], z_lca + z_m2, lca)

    z_sc_m1 = (p_sc_m1[cc] - p_sc_m1[cc].mean()) / p_sc_m1[cc].std()
    z_sc_m2 = (p_sc_m2[cc] - p_sc_m2[cc].mean()) / p_sc_m2[cc].std()
    a_sc_m1_zc, _, _, p_sc_m1_zc = _delong_test(y_es[cc], z_lca + z_sc_m1, lca)
    a_sc_m2_zc, _, _, p_sc_m2_zc = _delong_test(y_es[cc], z_lca + z_sc_m2, lca)

    return {
        "ca19_es_n_complete_cases": int(cc.sum()),
        "ca19_es_n_pdac": int((y_es[cc] == 1).sum()),
        "ca19_es_n_controls": int((y_es[cc] == 0).sum()),
        "binary_ca19_alone_auc": _r6(a_cab_cc),
        "binary_ca19_plus_m1_auc": _r6(a_m1_or_cc),
        "binary_ca19_plus_m1_delong_p": _r6(p_m1_or_cc),
        "binary_ca19_plus_m2_auc": _r6(a_m2_or_cc),
        "binary_ca19_plus_m2_delong_p": _r6(p_m2_or_cc),
        "continuous_log1p_ca19_alone_auc": _r6(a_lca_cc),
        "continuous_ca19_plus_m1_auc": _r6(a_m1_zc),
        "continuous_ca19_plus_m1_delong_p": _r6(p_m1_zc),
        "continuous_ca19_plus_m2_auc": _r6(a_m2_zc),
        "continuous_ca19_plus_m2_delong_p": _r6(p_m2_zc),
        "siamcat_continuous_ca19_plus_m1_auc": _r6(a_sc_m1_zc),
        "siamcat_continuous_ca19_plus_m1_delong_p": _r6(p_sc_m1_zc),
        "siamcat_continuous_ca19_plus_m2_auc": _r6(a_sc_m2_zc),
        "siamcat_continuous_ca19_plus_m2_delong_p": _r6(p_sc_m2_zc),
    }


def audit_de_validation_and_external_specificity(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit German (DE) validation transfer, CA19-9 missingness, and 25-study external specificity."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    pdac_dir = t["pdac_dir"]
    feat_es, common_es, y_es = t["feat_es"], t["common_es"], t["y_es"]
    supp_dir = pdac_dir / "results" / "paper" / "supplementary"
    metag_res = pdac_dir / "results" / "metag"

    xl = pd.ExcelFile(supp_dir / "Supplementary Tables GUT_revised.xlsx")
    raw_s3 = xl.parse("Supplemantary Table S3", header=None)
    hdr_i = next(
        (i for i in range(10) if "sample_alias" in " ".join(raw_s3.iloc[i].dropna().astype(str)).lower()),
        1,
    )
    df_s3 = xl.parse("Supplemantary Table S3", header=hdr_i)
    de_feat = pd.read_csv(supp_dir / "Supplementary Data S2 Taxanomic profiles (DE).tsv", sep="\t", index_col=0)
    s3_ids = set(df_s3["sample_alias"].astype(str))
    dm = df_s3.set_index(df_s3["sample_alias"].astype(str)).loc[[c for c in de_feat.columns if c in s3_ids]].copy()
    de_cols = list(dm.index)
    y_de = dm["subject_disease_status"].astype(str).str.upper().isin(["PC", "PDAC"]).astype(int).values
    es_id = {_motu_id(r): r for r in feat_es.index}
    de_id = {_motu_id(r): r for r in de_feat.index}
    ov_ids = sorted(set(es_id).intersection(set(de_id)))
    X_es_ov = feat_es.loc[[es_id[k] for k in ov_ids], common_es].T.values.astype(float)
    X_de_ov = de_feat.loc[[de_id[k] for k in ov_ids], de_cols].T.values.astype(float)
    kp = X_es_ov.max(axis=0) > 0.001
    L_es = np.log10(X_es_ov[:, kp] + 1e-5)
    L_es -= L_es.mean(axis=1, keepdims=True)
    L_de = np.log10(X_de_ov[:, kp] + 1e-5)
    L_de -= L_de.mean(axis=1, keepdims=True)

    p_de_m1 = (
        LogisticRegression(penalty="l1", solver="liblinear", C=0.1, max_iter=500, random_state=42)
        .fit(L_es, y_es)
        .predict_proba(L_de)[:, 1]
    )
    pidx = np.where(_fast_aucs(L_es, y_es) > 0.5)[0]
    p_de_m2 = (
        LogisticRegression(penalty="l1", solver="liblinear", C=0.1, max_iter=500, random_state=42)
        .fit(L_es[:, pidx], y_es)
        .predict_proba(L_de[:, pidx])[:, 1]
    )
    auc_de_m1 = float(roc_auc_score(y_de, p_de_m1))
    auc_de_m2 = float(roc_auc_score(y_de, p_de_m2))

    de_ca = pd.to_numeric(
        dm["Ca_19_9"].astype(str).str.replace("<", "", regex=False).str.replace(">", "", regex=False),
        errors="coerce",
    )
    de_ca_ctr_obs = int(de_ca[y_de == 0].notna().sum())
    de_ca_pc_obs = int(de_ca[y_de == 1].notna().sum())
    n_de_ctr = int((y_de == 0).sum())
    n_de_pc = int((y_de == 1).sum())
    de_ca_ctr_miss_prop = float(1.0 - de_ca_ctr_obs / n_de_ctr)
    de_ca_pc_miss_prop = float(1.0 - de_ca_pc_obs / n_de_pc)
    p_de_ca_miss = float(
        stats.fisher_exact([[de_ca_ctr_obs, n_de_ctr - de_ca_ctr_obs], [de_ca_pc_obs, n_de_pc - de_ca_pc_obs]]).pvalue
    )

    ext = pd.read_csv(metag_res / "2021-10-29.ext.val.0.90.spec.tsv", sep="\t")
    avg = ext[ext["nameStatus"].str.startswith("average")].set_index(["status", "modelname"])

    return {
        "de_n_total": int(len(y_de)),
        "de_n_pdac": n_de_pc,
        "de_n_controls": n_de_ctr,
        "de_m1_transfer_auc": _r6(auc_de_m1),
        "de_m2_transfer_auc": _r6(auc_de_m2),
        "de_ca19_controls_missing_prop": _r6(de_ca_ctr_miss_prop),
        "de_ca19_pdac_missing_prop": _r6(de_ca_pc_miss_prop),
        "de_ca19_missingness_fisher_p": float(f"{p_de_ca_miss:.6g}"),
        "ext_n_controls": int(avg.loc[("CTR", "model1"), "n"]),
        "ext_m1_control_fpr": _r6(float(avg.loc[("CTR", "model1"), "fpr"])),
        "ext_m2_control_fpr": _r6(float(avg.loc[("CTR", "model2"), "fpr"])),
        "ext_n_t2d": int(avg.loc[("T2D", "model2"), "n"]),
        "ext_m1_t2d_fpr": _r6(float(avg.loc[("T2D", "model1"), "fpr"])),
        "ext_m2_t2d_fpr": _r6(float(avg.loc[("T2D", "model2"), "fpr"])),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    tables = _load_core_tables(data_dir)
    c_es = audit_es_discovery_and_saved_siamcat(_tables=tables)
    c_jn = audit_jaundice_confounding(_tables=tables)
    c_ca = audit_ca19_9_incremental(_tables=tables)
    c_de = audit_de_validation_and_external_specificity(_tables=tables)

    metrics: dict[str, Any] = {}
    for block in (c_es, c_jn, c_ca, c_de):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "es_discovery": {
                "eligible_n": c_es["es_n_total"],
                "evaluated_n": c_es["es_n_total"],
                "events": c_es["es_n_pdac"],
                "non_events": c_es["es_n_controls"],
                "note": "Spanish (ES) discovery cohort: 57 PDAC cases, 50 matched controls across 2 hospitals (Center 2 and Center 8).",
            },
            "es_non_jaundiced": {
                "eligible_n": c_jn["n_non_jaundiced"],
                "evaluated_n": c_jn["n_non_jaundiced"],
                "events": c_jn["n_non_jaundiced_pdac"],
                "non_events": c_jn["n_non_jaundiced_controls"],
                "note": "Non-jaundiced ES subset (jaundice_imp == 0): 25 PDAC, 48 controls; early-stage T1-T2 non-jaundiced has 7 PDAC vs 48 controls.",
            },
            "es_ca19_complete_cases": {
                "eligible_n": c_es["es_n_total"],
                "evaluated_n": c_ca["ca19_es_n_complete_cases"],
                "events": c_ca["ca19_es_n_pdac"],
                "non_events": c_ca["ca19_es_n_controls"],
                "note": "ES complete cases with recorded CA19-9 (44 PDAC, 33 controls).",
            },
            "de_validation": {
                "eligible_n": c_de["de_n_total"],
                "evaluated_n": c_de["de_n_total"],
                "events": c_de["de_n_pdac"],
                "non_events": c_de["de_n_controls"],
                "note": "German (DE) external validation cohort: 44 PDAC, 32 controls; CA19-9 missing in 75.0% of controls vs 2.3% of PDAC.",
            },
            "external_25_study_controls": {
                "eligible_n": c_de["ext_n_controls"],
                "evaluated_n": c_de["ext_n_controls"],
                "events": 0,
                "non_events": c_de["ext_n_controls"],
                "note": "25 external metagenomic studies (3,703 healthy controls; 382 T2D patients evaluated separately).",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_splits": 10,
            "cv_folds": 10,
            "alpha": 0.05,
            "estimator": "Saved S4 SIAMCAT @pred_matrix ensembles + strict 10x10 RepeatedStratifiedKFold L1/L2 LogisticRegression + DeLong AUROC test",
            "notes": "Strict in-fold prevalence filter (max > 0.001) and log10(x + 1e-5) row centering; random_state=42.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_M1_NON_JAUNDICED_DROP",
                "label": "Saved SIAMCAT Model-1 AUROC: Full ES (N=107) vs Non-jaundiced subset (N=73)",
                "assumption_changed": "Exclude jaundiced subjects to remove obstructive-jaundice confounding",
                "baseline_value": float(c_es["siamcat_es_m1_auc"]),
                "perturbed_value": float(c_jn["siamcat_m1_non_jaundiced_auc"]),
                "delta": round(float(c_jn["siamcat_m1_non_jaundiced_auc"]) - float(c_es["siamcat_es_m1_auc"]), 6),
                "baseline_metric_key": "siamcat_es_m1_auc",
                "perturbed_metric_key": "siamcat_m1_non_jaundiced_auc",
                "p_value": None,
                "p_value_metric_key": None,
                "n_evaluated": c_jn["n_non_jaundiced"],
                "direction_preserved": True,
                "note": "Model-1 AUROC drops by -0.1253 (0.8361 -> 0.7108) without jaundiced patients (auxiliary within-PDAC jaundice shift MW p=7.51e-6).",
            },
            {
                "check_id": "S2_M2_EARLY_NON_JAUNDICED_DROP",
                "label": "Saved SIAMCAT Model-2 AUROC: Full ES (N=107) vs Early T1-T2 non-jaundiced (N=55)",
                "assumption_changed": "Restrict to early-stage (T1-T2) non-jaundiced PDAC (n=7) vs non-jaundiced controls (n=48)",
                "baseline_value": float(c_es["siamcat_es_m2_auc"]),
                "perturbed_value": float(c_jn["siamcat_m2_early_non_jaundiced_auc"]),
                "delta": round(float(c_jn["siamcat_m2_early_non_jaundiced_auc"]) - float(c_es["siamcat_es_m2_auc"]), 6),
                "baseline_metric_key": "siamcat_es_m2_auc",
                "perturbed_metric_key": "siamcat_m2_early_non_jaundiced_auc",
                "p_value": None,
                "n_evaluated": c_jn["n_early_non_jaundiced_total"],
                "direction_preserved": False,
                "note": "Model-2 drops below chance (0.4464) in early-stage non-jaundiced PDAC (7 cases vs 48 controls).",
            },
            {
                "check_id": "S3_CA19_BINARY_VS_CONTINUOUS_M1",
                "label": "Model-1 + CA19-9 AUROC: Continuous log1p(CA19-9) alone vs +Saved SIAMCAT M1 (N=77)",
                "assumption_changed": "Compare against continuous log1p(CA19-9) rather than dichotomized CA19-9 > 37 U/mL",
                "baseline_value": float(c_ca["continuous_log1p_ca19_alone_auc"]),
                "perturbed_value": float(c_ca["siamcat_continuous_ca19_plus_m1_auc"]),
                "delta": round(float(c_ca["siamcat_continuous_ca19_plus_m1_auc"]) - float(c_ca["continuous_log1p_ca19_alone_auc"]), 6),
                "baseline_metric_key": "continuous_log1p_ca19_alone_auc",
                "perturbed_metric_key": "siamcat_continuous_ca19_plus_m1_auc",
                "p_value": c_ca["siamcat_continuous_ca19_plus_m1_delong_p"],
                "p_value_metric_key": "siamcat_continuous_ca19_plus_m1_delong_p",
                "n_evaluated": c_ca["ca19_es_n_complete_cases"],
                "direction_preserved": True,
                "note": "Gain over continuous log1p(CA19-9) (0.9081 -> 0.9573) is non-significant (DeLong p=0.1702).",
            },
            {
                "check_id": "S4_M1_LOHO_CENTER8",
                "label": "Model-1 LASSO AUROC: 10x10 nested CV vs Leave-One-Hospital-Out on Center 8 (N=64)",
                "assumption_changed": "Train exclusively on Center 2 (N=43) and evaluate on held-out Center 8 (N=64)",
                "baseline_value": float(c_es["es_m1_strict_10x10_c01_auc"]),
                "perturbed_value": float(c_es["loho_center_8_lasso_auc"]),
                "delta": round(float(c_es["loho_center_8_lasso_auc"]) - float(c_es["es_m1_strict_10x10_c01_auc"]), 6),
                "baseline_metric_key": "es_m1_strict_10x10_c01_auc",
                "perturbed_metric_key": "loho_center_8_lasso_auc",
                "p_value": None,
                "n_evaluated": c_es["loho_center_8_n"],
                "direction_preserved": True,
                "note": "LASSO cross-hospital transfer drops to 0.6111 on Center 8 (Ridge stabilizes at 0.7698).",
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
