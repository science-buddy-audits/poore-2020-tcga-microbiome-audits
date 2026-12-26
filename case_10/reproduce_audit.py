#!/usr/bin/env python3
"""Standalone deterministic reproduction script for Case 10 (PMC9185815, Gut 2022):
Kartal et al., A faecal microbiota signature with high specificity for pancreatic cancer.

Uses pure-Python rdata (no pyreadr/Rscript required) and outputs ./audit_metrics.json.
"""
from __future__ import annotations

import json
import os
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import rdata
import statsmodels.api as sm
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.model_selection import RepeatedStratifiedKFold

warnings.filterwarnings("ignore")

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_10"),
    )
)
OUT_JSON = Path(__file__).resolve().parent / "audit_metrics.json"


def r6(v: float | int | None) -> float | int | None:
    if v is None:
        return None
    if isinstance(v, (np.integer, int)):
        return int(v)
    f = float(v)
    return None if (np.isnan(f) or np.isinf(f)) else round(f, 6)


def delong_test(y_true: np.ndarray, s1: np.ndarray, s2: np.ndarray) -> tuple[float, float, float, float]:
    y = np.asarray(y_true, dtype=int)
    s1, s2 = np.asarray(s1, float), np.asarray(s2, float)
    pos, neg = (y == 1), (y == 0)
    m, n = int(pos.sum()), int(neg.sum())

    def plac(s: np.ndarray):
        c = (s[pos, None] > s[None, neg]).astype(float) + 0.5 * (s[pos, None] == s[None, neg])
        return float(c.mean()), c.mean(axis=1), c.mean(axis=0)

    a1, v10_1, v01_1 = plac(s1)
    a2, v10_2, v01_2 = plac(s2)
    S = np.cov(np.vstack([v10_1, v10_2])) / m + np.cov(np.vstack([v01_1, v01_2])) / n
    var = S[0, 0] + S[1, 1] - 2.0 * S[0, 1]
    p = float(2.0 * stats.norm.sf(abs(a1 - a2) / np.sqrt(var))) if var > 0 else float("nan")
    return a1, a2, a1 - a2, p


def fast_aucs(X: np.ndarray, y: np.ndarray) -> np.ndarray:
    rk = np.apply_along_axis(stats.rankdata, 0, X)
    pos = y == 1
    n1, n0 = pos.sum(), (~pos).sum()
    return (rk[pos].sum(axis=0) - n1 * (n1 + 1) / 2.0) / (n1 * n0)


def cv_es(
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
            aucs = fast_aucs(Xtr, y[tr])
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


def motu_id(s: str) -> str:
    m = re.search(r"\[(?:ref_mOTU_v25_|meta_mOTU_v25_|r_|m_)?([0-9]+)\]", str(s))
    return m.group(1) if m else str(s)


def sens_at_90spec(y: np.ndarray, p: np.ndarray) -> tuple[float, float]:
    fpr, tpr, _ = roc_curve(y, p)
    idx = np.where((1.0 - fpr) >= 0.90)[0]
    best = idx[np.argmax(tpr[idx])]
    return float(tpr[best]), float(fpr[best])


def load_siamcat_pred_mean(rdata_path: Path, sample_order: list[str]) -> np.ndarray:
    """Extract sample-averaged predictions from an S4 SIAMCAT @pred_matrix slot via pure-Python rdata."""
    parsed = rdata.parser.parse_file(str(rdata_path))
    cur = parsed.object
    while cur is not None and cur.value is not None:
        attr = cur.value[0].attributes
        while attr is not None and attr.value is not None:
            tag = attr.tag.value.value.decode("utf-8", "replace") if attr.tag is not None and attr.tag.value is not None else ""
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


def main() -> None:
    pdac_dir = DATA_DIR / "PDAC"
    supp_dir = pdac_dir / "results" / "paper" / "supplementary"
    metag_res = pdac_dir / "results" / "metag"

    # Load metag.pc.Rdata via rdata (works identically across macOS & Linux)
    parsed = rdata.parser.parse_file(str(pdac_dir / "Rdata" / "metag.pc.Rdata"))
    mpc = rdata.conversion.convert(parsed)
    meta_es = mpc["meta.st.cancer"].copy()
    feat_es_raw = mpc["feat.st.rel.cancer.3mg"]
    if isinstance(feat_es_raw, pd.DataFrame):
        feat_es = feat_es_raw.copy()
    else:
        # xarray.DataArray returned by rdata for R matrix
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

    # 1. Strict 10x10 CV vs global preprocessing (ES discovery, N=107)
    p_m1_glob, auc_m1_glob = cv_es(X_es, y_es, global_pre=True, C=0.1)
    p_m1, auc_m1 = cv_es(X_es, y_es, global_pre=False, C=0.1)
    _, auc_m1_c25 = cv_es(X_es, y_es, global_pre=False, C=0.25)
    _, auc_m1_ridge = cv_es(X_es, y_es, global_pre=False, C=0.05, model="ridge")
    p_m2, auc_m2 = cv_es(X_es, y_es, global_pre=False, enrich=True, thres_fs=None, C=0.1)
    _, auc_m2_top50 = cv_es(X_es, y_es, global_pre=False, enrich=True, thres_fs=50, C=0.1)
    sens_m1_90, _ = sens_at_90spec(y_es, p_m1)
    sens_m2_90, _ = sens_at_90spec(y_es, p_m2)

    # 2. Leave-One-Hospital-Out (Center 2 vs Center 8)
    loho: dict[str, dict[str, float | int]] = {}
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
        loho[f"center_{int(ct)}"] = {
            "n": int(te.sum()),
            "n_pdac": int(y_es[te].sum()),
            "lasso_auc": r6(roc_auc_score(y_es[te], pl)),
            "ridge_auc": r6(roc_auc_score(y_es[te], pr)),
        }

    # 3. Jaundice stratification & multivariable logistic regression
    ji = pd.to_numeric(df_es["jaundice_imp"], errors="coerce")
    dia = pd.to_numeric(df_es["diabetes"], errors="coerce")
    stage_num = pd.to_numeric(df_es["stage"], errors="coerce")
    m_nonj = (ji == 0).values
    m_jpc = (((y_es == 1) & (ji == 1)) | ((y_es == 0) & (ji == 0))).values
    m_early_nj = (((y_es == 0) & (ji == 0)) | ((y_es == 1) & (ji == 0) & stage_num.isin([1, 2]))).values
    auc_m1_nj = float(roc_auc_score(y_es[m_nonj], p_m1[m_nonj]))
    auc_m2_nj = float(roc_auc_score(y_es[m_nonj], p_m2[m_nonj]))
    auc_m1_j = float(roc_auc_score(y_es[m_jpc], p_m1[m_jpc]))
    auc_m2_j = float(roc_auc_score(y_es[m_jpc], p_m2[m_jpc]))
    auc_m1_enj = float(roc_auc_score(y_es[m_early_nj], p_m1[m_early_nj]))
    auc_m2_enj = float(roc_auc_score(y_es[m_early_nj], p_m2[m_early_nj]))
    p_mw_m1 = float(stats.mannwhitneyu(p_m1[(y_es == 1) & (ji == 1)], p_m1[(y_es == 1) & (ji == 0)]).pvalue)
    p_mw_m2 = float(stats.mannwhitneyu(p_m2[(y_es == 1) & (ji == 1)], p_m2[(y_es == 1) & (ji == 0)]).pvalue)

    adj_res: dict[str, dict[str, float | int]] = {}
    for tag, arr in [("model_1", p_m1), ("model_2", p_m2)]:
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
        adj_res[tag] = {
            "n": int(len(reg)),
            "score_z_or": r6(np.exp(fit.params["z"])),
            "score_z_p": r6(fit.pvalues["z"]),
            "jaundice_or": r6(np.exp(fit.params["jaund"])),
            "jaundice_p": r6(fit.pvalues["jaund"]),
        }

    # 4. Incremental AUROC over binary vs continuous log1p(CA19-9) on ES complete cases (N=77)
    ca_code = pd.to_numeric(df_es["coded_ca19"], errors="coerce")
    ca_cont = pd.to_numeric(
        df_es["CA19"].astype(str).str.replace("<", "", regex=False).str.replace(">", "", regex=False),
        errors="coerce",
    )
    cc = ca_code.isin([-1, 1]).values
    cab_cc = (ca_code[cc] == 1).astype(float).values
    lca = np.log1p(ca_cont[cc].values)
    a_m1_or_cc, a_cab_cc, _, p_m1_or_cc = delong_test(y_es[cc], p_m1[cc] + cab_cc, cab_cc)
    a_m2_or_cc, _, _, p_m2_or_cc = delong_test(y_es[cc], p_m2[cc] + cab_cc, cab_cc)
    z_lca = (lca - lca.mean()) / lca.std()
    z_m1 = (p_m1[cc] - p_m1[cc].mean()) / p_m1[cc].std()
    z_m2 = (p_m2[cc] - p_m2[cc].mean()) / p_m2[cc].std()
    a_m1_zc, a_lca_cc, _, p_m1_zc = delong_test(y_es[cc], z_lca + z_m1, lca)
    a_m2_zc, _, _, p_m2_zc = delong_test(y_es[cc], z_lca + z_m2, lca)

    # 4b. Authors' saved S4 SIAMCAT @pred_matrix models (ES discovery, N=107)
    p_sc_m1 = load_siamcat_pred_mean(pdac_dir / "Rdata" / "pc.st.naive.Rdata", common_es)
    p_sc_m2 = load_siamcat_pred_mean(pdac_dir / "Rdata" / "pc.st.constrain.enricht.Rdata", common_es)
    sc_m1_auc = float(roc_auc_score(y_es, p_sc_m1))
    sc_m2_auc = float(roc_auc_score(y_es, p_sc_m2))
    sc_m1_sens90, _ = sens_at_90spec(y_es, p_sc_m1)
    sc_m2_sens90, _ = sens_at_90spec(y_es, p_sc_m2)
    sc_m1_nj = float(roc_auc_score(y_es[m_nonj], p_sc_m1[m_nonj]))
    sc_m2_nj = float(roc_auc_score(y_es[m_nonj], p_sc_m2[m_nonj]))
    sc_m1_enj = float(roc_auc_score(y_es[m_early_nj], p_sc_m1[m_early_nj]))
    sc_m2_enj = float(roc_auc_score(y_es[m_early_nj], p_sc_m2[m_early_nj]))
    z_sc_m1 = (p_sc_m1[cc] - p_sc_m1[cc].mean()) / p_sc_m1[cc].std()
    z_sc_m2 = (p_sc_m2[cc] - p_sc_m2[cc].mean()) / p_sc_m2[cc].std()
    a_sc_m1_zc, _, _, p_sc_m1_zc = delong_test(y_es[cc], z_lca + z_sc_m1, lca)
    a_sc_m2_zc, _, _, p_sc_m2_zc = delong_test(y_es[cc], z_lca + z_sc_m2, lca)

    # 5. German (DE) validation transfer & CA19-9 differential missingness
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
    es_id = {motu_id(r): r for r in feat_es.index}
    de_id = {motu_id(r): r for r in de_feat.index}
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
    pidx = np.where(fast_aucs(L_es, y_es) > 0.5)[0]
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

    # 6. External 25-study specificity (from authors' released 2021-10-29.ext.val.0.90.spec.tsv)
    ext = pd.read_csv(metag_res / "2021-10-29.ext.val.0.90.spec.tsv", sep="\t")
    avg = ext[ext["nameStatus"].str.startswith("average")].set_index(["status", "modelname"])
    fpr_m1_ctr = float(avg.loc[("CTR", "model1"), "fpr"])
    fpr_m2_ctr = float(avg.loc[("CTR", "model2"), "fpr"])
    n_ext_ctr = int(avg.loc[("CTR", "model1"), "n"])
    fpr_m1_t2d = float(avg.loc[("T2D", "model1"), "fpr"])
    fpr_m2_t2d = float(avg.loc[("T2D", "model2"), "fpr"])
    n_ext_t2d = int(avg.loc[("T2D", "model2"), "n"])

    metrics = {
        "case_id": "case_10",
        "pmcid": "PMC9185815",
        "doi": "10.1136/gutjnl-2021-324755",
        "es_discovery": {
            "n_total": int(len(y_es)),
            "n_pdac": int(y_es.sum()),
            "n_controls": int((y_es == 0).sum()),
            "m1_strict_10x10_c01_auc": r6(auc_m1),
            "m1_strict_10x10_c025_auc": r6(auc_m1_c25),
            "m1_global_pre_c01_auc": r6(auc_m1_glob),
            "m1_ridge_strict_auc": r6(auc_m1_ridge),
            "m2_strict_10x10_auc": r6(auc_m2),
            "m2_strict_top50_auc": r6(auc_m2_top50),
            "m1_sens_at_90spec": r6(sens_m1_90),
            "m2_sens_at_90spec": r6(sens_m2_90),
            "loho": loho,
        },
        "jaundice_confounding": {
            "n_non_jaundiced": int(m_nonj.sum()),
            "n_early_non_jaundiced_total": int(m_early_nj.sum()),
            "n_early_non_jaundiced_pdac": int((y_es[m_early_nj] == 1).sum()),
            "n_early_non_jaundiced_controls": int((y_es[m_early_nj] == 0).sum()),
            "m1_non_jaundiced_auc": r6(auc_m1_nj),
            "m2_non_jaundiced_auc": r6(auc_m2_nj),
            "m1_jaundiced_pdac_vs_ctr_auc": r6(auc_m1_j),
            "m2_jaundiced_pdac_vs_ctr_auc": r6(auc_m2_j),
            "m1_early_non_jaundiced_auc": r6(auc_m1_enj),
            "m2_early_non_jaundiced_auc": r6(auc_m2_enj),
            "within_pdac_jaundice_mw_p_m1": p_mw_m1,
            "within_pdac_jaundice_mw_p_m2": p_mw_m2,
            "multivariable_logit_adjusted": adj_res,
        },
        "ca19_9_incremental_es_complete_cases": {
            "n_complete_cases": int(cc.sum()),
            "binary_ca19_alone_auc": r6(a_cab_cc),
            "binary_ca19_plus_m1_auc": r6(a_m1_or_cc),
            "binary_ca19_plus_m1_delong_p": r6(p_m1_or_cc),
            "binary_ca19_plus_m2_auc": r6(a_m2_or_cc),
            "binary_ca19_plus_m2_delong_p": r6(p_m2_or_cc),
            "continuous_log1p_ca19_alone_auc": r6(a_lca_cc),
            "continuous_ca19_plus_m1_auc": r6(a_m1_zc),
            "continuous_ca19_plus_m1_delong_p": r6(p_m1_zc),
            "continuous_ca19_plus_m2_auc": r6(a_m2_zc),
            "continuous_ca19_plus_m2_delong_p": r6(p_m2_zc),
        },
        "saved_siamcat_es": {
            "n_total": int(len(y_es)),
            "m1_auc": r6(sc_m1_auc),
            "m2_auc": r6(sc_m2_auc),
            "m1_sens_at_90spec": r6(sc_m1_sens90),
            "m2_sens_at_90spec": r6(sc_m2_sens90),
            "m1_non_jaundiced_auc": r6(sc_m1_nj),
            "m2_non_jaundiced_auc": r6(sc_m2_nj),
            "m1_early_non_jaundiced_auc": r6(sc_m1_enj),
            "m2_early_non_jaundiced_auc": r6(sc_m2_enj),
            "continuous_ca19_plus_m1_auc": r6(a_sc_m1_zc),
            "continuous_ca19_plus_m1_delong_p": r6(p_sc_m1_zc),
            "continuous_ca19_plus_m2_auc": r6(a_sc_m2_zc),
            "continuous_ca19_plus_m2_delong_p": r6(p_sc_m2_zc),
        },
        "de_validation": {
            "n_total": int(len(y_de)),
            "n_pdac": n_de_pc,
            "n_controls": n_de_ctr,
            "m1_transfer_auc": r6(auc_de_m1),
            "m2_transfer_auc": r6(auc_de_m2),
            "ca19_controls_missing_prop": r6(de_ca_ctr_miss_prop),
            "ca19_pdac_missing_prop": r6(de_ca_pc_miss_prop),
            "ca19_missingness_fisher_p": p_de_ca_miss,
        },
        "external_25_study_specificity": {
            "n_external_controls": n_ext_ctr,
            "m1_control_fpr": r6(fpr_m1_ctr),
            "m2_control_fpr": r6(fpr_m2_ctr),
            "n_external_t2d": n_ext_t2d,
            "m1_t2d_fpr": r6(fpr_m1_t2d),
            "m2_t2d_fpr": r6(fpr_m2_t2d),
        },
    }

    OUT_JSON.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"[case_10] Wrote {OUT_JSON}")
    print(f"  ES strict 10x10 CV: M1={auc_m1:.4f} (C=0.25: {auc_m1_c25:.4f}) | M2={auc_m2:.4f} | Ext M2 CTR FPR={fpr_m2_ctr:.4f} (N={n_ext_ctr})")
    print(f"  Non-jaundiced AUC: M1={auc_m1_nj:.4f}, M2={auc_m2_nj:.4f} | Within-PDAC jaundice p: M1={p_mw_m1:.2e}, M2={p_mw_m2:.2e}")
    print(f"  Continuous log1p(CA19-9) N={int(cc.sum())}: alone={a_lca_cc:.4f} vs +M1={a_m1_zc:.4f} (p={p_m1_zc:.4f}), +M2={a_m2_zc:.4f} (p={p_m2_zc:.4f})")
    print(f"  DE CA19-9 missingness: CTR={de_ca_ctr_miss_prop:.1%} vs PDAC={de_ca_pc_miss_prop:.1%} (Fisher p={p_de_ca_miss:.2e})")


if __name__ == "__main__":
    main()
