#!/usr/bin/env python3
"""Standalone deterministic reproduction script for Case 05 (PMC10989844, iMeta 2023):
Intratumoral microbiota is associated with prognosis in patients with adrenocortical carcinoma.

Outputs deterministic JSON to ./audit_metrics.json.
"""
from __future__ import annotations

import json
import os
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, LogNormalAFTFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
from scipy import stats
from scipy.spatial.distance import pdist, squareform
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_05"),
    )
)
OUT_JSON = Path(__file__).resolve().parent / "audit_metrics.json"


def r6(x: float | int | None) -> float | int | None:
    if x is None:
        return None
    if isinstance(x, (np.integer, int)):
        return int(x)
    f = float(x)
    return None if (np.isnan(f) or np.isinf(f)) else round(f, 6)


def fit_cox(df: pd.DataFrame, dur: str = "OS.time", ev: str = "OS", strata: list[str] | None = None):
    for pen in (0.0, 0.01, 0.1):
        try:
            cph = CoxPHFitter(penalizer=pen)
            cph.fit(df, duration_col=dur, event_col=ev, strata=strata)
            return cph, pen
        except Exception:
            continue
    raise RuntimeError("CoxPHFitter failed for all penalizers")


def exact_pam_k2(D: np.ndarray) -> np.ndarray:
    n = D.shape[0]
    best_cost, best_pair = np.inf, (0, 1)
    for i in range(n - 1):
        costs = np.minimum(D[i : i + 1, :], D[i + 1 :, :]).sum(axis=1)
        jr = int(np.argmin(costs))
        if costs[jr] < best_cost:
            best_cost, best_pair = float(costs[jr]), (i, i + 1 + jr)
    return (D[best_pair[0]] <= D[best_pair[1]]).astype(int)


def cm_dist(X: np.ndarray) -> np.ndarray:
    Xc = np.maximum(X, 0.0)
    d_bc = np.nan_to_num(squareform(pdist(Xc, "braycurtis")), nan=0.0)
    d_jd = np.nan_to_num(squareform(pdist((Xc > 0).astype(float), "jaccard")), nan=0.0)
    return 0.5 * d_bc + 0.5 * d_jd


def author_cm_dist(X: np.ndarray) -> np.ndarray:
    """Exact distance from 04.ACC_Microbiome_Clustering_Voom-SNM.R:57-73:
    clip negatives, Bray-Curtis + quantitative Jaccard (2*bc/(1+bc)), max-normalized 50/50."""
    Xc = np.maximum(X, 0.0)
    bc = np.nan_to_num(squareform(pdist(Xc, "braycurtis")), nan=0.0)
    qj = np.where(1.0 + bc > 0, (2.0 * bc) / (1.0 + bc), 0.0)
    bc_n = bc / bc.max() if bc.max() > 0 else bc
    qj_n = qj / qj.max() if qj.max() > 0 else qj
    return 0.5 * bc_n + 0.5 * qj_n


def find_genus_col(g: str, cols: pd.Index) -> str | None:
    for c in cols:
        if c.endswith("g__" + g) or c.endswith("." + g) or ("g__" + g) in c:
            return str(c)
    return None


def main() -> None:
    acc_dir = DATA_DIR / "ACC_Project"
    tab_dir = acc_dir / "Tables"

    meta77 = pd.read_csv(tab_dir / "metadata_77_ACC.csv", index_col=0)
    clust = pd.read_csv(tab_dir / "Unspervised_clustering.csv")
    clin_tsv = pd.read_csv(acc_dir / "00.Data" / "ACC_clinic.tsv", sep="\t")
    xena_surv = pd.read_csv(DATA_DIR / "xena" / "ACC_survival.txt", sep="\t")

    m = meta77.copy()
    if "id" not in m.columns:
        m["id"] = m.index
    m = m.merge(clust, left_on="id", right_on=clust.columns[0], how="left")
    m = m.merge(clin_tsv, on="PATIENT_ID", how="left", suffixes=("", "_clin"))
    if "OS" not in m.columns or m["OS"].isna().any():
        xs = xena_surv.sort_values(["_PATIENT", "sample"], kind="mergesort").drop_duplicates("_PATIENT")
        m = m.merge(xs[["_PATIENT", "OS", "OS.time"]], left_on="PATIENT_ID", right_on="_PATIENT", how="left", suffixes=("", "_xena"))
    m = m.sort_values("id", kind="mergesort").reset_index(drop=True)

    tiers = {
        "RAW": "Raw-ACC.csv",
        "NR": "Voom-SNM-ACC.csv",
        "LR": "Voom-SNM-Filter-Likely-ACC.csv",
        "CR": "Voom-SNM-Filter-Plate_Center-ACC.csv",
        "PR": "Voom-SNM-Filter-Putative-ACC.csv",
        "SR": "Voom-SNM-Filter-Stringent-ACC.csv",
    }
    mats = {t: pd.read_csv(tab_dir / fn, index_col=0).loc[m["id"]] for t, fn in tiers.items()}
    R77, V_NR, V_LR, V_CR, V_PR, V_SR = mats["RAW"], mats["NR"], mats["LR"], mats["CR"], mats["PR"], mats["SR"]

    for short, col in [
        ("NR", "Without_combined"),
        ("LR", "Likely_combined"),
        ("PC", "PC_combined"),
        ("Putative", "Putative_combined"),
        ("SR", "Strigent_combined"),
    ]:
        u = sorted(m[col].dropna().unique())
        hi = u[0] if m.loc[m[col] == u[0], "OS"].mean() >= m.loc[m[col] == u[1], "OS"].mean() else u[1]
        m["MS1_" + short] = (m[col] == hi).astype(int)

    stg_map = {"Stage I": 1, "Stage II": 2, "Stage III": 3, "Stage IV": 4}
    stg_src = "Clinical.Stage" if "Clinical.Stage" in m.columns else "pathologic_stage_label"
    m["stage_num"] = m[stg_src].astype(str).str.strip().map(stg_map).fillna(
        m["pathologic_stage_label"].astype(str).str.strip().map(stg_map)
    )
    m["T_num"] = m["T.stage"].astype(str).str.replace("T", "", regex=False).apply(pd.to_numeric, errors="coerce")
    m["is_C1A"] = m["C1A_C1B"].astype(str).str.contains("C1A", case=False).astype(float)
    m.loc[m["C1A_C1B"].isna(), "is_C1A"] = np.nan
    m["raw_total"] = R77.sum(axis=1).values
    m["raw_richness"] = (R77 > 0).sum(axis=1).values

    ht = pd.read_csv(tab_dir / "TCGA-ACC.htseq_counts.tsv", sep="\t", index_col=0)
    assert ht.columns.is_unique, "Expected unique sample columns in TCGA-ACC.htseq_counts.tsv"
    ht_sum = (np.power(2.0, ht) - 1.0).sum(axis=0) if ht.values.max() < 50 else ht.sum(axis=0)
    m["log2_host_lib"] = np.log2(
        m["PATIENT_ID"].map(pd.Series(ht_sum.values, index=[str(c)[:12] for c in ht.columns]).groupby(level=0).mean()) + 1.0
    )

    n_os_events_metadata77 = int(
        (meta77["vital_status"].astype(str).str.lower() == "dead").sum()
    ) if "vital_status" in meta77.columns else None

    # Verify author_cm_dist reproduces Unspervised_clustering.csv 77/77 across all 5 Voom tiers
    author_cm_voom_agree = {}
    for short, V in [("NR", V_NR), ("LR", V_LR), ("PC", V_CR), ("Putative", V_PR), ("SR", V_SR)]:
        lb_v = exact_pam_k2(author_cm_dist(V.values.astype(float)))
        ag = float(max((lb_v == m["MS1_" + short]).mean(), (1 - lb_v == m["MS1_" + short]).mean()))
        author_cm_voom_agree[short] = r6(ag)

    # 1. Author headline clusters & 100%-zero-read Voom-SNM artifact
    for t, V in [("NR", V_NR), ("LR", V_LR), ("CR", V_CR), ("PR", V_PR), ("SR", V_SR)]:
        zc = [c for c in V.columns if c in R77.columns and (R77[c] == 0).all()]
        m["zb_" + t] = V[zc].mean(axis=1).values

    putative_spike_ins = [c for c in V_PR.columns if str(c).startswith("contaminant")]
    putative_microbial_cols = [c for c in V_PR.columns if c not in putative_spike_ins]

    cph_pc, _ = fit_cox(m[["OS.time", "OS", "MS1_PC"]])
    hr_pc_uni, p_pc_uni = float(np.exp(cph_pc.params_["MS1_PC"])), float(cph_pc.summary.loc["MS1_PC", "p"])
    lr_pc = logrank_test(
        m.loc[m["MS1_PC"] == 1, "OS.time"], m.loc[m["MS1_PC"] == 0, "OS.time"],
        m.loc[m["MS1_PC"] == 1, "OS"], m.loc[m["MS1_PC"] == 0, "OS"],
    )
    cph_put, _ = fit_cox(m[["OS.time", "OS", "MS1_Putative"]])
    hr_put_uni, p_put_uni = float(np.exp(cph_put.params_["MS1_Putative"])), float(cph_put.summary.loc["MS1_Putative", "p"])

    zcols_pr = [c for c in V_PR.columns if c in R77.columns and (R77[c] == 0).all()]
    auc_zb_put = float(max(roc_auc_score(m["MS1_Putative"], m["zb_PR"]), 1.0 - roc_auc_score(m["MS1_Putative"], m["zb_PR"])))
    p_zb_put_mw = float(stats.mannwhitneyu(m.loc[m["MS1_Putative"] == 1, "zb_PR"], m.loc[m["MS1_Putative"] == 0, "zb_PR"]).pvalue)
    auc_zb_sr = float(max(roc_auc_score(m["MS1_SR"], m["zb_SR"]), 1.0 - roc_auc_score(m["MS1_SR"], m["zb_SR"])))
    cph_zb, _ = fit_cox(m[["OS.time", "OS", "zb_PR"]])
    hr_zb_os, p_zb_os_cox = float(np.exp(cph_zb.params_["zb_PR"])), float(cph_zb.summary.loc["zb_PR", "p"])
    auc_zb_os = float(max(roc_auc_score(m["OS"], m["zb_PR"]), 1.0 - roc_auc_score(m["OS"], m["zb_PR"])))
    rho_zb_rich = float(stats.spearmanr(m["zb_PR"], m["raw_richness"]).statistic)
    rho_zb_hlib = float(stats.spearmanr(m["zb_PR"], m["log2_host_lib"], nan_policy="omit").statistic)
    rho_zb_c1a = float(stats.spearmanr(m["zb_PR"], m["is_C1A"], nan_policy="omit").statistic)

    D_zero = np.nan_to_num(squareform(pdist(np.maximum(V_PR[zcols_pr].values, 0.0), "braycurtis")), nan=0.0)
    lab_z = exact_pam_k2(D_zero)
    if m.loc[lab_z == 1, "OS"].mean() < m.loc[lab_z == 0, "OS"].mean():
        lab_z = 1 - lab_z
    agree_z_pc = float(max((lab_z == m["MS1_PC"]).mean(), (1 - lab_z == m["MS1_PC"]).mean()))
    agree_z_put = float(max((lab_z == m["MS1_Putative"]).mean(), (1 - lab_z == m["MS1_Putative"]).mean()))
    lr_z_p = float(
        logrank_test(
            m.loc[lab_z == 1, "OS.time"], m.loc[lab_z == 0, "OS.time"],
            m.loc[lab_z == 1, "OS"], m.loc[lab_z == 0, "OS"],
        ).p_value
    )

    # 2. Raw Kraken PAM clustering across 15 specifications (both author_cm_dist & binary-Jaccard cm_dist)
    raw_subsets = {
        "RAW_all": list(R77.columns),
        "RAW_NR": [c for c in V_NR.columns if c in R77.columns],
        "RAW_CR": [c for c in V_CR.columns if c in R77.columns],
        "RAW_PR": [c for c in V_PR.columns if c in R77.columns],
        "RAW_NZ50": [c for c in R77.columns if (R77[c] > 0).mean() >= 0.5],
    }
    raw_pvals: list[float] = []
    raw_author_pvals: list[float] = []
    raw_pr_tss_p = 1.0
    raw_pr_tss_author_p = 1.0
    for sname, cols in raw_subsets.items():
        Xr = R77[cols].values.astype(float)
        rs = np.maximum(Xr.sum(axis=1, keepdims=True), 1.0)
        for nname, Xn in [("TSS", Xr / rs), ("log1pCPM", np.log1p(Xr / rs * 1e6)), ("RawCount", Xr)]:
            lb = exact_pam_k2(cm_dist(Xn))
            pv = float(
                logrank_test(
                    m.loc[lb == 1, "OS.time"], m.loc[lb == 0, "OS.time"],
                    m.loc[lb == 1, "OS"], m.loc[lb == 0, "OS"],
                ).p_value
            )
            raw_pvals.append(pv)
            lb_a = exact_pam_k2(author_cm_dist(Xn))
            pv_a = float(
                logrank_test(
                    m.loc[lb_a == 1, "OS.time"], m.loc[lb_a == 0, "OS.time"],
                    m.loc[lb_a == 1, "OS"], m.loc[lb_a == 0, "OS"],
                ).p_value
            )
            raw_author_pvals.append(pv_a)
            if sname == "RAW_PR" and nname == "TSS":
                raw_pr_tss_p = pv
                raw_pr_tss_author_p = pv_a
    n_raw_null = int(sum(p >= 0.05 for p in raw_pvals))
    n_raw_author_null = int(sum(p >= 0.05 for p in raw_author_pvals))

    # 3. Exact 15-genus signature collapse & out-of-sample CV
    genus15 = [
        "Ilyobacter", "Isosphaera", "Singulisphaera", "Thermopetrobacter", "Chelativorans",
        "Pseudorhodobacter", "Wenxinia", "Acidocella", "Diaphorobacter", "Vitreoscilla",
        "Bacteriovorax", "Desulfuromonas", "Proteus", "Terrimicrobium", "Haloferula",
    ]
    c15_pr = [find_genus_col(g, V_PR.columns) for g in genus15]
    c15_raw = [find_genus_col(g, R77.columns) for g in genus15]
    p_voom_med, p_raw_pos_lr, p_raw_med_lr, p_raw_lcpm, p_voom_zb, rhos_zb, rhos_raw = [], [], [], [], [], [], []
    t_os = m["OS.time"].values
    e_os = m["OS"].values.astype(int)
    for cp, cr in zip(c15_pr, c15_raw):
        vx = V_PR[cp].values.astype(float)
        rx = R77[cr].values.astype(float)
        lcpm = np.log1p(rx / np.maximum(m["raw_total"].values, 1.0) * 1e6)
        cph_v, _ = fit_cox(pd.DataFrame({"OS.time": t_os, "OS": e_os, "x": (vx > np.median(vx)).astype(int)}))
        p_voom_med.append(float(cph_v.summary.loc["x", "p"]))
        cph_vz, _ = fit_cox(pd.DataFrame({"OS.time": t_os, "OS": e_os, "x": vx, "zb": m["zb_PR"].values}))
        p_voom_zb.append(float(cph_vz.summary.loc["x", "p"]))
        # Log-rank on raw presence (>0) avoids Hauck-Donner separation when 0 deaths occur in rx > 0
        pos_m = rx > 0
        if pos_m.sum() >= 3 and (~pos_m).sum() >= 3:
            p_raw_pos_lr.append(float(logrank_test(t_os[pos_m], t_os[~pos_m], e_os[pos_m], e_os[~pos_m]).p_value))
        else:
            p_raw_pos_lr.append(1.0)
        # Log-rank on raw log1pCPM median split (matching authors' 06.R median-split design)
        med_m = lcpm > np.median(lcpm)
        if med_m.sum() >= 3 and (~med_m).sum() >= 3:
            p_raw_med_lr.append(float(logrank_test(t_os[med_m], t_os[~med_m], e_os[med_m], e_os[~med_m]).p_value))
        else:
            p_raw_med_lr.append(1.0)
        cph_rl, _ = fit_cox(pd.DataFrame({"OS.time": t_os, "OS": e_os, "x": lcpm}))
        p_raw_lcpm.append(float(cph_rl.summary.loc["x", "p"]))
        rhos_zb.append(float(stats.spearmanr(vx, m["zb_PR"].values).statistic))
        rhos_raw.append(float(stats.spearmanr(vx, lcpm).statistic))

    y_os = e_os
    X15_pr = V_PR[c15_pr].values
    X15_raw = np.log1p(R77[c15_raw].values.astype(float) / np.maximum(m["raw_total"].values[:, None], 1.0) * 1e6)
    df_aft_pr = pd.DataFrame(X15_pr, columns=[f"g{i}" for i in range(15)])
    df_aft_pr["OS.time"], df_aft_pr["OS"] = t_os, y_os
    df_aft_raw = pd.DataFrame(X15_raw, columns=[f"g{i}" for i in range(15)])
    df_aft_raw["OS.time"], df_aft_raw["OS"] = t_os, y_os

    aft_in = LogNormalAFTFitter(penalizer=0.0).fit(df_aft_pr, duration_col="OS.time", event_col="OS")
    auc_15_aft_in = float(roc_auc_score(y_os, -aft_in.predict_median(df_aft_pr)))

    aucs_aft_pr_cv, cidx_aft_pr_cv = [], []
    aucs_aft_raw_cv, cidx_aft_raw_cv = [], []
    aucs_pr_lr_cv, aucs_raw_lr_cv = [], []
    for seed in range(10):
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
        oof_ap, oof_ar, oof_p, oof_r = np.zeros(len(m)), np.zeros(len(m)), np.zeros(len(m)), np.zeros(len(m))
        for tr, te in skf.split(X15_pr, y_os):
            fa = LogNormalAFTFitter(penalizer=0.1).fit(df_aft_pr.iloc[tr], "OS.time", "OS")
            oof_ap[te] = -fa.predict_median(df_aft_pr.iloc[te])
            fr = LogNormalAFTFitter(penalizer=0.1).fit(df_aft_raw.iloc[tr], "OS.time", "OS")
            oof_ar[te] = -fr.predict_median(df_aft_raw.iloc[te])
            oof_p[te] = LogisticRegression(C=1.0, max_iter=500).fit(X15_pr[tr], y_os[tr]).predict_proba(X15_pr[te])[:, 1]
            oof_r[te] = LogisticRegression(C=1.0, max_iter=500).fit(X15_raw[tr], y_os[tr]).predict_proba(X15_raw[te])[:, 1]
        aucs_aft_pr_cv.append(roc_auc_score(y_os, oof_ap))
        cidx_aft_pr_cv.append(concordance_index(t_os, -oof_ap, y_os))
        aucs_aft_raw_cv.append(roc_auc_score(y_os, oof_ar))
        cidx_aft_raw_cv.append(concordance_index(t_os, -oof_ar, y_os))
        aucs_pr_lr_cv.append(roc_auc_score(y_os, oof_p))
        aucs_raw_lr_cv.append(roc_auc_score(y_os, oof_r))

    # 50-permutation in-sample LogNormalAFTFitter null (holding model family constant)
    def fit_aft_perm(Xsub: np.ndarray, tp: np.ndarray, yp: np.ndarray) -> float:
        dfp = pd.DataFrame(Xsub, columns=[f"g{i}" for i in range(Xsub.shape[1])])
        dfp["OS.time"], dfp["OS"] = tp, yp
        for pen in (0.0, 0.01, 0.1):
            try:
                f = LogNormalAFTFitter(penalizer=pen).fit(dfp, "OS.time", "OS")
                return float(roc_auc_score(yp, -f.predict_median(dfp)))
            except Exception:
                continue
        return 0.5

    rng = np.random.default_rng(123)
    X_all_pr = V_PR.values
    # 35-candidate pool: top 35 variance microbial features as a size-matched screening pool
    cand35_idx = np.argsort(X_all_pr.var(axis=0))[-35:]
    perm_aft_full, perm_aft_35 = [], []
    for _ in range(50):
        idx_p = rng.permutation(len(m))
        tp, yp = t_os[idx_p], y_os[idx_p]
        sd = X_all_pr.std(axis=0) + 1e-8
        sc = np.abs(X_all_pr[yp == 1].mean(axis=0) - X_all_pr[yp == 0].mean(axis=0)) / sd
        top15_full = np.argsort(sc)[-15:]
        top15_35 = cand35_idx[np.argsort(sc[cand35_idx])[-15:]]
        perm_aft_full.append(fit_aft_perm(X_all_pr[:, top15_full], tp, yp))
        perm_aft_35.append(fit_aft_perm(X_all_pr[:, top15_35], tp, yp))

    # 4. Multivariate Cox: incremental value & tier-matched confounding
    def run_mv(cols: list[str], strata: str | None = None) -> dict[str, float | int]:
        sub = m[["OS.time", "OS"] + cols + ([strata] if strata else [])].dropna()
        cph, pen = fit_cox(sub, strata=[strata] if strata else None)
        return {
            "n": int(len(sub)),
            "hr": r6(np.exp(cph.params_[cols[0]])),
            "p": r6(cph.summary.loc[cols[0], "p"]),
            "penalizer": pen,
        }

    metrics = {
        "case_id": "case_05",
        "pmcid": "PMC10989844",
        "doi": "10.1002/imt2.102",
        "cohort": {
            "n_acc": int(len(m)),
            "n_os_events": int(m["OS"].sum()),
            "n_os_events_acc_clinic": int(m["OS"].sum()),
            "n_os_events_metadata77": n_os_events_metadata77,
            "ms1_pc_counts": {"MS1": int((m["MS1_PC"] == 1).sum()), "MS2": int((m["MS1_PC"] == 0).sum())},
            "ms1_putative_counts": {"MS1": int((m["MS1_Putative"] == 1).sum()), "MS2": int((m["MS1_Putative"] == 0).sum())},
            "putative_total_columns": int(V_PR.shape[1]),
            "putative_microbial_genera": int(len(putative_microbial_cols)),
            "putative_synthetic_spike_ins": int(len(putative_spike_ins)),
            "n_100pct_zero_raw_genera_in_putative": int(len(zcols_pr)),
            "pct_100pct_zero_of_microbial_genera": r6(100.0 * len(zcols_pr) / len(putative_microbial_cols)),
            "pct_100pct_zero_of_total_columns": r6(100.0 * len(zcols_pr) / V_PR.shape[1]),
        },
        "author_clusters_and_zero_read_artifact": {
            "author_cm_dist_reproduces_voom_tiers": author_cm_voom_agree,
            "ms1_pc_univariate_hr": r6(hr_pc_uni),
            "ms1_pc_univariate_cox_p": r6(p_pc_uni),
            "ms1_pc_logrank_p": r6(lr_pc.p_value),
            "ms1_putative_univariate_hr": r6(hr_put_uni),
            "ms1_putative_univariate_cox_p": r6(p_put_uni),
            "zb_pr_auc_vs_ms1_putative": r6(auc_zb_put),
            "zb_pr_mw_p_vs_ms1_putative": p_zb_put_mw,
            "zb_pr_os_hr": r6(hr_zb_os),
            "zb_pr_os_cox_p": r6(p_zb_os_cox),
            "zb_pr_os_auc": r6(auc_zb_os),
            "zb_sr_auc_vs_ms1_sr": r6(auc_zb_sr),
            "zb_pr_spearman_raw_richness": r6(rho_zb_rich),
            "zb_pr_spearman_host_lib": r6(rho_zb_hlib),
            "zb_pr_spearman_c1a": r6(rho_zb_c1a),
            "pam_105_absent_genera_agree_ms1_pc": r6(agree_z_pc),
            "pam_105_absent_genera_agree_ms1_putative": r6(agree_z_put),
            "pam_105_absent_genera_os_logrank_p": r6(lr_z_p),
        },
        "raw_kraken_pam_15_specs": {
            "n_specs": int(len(raw_pvals)),
            "n_null_author_cm_p_ge_005": n_raw_author_null,
            "prop_null_author_cm": r6(n_raw_author_null / len(raw_author_pvals)),
            "raw_pr_tss_author_cm_logrank_p": r6(raw_pr_tss_author_p),
            "n_null_binary_jaccard_cm_p_ge_005": n_raw_null,
            "prop_null_binary_jaccard_cm": r6(n_raw_null / len(raw_pvals)),
            "raw_pr_tss_logrank_p": r6(raw_pr_tss_p),
        },
        "fifteen_genus_signature": {
            "voom_pr_median_split_cox_sig_count": int(sum(p < 0.05 for p in p_voom_med)),
            "raw_presence_gt0_logrank_sig_count": int(sum(p < 0.05 for p in p_raw_pos_lr)),
            "raw_presence_gt0_logrank_min_p": r6(min(p_raw_pos_lr)),
            "raw_median_split_logrank_sig_count": int(sum(p < 0.05 for p in p_raw_med_lr)),
            "raw_median_split_logrank_min_p": r6(min(p_raw_med_lr)),
            "raw_log1pcpm_cox_sig_count": int(sum(p < 0.05 for p in p_raw_lcpm)),
            "raw_log1pcpm_median_p": r6(np.median(p_raw_lcpm)),
            "voom_pr_adj_zb_pr_cox_sig_count": int(sum(p < 0.05 for p in p_voom_zb)),
            "voom_pr_adj_zb_pr_median_p": r6(np.median(p_voom_zb)),
            "median_spearman_voom_vs_zb_pr": r6(np.median(rhos_zb)),
            "median_spearman_voom_vs_raw_lcpm": r6(np.median(rhos_raw)),
            "insample_aft_voom_pr_auc": r6(auc_15_aft_in),
            "cv_10x5_aft_voom_pr_auc": r6(np.mean(aucs_aft_pr_cv)),
            "cv_10x5_aft_voom_pr_c_index": r6(np.mean(cidx_aft_pr_cv)),
            "cv_10x5_aft_raw_lcpm_auc": r6(np.mean(aucs_aft_raw_cv)),
            "cv_10x5_aft_raw_lcpm_c_index": r6(np.mean(cidx_aft_raw_cv)),
            "cv_10x5_logreg_voom_pr_auc": r6(np.mean(aucs_pr_lr_cv)),
            "cv_10x5_logreg_raw_lcpm_auc": r6(np.mean(aucs_raw_lr_cv)),
            "perm_null_50_insample_aft_full_top15_auc": r6(np.mean(perm_aft_full)),
            "perm_null_50_insample_aft_35cand_top15_auc": r6(np.mean(perm_aft_35)),
        },
        "multivariate_cox_ms1_pc": {
            "plus_stage": run_mv(["MS1_PC", "stage_num"]),
            "site_stratified": run_mv(["MS1_PC"], strata="tissue_source_site_label"),
            "plus_zb_cr": run_mv(["MS1_PC", "zb_CR"]),
            "plus_zb_cr_and_stage": run_mv(["MS1_PC", "zb_CR", "stage_num"]),
            "plus_zb_pr": run_mv(["MS1_PC", "zb_PR"]),
            "plus_zb_pr_and_stage": run_mv(["MS1_PC", "zb_PR", "stage_num"]),
            "plus_stage_and_c1a": run_mv(["MS1_PC", "stage_num", "is_C1A"]),
        },
        "multivariate_cox_ms1_putative": {
            "plus_zb_pr": run_mv(["MS1_Putative", "zb_PR"]),
            "plus_zb_pr_and_stage": run_mv(["MS1_Putative", "zb_PR", "stage_num"]),
            "plus_stage_and_c1a": run_mv(["MS1_Putative", "stage_num", "is_C1A"]),
        },
    }

    OUT_JSON.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"[case_05] Wrote {OUT_JSON}")
    print(
        f"  105/{len(putative_microbial_cols)} absent microbial genera zb_PR -> AUC vs MS1_Putative={auc_zb_put:.4f}, "
        f"PAM-on-absent agree MS1_PC={agree_z_pc:.1%} / MS1_Putative={agree_z_put:.1%} (OS p={lr_z_p:.5f})"
    )
    print(
        f"  Raw PAM null: author_cm={n_raw_author_null}/{len(raw_author_pvals)}, bin_jaccard={n_raw_null}/{len(raw_pvals)} | "
        f"15-genus raw_pos_lr={metrics['fifteen_genus_signature']['raw_presence_gt0_logrank_sig_count']}/15, "
        f"raw_med_lr={metrics['fifteen_genus_signature']['raw_median_split_logrank_sig_count']}/15 | "
        f"10x5-CV AFT RAW={metrics['fifteen_genus_signature']['cv_10x5_aft_raw_lcpm_auc']}"
    )


if __name__ == "__main__":
    main()
