#!/usr/bin/env python3
"""Independent offline audit reproduction script for poore_2020 case_05.

Audits Li et al., iMeta (2023) (`PMC10989844`, TCGA-ACC).
Reads public datasets from DATA_DIR (default: ../data/case_05 or staged benchmark
pack) and writes flat deterministic metrics to `audit_metrics.json` and safe
aggregate summaries to `intermediate_results.json`.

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
from lifelines import CoxPHFitter, LogNormalAFTFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
from scipy import stats
from scipy.spatial.distance import pdist, squareform
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

CASE_ID = "case_05"
CASE_DIR = Path(__file__).resolve().parent

GENUS15: tuple[str, ...] = (
    "Ilyobacter", "Isosphaera", "Singulisphaera", "Thermopetrobacter", "Chelativorans",
    "Pseudorhodobacter", "Wenxinia", "Acidocella", "Diaphorobacter", "Vitreoscilla",
    "Bacteriovorax", "Desulfuromonas", "Proteus", "Terrimicrobium", "Haloferula",
)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_05 data directory respecting DATA_DIR and published/workspace fallbacks."""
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


def _r6(x: float | int) -> float | int:
    if isinstance(x, (np.integer, int)):
        return int(x)
    return round(float(x), 6)


def _fit_cox(df: pd.DataFrame, dur: str = "OS.time", ev: str = "OS", strata: list[str] | None = None):
    for pen in (0.0, 0.01, 0.1):
        try:
            cph = CoxPHFitter(penalizer=pen)
            cph.fit(df, duration_col=dur, event_col=ev, strata=strata)
            return cph, pen
        except Exception:
            continue
    raise RuntimeError("CoxPHFitter failed for all penalizers")


def _exact_pam_k2(D: np.ndarray) -> np.ndarray:
    n = D.shape[0]
    best_cost, best_pair = np.inf, (0, 1)
    for i in range(n - 1):
        costs = np.minimum(D[i : i + 1, :], D[i + 1 :, :]).sum(axis=1)
        jr = int(np.argmin(costs))
        if costs[jr] < best_cost:
            best_cost, best_pair = float(costs[jr]), (i, i + 1 + jr)
    return (D[best_pair[0]] <= D[best_pair[1]]).astype(int)


def _cm_dist(X: np.ndarray) -> np.ndarray:
    Xc = np.maximum(X, 0.0)
    d_bc = np.nan_to_num(squareform(pdist(Xc, "braycurtis")), nan=0.0)
    d_jd = np.nan_to_num(squareform(pdist((Xc > 0).astype(float), "jaccard")), nan=0.0)
    return 0.5 * d_bc + 0.5 * d_jd


def _author_cm_dist(X: np.ndarray) -> np.ndarray:
    """Exact distance from 04.ACC_Microbiome_Clustering_Voom-SNM.R:57-73."""
    Xc = np.maximum(X, 0.0)
    bc = np.nan_to_num(squareform(pdist(Xc, "braycurtis")), nan=0.0)
    qj = np.where(1.0 + bc > 0, (2.0 * bc) / (1.0 + bc), 0.0)
    bc_n = bc / bc.max() if bc.max() > 0 else bc
    qj_n = qj / qj.max() if qj.max() > 0 else qj
    return 0.5 * bc_n + 0.5 * qj_n


def _find_genus_col(g: str, cols: pd.Index) -> str:
    for c in cols:
        if c.endswith("g__" + g) or c.endswith("." + g) or ("g__" + g) in c:
            return str(c)
    raise KeyError(f"Genus {g!r} not found in columns")


def _load_core_tables(data_dir: Path | None = None) -> dict[str, Any]:
    d = resolve_data_dir(data_dir)
    acc_dir = d / "ACC_Project"
    tab_dir = acc_dir / "Tables"

    meta77 = pd.read_csv(tab_dir / "metadata_77_ACC.csv", index_col=0)
    clust = pd.read_csv(tab_dir / "Unspervised_clustering.csv")
    clin_tsv = pd.read_csv(acc_dir / "00.Data" / "ACC_clinic.tsv", sep="\t")
    xena_surv = pd.read_csv(d / "xena" / "ACC_survival.txt", sep="\t")

    m = meta77.copy()
    if "id" not in m.columns:
        m["id"] = m.index
    m = m.merge(clust, left_on="id", right_on=clust.columns[0], how="left")
    m = m.merge(clin_tsv, on="PATIENT_ID", how="left", suffixes=("", "_clin"))
    if "OS" not in m.columns or m["OS"].isna().any():
        xs = xena_surv.sort_values(["_PATIENT", "sample"], kind="mergesort").drop_duplicates("_PATIENT")
        m = m.merge(
            xs[["_PATIENT", "OS", "OS.time"]],
            left_on="PATIENT_ID",
            right_on="_PATIENT",
            how="left",
            suffixes=("", "_xena"),
        )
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
    R77 = mats["RAW"]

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
        m["PATIENT_ID"].map(
            pd.Series(ht_sum.values, index=[str(c)[:12] for c in ht.columns]).groupby(level=0).mean()
        )
        + 1.0
    )

    for tname in ("NR", "LR", "CR", "PR", "SR"):
        V = mats[tname]
        zc = [c for c in V.columns if c in R77.columns and (R77[c] == 0).all()]
        m["zb_" + tname] = V[zc].mean(axis=1).values

    n_os_events_metadata77 = int((meta77["vital_status"].astype(str).str.lower() == "dead").sum())

    return {
        "data_dir": d,
        "m": m,
        "mats": mats,
        "n_os_events_metadata77": n_os_events_metadata77,
    }


def audit_zero_read_cluster_artifact(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit author Voom-SNM clusters and the 105 completely absent (0 raw read) genera artifact."""
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    m, mats = t["m"], t["mats"]
    R77, V_NR, V_LR, V_CR, V_PR, V_SR = mats["RAW"], mats["NR"], mats["LR"], mats["CR"], mats["PR"], mats["SR"]

    out: dict[str, Any] = {
        "n_acc": int(len(m)),
        "n_os_events": int(m["OS"].sum()),
        "n_os_events_metadata77": int(t["n_os_events_metadata77"]),
        "ms1_pc_n": int((m["MS1_PC"] == 1).sum()),
        "ms2_pc_n": int((m["MS1_PC"] == 0).sum()),
        "ms1_putative_n": int((m["MS1_Putative"] == 1).sum()),
        "ms2_putative_n": int((m["MS1_Putative"] == 0).sum()),
    }

    for short, V in [("nr", V_NR), ("lr", V_LR), ("pc", V_CR), ("putative", V_PR), ("sr", V_SR)]:
        col_key = {"nr": "NR", "lr": "LR", "pc": "PC", "putative": "Putative", "sr": "SR"}[short]
        lb_v = _exact_pam_k2(_author_cm_dist(V.values.astype(float)))
        ag = float(max((lb_v == m["MS1_" + col_key]).mean(), (1 - lb_v == m["MS1_" + col_key]).mean()))
        out[f"author_cm_agree_{short}"] = _r6(ag)

    putative_spike_ins = [c for c in V_PR.columns if str(c).startswith("contaminant")]
    putative_microbial_cols = [c for c in V_PR.columns if c not in putative_spike_ins]
    zcols_pr = [c for c in V_PR.columns if c in R77.columns and (R77[c] == 0).all()]

    cph_pc, _ = _fit_cox(m[["OS.time", "OS", "MS1_PC"]])
    hr_pc_uni, p_pc_uni = float(np.exp(cph_pc.params_["MS1_PC"])), float(cph_pc.summary.loc["MS1_PC", "p"])
    lr_pc = logrank_test(
        m.loc[m["MS1_PC"] == 1, "OS.time"], m.loc[m["MS1_PC"] == 0, "OS.time"],
        m.loc[m["MS1_PC"] == 1, "OS"], m.loc[m["MS1_PC"] == 0, "OS"],
    )
    cph_put, _ = _fit_cox(m[["OS.time", "OS", "MS1_Putative"]])
    hr_put_uni, p_put_uni = float(np.exp(cph_put.params_["MS1_Putative"])), float(cph_put.summary.loc["MS1_Putative", "p"])

    auc_zb_put = float(max(roc_auc_score(m["MS1_Putative"], m["zb_PR"]), 1.0 - roc_auc_score(m["MS1_Putative"], m["zb_PR"])))
    p_zb_put_mw = float(stats.mannwhitneyu(m.loc[m["MS1_Putative"] == 1, "zb_PR"], m.loc[m["MS1_Putative"] == 0, "zb_PR"]).pvalue)
    auc_zb_sr = float(max(roc_auc_score(m["MS1_SR"], m["zb_SR"]), 1.0 - roc_auc_score(m["MS1_SR"], m["zb_SR"])))
    cph_zb, _ = _fit_cox(m[["OS.time", "OS", "zb_PR"]])
    hr_zb_os, p_zb_os_cox = float(np.exp(cph_zb.params_["zb_PR"])), float(cph_zb.summary.loc["zb_PR", "p"])
    auc_zb_os = float(max(roc_auc_score(m["OS"], m["zb_PR"]), 1.0 - roc_auc_score(m["OS"], m["zb_PR"])))
    rho_zb_rich = float(stats.spearmanr(m["zb_PR"], m["raw_richness"]).statistic)
    rho_zb_hlib = float(stats.spearmanr(m["zb_PR"], m["log2_host_lib"], nan_policy="omit").statistic)
    rho_zb_c1a = float(stats.spearmanr(m["zb_PR"], m["is_C1A"], nan_policy="omit").statistic)

    D_zero = np.nan_to_num(squareform(pdist(np.maximum(V_PR[zcols_pr].values, 0.0), "braycurtis")), nan=0.0)
    lab_z = _exact_pam_k2(D_zero)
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

    out.update(
        {
            "putative_total_columns": int(V_PR.shape[1]),
            "putative_microbial_genera": int(len(putative_microbial_cols)),
            "putative_synthetic_spike_ins": int(len(putative_spike_ins)),
            "n_100pct_zero_raw_genera_in_putative": int(len(zcols_pr)),
            "pct_100pct_zero_of_microbial_genera": _r6(100.0 * len(zcols_pr) / len(putative_microbial_cols)),
            "pct_100pct_zero_of_total_columns": _r6(100.0 * len(zcols_pr) / V_PR.shape[1]),
            "ms1_pc_univariate_hr": _r6(hr_pc_uni),
            "ms1_pc_univariate_cox_p": _r6(p_pc_uni),
            "ms1_pc_logrank_p": _r6(lr_pc.p_value),
            "ms1_putative_univariate_hr": _r6(hr_put_uni),
            "ms1_putative_univariate_cox_p": _r6(p_put_uni),
            "zb_pr_auc_vs_ms1_putative": _r6(auc_zb_put),
            "zb_pr_mw_p_vs_ms1_putative": float(f"{p_zb_put_mw:.6e}"),
            "zb_pr_os_hr": _r6(hr_zb_os),
            "zb_pr_os_cox_p": _r6(p_zb_os_cox),
            "zb_pr_os_auc": _r6(auc_zb_os),
            "zb_sr_auc_vs_ms1_sr": _r6(auc_zb_sr),
            "zb_pr_spearman_raw_richness": _r6(rho_zb_rich),
            "zb_pr_spearman_host_lib": _r6(rho_zb_hlib),
            "zb_pr_spearman_c1a": _r6(rho_zb_c1a),
            "pam_105_absent_genera_agree_ms1_pc": _r6(agree_z_pc),
            "pam_105_absent_genera_agree_ms1_putative": _r6(agree_z_put),
            "pam_105_absent_genera_os_logrank_p": _r6(lr_z_p),
        }
    )
    return out


def audit_raw_kraken_pam_specs(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit direct PAM k=2 clustering on raw Kraken counts across 15 specifications."""
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    m, mats = t["m"], t["mats"]
    R77, V_NR, V_CR, V_PR = mats["RAW"], mats["NR"], mats["CR"], mats["PR"]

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
            lb = _exact_pam_k2(_cm_dist(Xn))
            pv = float(
                logrank_test(
                    m.loc[lb == 1, "OS.time"], m.loc[lb == 0, "OS.time"],
                    m.loc[lb == 1, "OS"], m.loc[lb == 0, "OS"],
                ).p_value
            )
            raw_pvals.append(pv)
            lb_a = _exact_pam_k2(_author_cm_dist(Xn))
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
    return {
        "raw_pam_n_specs": int(len(raw_pvals)),
        "raw_pam_n_null_author_cm_p_ge_005": n_raw_author_null,
        "raw_pam_prop_null_author_cm": _r6(n_raw_author_null / len(raw_author_pvals)),
        "raw_pr_tss_author_cm_logrank_p": _r6(raw_pr_tss_author_p),
        "raw_pam_n_null_binary_jaccard_cm_p_ge_005": n_raw_null,
        "raw_pam_prop_null_binary_jaccard_cm": _r6(n_raw_null / len(raw_pvals)),
        "raw_pr_tss_logrank_p": _r6(raw_pr_tss_p),
    }


def audit_fifteen_genus_signature(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit the exact 15-genus survival signature on Voom-PR vs raw Kraken, 10x5 CV, and 50 permutations."""
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    m, mats = t["m"], t["mats"]
    R77, V_PR = mats["RAW"], mats["PR"]

    c15_pr = [_find_genus_col(g, V_PR.columns) for g in GENUS15]
    c15_raw = [_find_genus_col(g, R77.columns) for g in GENUS15]
    p_voom_med, p_raw_pos_lr, p_raw_med_lr, p_raw_lcpm, p_voom_zb, rhos_zb, rhos_raw = [], [], [], [], [], [], []
    t_os = m["OS.time"].values
    e_os = m["OS"].values.astype(int)
    for cp, cr in zip(c15_pr, c15_raw):
        vx = V_PR[cp].values.astype(float)
        rx = R77[cr].values.astype(float)
        lcpm = np.log1p(rx / np.maximum(m["raw_total"].values, 1.0) * 1e6)
        cph_v, _ = _fit_cox(pd.DataFrame({"OS.time": t_os, "OS": e_os, "x": (vx > np.median(vx)).astype(int)}))
        p_voom_med.append(float(cph_v.summary.loc["x", "p"]))
        cph_vz, _ = _fit_cox(pd.DataFrame({"OS.time": t_os, "OS": e_os, "x": vx, "zb": m["zb_PR"].values}))
        p_voom_zb.append(float(cph_vz.summary.loc["x", "p"]))
        pos_m = rx > 0
        if pos_m.sum() >= 3 and (~pos_m).sum() >= 3:
            p_raw_pos_lr.append(float(logrank_test(t_os[pos_m], t_os[~pos_m], e_os[pos_m], e_os[~pos_m]).p_value))
        else:
            p_raw_pos_lr.append(1.0)
        med_m = lcpm > np.median(lcpm)
        if med_m.sum() >= 3 and (~med_m).sum() >= 3:
            p_raw_med_lr.append(float(logrank_test(t_os[med_m], t_os[~med_m], e_os[med_m], e_os[~med_m]).p_value))
        else:
            p_raw_med_lr.append(1.0)
        cph_rl, _ = _fit_cox(pd.DataFrame({"OS.time": t_os, "OS": e_os, "x": lcpm}))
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

    def _fit_aft_perm(Xsub: np.ndarray, tp: np.ndarray, yp: np.ndarray) -> float:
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
    cand35_idx = np.argsort(X_all_pr.var(axis=0))[-35:]
    perm_aft_full, perm_aft_35 = [], []
    for _ in range(50):
        idx_p = rng.permutation(len(m))
        tp, yp = t_os[idx_p], y_os[idx_p]
        sd = X_all_pr.std(axis=0) + 1e-8
        sc = np.abs(X_all_pr[yp == 1].mean(axis=0) - X_all_pr[yp == 0].mean(axis=0)) / sd
        top15_full = np.argsort(sc)[-15:]
        top15_35 = cand35_idx[np.argsort(sc[cand35_idx])[-15:]]
        perm_aft_full.append(_fit_aft_perm(X_all_pr[:, top15_full], tp, yp))
        perm_aft_35.append(_fit_aft_perm(X_all_pr[:, top15_35], tp, yp))

    return {
        "voom_pr_median_split_cox_sig_count": int(sum(p < 0.05 for p in p_voom_med)),
        "raw_presence_gt0_logrank_sig_count": int(sum(p < 0.05 for p in p_raw_pos_lr)),
        "raw_presence_gt0_logrank_min_p": _r6(min(p_raw_pos_lr)),
        "raw_median_split_logrank_sig_count": int(sum(p < 0.05 for p in p_raw_med_lr)),
        "raw_median_split_logrank_min_p": _r6(min(p_raw_med_lr)),
        "raw_log1pcpm_cox_sig_count": int(sum(p < 0.05 for p in p_raw_lcpm)),
        "raw_log1pcpm_median_p": _r6(np.median(p_raw_lcpm)),
        "voom_pr_adj_zb_pr_cox_sig_count": int(sum(p < 0.05 for p in p_voom_zb)),
        "voom_pr_adj_zb_pr_median_p": _r6(np.median(p_voom_zb)),
        "median_spearman_voom_vs_zb_pr": _r6(np.median(rhos_zb)),
        "median_spearman_voom_vs_raw_lcpm": _r6(np.median(rhos_raw)),
        "insample_aft_voom_pr_auc": _r6(auc_15_aft_in),
        "cv_10x5_aft_voom_pr_auc": _r6(np.mean(aucs_aft_pr_cv)),
        "cv_10x5_aft_voom_pr_c_index": _r6(np.mean(cidx_aft_pr_cv)),
        "cv_10x5_aft_raw_lcpm_auc": _r6(np.mean(aucs_aft_raw_cv)),
        "cv_10x5_aft_raw_lcpm_c_index": _r6(np.mean(cidx_aft_raw_cv)),
        "cv_10x5_logreg_voom_pr_auc": _r6(np.mean(aucs_pr_lr_cv)),
        "cv_10x5_logreg_raw_lcpm_auc": _r6(np.mean(aucs_raw_lr_cv)),
        "perm_null_50_insample_aft_full_top15_auc": _r6(np.mean(perm_aft_full)),
        "perm_null_50_insample_aft_35cand_top15_auc": _r6(np.mean(perm_aft_35)),
    }


def audit_multivariate_cox_attenuation(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit tier-matched multivariate Cox models adjusting for stage, site, zero-baseline, and C1A."""
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    m = t["m"]

    def _run_mv(prefix: str, cols: list[str], strata: str | None = None) -> dict[str, Any]:
        sub = m[["OS.time", "OS"] + cols + ([strata] if strata else [])].dropna()
        cph, _ = _fit_cox(sub, strata=[strata] if strata else None)
        return {
            f"{prefix}_n": int(len(sub)),
            f"{prefix}_hr": _r6(np.exp(cph.params_[cols[0]])),
            f"{prefix}_p": _r6(cph.summary.loc[cols[0], "p"]),
        }

    out: dict[str, Any] = {}
    specs = [
        ("ms1_pc_plus_stage", ["MS1_PC", "stage_num"], None),
        ("ms1_pc_site_strat", ["MS1_PC"], "tissue_source_site_label"),
        ("ms1_pc_plus_zb_cr", ["MS1_PC", "zb_CR"], None),
        ("ms1_pc_plus_zb_cr_stage", ["MS1_PC", "zb_CR", "stage_num"], None),
        ("ms1_pc_plus_zb_pr", ["MS1_PC", "zb_PR"], None),
        ("ms1_pc_plus_zb_pr_stage", ["MS1_PC", "zb_PR", "stage_num"], None),
        ("ms1_pc_plus_stage_c1a", ["MS1_PC", "stage_num", "is_C1A"], None),
        ("ms1_put_plus_zb_pr", ["MS1_Putative", "zb_PR"], None),
        ("ms1_put_plus_zb_pr_stage", ["MS1_Putative", "zb_PR", "stage_num"], None),
        ("ms1_put_plus_stage_c1a", ["MS1_Putative", "stage_num", "is_C1A"], None),
    ]
    for pfx, cols, st in specs:
        out.update(_run_mv(pfx, cols, st))
    return out


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    tables = _load_core_tables(data_dir)
    m_z = audit_zero_read_cluster_artifact(_tables=tables)
    m_raw = audit_raw_kraken_pam_specs(_tables=tables)
    m_sig = audit_fifteen_genus_signature(_tables=tables)
    m_cox = audit_multivariate_cox_attenuation(_tables=tables)

    metrics: dict[str, Any] = {}
    for block in (m_z, m_raw, m_sig, m_cox):
        metrics.update(block)

    n_acc = int(m_z["n_acc"])
    n_ev = int(m_z["n_os_events"])
    m_df = tables["m"]
    c1a_sub = m_df[["OS.time", "OS", "MS1_PC", "stage_num", "is_C1A"]].dropna()
    c1a_n = int(len(c1a_sub))
    c1a_ev = int(c1a_sub["OS"].sum())

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "tcga_acc_full": {
                "eligible_n": n_acc,
                "evaluated_n": n_acc,
                "events": n_ev,
                "non_events": n_acc - n_ev,
                "note": "Exact 77 TCGA-ACC primary tumors (27 OS events in ACC_clinic.tsv/Xena vs 24 in metadata_77_ACC.csv) from ZhangDengwei/ACC_Project.",
            },
            "tcga_acc_c1a_complete": {
                "eligible_n": n_acc,
                "evaluated_n": c1a_n,
                "events": c1a_ev,
                "non_events": c1a_n - c1a_ev,
                "note": "76 of 77 TCGA-ACC tumors with non-missing host C1A/C1B transcriptomic subtype label.",
            },
            "raw_kraken_pam_specifications": {
                "eligible_n": int(m_raw["raw_pam_n_specs"]),
                "evaluated_n": int(m_raw["raw_pam_n_specs"]),
                "note": "15 raw Kraken PAM k=2 specifications (5 genus subsets x 3 normalizations: TSS, log1pCPM, RawCount).",
            },
            "fifteen_genus_signature": {
                "eligible_n": 15,
                "evaluated_n": 15,
                "note": "15 prognostic genera hard-coded in authors' 07.Clinical_Analysis.Rmd evaluated across Voom-PR, raw Kraken, and zb_PR-adjusted Cox models.",
            },
        },
        "model_settings_and_seeds": {
            "seed": 123,
            "n_splits": 5,
            "n_permutations": 50,
            "alpha": 0.05,
            "estimator": "Exact PAM k=2 (author_cm_dist & binary-Jaccard cm_dist), CoxPHFitter (penalizer=0.0 fallback 0.01/0.1), LogNormalAFTFitter (in-sample pen=0.0, 10x5 StratifiedKFold CV pen=0.1), LogisticRegression (C=1.0)",
            "notes": "10x5-fold StratifiedKFold uses seeds 0..9; 50-permutation in-sample AFT null uses numpy default_rng(123).",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_AFT_INSAMPLE_VS_RAW_CV",
                "label": "15-genus LogNormal AFT ROC-AUC: Voom-PR in-sample vs 10x5-CV on raw log1pCPM",
                "assumption_changed": "Replace in-sample Voom-PR fit with leak-free 10x5-fold CV on raw Kraken log1pCPM for the exact 15 genera",
                "baseline_value": m_sig["insample_aft_voom_pr_auc"],
                "perturbed_value": m_sig["cv_10x5_aft_raw_lcpm_auc"],
                "delta": round(m_sig["cv_10x5_aft_raw_lcpm_auc"] - m_sig["insample_aft_voom_pr_auc"], 6),
                "baseline_metric_key": "insample_aft_voom_pr_auc",
                "perturbed_metric_key": "cv_10x5_aft_raw_lcpm_auc",
                "p_value": None,
                "n_evaluated": n_acc,
                "direction_preserved": False,
                "note": "15-genus ROC-AUC collapses from 0.832593 in-sample (paper 0.83) to 0.528963 (near chance) under 10x5-CV on raw Kraken log1pCPM.",
            },
            {
                "check_id": "S2_FIFTEEN_GENERA_VOOM_VS_RAW_MEDIAN",
                "label": "15-genus univariate survival significance count: Voom-PR vs raw log1pCPM median split",
                "assumption_changed": "Evaluate the exact 15 genera on raw Kraken log1pCPM median-split log-rank instead of Voom-PR",
                "baseline_value": float(m_sig["voom_pr_median_split_cox_sig_count"]),
                "perturbed_value": float(m_sig["raw_median_split_logrank_sig_count"]),
                "delta": round(float(m_sig["raw_median_split_logrank_sig_count"]) - float(m_sig["voom_pr_median_split_cox_sig_count"]), 6),
                "baseline_metric_key": "voom_pr_median_split_cox_sig_count",
                "perturbed_metric_key": "raw_median_split_logrank_sig_count",
                "p_value": None,
                "n_evaluated": n_acc,
                "direction_preserved": False,
                "note": "All 15/15 genera are significant on Voom-PR median splits, but 0/15 are significant on raw median splits (min p=0.06994) or raw presence >0 (min p=0.089488).",
            },
            {
                "check_id": "S3_MS1_PC_COX_UNIVARIATE_VS_ZB_PR_STAGE",
                "label": "MS1_PC Cox HR: Univariate vs adjusted for absent-genus baseline zb_PR + Stage",
                "assumption_changed": "Add absent-genus baseline zb_PR and Clinical Stage to the MS1_PC Cox proportional hazards model",
                "baseline_value": m_z["ms1_pc_univariate_hr"],
                "perturbed_value": m_cox["ms1_pc_plus_zb_pr_stage_hr"],
                "delta": round(m_cox["ms1_pc_plus_zb_pr_stage_hr"] - m_z["ms1_pc_univariate_hr"], 6),
                "baseline_metric_key": "ms1_pc_univariate_hr",
                "perturbed_metric_key": "ms1_pc_plus_zb_pr_stage_hr",
                "p_value": m_cox["ms1_pc_plus_zb_pr_stage_p"],
                "p_value_metric_key": "ms1_pc_plus_zb_pr_stage_p",
                "n_evaluated": n_acc,
                "direction_preserved": False,
                "note": "MS1_PC attenuates from HR=10.404 (p=0.001462) to non-significant HR=2.939 (p=0.248304) once adjusted for zb_PR and Stage.",
            },
            {
                "check_id": "S4_MS1_PC_COX_STAGE_VS_STAGE_C1A",
                "label": "MS1_PC Cox HR: Stage-adjusted vs Stage + host C1A subtype adjusted",
                "assumption_changed": "Add established host C1A transcriptomic subtype alongside Clinical Stage",
                "baseline_value": m_cox["ms1_pc_plus_stage_hr"],
                "perturbed_value": m_cox["ms1_pc_plus_stage_c1a_hr"],
                "delta": round(m_cox["ms1_pc_plus_stage_c1a_hr"] - m_cox["ms1_pc_plus_stage_hr"], 6),
                "baseline_metric_key": "ms1_pc_plus_stage_hr",
                "perturbed_metric_key": "ms1_pc_plus_stage_c1a_hr",
                "p_value": m_cox["ms1_pc_plus_stage_c1a_p"],
                "p_value_metric_key": "ms1_pc_plus_stage_c1a_p",
                "n_evaluated": c1a_n,
                "direction_preserved": False,
                "note": "MS1_PC loses statistical significance once host C1A is included (HR=3.592, p=0.101305, N=76).",
            },
            {
                "check_id": "S5_ZERO_BASELINE_PUTATIVE_VS_STRINGENT",
                "label": "Absent-genus baseline separation AUC: Putative tier (zb_PR) vs Stringent tier (zb_SR)",
                "assumption_changed": "Compare absent-genus cluster separation in Putative tier against Stringent tier (which lacks zero-baseline variance)",
                "baseline_value": m_z["zb_pr_auc_vs_ms1_putative"],
                "perturbed_value": m_z["zb_sr_auc_vs_ms1_sr"],
                "delta": round(m_z["zb_sr_auc_vs_ms1_sr"] - m_z["zb_pr_auc_vs_ms1_putative"], 6),
                "baseline_metric_key": "zb_pr_auc_vs_ms1_putative",
                "perturbed_metric_key": "zb_sr_auc_vs_ms1_sr",
                "p_value": None,
                "n_evaluated": n_acc,
                "direction_preserved": False,
                "note": "Explains why the Stringent tier was null in the original paper: zb_SR has near-zero variance (AUC=0.512534 vs zb_PR AUC=1.000000).",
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


if __name__ == "__main__":
    run_audit()
