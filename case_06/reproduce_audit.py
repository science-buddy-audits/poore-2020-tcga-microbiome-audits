#!/usr/bin/env python3
"""Independent offline audit reproduction script for Case 06 (PMC10636862, J Transl Med 2023):
Leveraging circulating microbiome signatures to predict tumor immune microenvironment and
prognosis of patients with non-small cell lung cancer.

Reads public datasets from DATA_DIR (default: ../data/case_06 or staged benchmark
pack) and writes flat deterministic metrics to `audit_metrics.json` and safe
aggregate summaries to `intermediate_results.json`.

All core analytical stages are exposed as modular, callable functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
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
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
from scipy import stats
from sklearn.model_selection import StratifiedGroupKFold

warnings.filterwarnings("ignore")

CASE_ID = "case_06"
CASE_DIR = Path(__file__).resolve().parent


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_06 data directory respecting DATA_DIR and published/workspace fallbacks."""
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


def _r6(v: float | int | None) -> float | int:
    if isinstance(v, (np.integer, int)):
        return int(v)
    return round(float(v), 6)


def _cox_score_pvals(X: np.ndarray, T: np.ndarray, E: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    order = np.argsort(-T, kind="mergesort")
    Xs, Ts, Es = X[order], T[order], E[order]
    n = len(Ts)
    cs1, cs2 = np.cumsum(Xs, axis=0), np.cumsum(Xs * Xs, axis=0)
    cs_n = np.arange(1, n + 1, dtype=float)
    last = np.zeros(n, dtype=int)
    for i in range(n - 1, -1, -1):
        last[i] = i if (i == n - 1 or Ts[i] != Ts[i + 1]) else last[i + 1]
    rm = cs1[last] / cs_n[last][:, None]
    rv = np.maximum(cs2[last] / cs_n[last][:, None] - rm * rm, 0.0)
    ev = Es == 1
    U, I = np.sum(Xs[ev] - rm[ev], axis=0), np.sum(rv[ev], axis=0)
    z = np.where(I > 1e-12, U / np.sqrt(np.maximum(I, 1e-12)), 0.0)
    return z, 2.0 * stats.norm.sf(np.abs(z))


def _td_auc_ipcw(score: np.ndarray, T: np.ndarray, E: np.ndarray, t_eval: float) -> float:
    km = KaplanMeierFitter().fit(T, 1 - E)
    cases, ctrls = np.where((T <= t_eval) & (E == 1))[0], np.where(T > t_eval)[0]
    if len(cases) == 0 or len(ctrls) == 0:
        return float("nan")
    w = np.array([1.0 / max(float(km.predict(max(T[i] - 1e-6, 0.0))), 1e-6) for i in cases])
    num = sum(
        wi * ((score[i] > score[ctrls]).sum() + 0.5 * (score[i] == score[ctrls]).sum())
        for wi, i in zip(w, cases)
    )
    return float(num / (w.sum() * len(ctrls)))


def _maxstat_cutpoint(score: np.ndarray, T: np.ndarray, E: np.ndarray, minprop: float = 0.1) -> tuple[float, float, float]:
    qs, n = np.sort(np.unique(score)), len(score)
    lo = max(5, int(np.ceil(minprop * n)))
    best = (-1.0, float(np.median(score)), 1.0)
    for c in qs:
        hi = score > c
        if hi.sum() < lo or (~hi).sum() < lo:
            continue
        lr = logrank_test(T[hi], T[~hi], E[hi], E[~hi])
        if lr.test_statistic > best[0]:
            best = (float(lr.test_statistic), float(c), float(lr.p_value))
    return best[1], best[0], best[2]


def _safe_cox(df: pd.DataFrame, dur: str, ev: str, start_pen: float = 0.0):
    d = df.replace([np.inf, -np.inf], np.nan).dropna()
    cols = [c for c in d.columns if c in (dur, ev) or d[c].std() > 1e-8]
    d = d[cols]
    for pen in [start_pen] + [p for p in [0.01, 0.1, 0.5, 2.0] if p > start_pen]:
        try:
            return CoxPHFitter(penalizer=pen).fit(d, dur, ev), pen
        except Exception:
            continue
    return None, None


def _load_case06_bundle(data_dir: Path | None = None) -> dict[str, Any]:
    """Load Table S4, Poore metadata, Xena survival, and Voom-SNM Likely matrix for the 109 NSCLC aliquots."""
    d = resolve_data_dir(data_dir)
    with open(d / "supplements" / "2_12967_2023_4582_MOESM2_ESM.xlsx.bioc.json", encoding="utf-8") as f:
        txt = json.load(f)[0]["documents"][0]["passages"][1]["text"]
    lines = [ln.strip() for ln in re.split(r"[\u2029\r\n]+", txt) if ln.strip()]
    raw_hdr = [c.strip() for c in lines[1].split("\u2028") if c.strip()]
    hdr: list[str] = []
    for h in raw_hdr:
        hdr.append(("MAPS_c1" if "MAPS_c1" not in hdr else "MAPS_c2") if h == "MAPS" else h)
    rows = [ln.split("\u2028")[: len(hdr)] for ln in lines[2:] if len(ln.split("\u2028")) >= len(hdr)]
    s4 = pd.DataFrame([[c.strip() for c in r] for r in rows], columns=hdr).rename(columns={"Sample": "kraken_id"})
    for mc in ("MAPS_c1", "MAPS_c2"):
        vals = pd.to_numeric(s4[mc], errors="coerce")
        if vals.notna().mean() > 0.9:
            s4["MAPS_score"] = vals
    pub_coefs = {
        c.replace("-coefficient", ""): float(pd.to_numeric(s4[c], errors="coerce").dropna().iloc[0])
        for c in hdr
        if c.endswith("-coefficient")
    }

    meta = pd.read_csv(d / "Metadata-TCGA-Kraken-17625-Samples.csv").rename(columns={"Unnamed: 0": "kraken_id"})
    meta["kraken_id"] = meta["kraken_id"].astype(str)
    uuid_map = pd.read_csv(d / "xena" / "gdc_case_uuid_to_barcode.tsv", sep="\t")
    uuid_map["cu_low"] = uuid_map["case_id"].astype(str).str.lower()
    uuid_map = uuid_map.sort_values(["cu_low", "submitter_id"], kind="mergesort").drop_duplicates("cu_low", keep="first")

    surv = pd.concat(
        [
            pd.read_csv(d / "xena" / "LUAD_survival.txt", sep="\t").rename(columns={"sample": "xena_sample"}),
            pd.read_csv(d / "xena" / "LUSC_survival.txt", sep="\t").rename(columns={"sample": "xena_sample"}),
        ],
        ignore_index=True,
    )
    surv = surv.sort_values(["_PATIENT", "xena_sample"], kind="mergesort").drop_duplicates("_PATIENT", keep="first")

    cohort = s4[["kraken_id", "MAPS_score"]].merge(meta, on="kraken_id", how="left")
    cohort["cu_low"] = cohort["case_uuid"].astype(str).str.lower()
    cohort = cohort.merge(uuid_map[["cu_low", "submitter_id"]], on="cu_low", how="left")
    fn_barcode = cohort["filename"].astype(str).str.extract(r"(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})")[0]
    cohort["submitter_id"] = cohort["submitter_id"].fillna(fn_barcode)
    cohort = cohort.merge(
        surv[["_PATIENT", "OS", "OS.time", "DSS", "DSS.time", "PFI", "PFI.time"]],
        left_on="submitter_id",
        right_on="_PATIENT",
        how="left",
    )
    cohort = cohort.sort_values("kraken_id", kind="mergesort").reset_index(drop=True)
    id_set = set(cohort["kraken_id"])

    vsnm = pd.concat(
        [
            ch[ch["Unnamed: 0"].astype(str).isin(id_set)]
            for ch in pd.read_csv(
                d / "Kraken-TCGA-Voom-SNM-Likely-Contaminants-Removed-Data.csv", chunksize=3000
            )
        ],
        ignore_index=True,
    )
    vsnm["Unnamed: 0"] = vsnm["Unnamed: 0"].astype(str)
    vsnm = vsnm.set_index("Unnamed: 0").loc[cohort["kraken_id"]]
    g_cols = [c for c in vsnm.columns if ".g__" in c]

    coh_m = cohort[cohort["OS"].notna() & cohort["OS.time"].notna()].copy().reset_index(drop=True)
    T_m, E_m = coh_m["OS.time"].values.astype(float), coh_m["OS"].values.astype(int)
    X_m = vsnm.loc[coh_m["kraken_id"], g_cols].values
    maps_m = coh_m["MAPS_score"].values
    pt_ids = coh_m["case_uuid"].values

    opt_c, opt_stat, opt_p = _maxstat_cutpoint(maps_m, T_m, E_m)
    med_c = float(np.median(maps_m))
    cohort["hi_opt"] = (cohort["MAPS_score"] > opt_c).astype(int)
    cohort["hi_med"] = (cohort["MAPS_score"] > med_c).astype(int)

    coh_m["MAPS_low"] = (coh_m["MAPS_score"] <= opt_c).astype(int)
    age_num = pd.to_numeric(coh_m["age_at_diagnosis"], errors="coerce")
    coh_m["age_z"] = (age_num - age_num.mean()) / age_num.std()
    coh_m["is_male"] = (coh_m["gender"].astype(str).str.upper() == "MALE").astype(int)
    coh_m["st_s"] = coh_m["pathologic_stage_label"].astype(str).str.extract(r"(Stage I{1,3}V?)")[0]
    coh_m["st_II"] = (coh_m["st_s"] == "Stage II").astype(int)
    coh_m["st_III_IV"] = coh_m["st_s"].isin(["Stage III", "Stage IV"]).astype(int)
    cov_c = ["age_z", "is_male", "st_II", "st_III_IV"]

    return {
        "data_dir": d,
        "cohort": cohort,
        "coh_m": coh_m,
        "id_set": id_set,
        "vsnm": vsnm,
        "g_cols": g_cols,
        "pub_coefs": pub_coefs,
        "T_m": T_m,
        "E_m": E_m,
        "X_m": X_m,
        "maps_m": maps_m,
        "pt_ids": pt_ids,
        "opt_c": opt_c,
        "opt_stat": opt_stat,
        "opt_p": opt_p,
        "med_c": med_c,
        "cov_c": cov_c,
    }


def audit_insample_reproduction_and_fdr(
    data_dir: Path | None = None,
    _bundle: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit exact 109-sample Table S4 reproduction, 1,553-genus BH-FDR screen, and clinical Cox."""
    warnings.filterwarnings("ignore")
    b = _bundle if _bundle is not None else _load_case06_bundle(data_dir)
    cohort, coh_m, vsnm, g_cols, pub_coefs = b["cohort"], b["coh_m"], b["vsnm"], b["g_cols"], b["pub_coefs"]
    T_m, E_m, X_m, maps_m, opt_c, opt_p, cov_c = (
        b["T_m"], b["E_m"], b["X_m"], b["maps_m"], b["opt_c"], b["opt_p"], b["cov_c"]
    )

    maps_recomp = sum(vsnm[t] * beta for t, beta in pub_coefs.items()).values
    maps_max_diff = float(np.abs(cohort["MAPS_score"].values - maps_recomp).max())

    dup_ids = cohort["case_uuid"].value_counts()[lambda s: s > 1].index
    dup_disc_opt = int((cohort[cohort["case_uuid"].isin(dup_ids)].groupby("case_uuid")["hi_opt"].nunique() > 1).sum())
    dup_disc_med = int((cohort[cohort["case_uuid"].isin(dup_ids)].groupby("case_uuid")["hi_med"].nunique() > 1).sum())

    uni_p = []
    for j in range(len(g_cols)):
        try:
            p = float(CoxPHFitter().fit(pd.DataFrame({"T": T_m, "E": E_m, "x": X_m[:, j]}), "T", "E").summary.loc["x", "p"])
        except Exception:
            p = float(
                CoxPHFitter(penalizer=0.01)
                .fit(pd.DataFrame({"T": T_m, "E": E_m, "x": X_m[:, j]}), "T", "E")
                .summary.loc["x", "p"]
            )
        uni_p.append(p)
    uni_p_arr = np.array(uni_p)
    ord_u = np.argsort(uni_p_arr)
    uni_fdr = np.empty_like(uni_p_arr)
    uni_fdr[ord_u] = np.clip(
        np.minimum.accumulate((uni_p_arr[ord_u] * len(uni_p_arr) / np.arange(1, len(uni_p_arr) + 1))[::-1])[::-1],
        0,
        1,
    )
    uni_nom_cnt = int((uni_p_arr < 0.05).sum())
    uni_fdr_cnt = int((uni_fdr < 0.05).sum())
    uni_min_fdr = float(uni_fdr.min())

    sel36_idx = np.where(uni_p_arr < 0.05)[0]
    sel36_cols = [g_cols[j] for j in sel36_idx]
    df36 = pd.DataFrame(X_m[:, sel36_idx], columns=sel36_cols)
    df36["T"], df36["E"] = T_m, E_m
    c36, pen36 = _safe_cox(df36, "T", "E", start_pen=0.0)
    matched14 = [g for g in pub_coefs if c36 is not None and g in c36.params_.index and c36.summary.loc[g, "p"] < 0.05]
    max_coef_diff_36 = float(max(abs(float(c36.params_[g]) - pub_coefs[g]) for g in pub_coefs if g in c36.params_.index))

    pub_c = float(concordance_index(T_m, -maps_m, E_m))
    pub_a1 = _td_auc_ipcw(maps_m, T_m, E_m, 365.25)
    pub_a3 = _td_auc_ipcw(maps_m, T_m, E_m, 3 * 365.25)
    pub_a5 = _td_auc_ipcw(maps_m, T_m, E_m, 5 * 365.25)
    du_first = coh_m.sort_values(["case_uuid", "kraken_id"], kind="mergesort").drop_duplicates("case_uuid", keep="first")
    uniq_c = float(concordance_index(du_first["OS.time"].values, -du_first["MAPS_score"].values, du_first["OS"].values))
    pt_os = coh_m.groupby("case_uuid")["OS"].first()
    cohort_unique_deaths = int(pt_os.sum())
    cohort_unique_censored = int((pt_os == 0).sum())
    cohort_duplicated_deaths = int(E_m.sum() - cohort_unique_deaths)

    cc = coh_m[["OS.time", "OS", "MAPS_low", "MAPS_score", "case_uuid"] + cov_c].dropna()
    c_clin, _ = _safe_cox(cc[["OS.time", "OS"] + cov_c], "OS.time", "OS")
    c_clin_m, _ = _safe_cox(cc[["OS.time", "OS", "MAPS_low"] + cov_c], "OS.time", "OS")

    return {
        "n_total_blood_aliquots": int(len(cohort)),
        "n_unique_patients": int(cohort["case_uuid"].nunique()),
        "n_duplicated_patients": int(len(dup_ids)),
        "dup_discordant_opt_cutpoint": dup_disc_opt,
        "dup_discordant_median_cutpoint": dup_disc_med,
        "n_mapped_xena_os": int(len(coh_m)),
        "n_mapped_unique_patients": int(coh_m["case_uuid"].nunique()),
        "n_os_events": int(E_m.sum()),
        "cohort_unique_deaths": cohort_unique_deaths,
        "cohort_unique_censored": cohort_unique_censored,
        "cohort_duplicated_deaths": cohort_duplicated_deaths,
        "epv_14_genera": _r6(E_m.sum() / 14.0),
        "epv_36_genera_stage2_fit": _r6(E_m.sum() / max(len(sel36_cols), 1)),
        "epv_unique_14": _r6(cohort_unique_deaths / 14.0),
        "epv_unique_36": _r6(cohort_unique_deaths / max(len(sel36_cols), 1)),
        "exact_36_genus_fit_penalizer": float(pen36),
        "exact_36_genus_fit_matched_14_count": int(len(matched14)),
        "exact_36_genus_fit_max_coef_diff": _r6(max_coef_diff_36),
        "maps_exact_reproduction_max_abs_diff": float(maps_max_diff),
        "insample_c_index": _r6(pub_c),
        "insample_unique_patient_c_index": _r6(uniq_c),
        "insample_auc_1y": _r6(pub_a1),
        "insample_auc_3y": _r6(pub_a3),
        "insample_auc_5y": _r6(pub_a5),
        "insample_maxstat_cutpoint": _r6(opt_c),
        "insample_maxstat_logrank_p": float(opt_p),
        "clin_only_c_index": _r6(c_clin.concordance_index_),
        "clin_plus_insample_maps_c_index": _r6(c_clin_m.concordance_index_),
        "clin_plus_insample_maps_hr": _r6(np.exp(c_clin_m.params_["MAPS_low"])),
        "clin_plus_insample_maps_p": float(c_clin_m.summary.loc["MAPS_low", "p"]),
        "univariate_n_genera": int(len(g_cols)),
        "univariate_nominal_p_lt_005": uni_nom_cnt,
        "univariate_expected_under_null": _r6(0.05 * len(g_cols)),
        "univariate_bh_fdr_lt_005": uni_fdr_cnt,
        "univariate_min_bh_fdr": _r6(uni_min_fdr),
    }


def audit_null_permutation_and_nested_cv(
    data_dir: Path | None = None,
    _bundle: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit 100-permutation cardinality-matched null and 5x5 patient-grouped nested CV protocols."""
    warnings.filterwarnings("ignore")
    np.random.seed(42)
    b = _bundle if _bundle is not None else _load_case06_bundle(data_dir)
    coh_m, g_cols, pub_coefs = b["coh_m"], b["g_cols"], b["pub_coefs"]
    T_m, E_m, X_m, maps_m, pt_ids, cov_c = b["T_m"], b["E_m"], b["X_m"], b["maps_m"], b["pt_ids"], b["cov_c"]

    pub_c = float(concordance_index(T_m, -maps_m, E_m))
    uniq_pts, inv_pt = np.unique(pt_ids, return_inverse=True)
    pt_T = np.array([T_m[inv_pt == i][0] for i in range(len(uniq_pts))])
    pt_E = np.array([E_m[inv_pt == i][0] for i in range(len(uniq_pts))])
    perm_c, perm_a1, perm_a3, perm_a5, perm_lrp = [], [], [], [], []
    for _ in range(100):
        pi = np.random.permutation(len(uniq_pts))
        Tp, Ep = pt_T[pi][inv_pt], pt_E[pi][inv_pt]
        _, ps = _cox_score_pvals(X_m, Tp, Ep)
        sel = np.where(ps < 0.05)[0]
        if len(sel) < 5:
            continue
        sel = sel[np.argsort(ps[sel])[: min(len(sel), 36)]]
        df_p = pd.DataFrame(X_m[:, sel], columns=[f"x{j}" for j in range(len(sel))])
        df_p["T"], df_p["E"] = Tp, Ep
        c1, _ = _safe_cox(df_p, "T", "E", 0.1)
        if c1 is None:
            continue
        t14 = c1.summary.sort_values("p").index[: min(14, len(c1.params_))].tolist()
        c2, _ = _safe_cox(df_p[t14 + ["T", "E"]], "T", "E", 0.05)
        if c2 is None:
            continue
        sc = df_p[list(c2.params_.index)].values @ c2.params_.values
        perm_c.append(concordance_index(Tp, -sc, Ep))
        perm_a1.append(_td_auc_ipcw(sc, Tp, Ep, 365.25))
        perm_a3.append(_td_auc_ipcw(sc, Tp, Ep, 3 * 365.25))
        perm_a5.append(_td_auc_ipcw(sc, Tp, Ep, 5 * 365.25))
        perm_lrp.append(_maxstat_cutpoint(sc, Tp, Ep)[2])
    perm_c_arr = np.array(perm_c)
    perm_a1_arr, perm_a3_arr, perm_a5_arr = np.array(perm_a1), np.array(perm_a3), np.array(perm_a5)
    perm_lrp_arr = np.array(perm_lrp)
    null_emp_p_c = float((np.sum(perm_c_arr >= pub_c) + 1) / (len(perm_c_arr) + 1))

    def _run_cv(method: str, n_rep: int = 5) -> dict[str, float]:
        cs, a1s, a3s, a5s, lrps, clin_cs, clin_ps = [], [], [], [], [], [], []
        for rep in range(n_rep):
            sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=100 + rep)
            oof, oof_hi = np.full(len(T_m), np.nan), np.full(len(T_m), np.nan)
            for tr, te in sgkf.split(X_m, E_m, pt_ids):
                mu = X_m[tr].mean(0)
                sd = np.where(X_m[tr].std(0) > 1e-8, X_m[tr].std(0), 1.0)
                Xtr, Xte, Ttr, Etr = (X_m[tr] - mu) / sd, (X_m[te] - mu) / sd, T_m[tr], E_m[tr]
                _, ps = _cox_score_pvals(Xtr, Ttr, Etr)
                if method == "author":
                    sel = np.where(ps < 0.05)[0]
                    sel = np.argsort(ps)[:14] if len(sel) < 3 else sel[np.argsort(ps[sel])[: min(len(sel), 36)]]
                    df_tr = pd.DataFrame(Xtr[:, sel], columns=[f"x{j}" for j in range(len(sel))])
                    df_tr["T"], df_tr["E"] = Ttr, Etr
                    c1, _ = _safe_cox(df_tr, "T", "E", 0.1)
                    t14 = c1.summary.sort_values("p").index[: min(14, len(c1.params_))].tolist()
                    c2, _ = _safe_cox(df_tr[t14 + ["T", "E"]], "T", "E", 0.05)
                    idx = [sel[int(k[1:])] for k in c2.params_.index]
                    sc_tr, sc_te = Xtr[:, idx] @ c2.params_.values, Xte[:, idx] @ c2.params_.values
                elif method == "exact_p05":
                    sel = np.where(ps < 0.05)[0]
                    if len(sel) < 2:
                        sel = np.argsort(ps)[:5]
                    df_tr = pd.DataFrame(Xtr[:, sel], columns=[f"x{j}" for j in range(len(sel))])
                    df_tr["T"], df_tr["E"] = Ttr, Etr
                    c1, _ = _safe_cox(df_tr, "T", "E", 1e-4)
                    sig_cols = c1.summary[c1.summary["p"] < 0.05].index.tolist()
                    if not sig_cols:
                        sig_cols = c1.summary.sort_values("p").index[: min(5, len(c1.params_))].tolist()
                    idx = [sel[int(k[1:])] for k in sig_cols]
                    coefs = c1.params_.loc[sig_cols].values
                    sc_tr, sc_te = Xtr[:, idx] @ coefs, Xte[:, idx] @ coefs
                elif method == "ridge_top50":
                    sel = np.argsort(ps)[:50]
                    df_tr = pd.DataFrame(Xtr[:, sel], columns=[f"x{j}" for j in range(len(sel))])
                    df_tr["T"], df_tr["E"] = Ttr, Etr
                    c = CoxPHFitter(penalizer=5.0, l1_ratio=0.0).fit(df_tr, "T", "E")
                    sc_tr, sc_te = Xtr[:, sel] @ c.params_.values, Xte[:, sel] @ c.params_.values
                else:
                    idx = [g_cols.index(g) for g in pub_coefs]
                    df_tr = pd.DataFrame(Xtr[:, idx], columns=[f"x{j}" for j in range(14)])
                    df_tr["T"], df_tr["E"] = Ttr, Etr
                    c, _ = _safe_cox(df_tr, "T", "E", 0.05)
                    idx_u = [idx[int(k[1:])] for k in c.params_.index]
                    sc_tr, sc_te = Xtr[:, idx_u] @ c.params_.values, Xte[:, idx_u] @ c.params_.values
                cut_tr = _maxstat_cutpoint(sc_tr, Ttr, Etr)[0]
                oof[te], oof_hi[te] = sc_te, (sc_te > cut_tr).astype(float)
            cs.append(concordance_index(T_m, -oof, E_m))
            a1s.append(_td_auc_ipcw(oof, T_m, E_m, 365.25))
            a3s.append(_td_auc_ipcw(oof, T_m, E_m, 3 * 365.25))
            a5s.append(_td_auc_ipcw(oof, T_m, E_m, 5 * 365.25))
            if (oof_hi == 1).sum() >= 3 and (oof_hi == 0).sum() >= 3:
                lrps.append(logrank_test(T_m[oof_hi == 1], T_m[oof_hi == 0], E_m[oof_hi == 1], E_m[oof_hi == 0]).p_value)
            if method == "author":
                df_cl = coh_m[["OS.time", "OS"] + cov_c].copy()
                df_cl["oof_z"] = (oof - oof.mean()) / oof.std()
                fc, _ = _safe_cox(df_cl, "OS.time", "OS")
                if fc is not None:
                    clin_cs.append(fc.concordance_index_)
                    clin_ps.append(fc.summary.loc["oof_z", "p"])
        res: dict[str, float] = {
            "c_mean": float(_r6(np.mean(cs))),
            "c_sd": float(_r6(np.std(cs))),
            "auc_1y": float(_r6(np.nanmean(a1s))),
            "auc_3y": float(_r6(np.nanmean(a3s))),
            "auc_5y": float(_r6(np.nanmean(a5s))),
            "med_logrank_p": float(_r6(np.nanmedian(lrps))),
        }
        if clin_cs:
            res["clin_plus_oof_c"] = float(_r6(np.mean(clin_cs)))
            res["clin_plus_oof_med_p"] = float(_r6(np.median(clin_ps)))
        return res

    cv_auth = _run_cv("author", 5)
    cv_exact_p05 = _run_cv("exact_p05", 5)
    cv_ridge = _run_cv("ridge_top50", 5)
    cv_fix14 = _run_cv("fixed14_cv", 5)

    out: dict[str, Any] = {
        "null_perm_n_completed": int(len(perm_c_arr)),
        "null_perm_median_c_index": _r6(np.median(perm_c_arr)),
        "null_perm_p95_c_index": _r6(np.percentile(perm_c_arr, 95)),
        "null_perm_empirical_p_vs_observed_c": _r6(null_emp_p_c),
        "null_perm_median_auc_1y": _r6(np.nanmedian(perm_a1_arr)),
        "null_perm_median_auc_3y": _r6(np.nanmedian(perm_a3_arr)),
        "null_perm_median_auc_5y": _r6(np.nanmedian(perm_a5_arr)),
        "null_perm_pct_logrank_p_lt_0001": _r6(100.0 * float((perm_lrp_arr < 0.001).mean())),
    }
    for prefix, block in (
        ("cv_exact_p05", cv_exact_p05),
        ("cv_author", cv_auth),
        ("cv_ridge_top50", cv_ridge),
        ("cv_leaked_fixed14", cv_fix14),
    ):
        for k, v in block.items():
            out[f"{prefix}_{k}"] = v
    return out


def audit_raw_sparsity_and_decontamination(
    data_dir: Path | None = None,
    _bundle: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit raw Kraken zero-read sparsity and Poore decontamination retention across the 14 MAPS genera."""
    warnings.filterwarnings("ignore")
    b = _bundle if _bundle is not None else _load_case06_bundle(data_dir)
    d, cohort, coh_m, id_set, pub_coefs = b["data_dir"], b["cohort"], b["coh_m"], b["id_set"], b["pub_coefs"]
    T_m, E_m = b["T_m"], b["E_m"]

    raw = pd.concat(
        [
            ch[ch["Unnamed: 0"].astype(str).isin(id_set)]
            for ch in pd.read_csv(d / "Kraken-TCGA-Raw-Data-17625-Samples.csv", chunksize=3000)
        ],
        ignore_index=True,
    )
    raw["Unnamed: 0"] = raw["Unnamed: 0"].astype(str)
    raw = raw.set_index("Unnamed: 0").loc[cohort["kraken_id"]]
    raw_m = raw.loc[coh_m["kraken_id"]]

    z_pcts: dict[str, float] = {}
    raw_p_sig = 0
    for g in pub_coefs:
        rc_a = raw[g].values if g in raw.columns else np.zeros(len(raw))
        g_slug = g.split(".")[-1].replace("g__", "").lower()
        z_pcts[g_slug] = round(float((rc_a == 0).mean()), 4)
        rc = raw_m[g].values if g in raw_m.columns else np.zeros(len(raw_m))
        fr, _ = (
            _safe_cox(pd.DataFrame({"T": T_m, "E": E_m, "x": np.log1p(rc)}), "T", "E", 0.01)
            if (rc > 0).sum() >= 2
            else (None, None)
        )
        if fr is not None and fr.summary.loc["x", "p"] < 0.05:
            raw_p_sig += 1

    z50_cnt = sum(v >= 0.5 for v in z_pcts.values())
    z90_cnt = sum(v >= 0.9 for v in z_pcts.values())
    base_n = len(pd.read_csv(d / "Kraken-TCGA-Voom-SNM-Likely-Contaminants-Removed-Data.csv", nrows=0).columns) - 1
    pc_cols = set(pd.read_csv(d / "Kraken-TCGA-Voom-SNM-Plate-Center-Filtering-Data.csv", nrows=0).columns)
    ms_cols = set(pd.read_csv(d / "Kraken-TCGA-Voom-SNM-Most-Stringent-Filtering-Data.csv", nrows=0).columns)
    pc_kept = sum(g in pc_cols for g in pub_coefs)
    ms_kept = sum(g in ms_cols for g in pub_coefs)
    pc_base = (len(pc_cols) - 1) / base_n
    ms_base = (len(ms_cols) - 1) / base_n
    pc_binom_p = float(stats.binom.cdf(pc_kept, 14, pc_base))
    ms_binom_p = float(stats.binom.cdf(ms_kept, 14, ms_base))

    out: dict[str, Any] = {
        "raw_n_genera_ge_50pct_zero": int(z50_cnt),
        "raw_n_genera_ge_90pct_zero": int(z90_cnt),
        "raw_log1p_cox_p_lt_005_count": int(raw_p_sig),
        "plate_center_retained": int(pc_kept),
        "plate_center_base_rate": _r6(pc_base),
        "plate_center_binom_p": _r6(pc_binom_p),
        "most_stringent_retained": int(ms_kept),
        "most_stringent_base_rate": _r6(ms_base),
        "most_stringent_binom_p": _r6(ms_binom_p),
    }
    for g_slug, frac in z_pcts.items():
        out[f"raw_zero_frac_{g_slug}"] = frac
    return out


def audit_tumor_rna_and_cibersort(
    data_dir: Path | None = None,
    _bundle: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit matched LUAD+LUSC primary tumor HiSeqV2 DEGs, checkpoints, and Thorsson 2018 CIBERSORT."""
    warnings.filterwarnings("ignore")
    b = _bundle if _bundle is not None else _load_case06_bundle(data_dir)
    d, cohort = b["data_dir"], b["cohort"]

    pt_set = set(cohort["submitter_id"].dropna())
    rna_parts = []
    for rna_fn in ("LUAD_HiSeqV2.gz", "LUSC_HiSeqV2.gz"):
        lh = pd.read_csv(d / "xena" / rna_fn, sep="\t", nrows=0).columns.tolist()
        part = pd.read_csv(
            d / "xena" / rna_fn,
            sep="\t",
            usecols=[lh[0]] + [c for c in lh[1:] if c[:12] in pt_set and c.endswith("-01")],
        ).set_index(lh[0])
        part.columns = [c[:12] for c in part.columns]
        rna_parts.append(part)
    rna = pd.concat(rna_parts, axis=1)
    rna = rna.loc[:, ~rna.columns.duplicated()]
    coh_ru = (
        cohort[cohort["submitter_id"].isin(rna.columns)]
        .sort_values(["submitter_id", "kraken_id"], kind="mergesort")
        .drop_duplicates("submitter_id", keep="first")
    )
    hi_u = coh_ru["hi_opt"].values == 1
    Y_all = rna[coh_ru["submitter_id"]].values
    _, p_all = stats.ttest_ind(Y_all[:, hi_u], Y_all[:, ~hi_u], axis=1, equal_var=False)
    p_v = p_all[~np.isnan(p_all)]
    ord_r = np.argsort(p_v)
    fdr_r = np.empty_like(p_v)
    fdr_r[ord_r] = np.clip(
        np.minimum.accumulate((p_v[ord_r] * len(p_v) / np.arange(1, len(p_v) + 1))[::-1])[::-1], 0, 1
    )
    rna_fdr_degs = int((fdr_r < 0.05).sum())
    rna_min_fdr = float(fdr_r.min())
    pdl1_p = float(
        stats.mannwhitneyu(
            rna.loc["CD274", coh_ru["submitter_id"]].values[hi_u],
            rna.loc["CD274", coh_ru["submitter_id"]].values[~hi_u],
        ).pvalue
    )
    ctla4_p = float(
        stats.mannwhitneyu(
            rna.loc["CTLA4", coh_ru["submitter_id"]].values[hi_u],
            rna.loc["CTLA4", coh_ru["submitter_id"]].values[~hi_u],
        ).pvalue
    )
    cib = pd.read_csv(d / "xena" / "TCGA_CIBERSORT_Thorsson2018.tsv", sep="\t")
    cib["pt"] = cib["SampleID"].astype(str).str.replace(".", "-", regex=False).str[:12]
    cib = cib.sort_values(["pt", "SampleID"], kind="mergesort").drop_duplicates("pt", keep="first").set_index("pt")
    coh_cib = coh_ru[coh_ru["submitter_id"].isin(cib.index)]
    hi_cib = coh_cib["hi_opt"].values == 1
    plasma_p = float(
        stats.mannwhitneyu(
            cib.loc[coh_cib["submitter_id"], "Plasma.cells"].values[hi_cib],
            cib.loc[coh_cib["submitter_id"], "Plasma.cells"].values[~hi_cib],
        ).pvalue
    )

    return {
        "rna_n_matched_unique_nsclc": int(len(coh_ru)),
        "rna_n_matched_cibersort": int(len(coh_cib)),
        "rna_degs_fdr_lt_005": rna_fdr_degs,
        "rna_min_deg_fdr": _r6(rna_min_fdr),
        "rna_cd274_pdl1_mw_p": _r6(pdl1_p),
        "rna_ctla4_mw_p": _r6(ctla4_p),
        "cibersort_plasma_cells_mw_p": _r6(plasma_p),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    bundle = _load_case06_bundle(data_dir)
    m1 = audit_insample_reproduction_and_fdr(_bundle=bundle)
    m2 = audit_null_permutation_and_nested_cv(_bundle=bundle)
    m3 = audit_raw_sparsity_and_decontamination(_bundle=bundle)
    m4 = audit_tumor_rna_and_cibersort(_bundle=bundle)

    metrics: dict[str, Any] = {}
    for block in (m1, m2, m3, m4):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "nsclc_blood_aliquots": {
                "eligible_n": m1["n_total_blood_aliquots"],
                "evaluated_n": m1["n_mapped_xena_os"],
                "events": m1["n_os_events"],
                "non_events": m1["n_mapped_xena_os"] - m1["n_os_events"],
                "note": "109 TCGA NSCLC blood aliquots (32 OS event rows, 77 censored rows) from 98 unique patients (80 LUAD + 18 LUSC; 11 duplicated LUAD patients; 28 unique patient deaths, 70 unique censored patients, 4 deaths counted twice). Row-level EPV: 32/36 = 0.888889, 32/14 = 2.285714; unique-event ratios: 28/36 = 0.777778, 28/14 = 2.000000.",
            },
            "nsclc_unique_patients": {
                "eligible_n": m1["n_mapped_unique_patients"],
                "evaluated_n": m1["n_mapped_unique_patients"],
                "events": m1["cohort_unique_deaths"],
                "non_events": m1["cohort_unique_censored"],
                "note": "98 unique TCGA NSCLC patients (80 LUAD + 18 LUSC): 28 unique patient deaths, 70 unique censored patients, 11 duplicated patients with 4 deaths counted twice across the 109 aliquot rows. Unique-event ratios: 28/36 = 0.777778, 28/14 = 2.000000.",
            },
            "univariate_genera_screen": {
                "eligible_n": m1["univariate_n_genera"],
                "evaluated_n": m1["univariate_n_genera"],
                "note": "All 1,553 genera in Poore Voom-SNM Likely-Contaminants-Removed matrix screened by univariate Cox PH.",
            },
            "maps_14_genera_panel": {
                "eligible_n": 14,
                "evaluated_n": 14,
                "note": "Published 14-genus MAPS blood signature evaluated for raw Kraken zero-read sparsity and Poore decontamination retention.",
            },
            "matched_unique_nsclc_tumors": {
                "eligible_n": m1["n_unique_patients"],
                "evaluated_n": m4["rna_n_matched_unique_nsclc"],
                "note": "97 unique NSCLC primary tumors matched to UCSC Xena LUAD/LUSC HiSeqV2 and Thorsson 2018 CIBERSORT.",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_permutations": 100,
            "n_splits": 5,
            "alpha": 0.05,
            "model_seeds": [100, 101, 102, 103, 104],
            "estimator": "CoxPHFitter (unpenalized 36-genus reproduction, Ridge top-50 penalizer=5.0), IPCW time-dependent ROC AUC, StratifiedGroupKFold 5x5 patient-grouped nested CV",
            "notes": "100 patient-level survival permutations use np.random.seed(42); 5x5 patient-grouped nested CV uses StratifiedGroupKFold with seeds 100-104.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_INSAMPLE_VS_LEAKFREE_AUTHOR_CV",
                "label": "Published in-sample MAPS C-index vs leak-free 5x5 patient-grouped nested CV (audit <=36->14 refit)",
                "assumption_changed": "Confine score-test screening (<=36 candidates), penalized stage-1/stage-2 Cox refit (penalties 0.1/0.05 -> top-14), and maxstat cutpoint strictly inside training folds grouped by patient",
                "baseline_value": m1["insample_c_index"],
                "perturbed_value": m2["cv_author_c_mean"],
                "delta": round(m2["cv_author_c_mean"] - m1["insample_c_index"], 6),
                "baseline_metric_key": "insample_c_index",
                "perturbed_metric_key": "cv_author_c_mean",
                "p_value": None,
                "n_evaluated": m1["n_mapped_xena_os"],
                "direction_preserved": False,
                "note": "Out-of-fold C-index drops from 0.877622 to a below-0.50 point estimate of 0.472827 (SD=0.050515; auxiliary median OOF log-rank p=0.455781, which does not test C against 0.50).",
            },
            {
                "check_id": "S2_INSAMPLE_VS_EXACT_P05_CV",
                "label": "Published in-sample MAPS C-index vs leak-free p<0.05 -> multivariate p<0.05 nested CV refit",
                "assumption_changed": "Confine p<0.05 two-stage selection (starting penalty 0.0001 with fallbacks) inside 5x5 patient-grouped CV",
                "baseline_value": m1["insample_c_index"],
                "perturbed_value": m2["cv_exact_p05_c_mean"],
                "delta": round(m2["cv_exact_p05_c_mean"] - m1["insample_c_index"], 6),
                "baseline_metric_key": "insample_c_index",
                "perturbed_metric_key": "cv_exact_p05_c_mean",
                "p_value": None,
                "n_evaluated": m1["n_mapped_xena_os"],
                "direction_preserved": False,
                "note": "Leak-free p<0.05 grouped nested CV refit yields below-0.50 OOF C=0.461638 (SD=0.030087; auxiliary median OOF log-rank p=0.487299).",
            },
            {
                "check_id": "S3_INSAMPLE_VS_RIDGE_TOP50_CV",
                "label": "Published in-sample MAPS C-index vs leak-free Ridge top-50 Cox nested CV",
                "assumption_changed": "Replace two-stage selection with L2-penalized Ridge Cox (penalizer=5.0) on top-50 in-fold microbial groups",
                "baseline_value": m1["insample_c_index"],
                "perturbed_value": m2["cv_ridge_top50_c_mean"],
                "delta": round(m2["cv_ridge_top50_c_mean"] - m1["insample_c_index"], 6),
                "baseline_metric_key": "insample_c_index",
                "perturbed_metric_key": "cv_ridge_top50_c_mean",
                "p_value": None,
                "n_evaluated": m1["n_mapped_xena_os"],
                "direction_preserved": False,
                "note": "Regularized leak-free Ridge Cox also yields a below-0.50 OOF point estimate (C=0.409391, SD=0.064938; auxiliary median OOF log-rank p=0.487330).",
            },
            {
                "check_id": "S4_LEAKED_FIXED14_VS_LEAKFREE_CV",
                "label": "Pre-selected 14-variable CV (leaked) vs leak-free audit nested CV",
                "assumption_changed": "Remove full-cohort pre-CV feature selection by re-selecting features strictly inside each training fold",
                "baseline_value": m2["cv_leaked_fixed14_c_mean"],
                "perturbed_value": m2["cv_author_c_mean"],
                "delta": round(m2["cv_author_c_mean"] - m2["cv_leaked_fixed14_c_mean"], 6),
                "baseline_metric_key": "cv_leaked_fixed14_c_mean",
                "perturbed_metric_key": "cv_author_c_mean",
                "p_value": None,
                "n_evaluated": m1["n_mapped_xena_os"],
                "direction_preserved": False,
                "note": "Removing prior full-cohort feature selection drops OOF C from 0.862637 to 0.472827, identifying pre-CV selection leakage as a primary driver of the apparent discrimination.",
            },
            {
                "check_id": "S5_CLINICAL_ONLY_VS_CLINICAL_PLUS_OOF_MAPS",
                "label": "Clinical-only Cox (age, sex, stage; pooled rows) vs Clinical + leak-free OOF MAPS",
                "assumption_changed": "Add leak-free out-of-fold MAPS z-score to baseline clinical Cox model fitted on pooled aliquot rows",
                "baseline_value": m1["clin_only_c_index"],
                "perturbed_value": m2["cv_author_clin_plus_oof_c"],
                "delta": round(m2["cv_author_clin_plus_oof_c"] - m1["clin_only_c_index"], 6),
                "baseline_metric_key": "clin_only_c_index",
                "perturbed_metric_key": "cv_author_clin_plus_oof_c",
                "p_value": m2["cv_author_clin_plus_oof_med_p"],
                "p_value_metric_key": "cv_author_clin_plus_oof_med_p",
                "n_evaluated": m1["n_mapped_xena_os"],
                "direction_preserved": False,
                "note": "Adding out-of-fold MAPS to the pooled-row clinical model yields C=0.762837 vs 0.754246 (median p=0.438906), showing no statistically significant incremental improvement without proving zero gain.",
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
