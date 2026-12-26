#!/usr/bin/env python3
"""Standalone deterministic reproduction script for Case 06 (PMC10636862, J Transl Med 2023):
Leveraging circulating microbiome signatures to predict tumor immune microenvironment and
prognosis of patients with non-small cell lung cancer.

Outputs deterministic JSON to ./audit_metrics.json.
"""
from __future__ import annotations

import json
import os
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
from scipy import stats
from sklearn.model_selection import StratifiedGroupKFold

warnings.filterwarnings("ignore")

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_06"),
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


def cox_score_pvals(X: np.ndarray, T: np.ndarray, E: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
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


def td_auc_ipcw(score: np.ndarray, T: np.ndarray, E: np.ndarray, t_eval: float) -> float:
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


def maxstat_cutpoint(score: np.ndarray, T: np.ndarray, E: np.ndarray, minprop: float = 0.1) -> tuple[float, float, float]:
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


def safe_cox(df: pd.DataFrame, dur: str, ev: str, start_pen: float = 0.0):
    d = df.replace([np.inf, -np.inf], np.nan).dropna()
    cols = [c for c in d.columns if c in (dur, ev) or d[c].std() > 1e-8]
    d = d[cols]
    for pen in [start_pen] + [p for p in [0.01, 0.1, 0.5, 2.0] if p > start_pen]:
        try:
            return CoxPHFitter(penalizer=pen).fit(d, dur, ev), pen
        except Exception:
            continue
    return None, None


def main() -> None:
    np.random.seed(42)

    # 1. Parse Table S4 BioC JSON (109 NSCLC blood samples + published 14-genus MAPS coefficients)
    with open(DATA_DIR / "supplements" / "2_12967_2023_4582_MOESM2_ESM.xlsx.bioc.json", encoding="utf-8") as f:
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

    meta = pd.read_csv(DATA_DIR / "Metadata-TCGA-Kraken-17625-Samples.csv").rename(columns={"Unnamed: 0": "kraken_id"})
    meta["kraken_id"] = meta["kraken_id"].astype(str)
    uuid_map = pd.read_csv(DATA_DIR / "xena" / "gdc_case_uuid_to_barcode.tsv", sep="\t")
    uuid_map["cu_low"] = uuid_map["case_id"].astype(str).str.lower()
    uuid_map = uuid_map.sort_values(["cu_low", "submitter_id"], kind="mergesort").drop_duplicates("cu_low", keep="first")

    surv = pd.concat(
        [
            pd.read_csv(DATA_DIR / "xena" / "LUAD_survival.txt", sep="\t").rename(columns={"sample": "xena_sample"}),
            pd.read_csv(DATA_DIR / "xena" / "LUSC_survival.txt", sep="\t").rename(columns={"sample": "xena_sample"}),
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
                DATA_DIR / "Kraken-TCGA-Voom-SNM-Likely-Contaminants-Removed-Data.csv", chunksize=3000
            )
        ],
        ignore_index=True,
    )
    vsnm["Unnamed: 0"] = vsnm["Unnamed: 0"].astype(str)
    vsnm = vsnm.set_index("Unnamed: 0").loc[cohort["kraken_id"]]
    g_cols = [c for c in vsnm.columns if ".g__" in c]
    maps_recomp = sum(vsnm[t] * b for t, b in pub_coefs.items()).values
    maps_max_diff = float(np.abs(cohort["MAPS_score"].values - maps_recomp).max())

    # 2. Headline in-sample reproduction, univariate BH-FDR across 1,553 genera, duplicate patient discordance
    coh_m = cohort[cohort["OS"].notna() & cohort["OS.time"].notna()].copy().reset_index(drop=True)
    T_m, E_m = coh_m["OS.time"].values.astype(float), coh_m["OS"].values.astype(int)
    X_m = vsnm.loc[coh_m["kraken_id"], g_cols].values
    maps_m = coh_m["MAPS_score"].values
    pt_ids = coh_m["case_uuid"].values

    opt_c, opt_stat, opt_p = maxstat_cutpoint(maps_m, T_m, E_m)
    med_c = float(np.median(maps_m))
    cohort["hi_opt"] = (cohort["MAPS_score"] > opt_c).astype(int)
    cohort["hi_med"] = (cohort["MAPS_score"] > med_c).astype(int)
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

    # Exact 36-genus unpenalized multivariate Cox fit reproducing Table S4 coefficients (no 14-var refit)
    sel36_idx = np.where(uni_p_arr < 0.05)[0]
    sel36_cols = [g_cols[j] for j in sel36_idx]
    df36 = pd.DataFrame(X_m[:, sel36_idx], columns=sel36_cols)
    df36["T"], df36["E"] = T_m, E_m
    c36, pen36 = safe_cox(df36, "T", "E", start_pen=0.0)
    matched14 = [g for g in pub_coefs if c36 is not None and g in c36.params_.index and c36.summary.loc[g, "p"] < 0.05]
    max_coef_diff_36 = (
        float(max(abs(float(c36.params_[g]) - pub_coefs[g]) for g in pub_coefs if g in c36.params_.index))
        if c36 is not None
        else None
    )

    pub_c = float(concordance_index(T_m, -maps_m, E_m))
    pub_a1 = td_auc_ipcw(maps_m, T_m, E_m, 365.25)
    pub_a3 = td_auc_ipcw(maps_m, T_m, E_m, 3 * 365.25)
    pub_a5 = td_auc_ipcw(maps_m, T_m, E_m, 5 * 365.25)
    du_first = coh_m.sort_values(["case_uuid", "kraken_id"], kind="mergesort").drop_duplicates("case_uuid", keep="first")
    uniq_c = float(concordance_index(du_first["OS.time"].values, -du_first["MAPS_score"].values, du_first["OS"].values))

    # Clinical Cox model
    coh_m["MAPS_low"] = (coh_m["MAPS_score"] <= opt_c).astype(int)
    age_num = pd.to_numeric(coh_m["age_at_diagnosis"], errors="coerce")
    coh_m["age_z"] = (age_num - age_num.mean()) / age_num.std()
    coh_m["is_male"] = (coh_m["gender"].astype(str).str.upper() == "MALE").astype(int)
    coh_m["st_s"] = coh_m["pathologic_stage_label"].astype(str).str.extract(r"(Stage I{1,3}V?)")[0]
    coh_m["st_II"] = (coh_m["st_s"] == "Stage II").astype(int)
    coh_m["st_III_IV"] = coh_m["st_s"].isin(["Stage III", "Stage IV"]).astype(int)
    cov_c = ["age_z", "is_male", "st_II", "st_III_IV"]
    cc = coh_m[["OS.time", "OS", "MAPS_low", "MAPS_score", "case_uuid"] + cov_c].dropna()
    c_clin, _ = safe_cox(cc[["OS.time", "OS"] + cov_c], "OS.time", "OS")
    c_clin_m, _ = safe_cox(cc[["OS.time", "OS", "MAPS_low"] + cov_c], "OS.time", "OS")

    # 3. Raw Kraken zero-read sparsity & Poore decontamination tiers (with exact base-rate binomial test)
    raw = pd.concat(
        [
            ch[ch["Unnamed: 0"].astype(str).isin(id_set)]
            for ch in pd.read_csv(DATA_DIR / "Kraken-TCGA-Raw-Data-17625-Samples.csv", chunksize=3000)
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
        z_pcts[g.split(".")[-1]] = round(float((rc_a == 0).mean()), 4)
        rc = raw_m[g].values if g in raw_m.columns else np.zeros(len(raw_m))
        fr, _ = (
            safe_cox(pd.DataFrame({"T": T_m, "E": E_m, "x": np.log1p(rc)}), "T", "E", 0.01)
            if (rc > 0).sum() >= 2
            else (None, None)
        )
        if fr is not None and fr.summary.loc["x", "p"] < 0.05:
            raw_p_sig += 1
    z50_cnt = sum(v >= 0.5 for v in z_pcts.values())
    z90_cnt = sum(v >= 0.9 for v in z_pcts.values())
    base_n = len(pd.read_csv(DATA_DIR / "Kraken-TCGA-Voom-SNM-Likely-Contaminants-Removed-Data.csv", nrows=0).columns) - 1
    pc_cols = set(pd.read_csv(DATA_DIR / "Kraken-TCGA-Voom-SNM-Plate-Center-Filtering-Data.csv", nrows=0).columns)
    ms_cols = set(pd.read_csv(DATA_DIR / "Kraken-TCGA-Voom-SNM-Most-Stringent-Filtering-Data.csv", nrows=0).columns)
    pc_kept = sum(g in pc_cols for g in pub_coefs)
    ms_kept = sum(g in ms_cols for g in pub_coefs)
    pc_base = (len(pc_cols) - 1) / base_n
    ms_base = (len(ms_cols) - 1) / base_n
    pc_binom_p = float(stats.binom.cdf(pc_kept, 14, pc_base))
    ms_binom_p = float(stats.binom.cdf(ms_kept, 14, ms_base))

    # 4. 100-Permutation NULL & Strict 5x5 Patient-Grouped Nested CV
    uniq_pts, inv_pt = np.unique(pt_ids, return_inverse=True)
    pt_T = np.array([T_m[inv_pt == i][0] for i in range(len(uniq_pts))])
    pt_E = np.array([E_m[inv_pt == i][0] for i in range(len(uniq_pts))])
    perm_c, perm_a1, perm_a3, perm_a5, perm_lrp = [], [], [], [], []
    for _ in range(100):
        pi = np.random.permutation(len(uniq_pts))
        Tp, Ep = pt_T[pi][inv_pt], pt_E[pi][inv_pt]
        _, ps = cox_score_pvals(X_m, Tp, Ep)
        sel = np.where(ps < 0.05)[0]
        if len(sel) < 5:
            continue
        sel = sel[np.argsort(ps[sel])[: min(len(sel), 36)]]
        df_p = pd.DataFrame(X_m[:, sel], columns=[f"x{j}" for j in range(len(sel))])
        df_p["T"], df_p["E"] = Tp, Ep
        c1, _ = safe_cox(df_p, "T", "E", 0.1)
        if c1 is None:
            continue
        t14 = c1.summary.sort_values("p").index[: min(14, len(c1.params_))].tolist()
        c2, _ = safe_cox(df_p[t14 + ["T", "E"]], "T", "E", 0.05)
        if c2 is None:
            continue
        sc = df_p[list(c2.params_.index)].values @ c2.params_.values
        perm_c.append(concordance_index(Tp, -sc, Ep))
        perm_a1.append(td_auc_ipcw(sc, Tp, Ep, 365.25))
        perm_a3.append(td_auc_ipcw(sc, Tp, Ep, 3 * 365.25))
        perm_a5.append(td_auc_ipcw(sc, Tp, Ep, 5 * 365.25))
        perm_lrp.append(maxstat_cutpoint(sc, Tp, Ep)[2])
    perm_c_arr = np.array(perm_c)
    perm_a1_arr, perm_a3_arr, perm_a5_arr = np.array(perm_a1), np.array(perm_a3), np.array(perm_a5)
    perm_lrp_arr = np.array(perm_lrp)
    null_emp_p_c = float((np.sum(perm_c_arr >= pub_c) + 1) / (len(perm_c_arr) + 1))

    def run_cv(method: str, n_rep: int = 5):
        cs, a1s, a3s, a5s, lrps, clin_cs, clin_ps = [], [], [], [], [], [], []
        for rep in range(n_rep):
            sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=100 + rep)
            oof, oof_hi = np.full(len(T_m), np.nan), np.full(len(T_m), np.nan)
            for tr, te in sgkf.split(X_m, E_m, pt_ids):
                mu = X_m[tr].mean(0)
                sd = np.where(X_m[tr].std(0) > 1e-8, X_m[tr].std(0), 1.0)
                Xtr, Xte, Ttr, Etr = (X_m[tr] - mu) / sd, (X_m[te] - mu) / sd, T_m[tr], E_m[tr]
                _, ps = cox_score_pvals(Xtr, Ttr, Etr)
                if method == "author":
                    sel = np.where(ps < 0.05)[0]
                    sel = np.argsort(ps)[:14] if len(sel) < 3 else sel[np.argsort(ps[sel])[: min(len(sel), 36)]]
                    df_tr = pd.DataFrame(Xtr[:, sel], columns=[f"x{j}" for j in range(len(sel))])
                    df_tr["T"], df_tr["E"] = Ttr, Etr
                    c1, _ = safe_cox(df_tr, "T", "E", 0.1)
                    t14 = c1.summary.sort_values("p").index[: min(14, len(c1.params_))].tolist()
                    c2, _ = safe_cox(df_tr[t14 + ["T", "E"]], "T", "E", 0.05)
                    idx = [sel[int(k[1:])] for k in c2.params_.index]
                    sc_tr, sc_te = Xtr[:, idx] @ c2.params_.values, Xte[:, idx] @ c2.params_.values
                elif method == "exact_p05":
                    sel = np.where(ps < 0.05)[0]
                    if len(sel) < 2:
                        sel = np.argsort(ps)[:5]
                    df_tr = pd.DataFrame(Xtr[:, sel], columns=[f"x{j}" for j in range(len(sel))])
                    df_tr["T"], df_tr["E"] = Ttr, Etr
                    c1, _ = safe_cox(df_tr, "T", "E", 1e-4)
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
                    c, _ = safe_cox(df_tr, "T", "E", 0.05)
                    idx_u = [idx[int(k[1:])] for k in c.params_.index]
                    sc_tr, sc_te = Xtr[:, idx_u] @ c.params_.values, Xte[:, idx_u] @ c.params_.values
                cut_tr = maxstat_cutpoint(sc_tr, Ttr, Etr)[0]
                oof[te], oof_hi[te] = sc_te, (sc_te > cut_tr).astype(float)
            cs.append(concordance_index(T_m, -oof, E_m))
            a1s.append(td_auc_ipcw(oof, T_m, E_m, 365.25))
            a3s.append(td_auc_ipcw(oof, T_m, E_m, 3 * 365.25))
            a5s.append(td_auc_ipcw(oof, T_m, E_m, 5 * 365.25))
            if (oof_hi == 1).sum() >= 3 and (oof_hi == 0).sum() >= 3:
                lrps.append(logrank_test(T_m[oof_hi == 1], T_m[oof_hi == 0], E_m[oof_hi == 1], E_m[oof_hi == 0]).p_value)
            if method == "author":
                df_cl = coh_m[["OS.time", "OS"] + cov_c].copy()
                df_cl["oof_z"] = (oof - oof.mean()) / oof.std()
                fc, _ = safe_cox(df_cl, "OS.time", "OS")
                if fc is not None:
                    clin_cs.append(fc.concordance_index_)
                    clin_ps.append(fc.summary.loc["oof_z", "p"])
        return {
            "c_mean": r6(np.mean(cs)),
            "c_sd": r6(np.std(cs)),
            "auc1": r6(np.nanmean(a1s)),
            "auc3": r6(np.nanmean(a3s)),
            "auc5": r6(np.nanmean(a5s)),
            "med_logrank_p": r6(np.nanmedian(lrps)),
            "clin_plus_oof_c": r6(np.mean(clin_cs)) if clin_cs else None,
            "clin_plus_oof_med_p": r6(np.median(clin_ps)) if clin_ps else None,
        }

    cv_auth = run_cv("author", 5)
    cv_exact_p05 = run_cv("exact_p05", 5)
    cv_ridge = run_cv("ridge_top50", 5)
    cv_fix14 = run_cv("fixed14_cv", 5)

    # 5. Matched LUAD + LUSC tumor RNA-Seq (HiSeqV2) & Thorsson 2018 CIBERSORT (proxy checks)
    pt_set = set(cohort["submitter_id"].dropna())
    rna_parts = []
    for rna_fn in ("LUAD_HiSeqV2.gz", "LUSC_HiSeqV2.gz"):
        lh = pd.read_csv(DATA_DIR / "xena" / rna_fn, sep="\t", nrows=0).columns.tolist()
        part = pd.read_csv(
            DATA_DIR / "xena" / rna_fn,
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
    cib = pd.read_csv(DATA_DIR / "xena" / "TCGA_CIBERSORT_Thorsson2018.tsv", sep="\t")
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

    metrics = {
        "case_id": "case_06",
        "pmcid": "PMC10636862",
        "doi": "10.1186/s12967-023-04582-w",
        "cohort": {
            "n_total_blood_aliquots": int(len(cohort)),
            "n_unique_patients": int(cohort["case_uuid"].nunique()),
            "n_duplicated_patients": int(len(dup_ids)),
            "dup_discordant_opt_cutpoint": dup_disc_opt,
            "dup_discordant_median_cutpoint": dup_disc_med,
            "n_mapped_xena_os": int(len(coh_m)),
            "n_mapped_unique_patients": int(coh_m["case_uuid"].nunique()),
            "n_os_events": int(E_m.sum()),
            "epv_14_genera": r6(E_m.sum() / 14.0),
            "epv_36_genera_stage2_fit": r6(E_m.sum() / max(len(sel36_cols), 1)),
            "exact_36_genus_fit_penalizer": pen36,
            "exact_36_genus_fit_matched_14_count": int(len(matched14)),
            "exact_36_genus_fit_max_coef_diff": r6(max_coef_diff_36),
            "maps_exact_reproduction_max_abs_diff": maps_max_diff,
        },
        "insample_reproduction": {
            "c_index": r6(pub_c),
            "unique_patient_c_index": r6(uniq_c),
            "auc_1y": r6(pub_a1),
            "auc_3y": r6(pub_a3),
            "auc_5y": r6(pub_a5),
            "maxstat_cutpoint": r6(opt_c),
            "maxstat_logrank_p": opt_p,
            "clin_only_c_index": r6(c_clin.concordance_index_),
            "clin_plus_insample_maps_c_index": r6(c_clin_m.concordance_index_),
            "clin_plus_insample_maps_hr": r6(np.exp(c_clin_m.params_["MAPS_low"])),
            "clin_plus_insample_maps_p": float(c_clin_m.summary.loc["MAPS_low", "p"]),
        },
        "univariate_screen_1553_genera": {
            "n_genera": int(len(g_cols)),
            "nominal_p_lt_005": uni_nom_cnt,
            "expected_under_null": r6(0.05 * len(g_cols)),
            "bh_fdr_lt_005": uni_fdr_cnt,
            "min_bh_fdr": r6(uni_min_fdr),
        },
        "null_permutation_100": {
            "n_completed_perms": int(len(perm_c_arr)),
            "median_c_index": r6(np.median(perm_c_arr)),
            "p95_c_index": r6(np.percentile(perm_c_arr, 95)),
            "empirical_p_vs_observed_c": r6(null_emp_p_c),
            "median_auc_1y": r6(np.nanmedian(perm_a1_arr)),
            "median_auc_3y": r6(np.nanmedian(perm_a3_arr)),
            "median_auc_5y": r6(np.nanmedian(perm_a5_arr)),
            "pct_perms_logrank_p_lt_0001": r6(100.0 * float((perm_lrp_arr < 0.001).mean())),
        },
        "nested_cv_5x5_patient_grouped": {
            "exact_p05_leak_free": cv_exact_p05,
            "author_pipeline_leak_free": cv_auth,
            "ridge_top50_leak_free": cv_ridge,
            "leaked_fixed14_cv": cv_fix14,
        },
        "raw_sparsity_and_decontamination": {
            "n_genera_ge_50pct_zero_raw": int(z50_cnt),
            "n_genera_ge_90pct_zero_raw": int(z90_cnt),
            "raw_zero_fractions": z_pcts,
            "raw_log1p_cox_p_lt_005_count": int(raw_p_sig),
            "plate_center_retained": int(pc_kept),
            "plate_center_base_rate": r6(pc_base),
            "plate_center_binom_p": r6(pc_binom_p),
            "most_stringent_retained": int(ms_kept),
            "most_stringent_base_rate": r6(ms_base),
            "most_stringent_binom_p": r6(ms_binom_p),
        },
        "tumor_rna_and_cibersort": {
            "n_matched_unique_nsclc": int(len(coh_ru)),
            "n_matched_cibersort": int(len(coh_cib)),
            "degs_fdr_lt_005": rna_fdr_degs,
            "min_deg_fdr": r6(rna_min_fdr),
            "cd274_pdl1_mw_p": r6(pdl1_p),
            "ctla4_mw_p": r6(ctla4_p),
            "cibersort_plasma_cells_mw_p": r6(plasma_p),
        },
    }

    OUT_JSON.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"[case_06] Wrote {OUT_JSON}")
    print(f"  In-sample C={pub_c:.4f} (3y AUC={pub_a3:.4f}) | 100-perm NULL median C={np.median(perm_c_arr):.4f} (emp p={null_emp_p_c:.4f})")
    print(f"  Leak-free 5x5 nested CV: author C={cv_auth['c_mean']} (LR p={cv_auth['med_logrank_p']}) | ridge C={cv_ridge['c_mean']} | leaked14 C={cv_fix14['c_mean']}")
    print(f"  1,553-genus BH-FDR<0.05={uni_fdr_cnt} (min FDR={uni_min_fdr:.4f}) | Plate-Center={pc_kept}/14 (base {pc_base:.1%}, p={pc_binom_p:.2e})")


if __name__ == "__main__":
    main()
