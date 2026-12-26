#!/usr/bin/env python3
"""Standalone deterministic reproduction script for Case 08 (PMC10072283, Front Microbiol 2023):
The microbiome types of colorectal tissue are potentially associated with the prognosis of
patients with colorectal cancer.

Outputs deterministic JSON to ./audit_metrics.json.
"""
from __future__ import annotations

import itertools
import json
import os
import re
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.exceptions import ConvergenceError
from lifelines.statistics import logrank_test
from scipy import stats
from scipy.spatial.distance import pdist, squareform

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_08"),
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


def pam_exact(X: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    D = squareform(pdist(X, metric="euclidean"))
    n = D.shape[0]
    medoids = [int(np.argmin(D.sum(axis=1)))]
    dn = D[medoids[0]].copy()
    for _ in range(1, k):
        g = np.maximum(dn[None, :] - D, 0).sum(axis=1)
        g[medoids] = -1
        nxt = int(np.argmax(g))
        medoids.append(nxt)
        dn = np.minimum(dn, D[nxt])
    medoids_arr = np.array(medoids, dtype=int)
    for _ in range(80):
        bc, bs, inm = D[medoids_arr].min(axis=0).sum(), None, set(medoids_arr.tolist())
        for mi in range(k):
            do = D[np.delete(medoids_arr, mi)].min(axis=0)
            for c in range(n):
                if c in inm:
                    continue
                cc = np.minimum(do, D[c]).sum()
                if cc < bc - 1e-10:
                    bc, bs = cc, (mi, c)
        if bs is None:
            break
        medoids_arr[bs[0]] = bs[1]
    return np.argmin(D[medoids_arr], axis=0), medoids_arr, D


def fit_cox(dc: pd.DataFrame, cols_m: list[str]) -> tuple[float, float, int, float]:
    s = dc[["T", "E"] + cols_m].dropna()
    keep = [c for c in cols_m if s[c].nunique() > 1]
    if not keep or s["E"].sum() < 5:
        return float("nan"), float("nan"), len(s), float("nan")
    for pen in [0.0, 0.01, 0.1]:
        try:
            cph = CoxPHFitter(penalizer=pen).fit(s[["T", "E"] + keep], "T", "E")
            return float(cph.hazard_ratios_[keep[0]]), float(cph.summary.loc[keep[0], "p"]), len(s), pen
        except (ConvergenceError, ValueError, np.linalg.LinAlgError):
            continue
    return float("nan"), float("nan"), len(s), float("nan")


def fast_lr_p(T: np.ndarray, E: np.ndarray, m: np.ndarray) -> float:
    u = np.unique(T[E == 1])
    if len(u) == 0 or m.sum() == 0 or m.sum() == len(m):
        return 1.0
    oi = np.argsort(T, kind="mergesort")
    Ts, Es, Ms = T[oi], E[oi], m[oi].astype(float)
    ra, r1 = np.arange(len(T), 0, -1, dtype=float), np.cumsum(Ms[::-1])[::-1]
    lo, hi = np.searchsorted(Ts, u, side="left"), np.searchsorted(Ts, u, side="right")
    D = np.array([Es[a:b].sum() for a, b in zip(lo, hi)])
    O1 = np.array([(Es[a:b] * Ms[a:b]).sum() for a, b in zip(lo, hi)])
    Ra, R1 = ra[lo], r1[lo]
    E1 = R1 * D / Ra
    V = np.where(Ra > 1, R1 * (Ra - R1) * D * (Ra - D) / (Ra**2 * (Ra - 1)), 0.0)
    return float(stats.chi2.sf((O1.sum() - E1.sum()) ** 2 / V.sum(), 1)) if V.sum() > 1e-12 else 1.0


def main() -> None:
    meta = pd.read_csv(DATA_DIR / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    crc = meta[meta["investigation"].isin(["TCGA-COAD", "TCGA-READ"])].copy()
    crc = crc.sort_index(kind="mergesort")
    orig_idx = crc.index.copy()
    crc["bc_fn"] = crc["filename"].astype(str).str.extract(r"(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})")[0]

    coad_c = pd.read_csv(DATA_DIR / "xena" / "COAD_clinicalMatrix.tsv", sep="\t")
    read_c = pd.read_csv(DATA_DIR / "xena" / "READ_clinicalMatrix.tsv", sep="\t")
    coad_c["inv"], read_c["inv"] = "TCGA-COAD", "TCGA-READ"
    clin = pd.concat([coad_c, read_c], ignore_index=True, sort=False).sort_values(["_PATIENT", "sampleID"], kind="mergesort")
    xsurv = pd.concat(
        [
            pd.read_csv(DATA_DIR / "xena" / "COAD_survival.txt", sep="\t"),
            pd.read_csv(DATA_DIR / "xena" / "READ_survival.txt", sep="\t"),
        ],
        ignore_index=True,
    )
    xsurv = xsurv.sort_values([c for c in ("_PATIENT", xsurv.columns[0]) if c in xsurv.columns], kind="mergesort")
    psurv = xsurv.groupby("_PATIENT", sort=True)[["OS", "OS.time", "DSS", "DSS.time", "PFI", "PFI.time"]].first().reset_index()

    cpat = (
        clin.groupby("_PATIENT", sort=True)
        .agg(
            inv=("inv", "first"),
            age=("age_at_initial_pathologic_diagnosis", "first"),
            gender=("gender", "first"),
            yod=("year_of_initial_pathologic_diagnosis", "first"),
            dtd=("days_to_death", "first"),
            vital=("vital_status", "first"),
            stage=("pathologic_stage", "first"),
            pt=("pathologic_T", "first"),
            pn=("pathologic_N", "first"),
        )
        .reset_index()
    )
    for df_k, m_cols in [
        (cpat, ("inv", "age", "gender", "yod", "dtd", "vital", "stage", "pt", "pn")),
        (
            crc,
            (
                "investigation",
                "age_at_diagnosis",
                "gender",
                "year_of_diagnosis",
                "days_to_death",
                "vital_status",
                "pathologic_stage_label",
                "pathologic_t_label",
                "pathologic_n_label",
            ),
        ),
    ]:
        df_k["k_inv"] = df_k[m_cols[0]].astype(str)
        df_k["k_age"] = pd.to_numeric(df_k[m_cols[1]], errors="coerce").round(0)
        df_k["k_gen"] = df_k[m_cols[2]].astype(str).str.upper().str.strip()
        df_k["k_yod"] = pd.to_numeric(df_k[m_cols[3]], errors="coerce").round(0)
        df_k["k_dtd"] = pd.to_numeric(df_k[m_cols[4]], errors="coerce").round(0).fillna(-1)
        df_k["k_vit"] = df_k[m_cols[5]].astype(str).str.upper().str.strip()
        df_k["k_stg"] = df_k[m_cols[6]].astype(str).str.extract(r"(Stage\s+I[VX]?|Stage\s+I{1,3}[ABC]?)")[0].fillna("NA")
        df_k["k_pt"] = df_k[m_cols[7]].astype(str).str.strip().replace("nan", "NA")
        df_k["k_pn"] = df_k[m_cols[8]].astype(str).str.strip().replace("nan", "NA")

    key_tiers = [
        ["k_inv", "k_age", "k_gen", "k_yod", "k_vit", "k_dtd", "k_stg", "k_pt", "k_pn"],
        ["k_inv", "k_age", "k_gen", "k_yod", "k_vit", "k_dtd", "k_stg"],
        ["k_inv", "k_age", "k_gen", "k_yod", "k_vit", "k_dtd"],
        ["k_inv", "k_age", "k_gen", "k_yod", "k_stg", "k_pt", "k_pn"],
        ["k_inv", "k_age", "k_gen", "k_yod", "k_stg"],
        ["k_inv", "k_age", "k_gen", "k_yod", "k_pt", "k_pn"],
        ["k_inv", "k_age", "k_gen", "k_yod"],
        ["k_inv", "k_age", "k_gen", "k_stg", "k_pt", "k_pn"],
    ]

    def run_sig_match(df1: pd.DataFrame, df2: pd.DataFrame, pre: dict[str, str] | None = None) -> dict[str, str]:
        matched = dict(pre) if pre else {}
        for ks in key_tiers:
            c1 = df1[~df1["case_uuid"].isin(matched)]
            c2 = df2[~df2["_PATIENT"].isin(matched.values())]
            g1 = c1.groupby(ks, dropna=False).filter(lambda x: len(x) == 1)
            g2 = c2.groupby(ks, dropna=False).filter(lambda x: len(x) == 1)
            m = g1[["case_uuid"] + ks].merge(g2[["_PATIENT"] + ks], on=ks, how="inner")
            for cu, pid in zip(m["case_uuid"], m["_PATIENT"]):
                matched[cu] = pid
        return matched

    # Extract all known filename barcodes BEFORE deduplicating crc_u so zero filename barcodes are dropped
    known_m = (
        crc.dropna(subset=["bc_fn"])
        .assign(_sid_num=lambda d: d.index.to_series().str.extract(r"(\d+)")[0].astype(float))
        .sort_values(["case_uuid", "_sid_num"], kind="mergesort")
        .drop_duplicates("case_uuid", keep="first")
        .set_index("case_uuid")["bc_fn"]
        .to_dict()
    )
    crc_u = (
        crc.assign(_has_fn=crc["bc_fn"].notna().astype(int))
        .sort_values(["case_uuid", "_has_fn"], ascending=[True, False], kind="mergesort")
        .drop_duplicates("case_uuid", keep="first")
    )
    bench_m = run_sig_match(crc_u[crc_u["case_uuid"].isin(known_m)], cpat)
    bench_acc = sum(bench_m[k] == known_m[k] for k in bench_m) / max(len(bench_m), 1)
    full_m = run_sig_match(crc_u, cpat, pre=known_m)
    crc["patient_id"] = crc["case_uuid"].map(full_m)
    crc = (
        crc.reset_index()
        .rename(columns={"index": "sample_id"})
        .merge(psurv, left_on="patient_id", right_on="_PATIENT", how="left")
        .drop(columns=["_PATIENT"])
        .set_index("sample_id")
        .loc[orig_idx]
    )

    crc_ids = set(crc.index)
    raw = pd.concat(
        [
            ch.loc[ch.index.intersection(crc_ids)]
            for ch in pd.read_csv(DATA_DIR / "Kraken-TCGA-Raw-Data-17625-Samples.csv", index_col=0, chunksize=3000)
        ]
    ).loc[orig_idx]
    cols = raw.columns.tolist()
    phyla = pd.Series(
        [re.search(r"p__([^.]+)", c).group(1) if re.search(r"p__([^.]+)", c) else "NA" for c in cols],
        index=cols,
    )
    p_cols = phyla[phyla != "NA"].index
    p_mat = raw[p_cols].T.groupby(phyla[p_cols]).sum().T
    p_rel = p_mat.div(p_mat.sum(axis=1), axis=0)
    g_rel = raw.div(raw.sum(axis=1), axis=0)
    crc["sh_ln"] = -(g_rel * np.log(g_rel.replace(0, np.nan))).sum(axis=1)
    for p in ["Proteobacteria", "Firmicutes", "Actinobacteria", "Bacteroidetes"]:
        crc[p] = p_rel[p]
    pt = crc[crc["sample_type"] == "Primary Tumor"].copy()

    # Table S1 correlated null simulation (N=533, 50,000 replicates)
    parts15 = sorted(
        set(
            tuple(sorted(c)) if min(c) < min(set(range(5)) - set(c)) else tuple(sorted(set(range(5)) - set(c)))
            for r in [1, 2]
            for c in itertools.combinations(range(5), r)
        )
    )
    parts8_s1 = [(0,), (0, 1), (0, 2), (0, 3), (0, 4), (0, 1, 2), (0, 1, 3), (0, 1, 4)]
    pi_s1 = np.array([240, 71, 96, 86, 40], dtype=float) / 533.0
    ev, evec = np.linalg.eigh(np.diag(pi_s1) - np.outer(pi_s1, pi_s1))
    Z_sim = np.random.default_rng(2024).standard_normal((50000, 5)) @ (evec * np.sqrt(np.maximum(ev, 0))[None, :]).T

    def sim_minp(plist: list[tuple[int, ...]]) -> np.ndarray:
        W = np.zeros((5, len(plist)))
        den = np.zeros(len(plist))
        for j, p in enumerate(plist):
            W[list(p), j] = 1.0
            pp = pi_s1[list(p)].sum()
            den[j] = np.sqrt(pp * (1.0 - pp))
        return stats.chi2.sf((((Z_sim @ W) / den[None, :]) ** 2).max(axis=1), 1)

    s1_p8 = float((sim_minp(parts8_s1) <= 0.0067).mean())
    s1_p15 = float((sim_minp(parts15) <= 0.0067).mean())

    def audit_cohort(df_in: pd.DataFrame, allow_zero_t: bool = False):
        ds = df_in[df_in["OS"].notna() & (df_in["OS.time"] >= 0 if allow_zero_t else df_in["OS.time"] > 0)].copy()
        X4 = ds[["Proteobacteria", "Firmicutes", "Actinobacteria", "Bacteroidetes"]].values
        lab2, _, _ = pam_exact(X4, 2)
        lab5, _, _ = pam_exact(X4, 5)
        ds["pam2"], ds["pam5"] = lab2, lab5
        T, E = ds["OS.time"].values, ds["OS"].values
        p_lr2 = float(logrank_test(T[lab2 == 0], T[lab2 == 1], E[lab2 == 0], E[lab2 == 1]).p_value)
        pres = sorted(
            [
                (
                    p,
                    float(
                        logrank_test(
                            T[np.isin(lab5, list(p))], T[~np.isin(lab5, list(p))],
                            E[np.isin(lab5, list(p))], E[~np.isin(lab5, list(p))],
                        ).p_value
                    ),
                )
                for p in parts15
            ],
            key=lambda x: x[1],
        )
        bp, mp_obs = pres[0]
        pmasks = [np.isin(lab5, list(p)) for p in parts15]
        rng = np.random.default_rng(7)
        perm_p = float(
            (np.array([min(fast_lr_p(T[i], E[i], pm) for pm in pmasks) for i in (rng.permutation(len(T)) for _ in range(300))]) <= mp_obs).mean()
        )
        ds["best_merge"] = np.isin(lab5, list(bp)).astype(int)
        ds["stage_num"] = (
            ds["pathologic_stage_label"]
            .astype(str)
            .str.extract(r"(Stage\s+I[VX]?|Stage\s+I{1,3})")[0]
            .map({"Stage I": 1, "Stage II": 2, "Stage III": 3, "Stage IV": 4})
        )
        ds["age"] = pd.to_numeric(ds["age_at_diagnosis"], errors="coerce")
        ds["is_wgs"] = (ds["experimental_strategy"] == "WGS").astype(int)
        ds["is_hiseq"] = (ds["platform"] == "Illumina HiSeq").astype(int)
        ds["is_read"] = (ds["investigation"] == "TCGA-READ").astype(int)
        ds["is_male"] = (ds["gender"].astype(str).str.upper() == "MALE").astype(int)
        ds["T"], ds["E"] = ds["OS.time"], ds["OS"]
        ct_p, ct_s = pd.crosstab(ds["pam2"], ds["platform"]), pd.crosstab(ds["pam2"], ds["experimental_strategy"])
        chi_p, pv_p = stats.chi2_contingency(ct_p)[:2] if ct_p.shape[1] > 1 else (0.0, 1.0)
        chi_s, pv_s = stats.chi2_contingency(ct_s)[:2] if ct_s.shape[1] > 1 else (0.0, 1.0)
        hr_u, p_u, n_u, _ = fit_cox(ds, ["pam2"])
        hr_f, p_f, n_f, _ = fit_cox(ds, ["pam2", "age", "stage_num", "is_read", "is_male", "is_wgs", "is_hiseq"])
        hr_bm, p_bm, n_bm, _ = fit_cox(ds, ["best_merge", "age", "stage_num", "is_read", "is_male", "is_wgs", "is_hiseq"])
        ph_res = {}
        for ph in ["Proteobacteria", "Firmicutes", "Actinobacteria", "Bacteroidetes"]:
            ds["hi"] = (ds[ph] >= ds[ph].median()).astype(int)
            h0, p0, _, _ = fit_cox(ds, ["hi"])
            hf, pf, nf, _ = fit_cox(ds, ["hi", "age", "stage_num", "is_read", "is_male", "is_wgs", "is_hiseq"])
            ph_res[ph] = {"unadj_hr": r6(h0), "unadj_p": r6(p0), "full_hr": r6(hf), "full_p": r6(pf), "n": int(nf)}
        return ds, {
            "n": int(len(ds)),
            "deaths": int(ds["OS"].sum()),
            "pam2_unadj_hr": r6(hr_u),
            "pam2_unadj_cox_p": r6(p_u),
            "pam2_logrank_p": r6(p_lr2),
            "pam2_full_adj_hr": r6(hr_f),
            "pam2_full_adj_p": r6(p_f),
            "pam2_full_adj_n": int(n_f),
            "best_merge15_obs_min_lr_p": r6(mp_obs),
            "best_merge15_perm_snoop_p": r6(perm_p),
            "best_merge15_full_adj_hr": r6(hr_bm),
            "best_merge15_full_adj_p": r6(p_bm),
            "chi2_pam2_vs_platform": r6(chi_p),
            "p_pam2_vs_platform": float(pv_p),
            "chi2_pam2_vs_strategy": r6(chi_s),
            "p_pam2_vs_strategy": float(pv_s),
            "phyla": ph_res,
        }

    # Explicit deterministic strategy/platform/numeric-sample-id tie-breakers (no ASCII "s1000" < "s999" dependence)
    pt["_sid_num"] = pt.index.to_series().str.extract(r"(\d+)")[0].astype(float)
    pt["_is_wgs"] = (pt["experimental_strategy"] == "WGS").astype(int)
    pt["_is_hiseq"] = (pt["platform"] == "Illumina HiSeq").astype(int)

    # All un-deduplicated PT samples strategy confounding check (independent of any deduplication rule)
    pt_all_os = pt[pt["OS"].notna() & (pt["OS.time"] > 0)].copy()
    lab2_all_pt, _, _ = pam_exact(pt_all_os[["Proteobacteria", "Firmicutes", "Actinobacteria", "Bacteroidetes"]].values, 2)
    ct_all_strat = pd.crosstab(lab2_all_pt, pt_all_os["experimental_strategy"])
    chi_all_strat, pv_all_strat = stats.chi2_contingency(ct_all_strat)[:2]

    pt_fn = (
        pt[pt["bc_fn"].notna()]
        .sort_values(["case_uuid", "_is_wgs", "_is_hiseq", "_sid_num"], ascending=[True, False, False, True], kind="mergesort")
        .drop_duplicates("case_uuid", keep="first")
    )
    _, m_fn = audit_cohort(pt_fn, allow_zero_t=False)
    pt_all_dedup = (
        pt.sort_values(["case_uuid", "_is_wgs", "_is_hiseq", "_sid_num"], ascending=[True, False, False, True], kind="mergesort")
        .drop_duplicates("case_uuid", keep="first")
    )
    _, m_573 = audit_cohort(pt_all_dedup, allow_zero_t=False)
    pt_rna_dedup = (
        pt[pt["experimental_strategy"] == "RNA-Seq"]
        .sort_values(["case_uuid", "_is_hiseq", "_sid_num"], ascending=[True, False, True], kind="mergesort")
        .drop_duplicates("case_uuid", keep="first")
    )
    ds_575, m_575 = audit_cohort(pt_rna_dedup, allow_zero_t=False)

    # Co-occurrence network sign check: 33 bacterial phyla (k__Bacteria) within Cluster 1 & Cluster 2 + pooled N=575
    bact_p_cols = [c for c in p_cols if c.startswith("k__Bacteria.")]
    bact_p_mat = raw[bact_p_cols].T.groupby(phyla[bact_p_cols]).sum().T

    def compute_net(sub_pm: pd.DataFrame) -> dict:
        pm_c = sub_pm.loc[:, (sub_pm > 0).sum(axis=0) > 0]
        rel_c = pm_c.div(pm_c.sum(axis=1), axis=0)
        clr_c = np.log(pm_c + 0.5)
        clr_c = clr_c.sub(clr_c.mean(axis=1), axis=0)
        out_n = {"n_samples": int(len(pm_c)), "n_phyla": int(pm_c.shape[1])}
        for nm, mat, mth in [("raw_rel_pearson", rel_c, "pearson"), ("raw_rel_spearman", rel_c, "spearman"), ("clr_pearson", clr_c, "pearson")]:
            R = mat.corr(method=mth).values
            n_m = len(mat)
            P = 2 * stats.t.sf(np.abs(R * np.sqrt((n_m - 2) / np.maximum(1 - R**2, 1e-12))), df=n_m - 2)
            iu = np.triu_indices_from(R, k=1)
            rs = R[iu][(P[iu] < 0.01) & (np.abs(R[iu]) > 0.2)]
            neg_prop = float((rs < 0).sum() / max(len(rs), 1))
            out_n[nm] = {"edges": int(len(rs)), "pos": int((rs > 0).sum()), "neg": int((rs < 0).sum()), "neg_prop": r6(neg_prop)}
        return out_n

    net_res = {
        "pooled_all_phyla": compute_net(p_mat.loc[ds_575.index]),
        "pooled_bacteria_33phyla": compute_net(bact_p_mat.loc[ds_575.index]),
        "cluster_0_bacteria_33phyla": compute_net(bact_p_mat.loc[ds_575.index[ds_575["pam2"] == 0]]),
        "cluster_1_bacteria_33phyla": compute_net(bact_p_mat.loc[ds_575.index[ds_575["pam2"] == 1]]),
    }

    # Poore Voom-SNM decontamination sensitivity across all 5 staged tiers (N=575, linearized 2^x phylum relative abundances)
    voom_res = {}
    ids_575 = set(ds_575.index)
    named_g = ["Escherichia", "Staphylococcus", "Enterococcus", "Pseudomonas", "Neisseria", "Mycobacterium", "Streptococcus", "Lactobacillus", "Bacteroides"]
    for tag_v, fn in [
        ("voom_full", "Kraken-TCGA-Voom-SNM-Full-Data.csv"),
        ("voom_likely_contaminants_removed", "Kraken-TCGA-Voom-SNM-Likely-Contaminants-Removed-Data.csv"),
        ("voom_plate_center_filtering", "Kraken-TCGA-Voom-SNM-Plate-Center-Filtering-Data.csv"),
        ("voom_all_putative_removed", "Kraken-TCGA-Voom-SNM-All-Putative-Contaminants-Removed-Data.csv"),
        ("voom_most_stringent", "Kraken-TCGA-Voom-SNM-Most-Stringent-Filtering-Data.csv"),
    ]:
        vm = pd.concat(
            [c for c in (ch.loc[ch.index.intersection(ids_575)] for ch in pd.read_csv(DATA_DIR / fn, index_col=0, chunksize=3000)) if len(c) > 0]
        ).loc[ds_575.index]
        vlin = np.power(2.0, vm.values.astype(float))
        vlin_df = pd.DataFrame(vlin, index=vm.index, columns=vm.columns)
        vc = vm.columns.tolist()
        vp = pd.Series([re.search(r"p__([^.]+)", c).group(1) if re.search(r"p__([^.]+)", c) else "NA" for c in vc], index=vc)
        tot_lin = vlin_df.sum(axis=1).replace(0, np.nan)
        pdf = pd.DataFrame({p: vlin_df[vp[vp == p].index].sum(axis=1) / tot_lin for p in ["Proteobacteria", "Firmicutes", "Actinobacteria", "Bacteroidetes"] if (vp == p).any()}).fillna(0.0)
        l2v, _, _ = pam_exact(pdf.values, 2)
        p2v = float(logrank_test(ds_575.loc[l2v == 0, "T"], ds_575.loc[l2v == 1, "T"], ds_575.loc[l2v == 0, "E"], ds_575.loc[l2v == 1, "E"]).p_value)
        pg = sum(any(f"g__{g}" in c for c in vc) for g in named_g)
        voom_res[tag_v] = {
            "taxa": int(vm.shape[1]),
            "base_rate_vs_raw_1993": r6(vm.shape[1] / 1993.0),
            "retention_vs_voom_full_1795": r6(vm.shape[1] / 1795.0),
            "named_biomarker_genera_retained_of_9": int(pg),
            "pam2_logrank_p": r6(p2v),
        }

    metrics = {
        "case_id": "case_08",
        "pmcid": "PMC10072283",
        "doi": "10.3389/fmicb.2023.1100873",
        "linkage": {
            "signature_benchmark_precision": r6(bench_acc),
            "signature_benchmark_matched": int(len(bench_m)),
            "signature_benchmark_known_total": int(len(known_m)),
            "linked_crc_cases_with_os": int(crc[crc["OS"].notna()]["case_uuid"].nunique()),
            "total_crc_cases_in_poore": int(crc["case_uuid"].nunique()),
        },
        "table_s1_correlated_null_50k": {
            "n_reported": 533,
            "reported_min_p": 0.0067,
            "p_min_le_00067_given_8_merges": r6(s1_p8),
            "p_min_le_00067_given_15_merges": r6(s1_p15),
            "bonferroni_15_merges": r6(0.0067 * 15),
        },
        "all_pt_un_deduplicated_strategy_check": {
            "n_samples": int(len(pt_all_os)),
            "chi2_pam2_vs_strategy": r6(chi_all_strat),
            "p_pam2_vs_strategy": float(pv_all_strat),
        },
        "cohort_filename_only": m_fn,
        "cohort_all_pt_unique_wgs_pref": m_573,
        "cohort_rnaseq_unique": m_575,
        "cooccurrence_network_n575": net_res,
        "voom_snm_decontamination_n575": voom_res,
    }

    OUT_JSON.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"[case_08] Wrote {OUT_JSON}")
    print(
        f"  Table S1 50k null: P(min p<=0.0067 | 15 merges)={s1_p15:.4f} (Bonf={0.0067*15:.4f}) | "
        f"RNA-Seq N={m_575['n']} PAM2 LR p={m_575['pam2_logrank_p']} | Batch chi2 platform={m_575['chi2_pam2_vs_platform']} (p={m_575['p_pam2_vs_platform']:.2e})"
    )


if __name__ == "__main__":
    main()
