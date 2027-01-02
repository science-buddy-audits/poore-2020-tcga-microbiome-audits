#!/usr/bin/env python3
"""Independent offline audit reproduction script for Case 08 (PMC10072283, Front Microbiol 2023):
The microbiome types of colorectal tissue are potentially associated with the prognosis of
patients with colorectal cancer.

Reads public datasets from DATA_DIR (default: ../data/case_08 or staged benchmark
pack) and writes flat deterministic metrics to `audit_metrics.json` and safe
aggregate summaries to `intermediate_results.json`.

All core analytical stages are exposed as modular, callable functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import itertools
import json
import os
import re
import warnings
from pathlib import Path
from typing import Any

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.exceptions import ConvergenceError
from lifelines.statistics import logrank_test
from scipy import stats
from scipy.spatial.distance import pdist, squareform

CASE_ID = "case_08"
CASE_DIR = Path(__file__).resolve().parent

PARTS15: list[tuple[int, ...]] = sorted(
    set(
        tuple(sorted(c)) if min(c) < min(set(range(5)) - set(c)) else tuple(sorted(set(range(5)) - set(c)))
        for r in (1, 2)
        for c in itertools.combinations(range(5), r)
    )
)
PARTS8_S1: list[tuple[int, ...]] = [(0,), (0, 1), (0, 2), (0, 3), (0, 4), (0, 1, 2), (0, 1, 3), (0, 1, 4)]


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_08 data directory respecting DATA_DIR and published/workspace fallbacks."""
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


def _pam_exact(X: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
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


def _fit_cox(dc: pd.DataFrame, cols_m: list[str]) -> tuple[float, float, int, float]:
    s = dc[["T", "E"] + cols_m].dropna()
    keep = [c for c in cols_m if s[c].nunique() > 1]
    if not keep or s["E"].sum() < 5:
        return float("nan"), float("nan"), len(s), float("nan")
    for pen in (0.0, 0.01, 0.1):
        try:
            cph = CoxPHFitter(penalizer=pen).fit(s[["T", "E"] + keep], "T", "E")
            return float(cph.hazard_ratios_[keep[0]]), float(cph.summary.loc[keep[0], "p"]), len(s), pen
        except (ConvergenceError, ValueError, np.linalg.LinAlgError):
            continue
    return float("nan"), float("nan"), len(s), float("nan")


def _fast_lr_p(T: np.ndarray, E: np.ndarray, m: np.ndarray) -> float:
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


def _load_case08_bundle(data_dir: Path | None = None) -> dict[str, Any]:
    d = resolve_data_dir(data_dir)
    meta = pd.read_csv(d / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    crc = meta[meta["investigation"].isin(["TCGA-COAD", "TCGA-READ"])].copy()
    crc = crc.sort_index(kind="mergesort")
    orig_idx = crc.index.copy()
    crc["bc_fn"] = crc["filename"].astype(str).str.extract(r"(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})")[0]

    coad_c = pd.read_csv(d / "xena" / "COAD_clinicalMatrix.tsv", sep="\t")
    read_c = pd.read_csv(d / "xena" / "READ_clinicalMatrix.tsv", sep="\t")
    coad_c["inv"], read_c["inv"] = "TCGA-COAD", "TCGA-READ"
    clin = pd.concat([coad_c, read_c], ignore_index=True, sort=False).sort_values(["_PATIENT", "sampleID"], kind="mergesort")
    xsurv = pd.concat(
        [
            pd.read_csv(d / "xena" / "COAD_survival.txt", sep="\t"),
            pd.read_csv(d / "xena" / "READ_survival.txt", sep="\t"),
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
    for df_k, m_cols in (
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
    ):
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

    def _run_sig_match(df1: pd.DataFrame, df2: pd.DataFrame, pre: dict[str, str] | None = None) -> dict[str, str]:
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

    known_m = (
        crc.dropna(subset=["bc_fn"])
        .assign(_sid_num=lambda df_: df_.index.to_series().str.extract(r"(\d+)")[0].astype(float))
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
    bench_m = _run_sig_match(crc_u[crc_u["case_uuid"].isin(known_m)], cpat)
    bench_acc = sum(bench_m[k] == known_m[k] for k in bench_m) / max(len(bench_m), 1)
    full_m = _run_sig_match(crc_u, cpat, pre=known_m)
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
            for ch in pd.read_csv(d / "Kraken-TCGA-Raw-Data-17625-Samples.csv", index_col=0, chunksize=3000)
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
    for p in ("Proteobacteria", "Firmicutes", "Actinobacteria", "Bacteroidetes"):
        crc[p] = p_rel[p]

    pt = crc[crc["sample_type"] == "Primary Tumor"].copy()
    pt["_sid_num"] = pt.index.to_series().str.extract(r"(\d+)")[0].astype(float)
    pt["_is_wgs"] = (pt["experimental_strategy"] == "WGS").astype(int)
    pt["_is_hiseq"] = (pt["platform"] == "Illumina HiSeq").astype(int)

    pt_rna_dedup = (
        pt[pt["experimental_strategy"] == "RNA-Seq"]
        .sort_values(["case_uuid", "_is_hiseq", "_sid_num"], ascending=[True, False, True], kind="mergesort")
        .drop_duplicates("case_uuid", keep="first")
    )
    ds_575 = pt_rna_dedup[pt_rna_dedup["OS"].notna() & (pt_rna_dedup["OS.time"] > 0)].copy()
    lab2_575, _, _ = _pam_exact(ds_575[["Proteobacteria", "Firmicutes", "Actinobacteria", "Bacteroidetes"]].values, 2)
    ds_575["pam2"] = lab2_575
    ds_575["T"], ds_575["E"] = ds_575["OS.time"], ds_575["OS"]

    bact_p_cols = [c for c in p_cols if c.startswith("k__Bacteria.")]
    bact_p_mat = raw[bact_p_cols].T.groupby(phyla[bact_p_cols]).sum().T

    return {
        "data_dir": d,
        "crc": crc,
        "pt": pt,
        "ds_575": ds_575,
        "p_mat": p_mat,
        "bact_p_mat": bact_p_mat,
        "bench_acc": bench_acc,
        "bench_matched": int(len(bench_m)),
        "known_total": int(len(known_m)),
    }


def _audit_single_cohort(df_in: pd.DataFrame, prefix: str) -> dict[str, Any]:
    ds = df_in[df_in["OS"].notna() & (df_in["OS.time"] > 0)].copy()
    X4 = ds[["Proteobacteria", "Firmicutes", "Actinobacteria", "Bacteroidetes"]].values
    lab2, _, _ = _pam_exact(X4, 2)
    lab5, _, _ = _pam_exact(X4, 5)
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
            for p in PARTS15
        ],
        key=lambda x: x[1],
    )
    bp, mp_obs = pres[0]
    pmasks = [np.isin(lab5, list(p)) for p in PARTS15]
    rng = np.random.default_rng(7)
    perm_p = float(
        (np.array([min(_fast_lr_p(T[i], E[i], pm) for pm in pmasks) for i in (rng.permutation(len(T)) for _ in range(300))]) <= mp_obs).mean()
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

    hr_u, p_u, _, _ = _fit_cox(ds, ["pam2"])
    hr_f, p_f, n_f, _ = _fit_cox(ds, ["pam2", "age", "stage_num", "is_read", "is_male", "is_wgs", "is_hiseq"])
    hr_bm, p_bm, _, _ = _fit_cox(ds, ["best_merge", "age", "stage_num", "is_read", "is_male", "is_wgs", "is_hiseq"])

    out: dict[str, Any] = {
        f"{prefix}n": int(len(ds)),
        f"{prefix}deaths": int(ds["OS"].sum()),
        f"{prefix}pam2_unadj_hr": _r6(hr_u),
        f"{prefix}pam2_unadj_cox_p": _r6(p_u),
        f"{prefix}pam2_logrank_p": _r6(p_lr2),
        f"{prefix}pam2_full_adj_hr": _r6(hr_f),
        f"{prefix}pam2_full_adj_p": _r6(p_f),
        f"{prefix}pam2_full_adj_n": int(n_f),
        f"{prefix}best_merge15_obs_min_lr_p": _r6(mp_obs),
        f"{prefix}best_merge15_perm_snoop_p": _r6(perm_p),
        f"{prefix}best_merge15_full_adj_hr": _r6(hr_bm),
        f"{prefix}best_merge15_full_adj_p": _r6(p_bm),
        f"{prefix}chi2_pam2_vs_platform": _r6(chi_p),
        f"{prefix}p_pam2_vs_platform": float(pv_p),
        f"{prefix}chi2_pam2_vs_strategy": _r6(chi_s),
        f"{prefix}p_pam2_vs_strategy": float(pv_s),
    }
    for ph in ("Proteobacteria", "Firmicutes", "Actinobacteria", "Bacteroidetes"):
        ph_l = ph.lower()
        ds["hi"] = (ds[ph] >= ds[ph].median()).astype(int)
        h0, p0, _, _ = _fit_cox(ds, ["hi"])
        hf, pf, nf, _ = _fit_cox(ds, ["hi", "age", "stage_num", "is_read", "is_male", "is_wgs", "is_hiseq"])
        out[f"{prefix}{ph_l}_unadj_hr"] = _r6(h0)
        out[f"{prefix}{ph_l}_unadj_p"] = _r6(p0)
        out[f"{prefix}{ph_l}_full_hr"] = _r6(hf)
        out[f"{prefix}{ph_l}_full_p"] = _r6(pf)
        out[f"{prefix}{ph_l}_n"] = int(nf)
    return out


def audit_table_s1_null_and_linkage(
    data_dir: Path | None = None,
    _bundle: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit TCGA-CRC linkage, Table S1 50k correlated 5->2 merge null, and un-deduplicated PT strategy confounding."""
    warnings.filterwarnings("ignore")
    b = _bundle if _bundle is not None else _load_case08_bundle(data_dir)
    crc, pt = b["crc"], b["pt"]

    pi_s1 = np.array([240, 71, 96, 86, 40], dtype=float) / 533.0
    ev, evec = np.linalg.eigh(np.diag(pi_s1) - np.outer(pi_s1, pi_s1))
    Z_sim = np.random.default_rng(2024).standard_normal((50000, 5)) @ (evec * np.sqrt(np.maximum(ev, 0))[None, :]).T

    def _sim_minp(plist: list[tuple[int, ...]]) -> np.ndarray:
        W = np.zeros((5, len(plist)))
        den = np.zeros(len(plist))
        for j, p in enumerate(plist):
            W[list(p), j] = 1.0
            pp = pi_s1[list(p)].sum()
            den[j] = np.sqrt(pp * (1.0 - pp))
        return stats.chi2.sf((((Z_sim @ W) / den[None, :]) ** 2).max(axis=1), 1)

    s1_p8 = float((_sim_minp(PARTS8_S1) <= 0.0067).mean())
    s1_p15 = float((_sim_minp(PARTS15) <= 0.0067).mean())

    pt_all_os = pt[pt["OS"].notna() & (pt["OS.time"] > 0)].copy()
    lab2_all_pt, _, _ = _pam_exact(pt_all_os[["Proteobacteria", "Firmicutes", "Actinobacteria", "Bacteroidetes"]].values, 2)
    ct_all_strat = pd.crosstab(lab2_all_pt, pt_all_os["experimental_strategy"])
    chi_all_strat, pv_all_strat = stats.chi2_contingency(ct_all_strat)[:2]

    return {
        "linkage_signature_benchmark_precision": _r6(b["bench_acc"]),
        "linkage_signature_benchmark_matched": b["bench_matched"],
        "linkage_signature_benchmark_known_total": b["known_total"],
        "linkage_linked_crc_cases_with_os": int(crc[crc["OS"].notna()]["case_uuid"].nunique()),
        "linkage_total_crc_cases_in_poore": int(crc["case_uuid"].nunique()),
        "table_s1_n_reported": 533,
        "table_s1_reported_min_p": 0.0067,
        "table_s1_p_min_le_00067_given_8_merges": _r6(s1_p8),
        "table_s1_p_min_le_00067_given_15_merges": _r6(s1_p15),
        "table_s1_bonferroni_15_merges": _r6(0.0067 * 15),
        "all_pt_n_samples": int(len(pt_all_os)),
        "all_pt_chi2_pam2_vs_strategy": _r6(chi_all_strat),
        "all_pt_p_pam2_vs_strategy": float(pv_all_strat),
    }


def audit_cohort_survival_and_batch(
    data_dir: Path | None = None,
    _bundle: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit PAM k=2 survival, 15-merge snooping permutations, batch confounding, and phylum Cox across 3 cohorts."""
    warnings.filterwarnings("ignore")
    b = _bundle if _bundle is not None else _load_case08_bundle(data_dir)
    pt = b["pt"]

    pt_fn = (
        pt[pt["bc_fn"].notna()]
        .sort_values(["case_uuid", "_is_wgs", "_is_hiseq", "_sid_num"], ascending=[True, False, False, True], kind="mergesort")
        .drop_duplicates("case_uuid", keep="first")
    )
    pt_all_dedup = (
        pt.sort_values(["case_uuid", "_is_wgs", "_is_hiseq", "_sid_num"], ascending=[True, False, False, True], kind="mergesort")
        .drop_duplicates("case_uuid", keep="first")
    )
    pt_rna_dedup = (
        pt[pt["experimental_strategy"] == "RNA-Seq"]
        .sort_values(["case_uuid", "_is_hiseq", "_sid_num"], ascending=[True, False, True], kind="mergesort")
        .drop_duplicates("case_uuid", keep="first")
    )

    out: dict[str, Any] = {}
    out.update(_audit_single_cohort(pt_fn, "fn267_"))
    out.update(_audit_single_cohort(pt_all_dedup, "all577_"))
    out.update(_audit_single_cohort(pt_rna_dedup, "rna575_"))
    return out


def audit_cooccurrence_networks(
    data_dir: Path | None = None,
    _bundle: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit phylum co-occurrence network edge sign proportions (raw relative vs CLR) in N=575 RNA-Seq cohort."""
    warnings.filterwarnings("ignore")
    b = _bundle if _bundle is not None else _load_case08_bundle(data_dir)
    ds_575, p_mat, bact_p_mat = b["ds_575"], b["p_mat"], b["bact_p_mat"]

    def _compute_net(sub_pm: pd.DataFrame, prefix: str) -> dict[str, Any]:
        pm_c = sub_pm.loc[:, (sub_pm > 0).sum(axis=0) > 0]
        rel_c = pm_c.div(pm_c.sum(axis=1), axis=0)
        clr_c = np.log(pm_c + 0.5)
        clr_c = clr_c.sub(clr_c.mean(axis=1), axis=0)
        out_n: dict[str, Any] = {
            f"{prefix}n_samples": int(len(pm_c)),
            f"{prefix}n_phyla": int(pm_c.shape[1]),
        }
        for nm, mat, mth in (
            ("raw_pearson", rel_c, "pearson"),
            ("raw_spearman", rel_c, "spearman"),
            ("clr_pearson", clr_c, "pearson"),
        ):
            R = mat.corr(method=mth).values
            n_m = len(mat)
            P = 2 * stats.t.sf(np.abs(R * np.sqrt((n_m - 2) / np.maximum(1 - R**2, 1e-12))), df=n_m - 2)
            iu = np.triu_indices_from(R, k=1)
            rs = R[iu][(P[iu] < 0.01) & (np.abs(R[iu]) > 0.2)]
            neg_prop = float((rs < 0).sum() / max(len(rs), 1))
            out_n[f"{prefix}{nm}_edges"] = int(len(rs))
            out_n[f"{prefix}{nm}_pos"] = int((rs > 0).sum())
            out_n[f"{prefix}{nm}_neg"] = int((rs < 0).sum())
            out_n[f"{prefix}{nm}_neg_prop"] = _r6(neg_prop)
        return out_n

    out: dict[str, Any] = {}
    out.update(_compute_net(p_mat.loc[ds_575.index], "net_pooled_all_"))
    out.update(_compute_net(bact_p_mat.loc[ds_575.index], "net_pooled_bact33_"))
    out.update(_compute_net(bact_p_mat.loc[ds_575.index[ds_575["pam2"] == 0]], "net_cluster0_bact33_"))
    out.update(_compute_net(bact_p_mat.loc[ds_575.index[ds_575["pam2"] == 1]], "net_cluster1_bact33_"))
    return out


def audit_voom_decontamination_tiers(
    data_dir: Path | None = None,
    _bundle: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit PAM k=2 survival and named biomarker retention across all 5 linearized Poore Voom-SNM tiers (N=575)."""
    warnings.filterwarnings("ignore")
    b = _bundle if _bundle is not None else _load_case08_bundle(data_dir)
    d, ds_575 = b["data_dir"], b["ds_575"]

    ids_575 = set(ds_575.index)
    named_g = (
        "Escherichia", "Staphylococcus", "Enterococcus", "Pseudomonas",
        "Neisseria", "Mycobacterium", "Streptococcus", "Lactobacillus", "Bacteroides",
    )
    out: dict[str, Any] = {}
    for tag_v, fn in (
        ("voom_full", "Kraken-TCGA-Voom-SNM-Full-Data.csv"),
        ("voom_likely", "Kraken-TCGA-Voom-SNM-Likely-Contaminants-Removed-Data.csv"),
        ("voom_plate_center", "Kraken-TCGA-Voom-SNM-Plate-Center-Filtering-Data.csv"),
        ("voom_all_putative", "Kraken-TCGA-Voom-SNM-All-Putative-Contaminants-Removed-Data.csv"),
        ("voom_most_stringent", "Kraken-TCGA-Voom-SNM-Most-Stringent-Filtering-Data.csv"),
    ):
        vm = pd.concat(
            [c for c in (ch.loc[ch.index.intersection(ids_575)] for ch in pd.read_csv(d / fn, index_col=0, chunksize=3000)) if len(c) > 0]
        ).loc[ds_575.index]
        vlin = np.power(2.0, vm.values.astype(float))
        vlin_df = pd.DataFrame(vlin, index=vm.index, columns=vm.columns)
        vc = vm.columns.tolist()
        vp = pd.Series([re.search(r"p__([^.]+)", c).group(1) if re.search(r"p__([^.]+)", c) else "NA" for c in vc], index=vc)
        tot_lin = vlin_df.sum(axis=1).replace(0, np.nan)
        pdf = pd.DataFrame(
            {
                p: vlin_df[vp[vp == p].index].sum(axis=1) / tot_lin
                for p in ("Proteobacteria", "Firmicutes", "Actinobacteria", "Bacteroidetes")
                if (vp == p).any()
            }
        ).fillna(0.0)
        l2v, _, _ = _pam_exact(pdf.values, 2)
        p2v = float(logrank_test(ds_575.loc[l2v == 0, "T"], ds_575.loc[l2v == 1, "T"], ds_575.loc[l2v == 0, "E"], ds_575.loc[l2v == 1, "E"]).p_value)
        pg = sum(any(f"g__{g}" in c for c in vc) for g in named_g)
        out[f"{tag_v}_taxa"] = int(vm.shape[1])
        out[f"{tag_v}_base_rate_vs_raw_1993"] = _r6(vm.shape[1] / 1993.0)
        out[f"{tag_v}_retention_vs_voom_full_1795"] = _r6(vm.shape[1] / 1795.0)
        out[f"{tag_v}_named_biomarker_genera_retained_of_9"] = int(pg)
        out[f"{tag_v}_pam2_logrank_p"] = _r6(p2v)
    return out


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    bundle = _load_case08_bundle(data_dir)
    m1 = audit_table_s1_null_and_linkage(_bundle=bundle)
    m2 = audit_cohort_survival_and_batch(_bundle=bundle)
    m3 = audit_cooccurrence_networks(_bundle=bundle)
    m4 = audit_voom_decontamination_tiers(_bundle=bundle)

    metrics: dict[str, Any] = {}
    for block in (m1, m2, m3, m4):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "crc_rnaseq_unique": {
                "eligible_n": m1["linkage_linked_crc_cases_with_os"],
                "evaluated_n": m2["rna575_n"],
                "events": m2["rna575_deaths"],
                "non_events": m2["rna575_n"] - m2["rna575_deaths"],
                "note": "Primary deduplicated TCGA-COAD/READ RNA-Seq primary tumor cohort with OS.time > 0 (N=575, 122 deaths; N=561 complete clinical covariates).",
            },
            "crc_all_pt_wgs_pref": {
                "eligible_n": m1["linkage_linked_crc_cases_with_os"],
                "evaluated_n": m2["all577_n"],
                "events": m2["all577_deaths"],
                "non_events": m2["all577_n"] - m2["all577_deaths"],
                "note": "All-primary-tumor deduplicated CRC cohort preferring WGS over RNA-Seq (N=577, 123 deaths; N=563 complete clinical covariates).",
            },
            "crc_filename_only": {
                "eligible_n": m1["linkage_signature_benchmark_known_total"],
                "evaluated_n": m2["fn267_n"],
                "events": m2["fn267_deaths"],
                "non_events": m2["fn267_n"] - m2["fn267_deaths"],
                "note": "Exact filename-barcoded CRC primary tumor cohort with OS.time > 0 (N=267, 53 deaths).",
            },
            "crc_all_pt_undedup": {
                "eligible_n": m1["all_pt_n_samples"],
                "evaluated_n": m1["all_pt_n_samples"],
                "note": "All un-deduplicated TCGA-COAD/READ primary tumor aliquots with OS.time > 0 (N=1,050) used for assay-strategy batch check.",
            },
            "table_s1_reported_cohort": {
                "eligible_n": m1["table_s1_n_reported"],
                "evaluated_n": m1["table_s1_n_reported"],
                "note": "Paper Table S1 reported CRC cohort (N=533; 5 cluster sizes: 240, 71, 96, 86, 40) simulated across 50,000 correlated null replicates.",
            },
        },
        "model_settings_and_seeds": {
            "seed": 2024,
            "n_permutations": 300,
            "n_trials": 50000,
            "alpha": 0.05,
            "estimator": "Exact PAM k=2 & k=5 on 4 dominant phyla, Log-rank & CoxPHFitter (penalizer 0.0->0.1), 50k correlated Gaussian null (seed=2024), 300-perm 15-merge snooping test (seed=7), CLR/raw Pearson & Spearman networks",
            "notes": "All three survival cohorts enforce OS.time > 0 uniformly with deterministic strategy/platform/numeric-ID tie-breakers.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_TABLE_S1_8MERGES_VS_15MERGES",
                "label": "Table S1 correlated null P(min p <= 0.0067): 8 reported merges vs all 15 bipartitions",
                "assumption_changed": "Account for all 15 possible 5->2 cluster bipartitions instead of only the 8 listed in Table S1",
                "baseline_value": m1["table_s1_p_min_le_00067_given_8_merges"],
                "perturbed_value": m1["table_s1_p_min_le_00067_given_15_merges"],
                "delta": round(m1["table_s1_p_min_le_00067_given_15_merges"] - m1["table_s1_p_min_le_00067_given_8_merges"], 6),
                "baseline_metric_key": "table_s1_p_min_le_00067_given_8_merges",
                "perturbed_metric_key": "table_s1_p_min_le_00067_given_15_merges",
                "p_value": None,
                "n_evaluated": m1["table_s1_n_reported"],
                "direction_preserved": False,
                "note": (
                    f"Across 50,000 correlated null replicates at N={m1['table_s1_n_reported']}, "
                    f"the 8 documented Table S1 merges yield P={m1['table_s1_p_min_le_00067_given_8_merges']:.6f} "
                    f"while the expanded 15-bipartition sensitivity yields "
                    f"P={m1['table_s1_p_min_le_00067_given_15_merges']:.6f} "
                    f"(Bonferroni {m1['table_s1_bonferroni_15_merges']:.6f}), exceeding 0.05."
                ),
            },
            {
                "check_id": "S2_PAM2_RNA575_UNADJ_VS_FULL_ADJ",
                "label": "RNA-Seq (N=575) PAM k=2 OS Cox HR: Unadjusted vs full clinical+batch adjusted",
                "assumption_changed": "Adjust PAM k=2 Cox model for age, stage, READ vs COAD, sex, and sequencing platform",
                "baseline_value": m2["rna575_pam2_unadj_hr"],
                "perturbed_value": m2["rna575_pam2_full_adj_hr"],
                "delta": round(m2["rna575_pam2_full_adj_hr"] - m2["rna575_pam2_unadj_hr"], 6),
                "baseline_metric_key": "rna575_pam2_unadj_hr",
                "perturbed_metric_key": "rna575_pam2_full_adj_hr",
                "p_value": m2["rna575_pam2_full_adj_p"],
                "p_value_metric_key": "rna575_pam2_full_adj_p",
                "n_evaluated": m2["rna575_pam2_full_adj_n"],
                "direction_preserved": False,
                "note": "Unsupervised PAM k=2 is completely null unadjusted (p=0.653645) and after full adjustment (HR=0.984752, p=0.949899).",
            },
            {
                "check_id": "S3_PAM2_RNA575_VS_ALL577",
                "label": "PAM k=2 log-rank p: RNA-Seq deduplicated (N=575) vs All-PT WGS-preferred (N=577)",
                "assumption_changed": "Include WGS primary tumors (preferring WGS on duplicate patients) instead of restricting to RNA-Seq",
                "baseline_value": m2["rna575_pam2_logrank_p"],
                "perturbed_value": m2["all577_pam2_logrank_p"],
                "delta": round(m2["all577_pam2_logrank_p"] - m2["rna575_pam2_logrank_p"], 6),
                "baseline_metric_key": "rna575_pam2_logrank_p",
                "perturbed_metric_key": "all577_pam2_logrank_p",
                "p_value": None,
                "n_evaluated": m2["all577_n"],
                "direction_preserved": True,
                "note": "PAM k=2 survival remains completely null across RNA-Seq (p=0.6536), All-PT (p=0.6419), and Filename-Only (p=0.5725).",
            },
            {
                "check_id": "S4_NETWORK_RAW_VS_CLR_SIGN_FLIP",
                "label": "33-bacterial-phyla co-occurrence negative edge share (N=575): Raw relative Pearson vs CLR Pearson",
                "assumption_changed": "Apply centered log-ratio (CLR) compositional transform instead of uncorrected relative abundances",
                "baseline_value": m3["net_pooled_bact33_raw_pearson_neg_prop"],
                "perturbed_value": m3["net_pooled_bact33_clr_pearson_neg_prop"],
                "delta": round(m3["net_pooled_bact33_clr_pearson_neg_prop"] - m3["net_pooled_bact33_raw_pearson_neg_prop"], 6),
                "baseline_metric_key": "net_pooled_bact33_raw_pearson_neg_prop",
                "perturbed_metric_key": "net_pooled_bact33_clr_pearson_neg_prop",
                "p_value": None,
                "n_evaluated": m3["net_pooled_bact33_n_samples"],
                "direction_preserved": False,
                "note": "Raw relative abundances yield 5.63% negative edges (94.37% positive); CLR flips this to 61.68% negative edges.",
            },
            {
                "check_id": "S5_VOOM_FULL_VS_MOST_STRINGENT",
                "label": "Named biomarker retention (of 9) across Poore decontamination: Voom-Full vs Most-Stringent",
                "assumption_changed": "Apply Poore Most-Stringent decontamination filter instead of Voom-Full",
                "baseline_value": float(m4["voom_full_named_biomarker_genera_retained_of_9"]),
                "perturbed_value": float(m4["voom_most_stringent_named_biomarker_genera_retained_of_9"]),
                "delta": round(float(m4["voom_most_stringent_named_biomarker_genera_retained_of_9"]) - float(m4["voom_full_named_biomarker_genera_retained_of_9"]), 6),
                "baseline_metric_key": "voom_full_named_biomarker_genera_retained_of_9",
                "perturbed_metric_key": "voom_most_stringent_named_biomarker_genera_retained_of_9",
                "p_value": None,
                "p_value_metric_key": None,
                "n_evaluated": m2["rna575_n"],
                "direction_preserved": False,
                "note": "Only 1/9 named genera survives Most-Stringent filtering, and PAM k=2 OS remains null across all 5 Voom tiers (p=0.176-0.843).",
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
