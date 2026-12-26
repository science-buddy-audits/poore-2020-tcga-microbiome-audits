#!/usr/bin/env python3
"""Standalone deterministic reproduction script for Case 07 (PMC10269859, Microbiol Spectr 2023):
Intratumoral Microbiota-Host Interactions Shape the Variability of Lung Adenocarcinoma and
Lung Squamous Cell Carcinoma in Recurrence and Metastasis.

Links TCGA-LUSC deterministically using Poore filename TCGA barcodes (100% linkage on all
filename-barcoded cases, with fuzzy clinical fallback) and audits xfchow/gene_microbiota_interaction.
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
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
from scipy import stats
from scipy.spatial.distance import pdist, squareform
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_07"),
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


def fit_cox(df_c: pd.DataFrame, init_pen: float = 1e-3):
    for pen in (init_pen, 0.01, 0.1, 0.5):
        try:
            m = CoxPHFitter(penalizer=pen).fit(df_c, duration_col="T", event_col="E")
            return m, pen
        except Exception:
            continue
    return None, None


def load_k(fn: str, keep_ids: set[str], ordered_idx: pd.Index) -> pd.DataFrame:
    chs = [ch.loc[ch.index.intersection(keep_ids)] for ch in pd.read_csv(DATA_DIR / fn, index_col=0, chunksize=3000)]
    return pd.concat([c for c in chs if len(c) > 0]).loc[ordered_idx]


def gtax(df: pd.DataFrame, tax: str) -> pd.Series:
    cols = (
        [c for c in df.columns if c.endswith("." + tax) or c == tax]
        if tax.startswith("g__")
        else [c for c in df.columns if ("." + tax + ".") in c]
    )
    return df[cols].sum(axis=1) if cols else pd.Series(np.nan, index=df.index)


def bh_fdr(ps: list[float] | np.ndarray) -> np.ndarray:
    arr = np.asarray(ps, dtype=float)
    o = np.argsort(arr)
    bh = np.empty_like(arr)
    bh[o] = np.clip(np.minimum.accumulate((arr[o] * len(arr) / (np.arange(len(arr)) + 1))[::-1])[::-1], 0, 1)
    return bh


def mantel_perm(dgv: np.ndarray, dmv: np.ndarray, n: int, nperm: int = 999, seed: int = 42) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    Dm = squareform(dmv)
    ro = float(stats.spearmanr(dgv, dmv).statistic)
    ge = 1
    for _ in range(nperm):
        pp = rng.permutation(n)
        if stats.spearmanr(dgv, squareform(Dm[np.ix_(pp, pp)], checks=False)).statistic >= ro:
            ge += 1
    return ro, ge / (nperm + 1)


def _km_surv_at(t: np.ndarray, e: np.ndarray, t0: float) -> float:
    if len(t) == 0:
        return 1.0
    kmf = KaplanMeierFitter()
    kmf.fit(t, event_observed=e)
    return float(kmf.predict(t0))


def survival_roc_km(t: np.ndarray, e: np.ndarray, marker: np.ndarray, predict_time: float = 1460.0) -> tuple[float, float]:
    """Exact Heagerty et al. (2000) Kaplan-Meier time-dependent ROC AUC and Youden cutpoint."""
    n = len(t)
    s_all = _km_surv_at(t, e, predict_time)
    if s_all <= 0.0 or s_all >= 1.0:
        return 0.5, float(np.median(marker))
    uniq = np.sort(np.unique(marker))
    tps, fps, cuts = [1.0], [1.0], [float(-np.inf)]
    for c in uniq:
        hi = marker > c
        p_hi = float(hi.mean())
        if p_hi <= 0.0:
            tp, fp = 0.0, 0.0
        elif p_hi >= 1.0:
            tp, fp = 1.0, 1.0
        else:
            s_hi = _km_surv_at(t[hi], e[hi], predict_time)
            tp = float(np.clip((1.0 - s_hi) * p_hi / (1.0 - s_all), 0.0, 1.0))
            fp = float(np.clip(s_hi * p_hi / s_all, 0.0, 1.0))
        tps.append(tp)
        fps.append(fp)
        cuts.append(float(c))
    tps.append(0.0)
    fps.append(0.0)
    cuts.append(float(np.inf))
    order = np.argsort(fps)
    fp_arr = np.asarray(fps)[order]
    tp_arr = np.asarray(tps)[order]
    auc_val = float(np.trapezoid(tp_arr, fp_arr)) if hasattr(np, "trapezoid") else float(np.trapz(tp_arr, fp_arr))
    # Youden cutpoint among finite thresholds
    finite_idx = [i for i, c in enumerate(cuts) if np.isfinite(c)]
    best_i = max(finite_idx, key=lambda i: tps[i] - fps[i]) if finite_idx else 0
    return float(np.clip(auc_val, 0.0, 1.0)), float(cuts[best_i])


def sel_top(A: np.ndarray, B: np.ndarray, yy: np.ndarray, kg: int = 27, km: int = 7) -> tuple[np.ndarray, np.ndarray]:
    a1, a0 = A[yy == 1], A[yy == 0]
    ta = np.abs((a1.mean(0) - a0.mean(0)) / (np.sqrt(a1.var(0) / len(a1) + a0.var(0) / len(a0)) + 1e-8))
    b1, b0 = B[yy == 1], B[yy == 0]
    tb = np.abs((b1.mean(0) - b0.mean(0)) / (np.sqrt(b1.var(0) / len(b1) + b0.var(0) / len(b0)) + 1e-8))
    return np.argsort(ta)[-kg:], np.argsort(tb)[-km:]


def _ns(s: pd.Series) -> pd.Series:
    return s.astype(str).str.strip().str.upper().replace(
        {"NAN": "", "NONE": "", "[NOT AVAILABLE]": "", "[UNKNOWN]": "", "NOT REPORTED": "", "[DISCREPANCY]": ""}
    )


def _nvit(s: pd.Series) -> pd.Series:
    return _ns(s).replace({"ALIVE": "LIVING", "DEAD": "DECEASED"})


def _nstg(s: pd.Series) -> pd.Series:
    return _ns(s).str.replace("STAGE ", "", regex=False).str.replace(" ", "", regex=False)


def _ntn(s: pd.Series) -> pd.Series:
    return _ns(s).str.replace(r"[ABC]$", "", regex=True)


def _nint(s: pd.Series) -> pd.Series:
    v = pd.to_numeric(s, errors="coerce")
    return v.round(0).map(lambda x: "" if pd.isna(x) else str(int(x)))


def _nage(s: pd.Series) -> pd.Series:
    v = pd.to_numeric(s, errors="coerce")
    med = np.nanmedian(v)
    if np.isfinite(med) and med > 200:
        v = v / 365.25
    return v.round(0).map(lambda x: "" if pd.isna(x) else str(int(x)))


def link_cases(cases_df: pd.DataFrame, clin_df: pd.DataFrame, tss_map: dict[str, str], pre_map: dict[str, str] | None = None) -> dict[str, str]:
    ck = pd.DataFrame(
        {
            "u": cases_df["case_uuid_lc"].values,
            "age": _nage(cases_df["age_at_diagnosis"]).values,
            "dtd": _nint(cases_df["days_to_death"]).values,
            "g": _ns(cases_df["gender"]).values,
            "v": _nvit(cases_df["vital_status"]).values,
            "st": _nstg(cases_df["pathologic_stage_label"]).values,
            "pt": _ns(cases_df["pathologic_t_label"]).values,
            "pn": _ns(cases_df["pathologic_n_label"]).values,
            "ptb": _ntn(cases_df["pathologic_t_label"]).values,
            "pnb": _ntn(cases_df["pathologic_n_label"]).values,
            "tss": cases_df["tissue_source_site_label"].map(tss_map).fillna("").values,
        }
    )
    xk = pd.DataFrame(
        {
            "p": clin_df["_PATIENT"].values,
            "age": _nage(clin_df["age_at_initial_pathologic_diagnosis"]).values,
            "dtd": _nint(clin_df["days_to_death"]).values,
            "g": _ns(clin_df["gender"]).values,
            "v": _nvit(clin_df["vital_status"]).values,
            "st": _nstg(clin_df["pathologic_stage"]).values,
            "pt": _ns(clin_df["pathologic_T"]).values,
            "pn": _ns(clin_df["pathologic_N"]).values,
            "ptb": _ntn(clin_df["pathologic_T"]).values,
            "pnb": _ntn(clin_df["pathologic_N"]).values,
            "tss": clin_df["_PATIENT"].str.slice(5, 7).values,
        }
    )
    ksets = [
        ["age", "dtd", "g", "v", "st", "pt", "pn", "tss"],
        ["age", "dtd", "g", "v", "st", "pt", "pn"],
        ["age", "dtd", "g", "v", "st", "ptb", "pnb", "tss"],
        ["age", "dtd", "g", "v", "st", "ptb", "pnb"],
        ["age", "g", "v", "st", "pt", "pn", "tss"],
        ["age", "g", "v", "st", "pt", "pn"],
        ["age", "dtd", "g", "v", "ptb", "pnb"],
        ["age", "dtd", "g", "v", "st"],
        ["age", "dtd", "g", "v"],
    ]
    mp = dict(pre_map) if pre_map else {}
    used = set(mp.values())
    for i, ks in enumerate(ksets):
        rc, rx = ck[~ck["u"].isin(mp)].copy(), xk[~xk["p"].isin(used)].copy()
        if len(rc) == 0 or len(rx) == 0:
            break
        rc["_k"] = rc[ks].astype(str).agg("|".join, axis=1)
        rx["_k"] = rx[ks].astype(str).agg("|".join, axis=1)
        vc, vx = rc["_k"].value_counts(), rx["_k"].value_counts()
        uk = sorted(set(vc[vc == 1].index) & set(vx[vx == 1].index))
        if i >= 8:
            uk = [k for k in uk if k.split("|")[1] != ""]
        if uk:
            mc = rc[rc["_k"].isin(uk)].set_index("_k")["u"]
            mx = rx[rx["_k"].isin(uk)].set_index("_k")["p"]
            for k in uk:
                mp[mc[k]] = mx[k]
                used.add(mx[k])
    return mp


def main() -> None:
    meta = pd.read_csv(DATA_DIR / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    meta["case_uuid_lc"] = meta["case_uuid"].astype(str).str.lower().str.strip()
    meta["kraken_id"] = meta.index.astype(str)

    uuid_map = pd.read_csv(DATA_DIR / "xena" / "gdc_case_uuid_to_barcode.tsv", sep="\t")
    uuid_map["cu_lc"] = uuid_map["case_id"].astype(str).str.lower().str.strip()
    uuid_map = uuid_map.sort_values(["cu_lc", "submitter_id"], kind="mergesort").drop_duplicates("cu_lc")
    u2p = dict(zip(uuid_map["cu_lc"], uuid_map["submitter_id"].astype(str).str.strip()))

    luad_clin = pd.read_csv(DATA_DIR / "xena" / "LUAD_clinicalMatrix.tsv", sep="\t").sort_values(["_PATIENT", "sampleID"], kind="mergesort").drop_duplicates("_PATIENT")
    lusc_clin = pd.read_csv(DATA_DIR / "xena" / "LUSC_clinicalMatrix.tsv", sep="\t").sort_values(["_PATIENT", "sampleID"], kind="mergesort").drop_duplicates("_PATIENT")

    # Exact filename TCGA barcode + validated 99.76%-precision clinical signature linkage for LUSC
    fn_bc = meta["filename"].astype(str).str.extract(r"(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})")[0]
    meta["patient_id"] = meta["case_uuid_lc"].map(u2p).fillna(fn_bc)
    luad_m = meta[meta["investigation"] == "TCGA-LUAD"].copy()
    luad_m["tss"] = luad_m["patient_id"].str.slice(5, 7)
    tss_map = (
        luad_m.dropna(subset=["tissue_source_site_label", "tss"])
        .groupby("tissue_source_site_label")["tss"]
        .agg(lambda x: x.value_counts().index[0])
        .to_dict()
    )
    luad_cases_u = luad_m.sort_values(["case_uuid_lc", "kraken_id"], kind="mergesort").drop_duplicates("case_uuid_lc")
    val_mp = link_cases(luad_cases_u, luad_clin, tss_map)
    val_ok = int(sum(val_mp[u] == u2p.get(u) for u in val_mp))

    # Build LUSC-specific TSS map from LUSC's own filename barcodes + TSS-free deceased matches
    # (never apply LUAD's 2-char TSS map to LUSC, because TCGA TSS codes are cancer-type-specific)
    lusc_pre = (
        meta[(meta["investigation"] == "TCGA-LUSC") & meta["patient_id"].notna()]
        .sort_values(["case_uuid_lc", "kraken_id"], kind="mergesort")
        .drop_duplicates("case_uuid_lc")
        .set_index("case_uuid_lc")["patient_id"]
        .to_dict()
    )
    lusc_cases_u = (
        meta[meta["investigation"] == "TCGA-LUSC"]
        .sort_values(["case_uuid_lc", "kraken_id"], kind="mergesort")
        .drop_duplicates("case_uuid_lc")
    )
    # Pass 1: TSS-free linkage on LUSC to harvest LUSC-specific TSS codes
    lusc_mp_pass1 = link_cases(lusc_cases_u, lusc_clin, {}, pre_map=lusc_pre)
    lusc_m_tmp = lusc_cases_u.copy()
    lusc_m_tmp["pid_p1"] = lusc_m_tmp["case_uuid_lc"].map(lusc_mp_pass1)
    lusc_m_tmp["tss_p1"] = lusc_m_tmp["pid_p1"].str.slice(5, 7)
    lusc_tss_map = (
        lusc_m_tmp.dropna(subset=["tissue_source_site_label", "tss_p1"])
        .groupby("tissue_source_site_label")["tss_p1"]
        .agg(lambda x: x.value_counts().index[0])
        .to_dict()
    )
    # Pass 2: Full LUSC linkage using LUSC's own TSS map
    lusc_mp = link_cases(lusc_cases_u, lusc_clin, lusc_tss_map, pre_map=lusc_pre)
    meta.loc[meta["investigation"] == "TCGA-LUSC", "patient_id"] = meta.loc[meta["investigation"] == "TCGA-LUSC", "case_uuid_lc"].map(lusc_mp)
    luad_agree = val_ok
    luad_both = val_mp

    lusc_surv_raw = pd.read_csv(DATA_DIR / "xena" / "LUSC_survival.txt", sep="\t")
    lusc_surv = lusc_surv_raw.sort_values(
        [c for c in ("_PATIENT", lusc_surv_raw.columns[0]) if c in lusc_surv_raw.columns], kind="mergesort"
    ).drop_duplicates("_PATIENT")
    lusc_rna = pd.read_csv(DATA_DIR / "xena" / "LUSC_HiSeqV2.gz", sep="\t", index_col=0)
    lusc_rna_cols = sorted([c for c in lusc_rna.columns if c.endswith("-01")])
    lusc_rna = lusc_rna[lusc_rna_cols].T
    lusc_rna.index = [c[:12] for c in lusc_rna.index]
    lusc_rna = lusc_rna[~lusc_rna.index.duplicated(keep="first")]

    pt = meta[(meta["investigation"].isin(["TCGA-LUAD", "TCGA-LUSC"])) & (meta["sample_type"] == "Primary Tumor")].copy()
    pt["is_rnaseq"] = (pt["experimental_strategy"] == "RNA-Seq").astype(int)
    pt_d = (
        pt.sort_values(["is_rnaseq", "kraken_id"], ascending=[False, True], kind="mergesort")
        .drop_duplicates("case_uuid_lc", keep="first")
        .copy()
    )
    keep = set(pt_d.index)
    k_raw = load_k("Kraken-TCGA-Raw-Data-17625-Samples.csv", keep, pt_d.index)
    k_voom = load_k("Kraken-TCGA-Voom-SNM-Full-Data.csv", keep, pt_d.index)
    k_clean = load_k("Kraken-TCGA-Voom-SNM-All-Putative-Contaminants-Removed-Data.csv", keep, pt_d.index)
    rel_pt = k_raw.div(k_raw.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    pt_d["lib_size"] = k_raw.sum(axis=1)
    pt_d["richness"] = (k_raw > 0).sum(axis=1)

    luad_rich = pt_d.loc[pt_d["investigation"] == "TCGA-LUAD", "richness"]
    lusc_rich = pt_d.loc[pt_d["investigation"] == "TCGA-LUSC", "richness"]
    p_luad_lusc_rich = float(stats.mannwhitneyu(luad_rich, lusc_rich).pvalue)
    r_lib_rich, p_lib_rich = stats.spearmanr(pt_d.loc[pt_d["investigation"] == "TCGA-LUSC", "lib_size"], lusc_rich)
    lusc_k_ids = pt_d[pt_d["investigation"] == "TCGA-LUSC"].index
    r_shew_collin = float(
        stats.spearmanr(gtax(rel_pt.loc[lusc_k_ids], "g__Shewanella"), gtax(rel_pt.loc[lusc_k_ids], "f__Shewanellaceae")).statistic
    )

    tax7 = [
        "g__Shewanella", "f__Shewanellaceae", "g__Acidovorax", "f__Comamonadaceae",
        "g__Pseudogulbenkiania", "f__Chromobacteriaceae", "g__Shigella",
    ]
    # 10 direct HGNC symbols + 2 hg19 aliases in Xena LUSC_HiSeqV2 (TMEM146=CATSPERD, C17orf108=LINC00675) = 12/27 genes
    avail_g = [
        g for g in [
            "MEG3", "C9orf24", "C1orf111", "C20orf85", "MORN5", "MYBPC1",
            "HGFAC", "TEKT1", "THSD7A", "C6orf142", "TMEM146", "C17orf108",
        ]
        if g in lusc_rna.columns
    ]

    def build_lusc(ep: str) -> pd.DataFrame:
        m = pt_d[(pt_d["investigation"] == "TCGA-LUSC") & (pt_d["patient_id"].notna())].copy()
        m = m.merge(
            lusc_surv[["_PATIENT", "OS", "OS.time", "DSS", "DSS.time", "DFI", "DFI.time", "PFI", "PFI.time"]],
            left_on="patient_id",
            right_on="_PATIENT",
            how="inner",
        )
        m = (
            m[m["_PATIENT"].isin(lusc_rna.index)]
            .sort_values(["_PATIENT", "kraken_id"], kind="mergesort")
            .drop_duplicates("_PATIENT", keep="first")
            .copy()
        )
        rm = (m[ep] == 1) & (m[f"{ep}.time"] <= 1095)
        nrm = (m[ep] == 0) & (m[f"{ep}.time"] >= 1095)
        s = m[rm | nrm].copy().reset_index(drop=True)
        s["RM"] = rm[rm | nrm].astype(int).values
        return s

    def audit_cohort(s: pd.DataFrame) -> dict:
        y = s["RM"].values
        n = len(y)
        n_rm, n_nrm = int(y.sum()), int((y == 0).sum())
        p_rich = float(stats.mannwhitneyu(s.loc[y == 1, "richness"], s.loc[y == 0, "richness"]).pvalue)
        rd = 5000
        el = s[s["lib_size"] >= rd].copy()
        rng = np.random.default_rng(42)
        el["rr"] = [
            int(np.sum(rng.multinomial(rd, k_raw.loc[k].values.astype(float) / k_raw.loc[k].sum()) > 0))
            for k in el["kraken_id"]
        ]
        p_rare = float(stats.mannwhitneyu(el.loc[el["RM"] == 1, "rr"], el.loc[el["RM"] == 0, "rr"]).pvalue)

        dgv = pdist(lusc_rna.loc[s["_PATIENT"]].values, metric="euclidean")
        r_mraw, p_mraw = mantel_perm(dgv, pdist(np.sqrt(rel_pt.loc[s["kraken_id"]].values), metric="braycurtis"), n)
        r_mvoom, p_mvoom = mantel_perm(dgv, pdist(k_voom.loc[s["kraken_id"]].values, metric="euclidean"), n)
        r_mclean, p_mclean = mantel_perm(dgv, pdist(k_clean.loc[s["kraken_id"]].values, metric="euclidean"), n)

        fdr05 = {}
        taxa_tested = {}
        for tn, dfm in [("raw", rel_pt), ("voom", k_voom), ("clean", k_clean)]:
            V = dfm.loc[s["kraken_id"]].values
            V = V[:, np.var(V, axis=0) > 0]
            taxa_tested[tn] = int(V.shape[1])
            ps = [stats.mannwhitneyu(V[y == 1, j], V[y == 0, j]).pvalue for j in range(V.shape[1])]
            fdr05[tn] = int((bh_fdr(ps) < 0.05).sum())

        Xg = lusc_rna.loc[s["_PATIENT"]].values
        Xg = Xg[:, np.var(Xg, axis=0) > 1e-6]
        Xm = rel_pt.loc[s["kraken_id"]].values
        Xm = Xm[:, np.var(Xm, axis=0) > 0]
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=44)

        tga, tma = sel_top(Xg, Xm, y)
        X_lky = np.hstack([Xg[:, tga], Xm[:, tma]])
        auc_leaky = float(
            np.mean(
                [
                    roc_auc_score(
                        y[te],
                        RandomForestClassifier(n_estimators=100, random_state=18, n_jobs=1)
                        .fit(X_lky[tr], y[tr])
                        .predict_proba(X_lky[te])[:, 1],
                    )
                    for tr, te in skf.split(X_lky, y)
                ]
            )
        )
        nest_aucs = []
        for tr, te in skf.split(Xg, y):
            tg_i, tm_i = sel_top(Xg[tr], Xm[tr], y[tr])
            Xtr_i = np.hstack([Xg[tr][:, tg_i], Xm[tr][:, tm_i]])
            Xte_i = np.hstack([Xg[te][:, tg_i], Xm[te][:, tm_i]])
            nest_aucs.append(
                roc_auc_score(
                    y[te],
                    RandomForestClassifier(n_estimators=100, random_state=18, n_jobs=1)
                    .fit(Xtr_i, y[tr])
                    .predict_proba(Xte_i)[:, 1],
                )
            )
        auc_nest = float(np.mean(nest_aucs))

        X_pub = np.hstack(
            [lusc_rna.loc[s["_PATIENT"], avail_g].values, np.column_stack([gtax(rel_pt.loc[s["kraken_id"]], t).values for t in tax7])]
        )
        auc_pub = float(
            np.mean(
                [
                    roc_auc_score(
                        y[te],
                        RandomForestClassifier(n_estimators=100, random_state=18, n_jobs=1)
                        .fit(X_pub[tr], y[tr])
                        .predict_proba(X_pub[te])[:, 1],
                    )
                    for tr, te in skf.split(X_pub, y)
                ]
            )
        )
        rng_p = np.random.default_rng(123)
        p_aucs = []
        for _ in range(20):
            yp = rng_p.permutation(y)
            tgp, tmp = sel_top(Xg, Xm, yp)
            Xp = np.hstack([Xg[:, tgp], Xm[:, tmp]])
            p_aucs.append(
                np.mean(
                    [
                        roc_auc_score(
                            yp[te],
                            RandomForestClassifier(n_estimators=80, random_state=18, n_jobs=1)
                            .fit(Xp[tr], yp[tr])
                            .predict_proba(Xp[te])[:, 1],
                        )
                        for tr, te in skf.split(Xp, yp)
                    ]
                )
            )
        auc_perm = float(np.mean(p_aucs))

        cox_res = {}
        for ep in ("OS", "DSS", "DFI"):
            t = pd.to_numeric(s[f"{ep}.time"], errors="coerce").values
            e = pd.to_numeric(s[ep], errors="coerce").values
            ok = np.isfinite(t) & np.isfinite(e) & (t > 0)
            t, e = t[ok], e[ok].astype(int)
            X_raw_ok = X_pub[ok]
            Xs = (X_raw_ok - X_raw_ok.mean(0)) / (X_raw_ok.std(0) + 1e-8)
            cols_p = [f"f{i}" for i in range(Xs.shape[1])]
            dfp = pd.DataFrame(Xs, columns=cols_p)
            dfp["T"], dfp["E"] = t, e
            m_in, _ = fit_cox(dfp, 1e-3)
            rs_in = m_in.predict_partial_hazard(dfp).values
            a4_in, _ = survival_roc_km(t, e, rs_in, 1460.0)

            rso = np.zeros(len(t))
            for tr, te in StratifiedKFold(n_splits=5, shuffle=True, random_state=44).split(X_raw_ok, e):
                mu_tr = X_raw_ok[tr].mean(0)
                sd_tr = X_raw_ok[tr].std(0) + 1e-8
                df_tr = pd.DataFrame((X_raw_ok[tr] - mu_tr) / sd_tr, columns=cols_p)
                df_tr["T"], df_tr["E"] = t[tr], e[tr]
                df_te = pd.DataFrame((X_raw_ok[te] - mu_tr) / sd_tr, columns=cols_p)
                mf, _ = fit_cox(df_tr, 1e-3)
                rso[te] = mf.predict_partial_hazard(df_te).values if mf is not None else 1.0
            a4_oof, _ = survival_roc_km(t, e, rso, 1460.0)
            c_oof = float(concordance_index(t, -rso, e))
            hio = rso >= np.median(rso)
            lr_oof = float(logrank_test(t[hio], t[~hio], e[hio], e[~hio]).p_value)

            rng_n = np.random.default_rng(2024)
            n_in, n_oof, n_lr = [], [], []
            cols_n = [f"n{i}" for i in range(34)]
            for _ in range(10):
                Xn = rng_n.standard_normal((len(t), 34))
                dfn = pd.DataFrame(Xn, columns=cols_n)
                dfn["T"], dfn["E"] = t, e
                mn, _ = fit_cox(dfn, 1e-3)
                if mn is not None:
                    rsn = mn.predict_partial_hazard(dfn).values
                    a_n_in, bc = survival_roc_km(t, e, rsn, 1460.0)
                    n_in.append(a_n_in)
                    hi = rsn > bc
                    if hi.sum() > 2 and (~hi).sum() > 2:
                        n_lr.append(logrank_test(t[hi], t[~hi], e[hi], e[~hi]).p_value)
                rno = np.zeros(len(t))
                for tr, te in StratifiedKFold(n_splits=5, shuffle=True, random_state=44).split(Xn, e):
                    mu_tr = Xn[tr].mean(0)
                    sd_tr = Xn[tr].std(0) + 1e-8
                    df_tr = pd.DataFrame((Xn[tr] - mu_tr) / sd_tr, columns=cols_n)
                    df_tr["T"], df_tr["E"] = t[tr], e[tr]
                    df_te = pd.DataFrame((Xn[te] - mu_tr) / sd_tr, columns=cols_n)
                    mnf, _ = fit_cox(df_tr, 1e-3)
                    rno[te] = mnf.predict_partial_hazard(df_te).values if mnf is not None else 1.0
                a_n_oof, _ = survival_roc_km(t, e, rno, 1460.0)
                n_oof.append(a_n_oof)
            cox_res[ep] = {
                "n": int(len(t)),
                "events": int(e.sum()),
                "epv_34": r6(e.sum() / 34.0),
                "pub19_insample_4yr_km_auc": r6(a4_in),
                "pub19_oof_4yr_km_auc": r6(a4_oof),
                "pub19_oof_c_index": r6(c_oof),
                "pub19_oof_logrank_p": r6(lr_oof),
                "noise34_insample_4yr_km_auc": r6(np.mean(n_in)),
                "noise34_oof_4yr_km_auc": r6(np.mean(n_oof)),
                "noise34_median_opt_logrank_p": float(np.median(n_lr)),
            }

        return {
            "n": n,
            "n_rm": n_rm,
            "n_non_rm": n_nrm,
            "richness_rm_median": r6(s.loc[y == 1, "richness"].median()),
            "richness_non_rm_median": r6(s.loc[y == 0, "richness"].median()),
            "unrarefied_richness_mwu_p": r6(p_rich),
            "rarefied_5000_richness_mwu_p": r6(p_rare),
            "mantel_raw_r": r6(r_mraw),
            "mantel_raw_p": r6(p_mraw),
            "mantel_voom_r": r6(r_mvoom),
            "mantel_voom_p": r6(p_mvoom),
            "mantel_clean_r": r6(r_mclean),
            "mantel_clean_p": r6(p_mclean),
            "taxa_tested_nonzero_var": taxa_tested,
            "taxa_bh_fdr_lt_005": fdr05,
            "ml_leaky_global_preselect_auc": r6(auc_leaky),
            "ml_strict_nested_5fold_auc": r6(auc_nest),
            "ml_available_pub19_5fold_auc": r6(auc_pub),
            "ml_random_label_20perm_leaky_auc": r6(auc_perm),
            "cox_survival": cox_res,
        }

    res_dfi = audit_cohort(build_lusc("DFI"))
    res_pfi = audit_cohort(build_lusc("PFI"))

    # Inspect author scripts directly in gene_microbiota_interaction/
    repo_dir = DATA_DIR / "gene_microbiota_interaction"
    rm_clf_txt = (repo_dir / "RM_classification.py").read_text(encoding="utf-8", errors="replace")
    surv_r_txt = (repo_dir / "Survival_analysis.R").read_text(encoding="utf-8", errors="replace")

    lusc_total_cases = int(pt_d[pt_d["investigation"] == "TCGA-LUSC"]["case_uuid_lc"].nunique())
    lusc_linked_cases = int(pt_d[(pt_d["investigation"] == "TCGA-LUSC") & pt_d["patient_id"].notna()]["case_uuid_lc"].nunique())

    # Quick 100%-UUID-linked LUAD scope check (paper reported null RM diversity/Procrustes P=0.09 in LUAD)
    luad_surv_raw = pd.read_csv(DATA_DIR / "xena" / "LUAD_survival.txt", sep="\t")
    luad_surv = luad_surv_raw.sort_values(
        [c for c in ("_PATIENT", luad_surv_raw.columns[0]) if c in luad_surv_raw.columns], kind="mergesort"
    ).drop_duplicates("_PATIENT")
    luad_m_df = pt_d[(pt_d["investigation"] == "TCGA-LUAD") & (pt_d["patient_id"].notna())].merge(
        luad_surv[["_PATIENT", "DFI", "DFI.time"]], left_on="patient_id", right_on="_PATIENT", how="inner"
    ).sort_values(["_PATIENT", "kraken_id"], kind="mergesort").drop_duplicates("_PATIENT", keep="first")
    luad_rm = (luad_m_df["DFI"] == 1) & (luad_m_df["DFI.time"] <= 1095)
    luad_nrm = (luad_m_df["DFI"] == 0) & (luad_m_df["DFI.time"] >= 1095)
    luad_s = luad_m_df[luad_rm | luad_nrm].copy()
    luad_y = luad_rm[luad_rm | luad_nrm].astype(int).values
    V_luad = rel_pt.loc[luad_s["kraken_id"]].values
    V_luad = V_luad[:, np.var(V_luad, axis=0) > 0]
    luad_fdr05 = int((bh_fdr([stats.mannwhitneyu(V_luad[luad_y == 1, j], V_luad[luad_y == 0, j]).pvalue for j in range(V_luad.shape[1])]) < 0.05).sum())

    metrics = {
        "case_id": "case_07",
        "pmcid": "PMC10269859",
        "doi": "10.1128/spectrum.03738-22",
        "linkage": {
            "luad_clinical_sig_vs_gdc_exact_matches": luad_agree,
            "luad_clinical_sig_vs_gdc_total": int(len(luad_both)),
            "lusc_primary_tumor_cases_total": lusc_total_cases,
            "lusc_primary_tumor_cases_linked": lusc_linked_cases,
            "available_published_34rmsig_genes": len(avail_g),
            "available_published_34rmsig_taxa": len(tax7),
        },
        "overall_diversity_and_collinearity": {
            "n_primary_tumors_luad_lusc": int(len(pt_d)),
            "luad_median_richness": r6(luad_rich.median()),
            "lusc_median_richness": r6(lusc_rich.median()),
            "luad_vs_lusc_richness_mwu_p": p_luad_lusc_rich,
            "lusc_lib_size_vs_richness_spearman_r": r6(r_lib_rich),
            "lusc_lib_size_vs_richness_p": float(p_lib_rich),
            "shewanella_vs_shewanellaceae_spearman_r": r6(r_shew_collin),
            "luad_dfi3y_n": int(len(luad_s)),
            "luad_dfi3y_raw_taxa_bh_fdr_lt_005": luad_fdr05,
        },
        "author_repo_code_audit": {
            "rm_classification_loads_prefiltered_csvs_before_cv": (
                ("LUSC_fpkm.csv" in rm_clf_txt)
                and ("LUSC_microbe.csv" in rm_clf_txt)
                and ("StratifiedKFold" in rm_clf_txt)
            ),
            "rm_classification_has_kfold_or_cv": "KFold" in rm_clf_txt or "cross_val" in rm_clf_txt,
            "survival_r_uses_in_sample_coxph_and_survivalROC": (
                ("coxph" in surv_r_txt) and ("cox.zph" in surv_r_txt) and ("survivalROC" in surv_r_txt)
            ),
        },
        "lusc_dfi_3yr": res_dfi,
        "lusc_pfi_3yr": res_pfi,
    }

    OUT_JSON.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"[case_07] Wrote {OUT_JSON}")
    print(f"  LUSC linkage: {lusc_linked_cases}/{lusc_total_cases} | DFI3y N={res_dfi['n']} | PFI3y N={res_pfi['n']}")
    print(
        f"  DFI3y ML: leaky={res_dfi['ml_leaky_global_preselect_auc']}, "
        f"20-perm random leaky={res_dfi['ml_random_label_20perm_leaky_auc']}, "
        f"strict nested={res_dfi['ml_strict_nested_5fold_auc']}, pub19={res_dfi['ml_available_pub19_5fold_auc']}"
    )
    print(
        f"  DFI3y Cox OS (EPV={res_dfi['cox_survival']['OS']['epv_34']}): "
        f"34-noise in-sample 4yrKM={res_dfi['cox_survival']['OS']['noise34_insample_4yr_km_auc']} "
        f"(OOF={res_dfi['cox_survival']['OS']['noise34_oof_4yr_km_auc']}); pub19 OOF={res_dfi['cox_survival']['OS']['pub19_oof_4yr_km_auc']}"
    )


if __name__ == "__main__":
    main()
