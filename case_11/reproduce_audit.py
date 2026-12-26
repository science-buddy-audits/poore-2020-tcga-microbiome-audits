#!/usr/bin/env python3
"""Standalone deterministic reproduction script for Case 11 (PMC8528855, ISME J 2021):
Compositional and genetic alterations in Graves' disease gut microbiome reveal specific
diagnostic biomarkers.

Outputs deterministic JSON to ./audit_metrics.json.
"""
from __future__ import annotations

import json
import os
import warnings
from pathlib import Path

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

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_11"),
    )
)
BASE = DATA_DIR / "Graves_Disease_Microbiome"
OUT_JSON = Path(__file__).resolve().parent / "audit_metrics.json"


def r6(v: float | int | None) -> float | int | None:
    if v is None:
        return None
    if isinstance(v, (np.integer, int)):
        return int(v)
    f = float(v)
    return None if (np.isnan(f) or np.isinf(f)) else round(f, 6)


def clean_id(s: object) -> str:
    return str(s).strip().strip('"').strip("'")


def perm_r2(D: np.ndarray, X: np.ndarray, n_perm: int = 399, seed: int = 42) -> tuple[float, float]:
    D = np.asarray(D, dtype=float)
    n = D.shape[0]
    H = np.eye(n) - np.ones((n, n)) / n
    G = H @ (-0.5 * D**2) @ H
    sst = np.trace(G)

    def calc(Xm: np.ndarray) -> float:
        return float(np.trace((Xm @ np.linalg.pinv(Xm)) @ G) / sst)

    r2 = calc(X)
    rng = np.random.default_rng(seed)
    cnt = sum(1 for _ in range(n_perm) if calc(X[rng.permutation(n)]) >= r2)
    return r2, (cnt + 1) / (n_perm + 1)


def perm_partial(
    D: np.ndarray, X_red: np.ndarray, X_add: np.ndarray, n_perm: int = 399, seed: int = 42
) -> tuple[float, float]:
    D = np.asarray(D, dtype=float)
    n = D.shape[0]
    H = np.eye(n) - np.ones((n, n)) / n
    G = H @ (-0.5 * D**2) @ H
    sst = np.trace(G)
    ss_r = float(np.trace((X_red @ np.linalg.pinv(X_red)) @ G))

    def calc_add(Xa: np.ndarray) -> float:
        Xf = np.column_stack([X_red, Xa])
        return float((np.trace((Xf @ np.linalg.pinv(Xf)) @ G) - ss_r) / sst)

    r2_a = calc_add(X_add)
    rng = np.random.default_rng(seed)
    cnt = sum(1 for _ in range(n_perm) if calc_add(X_add[rng.permutation(n)]) >= r2_a)
    return r2_a, (cnt + 1) / (n_perm + 1)


def main() -> None:
    # 1. Part_01 & Part_02: Cohort metadata, covariates, alpha diversity, PERMANOVA
    info_raw = pd.read_excel(BASE / "Part_01" / "Grave_patients_Infro.xlsx", sheet_name="TEST_GROUP")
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
    info["old_s"] = info["old Sample ID"].map(clean_id)
    info["grp_s"] = info["GROUP_ID"].map(clean_id)
    cohort_counts = {str(k): int(v) for k, v in info["Degree"].value_counts().items()}
    p_age = float(stats.kruskal(*[d["Age"].dropna() for _, d in info.groupby("Degree")]).pvalue)
    p_bmi = float(stats.kruskal(*[d["BMI"].dropna() for _, d in info.groupby("Degree")]).pvalue)
    p_sex = float(stats.chi2_contingency(pd.crosstab(info["Degree"], info["Gender"]))[1])

    shan = pd.read_csv(BASE / "Part_02" / "shannon.csv")
    shan.columns = ["Sample", "shannon"]
    shan["Sample"] = shan["Sample"].map(clean_id)
    shan["grp"] = shan["Sample"].str.extract(r"^([A-Za-z]+)")
    p_shan_co_gr = float(
        stats.mannwhitneyu(shan.loc[shan["grp"] == "CO", "shannon"], shan.loc[shan["grp"] == "GR", "shannon"]).pvalue
    )
    p_shan_gs_gr = float(
        stats.mannwhitneyu(shan.loc[shan["grp"] == "GS", "shannon"], shan.loc[shan["grp"] == "GR", "shannon"]).pvalue
    )

    df_ait = pd.read_csv(BASE / "Part_02" / "Aitchison_distance.txt", sep="\t", index_col=0)
    df_ait.index = [clean_id(i) for i in df_ait.index]
    df_ait.columns = [clean_id(c) for c in df_ait.columns]
    meta_g = info.set_index("grp_s").loc[df_ait.index]
    X_dis = pd.get_dummies(meta_g["Degree"], drop_first=False).values.astype(float)
    r2_ait, p_ait = perm_r2(df_ait.values, X_dis, n_perm=399, seed=42)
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
    r2_ait_adj, p_ait_adj = perm_partial(D_c, X_cov, X_add, n_perm=399, seed=42)

    df_bc = pd.read_csv(BASE / "Part_02" / "tax_bray.dist.txt", sep="\t", index_col=0)
    df_bc.index = [clean_id(i) for i in df_bc.index]
    df_bc.columns = [clean_id(c) for c in df_bc.columns]
    r2_bc, p_bc = perm_r2(df_bc.loc[meta_g.index, meta_g.index].values, X_dis, n_perm=399, seed=42)

    # 2. Part_04: Direct audit of the authors' 5 saved RData Random Forest models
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

    def audit_rdata(fn: str) -> dict[str, float | int]:
        parsed = rdata.parser.parse_file(BASE / "Part_04" / fn)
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
        return {
            "n": int(len(y)),
            "n_health_vs_gr": int(m_gr.sum()),
            "cv_folds": int(rf["nfolds"][0]),
            "n_features": int(rf["importances"].shape[0]),
            "accuracy": r6(acc),
            "health_vs_gr_auc": r6(auc_gr),
            "health_vs_gs_auc": r6(auc_gs),
            "ovr_3class_auc": r6(auc_ovr),
        }

    rf_res = {
        k: audit_rdata(fn)
        for k, fn in [
            ("combined", "All_all_rf_clf_res.2foldcv.RData"),
            ("bins_mags", "bins_rf_clf_res.RData"),
            ("species", "species_rf_clf_res.RData"),
            ("genes", "genes_rf_clf_res.RData"),
            ("snps", "snp_rf_clf_res.RData"),
        ]
    }

    # 3. Leak-free nested 5x3 CV on Part_02 Species & MAG CLR matrices (GR vs CO)
    def nested_cv_auc(fn: str, p1: str = "GR", p2: str = "CO") -> dict[str, float | int]:
        df = pd.read_csv(BASE / "Part_02" / fn, sep="\t", index_col=0).T
        df.index = [clean_id(i) for i in df.index]
        pref = pd.Series(df.index, index=df.index).str.extract(r"^([A-Za-z]+)")[0]
        mk = pref.isin([p1, p2]).values
        Xm = df.loc[mk].apply(pd.to_numeric, errors="coerce").fillna(0).values.astype(np.float32)
        yb = (pref.loc[mk] == p1).astype(int).values
        rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=3, random_state=42)
        a_full, a_top = [], []
        for tr, te in rskf.split(Xm, yb):
            rf1 = RandomForestClassifier(n_estimators=200, random_state=42, n_jobs=1).fit(Xm[tr], yb[tr])
            a_full.append(roc_auc_score(yb[te], rf1.predict_proba(Xm[te])[:, 1]))
            idx = np.argsort(rf1.feature_importances_)[-min(32, Xm.shape[1]) :]
            rf2 = RandomForestClassifier(n_estimators=200, random_state=42, n_jobs=1).fit(Xm[tr][:, idx], yb[tr])
            a_top.append(roc_auc_score(yb[te], rf2.predict_proba(Xm[te][:, idx])[:, 1]))
        return {"n": int(len(yb)), "full_auc": r6(np.mean(a_full)), "top32_infold_auc": r6(np.mean(a_top))}

    nested_sp = nested_cv_auc("tax_clr_ab.txt", "GR", "CO")
    nested_mag = nested_cv_auc("mag_clr.txt", "GR", "CO")

    # 4. Part_04: Cross-disease 5-MAG negative-control & cohort scale discrepancy audit
    xl_dm = pd.ExcelFile(BASE / "Part_04" / "Disease_meta_analysis.xlsx")
    gdf = xl_dm.parse("GROUP")
    gdf["Sample"] = gdf["Sample"].map(clean_id)
    gmap = gdf.set_index("Sample")["Model"]
    mag_sh = xl_dm.parse("MAG")
    mag_sh.columns = [clean_id(c) for c in mag_sh.columns]
    scols = [c for c in mag_sh.columns if c in gmap.index]
    num_m = mag_sh[scols].apply(pd.to_numeric, errors="coerce")
    is_raw = (num_m.min(axis=1) >= 0) & (num_m.max(axis=1) <= 10.0) & num_m.notna().all(axis=1)
    raw_df = num_m[is_raw].copy()
    raw_df.index = mag_sh.loc[is_raw, "BIN_ID"].map(clean_id)
    coh_means = raw_df.sum(axis=0).groupby(gmap.loc[scols]).mean()
    scale_ratio = float(coh_means.max() / coh_means.min())
    gd_prefixes = {str(k): int(v) for k, v in pd.Series([s[:2] for s in gmap[gmap == "GD"].index]).value_counts().items()}

    five = ["BIN0001", "BIN0002", "BIN0019", "BIN0049", "BIN0065"]
    raw5 = raw_df.loc[five].T
    y_raw = gmap.loc[raw5.index]
    y_raw_pd = y_raw.replace({"PA": "PD", "PB": "PD"})
    auc_sh = xl_dm.parse("AUC")
    auc_sh.columns = [clean_id(c) for c in auc_sh.columns]
    auc_samps = [c for c in auc_sh.columns[9:] if c in gmap.index]
    auc5 = (
        auc_sh[auc_sh["MAG"].map(clean_id).isin(five)]
        .set_index("MAG")[auc_samps]
        .T.apply(pd.to_numeric, errors="coerce")
        .fillna(0)
    )
    y_auc = gmap.loc[auc_samps]
    y_auc_pd = y_auc.replace({"PA": "PD", "PB": "PD"})

    def cv_pair(X: pd.DataFrame, y: pd.Series, g1: str, g2: str) -> dict[str, float | int]:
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
        return {"n": int(len(yp)), "rf_auc": r6(np.mean(ar)), "lr_auc": r6(np.mean(al))}

    cross_disease = {
        "clr_gd_vs_pd": cv_pair(auc5, y_auc_pd, "GD", "PD"),
        "clr_neg_hainan_co_vs_pd": cv_pair(auc5, y_auc_pd, "CO", "PD"),
        "clr_neg_hainan_co_vs_ext_hb": cv_pair(auc5, y_auc, "CO", "HB"),
        "clr_within_hainan_gd_vs_co": cv_pair(auc5, y_auc, "GD", "CO"),
        "raw_gd_vs_pd": cv_pair(raw5, y_raw_pd, "GD", "PD"),
        "raw_neg_hainan_co_vs_pd": cv_pair(raw5, y_raw_pd, "CO", "PD"),
        "raw_neg_hainan_co_vs_ext_hb": cv_pair(raw5, y_raw, "CO", "HB"),
        "raw_within_hainan_gd_vs_co": cv_pair(raw5, y_raw, "GD", "CO"),
    }

    # 5. Part_03: SNP matrix zero-inflation & abundance-dropout confounding
    snp_df = pd.read_excel(BASE / "Part_03" / "SNP_profile.xlsx")
    old_to_deg = dict(zip(info["old_s"], info["Degree"]))
    snp_cols = [c for c in snp_df.columns if clean_id(c) in old_to_deg]
    V = snp_df[snp_cols].apply(pd.to_numeric, errors="coerce").values
    snp_zero_frac = float((V == 0).mean())
    s_deg = np.array([old_to_deg[clean_id(c)] for c in snp_cols])
    ih, ip1, ip2 = np.where(s_deg == "Health")[0], np.where(s_deg == "Ph1")[0], np.where(s_deg == "Ph2")[0]
    p_h_p2 = np.nan_to_num(stats.mannwhitneyu(V[:, ih], V[:, ip2], axis=1, method="asymptotic").pvalue, nan=1.0)
    p_p1_p2 = np.nan_to_num(stats.mannwhitneyu(V[:, ip1], V[:, ip2], axis=1, method="asymptotic").pvalue, nan=1.0)
    q_h_p2 = multipletests(p_h_p2, method="fdr_bh")[1]
    q_p1_p2 = multipletests(p_p1_p2, method="fdr_bh")[1]
    mh, mp1, mp2 = V[:, ih].mean(axis=1), V[:, ip1].mean(axis=1), V[:, ip2].mean(axis=1)
    mono = ((mh > mp1) & (mp1 > mp2)) | ((mh < mp1) & (mp1 < mp2))
    snp_fdr_mono = int(((q_h_p2 < 0.05) & (q_p1_p2 < 0.05) & mono).sum())

    metrics = {
        "case_id": "case_11",
        "pmcid": "PMC8528855",
        "doi": "10.1038/s41396-021-01016-7",
        "cohort_and_diversity": {
            "n_total": int(len(info)),
            "group_counts_test_group": cohort_counts,
            "age_kw_p": r6(p_age),
            "bmi_kw_p": r6(p_bmi),
            "sex_chi2_p": r6(p_sex),
            "aitchison_permanova_r2": r6(r2_ait),
            "aitchison_permanova_p": r6(p_ait),
            "aitchison_permanova_adj_r2": r6(r2_ait_adj),
            "aitchison_permanova_adj_p": r6(p_ait_adj),
            "bray_curtis_permanova_r2": r6(r2_bc),
            "bray_curtis_permanova_p": r6(p_bc),
            "shannon_co_vs_gr_mw_p": r6(p_shan_co_gr),
            "shannon_gs_vs_gr_mw_p": r6(p_shan_gs_gr),
        },
        "authors_saved_rdata_models": rf_res,
        "nested_cv_5x3_within_hainan": {
            "species_clr_gr_vs_co": nested_sp,
            "mags_clr_gr_vs_co": nested_mag,
        },
        "cross_disease_5mag_batch_audit": {
            "n_meta_samples": int(len(scols)),
            "raw_mag_cohort_scale_ratio_max_to_min": round(scale_ratio, 2),
            "gd_sample_prefixes_in_meta": gd_prefixes,
            "cv_5x5_pairs": cross_disease,
        },
        "snp_zero_inflation": {
            "n_sites": int(V.shape[0]),
            "n_samples": int(V.shape[1]),
            "exact_zero_fraction": r6(snp_zero_frac),
            "fdr_monotonic_sites": snp_fdr_mono,
        },
    }

    OUT_JSON.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"[case_11] Wrote {OUT_JSON}")
    print(
        f"  Saved RData Combined (N={rf_res['combined']['n']}, {rf_res['combined']['cv_folds']}-fold): "
        f"Acc={rf_res['combined']['accuracy']}, H_vs_GR={rf_res['combined']['health_vs_gr_auc']}, OVR={rf_res['combined']['ovr_3class_auc']}"
    )
    print(
        f"  Saved RData MAGs/bins (N={rf_res['bins_mags']['n']}, {rf_res['bins_mags']['cv_folds']}-fold): "
        f"Acc={rf_res['bins_mags']['accuracy']}, H_vs_GR={rf_res['bins_mags']['health_vs_gr_auc']}, OVR={rf_res['bins_mags']['ovr_3class_auc']}"
    )
    print(
        f"  5-MAG Cross-cohort CLR RF AUC: GD vs PD={cross_disease['clr_gd_vs_pd']['rf_auc']} | "
        f"NEG Hainan CO vs PD={cross_disease['clr_neg_hainan_co_vs_pd']['rf_auc']} | "
        f"NEG Hainan CO vs Ext HB={cross_disease['clr_neg_hainan_co_vs_ext_hb']['rf_auc']} (scale ratio={scale_ratio:.1f}x)"
    )


if __name__ == "__main__":
    main()
