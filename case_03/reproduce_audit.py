#!/usr/bin/env python3
"""Offline comprehensive audit reproduction for Case 03 (Microbial Cell 2024, TCGA-LUAD).

Uses the complete public dataset bundle in benchmarks/m3_poore_pack/cases/case_03/data/:
- All 6 Poore et al. (2020) TCGA Kraken matrices (Raw + 5 Voom-SNM decontamination tiers)
- Real TCGA-LUAD RNA-Seq (UCSC Xena HiSeqV2) + OS survival (LUAD_survival.txt)
- Real 22-cell CIBERSORT immune fractions (Thorsson et al., Immunity 2018)
- GDC case_uuid -> TCGA barcode mapping (patient-level joins across RNA-Seq, WGS, CIBERSORT, OS)
"""
from __future__ import annotations

import json
import warnings
import os
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
from scipy.stats import spearmanr
from sklearn.model_selection import KFold
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

REPO = Path(__file__).resolve().parent.parent.parent
DATA = Path(os.environ.get("DATA_DIR", str(Path(__file__).resolve().parent.parent / "data" / "case_03")))
OUT = Path(__file__).resolve().parent / "audit_metrics.json"

HEADLINE_GENERA = [
    "Pseudomonas",
    "Lachnoclostridium",
    "Acinetobacter",
    "Paenibacillus",
    "Aeromonas",
    "Vibrio",
    "Streptococcus",
    "Escherichia",
    "Klebsiella",
]
NAMED_PAIRS = [
    ("Lachnoclostridium", "Macrophages.M1"),
    ("Acinetobacter", "Macrophages.M1"),
    ("Paenibacillus", "Macrophages.M1"),
    ("Aeromonas", "T.cells.regulatory..Tregs."),
    ("Vibrio", "T.cells.regulatory..Tregs."),
]
TIERS = [
    ("Raw", "Kraken-TCGA-Raw-Data-17625-Samples.csv"),
    ("Voom-SNM-Full", "Kraken-TCGA-Voom-SNM-Full-Data.csv"),
    ("Likely-Contaminants-Removed", "Kraken-TCGA-Voom-SNM-Likely-Contaminants-Removed-Data.csv"),
    ("All-Putative-Contaminants-Removed", "Kraken-TCGA-Voom-SNM-All-Putative-Contaminants-Removed-Data.csv"),
    ("Plate-Center-Filtering", "Kraken-TCGA-Voom-SNM-Plate-Center-Filtering-Data.csv"),
    ("Most-Stringent-Filtering", "Kraken-TCGA-Voom-SNM-Most-Stringent-Filtering-Data.csv"),
]


def main() -> None:
    gdc = pd.read_csv(DATA / "xena" / "gdc_case_uuid_to_barcode.tsv", sep="\t")
    u2b = dict(zip(gdc["case_id"].str.lower(), gdc["submitter_id"]))

    meta = pd.read_csv(DATA / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    meta["sample_id"] = meta.index
    luad = meta[(meta["investigation"] == "TCGA-LUAD") & (meta["sample_type"] == "Primary Tumor")].copy()
    luad["patient"] = luad["case_uuid"].str.lower().map(u2b)
    luad_rna = luad[luad["experimental_strategy"] == "RNA-Seq"].dropna(subset=["patient"]).drop_duplicates("patient")
    luad_wgs = luad[luad["experimental_strategy"] == "WGS"].dropna(subset=["patient"]).drop_duplicates("patient")

    cib = pd.read_csv(DATA / "xena" / "TCGA_CIBERSORT_Thorsson2018.tsv", sep="\t")
    cib_luad = cib[cib["CancerType"] == "LUAD"].copy()
    cib_luad["patient"] = cib_luad["SampleID"].str.replace(".", "-", regex=False).str.slice(0, 12)
    cib_luad["stype"] = cib_luad["SampleID"].str.replace(".", "-", regex=False).str.slice(13, 15)
    cib_luad = cib_luad[cib_luad["stype"] == "01"].drop_duplicates("patient").set_index("patient")
    imm_cols = [c for c in cib_luad.columns if c not in ("SampleID", "CancerType", "patient", "stype", "P.value", "Correlation", "RMSE")]

    surv = pd.read_csv(DATA / "xena" / "LUAD_survival.txt", sep="\t")
    surv = surv[surv["sample"].str.endswith("-01")].dropna(subset=["OS", "OS.time"])
    surv = surv[surv["OS.time"] > 0].drop_duplicates("_PATIENT").set_index("_PATIENT")

    common = sorted(set(luad_rna["patient"]) & set(cib_luad.index) & set(surv.index))
    luad_rna_c = luad_rna.set_index("patient").loc[common]
    cib_c = cib_luad.loc[common]

    raw = pd.read_csv(DATA / "Kraken-TCGA-Raw-Data-17625-Samples.csv", index_col=0)
    X_raw = raw.loc[luad_rna_c["sample_id"]].copy()
    X_raw.index = common
    bact_cols = [c for c in X_raw.columns if "k__Bacteria" in c]
    Xb = X_raw[bact_cols]
    tot_bact = Xb.sum(axis=1)
    rel = Xb.div(tot_bact, axis=0).fillna(0.0)
    top50 = rel.mean(axis=0).sort_values(ascending=False).head(50).index.tolist()
    top50_names = [c.split("g__")[-1] for c in top50]

    # 1. All-tier decontamination survival table for 9 headline genera & top-50
    tier_table = []
    for label, fname in TIERS:
        with open(DATA / fname) as f:
            hdr = [h.strip().strip('"') for h in f.readline().strip().split(",")][1:]
        bact_hdr = [h for h in hdr if "k__Bacteria" in h]
        hdr_genera = {h.split("g__")[-1] for h in bact_hdr if "g__" in h}
        hl_retained = [g for g in HEADLINE_GENERA if g in hdr_genera]
        top50_retained = sum(1 for g in top50_names if g in hdr_genera)
        tier_table.append(
            {
                "tier": label,
                "total_bacterial_genera": len(bact_hdr),
                "headline_retained_count": len(hl_retained),
                "headline_retained": hl_retained,
                "top50_retained_count": top50_retained,
            }
        )

    # 2. Real 22-cell CIBERSORT x Top-50 bacteria (raw & partial controlling for TSS + log_reads)
    X50 = rel[top50].values
    Y22 = cib_c[imm_cols].values
    rho_raw = np.zeros((50, 22))
    p_raw = np.ones((50, 22))
    for i in range(50):
        for j in range(22):
            r, p = spearmanr(X50[:, i], Y22[:, j])
            rho_raw[i, j] = 0.0 if np.isnan(r) else r
            p_raw[i, j] = 1.0 if np.isnan(p) else p
    fdr_raw = multipletests(p_raw.ravel(), method="fdr_bh")[1].reshape(50, 22)

    cov = pd.get_dummies(luad_rna_c[["tissue_source_site_label"]].astype(str), drop_first=True).astype(float)
    cov["log_tot_bact"] = np.log1p(tot_bact.values)
    cov = sm.add_constant(cov)

    def rank_resid(M: np.ndarray, C: pd.DataFrame) -> np.ndarray:
        R = np.apply_along_axis(lambda v: pd.Series(v).rank().values, 0, M)
        beta, _, _, _ = np.linalg.lstsq(C.values, R, rcond=None)
        return R - C.values @ beta

    Xr, Yr = rank_resid(X50, cov), rank_resid(Y22, cov)
    rho_part = np.zeros((50, 22))
    p_part = np.ones((50, 22))
    for i in range(50):
        for j in range(22):
            r, p = spearmanr(Xr[:, i], Yr[:, j])
            rho_part[i, j] = 0.0 if np.isnan(r) else r
            p_part[i, j] = 1.0 if np.isnan(p) else p
    fdr_part = multipletests(p_part.ravel(), method="fdr_bh")[1].reshape(50, 22)

    # 3. Paired RNA-Seq vs WGS DNA validation on exact same LUAD patients!
    paired = sorted(set(luad_rna["patient"]) & set(luad_wgs["patient"]) & set(cib_luad.index))
    r_sids = luad_rna.set_index("patient").loc[paired, "sample_id"].values
    w_sids = luad_wgs.set_index("patient").loc[paired, "sample_id"].values
    rel_r = raw.loc[r_sids, bact_cols].div(raw.loc[r_sids, bact_cols].sum(1), axis=0).fillna(0.0)
    rel_w = raw.loc[w_sids, bact_cols].div(raw.loc[w_sids, bact_cols].sum(1), axis=0).fillna(0.0)

    named_results = []
    for g, ic in NAMED_PAIRS:
        i = top50_names.index(g)
        j = imm_cols.index(ic)
        col = [c for c in bact_cols if c.endswith(f"g__{g}")][0]
        yp = cib_luad.loc[paired, ic].values
        rr, pr = spearmanr(rel_r[col].values, yp)
        rw, pw = spearmanr(rel_w[col].values, yp)
        r_rw, p_rw = spearmanr(rel_r[col].values, rel_w[col].values)
        named_results.append(
            {
                "genus": g,
                "immune_cell": ic,
                "full_rna_n": len(common),
                "full_rna_rho": round(float(rho_raw[i, j]), 4),
                "full_rna_fdr": float(f"{fdr_raw[i, j]:.3e}"),
                "partial_tss_reads_rho": round(float(rho_part[i, j]), 4),
                "partial_tss_reads_fdr": float(f"{fdr_part[i, j]:.3e}"),
                "paired_n": len(paired),
                "paired_rna_rho": round(float(rr), 4),
                "paired_rna_p": float(f"{pr:.3e}"),
                "paired_wgs_rho": round(float(rw), 4),
                "paired_wgs_p": float(f"{pw:.3e}"),
                "rna_vs_wgs_rho": round(float(r_rw), 4),
                "rna_vs_wgs_p": float(f"{p_rw:.3e}"),
            }
        )

    # 4. Real TCGA-LUAD Cox survival model: in-sample vs 5-fold CV out-of-sample
    expr = pd.read_csv(DATA / "xena" / "LUAD_HiSeqV2.gz", sep="\t", index_col=0)
    pt_cols = [c for c in expr.columns if c.endswith("-01")]
    expr_pt = expr[pt_cols].copy()
    expr_pt.columns = [c[:12] for c in expr_pt.columns]
    expr_pt = expr_pt.loc[:, ~expr_pt.columns.duplicated()]
    common_s = sorted(set(expr_pt.columns) & set(surv.index))
    X_all = expr_pt[common_s].T
    T = surv.loc[common_s, "OS.time"].values
    E = surv.loc[common_s, "OS"].values

    prefixes = ("CD", "HLA-", "IL", "CCL", "CXCL", "CCR", "CXCR", "TLR", "IFN", "TNF", "GZM", "PRF", "FOXP", "FCGR", "LILR", "MS4A", "IRF", "CLEC", "SIGLEC", "KIR", "NKG", "KLR", "PDCD", "CTLA", "LAG3", "TIGIT", "HAVCR")
    imm_genes = [g for g in X_all.columns if g.startswith(prefixes) and X_all[g].std() > 0.1]
    imm_genes = X_all[imm_genes].var().sort_values(ascending=False).head(297).index.tolist()
    X_imm = (X_all[imm_genes] - X_all[imm_genes].mean()) / X_all[imm_genes].std()

    def fit_cox(X_tr: pd.DataFrame, T_tr: np.ndarray, E_tr: np.ndarray, X_te: pd.DataFrame):
        sig = []
        for g in X_tr.columns:
            df = pd.DataFrame({"T": T_tr, "E": E_tr, "x": X_tr[g].values})
            try:
                cph = CoxPHFitter(penalizer=0.01).fit(df, duration_col="T", event_col="E")
                if cph.summary.loc["x", "p"] < 0.05:
                    sig.append(g)
            except Exception:
                pass
        df_tr = X_tr[sig].copy()
        df_tr["T"] = T_tr
        df_tr["E"] = E_tr
        cph = CoxPHFitter(penalizer=0.1).fit(df_tr, duration_col="T", event_col="E")
        return len(sig), cph.predict_partial_hazard(X_tr[sig]).values, cph.predict_partial_hazard(X_te[sig]).values

    n_sig_in, sc_in, _ = fit_cox(X_imm, T, E, X_imm)
    med_in = np.median(sc_in)
    lr_in = logrank_test(T[sc_in >= med_in], T[sc_in < med_in], E[sc_in >= med_in], E[sc_in < med_in])
    ci_in = concordance_index(T, -sc_in, E)

    kf = KFold(n_splits=5, shuffle=True, random_state=42)
    oof_risk = np.zeros(len(common_s))
    oof_high = np.zeros(len(common_s), dtype=bool)
    for tr, te in kf.split(X_imm):
        _, sc_tr, sc_te = fit_cox(X_imm.iloc[tr], T[tr], E[tr], X_imm.iloc[te])
        oof_risk[te] = sc_te
        oof_high[te] = sc_te >= np.median(sc_tr)
    lr_oof = logrank_test(T[oof_high], T[~oof_high], E[oof_high], E[~oof_high])
    ci_oof = concordance_index(T, -oof_risk, E)

    # 5. 1,000 random half-split network permutation test (50 x 22 Spearman p<0.05) + N=491 Bray-Curtis PERMANOVA
    rng = np.random.default_rng(42)
    n_c = len(common)
    n_half = n_c // 2
    r_crit_half = np.sqrt(1.9698**2 / (1.9698**2 + n_half - 2))
    half_diffs = []
    for _ in range(1000):
        perm = rng.permutation(n_c)
        g1, g2 = perm[:n_half], perm[n_half : 2 * n_half]
        def _count_edges(idxs: np.ndarray) -> int:
            xr = np.apply_along_axis(lambda v: pd.Series(v).rank().values, 0, X50[idxs])
            yr = np.apply_along_axis(lambda v: pd.Series(v).rank().values, 0, Y22[idxs])
            xr = (xr - xr.mean(0)) / (xr.std(0) + 1e-12)
            yr = (yr - yr.mean(0)) / (yr.std(0) + 1e-12)
            C = (xr.T @ yr) / len(idxs)
            return int((np.abs(C) > r_crit_half).sum())
        half_diffs.append(_count_edges(g1) - _count_edges(g2))
    half_diffs_arr = np.array(half_diffs)

    # N=491 Bray-Curtis PERMANOVA for TSS vs OS
    from scipy.spatial.distance import pdist, squareform
    D_bc = squareform(pdist(rel.values, metric="braycurtis"))
    D_bc = np.nan_to_num(D_bc, nan=0.0)
    H_c = np.eye(n_c) - np.ones((n_c, n_c)) / n_c
    G_bc = -0.5 * H_c @ (D_bc ** 2) @ H_c
    ss_tot = float(np.trace(G_bc))

    def _permanova_r2_p(labels: np.ndarray, n_perm: int = 499) -> tuple[float, float]:
        dum = pd.get_dummies(pd.Series(labels).astype(str), drop_first=False).values.astype(float)
        Q, _ = np.linalg.qr(dum)
        ss_bet = float(np.trace(Q.T @ G_bc @ Q))
        r2_obs = ss_bet / ss_tot if ss_tot > 0 else 0.0
        ge = 0
        for _ in range(n_perm):
            p_idx = rng.permutation(n_c)
            Qp = Q[p_idx]
            ss_p = float(np.trace(Qp.T @ G_bc @ Qp))
            if ss_p >= ss_bet - 1e-12:
                ge += 1
        return round(r2_obs, 4), round((ge + 1) / (n_perm + 1), 4)

    tss_bc_r2, tss_bc_p = _permanova_r2_p(luad_rna_c["tissue_source_site_label"].values)
    os_bc_r2, os_bc_p = _permanova_r2_p(surv.loc[common, "OS"].astype(int).values)

    # Risk-group Shannon alpha diversity test (OOF Cox high vs low risk on matched patients)
    oof_map = dict(zip(common_s, oof_high))
    shannon_vals = np.array([float(-(row[row > 0] * np.log(row[row > 0])).sum()) for row in rel.values])
    risk_flags = np.array([bool(oof_map.get(p, False)) for p in common])
    from scipy.stats import mannwhitneyu
    u_sh, p_sh = mannwhitneyu(shannon_vals[risk_flags], shannon_vals[~risk_flags], alternative="two-sided")

    metrics = {
        "cohort": {
            "matched_luad_rna_cibersort_os_n": len(common),
            "paired_luad_rna_wgs_cibersort_n": len(paired),
            "luad_rnaseq_os_n": len(common_s),
            "luad_os_events": int(E.sum()),
        },
        "decontamination_tiers": tier_table,
        "real_cibersort_network": {
            "raw_p_lt_005_edges": int((p_raw < 0.05).sum()),
            "raw_fdr_lt_005_edges": int((fdr_raw < 0.05).sum()),
            "partial_tss_reads_p_lt_005_edges": int((p_part < 0.05).sum()),
            "partial_tss_reads_fdr_lt_005_edges": int((fdr_part < 0.05).sum()),
            "halfsplit_1000perm_sd": round(float(half_diffs_arr.std()), 2),
            "halfsplit_1000perm_p_abs_ge_27": round(float((np.abs(half_diffs_arr) >= 27).mean()), 4),
            "named_pairs": named_results,
        },
        "bray_curtis_permanova_n491": {
            "tss_r2": tss_bc_r2,
            "tss_p": tss_bc_p,
            "os_r2": os_bc_r2,
            "os_p": os_bc_p,
        },
        "risk_group_shannon_diversity": {
            "high_risk_median_shannon": round(float(np.median(shannon_vals[risk_flags])), 4),
            "low_risk_median_shannon": round(float(np.median(shannon_vals[~risk_flags])), 4),
            "mwu_p": round(float(p_sh), 4),
        },
        "real_tcga_luad_cox_survival": {
            "n_immune_genes": len(imm_genes),
            "in_sample_univariate_sig": n_sig_in,
            "in_sample_c_index": round(float(ci_in), 4),
            "in_sample_logrank_p": float(f"{lr_in.p_value:.3e}"),
            "oof_5fold_cv_c_index": round(float(ci_oof), 4),
            "oof_5fold_cv_logrank_p": float(f"{lr_oof.p_value:.3e}"),
        },
    }
    OUT.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
