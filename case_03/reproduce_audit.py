#!/usr/bin/env python3
"""Independent offline audit reproduction script for poore_2020 case_03.

Audits Shi et al., Microbial Cell (2024) (`PMC10876218`, TCGA-LUAD).
Reads public datasets from DATA_DIR (default: ../data/case_03 or staged benchmark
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

import numpy as np
import pandas as pd
import statsmodels.api as sm
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
from scipy.spatial.distance import pdist, squareform
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.model_selection import KFold
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

CASE_ID = "case_03"
CASE_DIR = Path(__file__).resolve().parent

HEADLINE_GENERA: tuple[str, ...] = (
    "Pseudomonas",
    "Lachnoclostridium",
    "Acinetobacter",
    "Paenibacillus",
    "Aeromonas",
    "Vibrio",
    "Streptococcus",
    "Escherichia",
    "Klebsiella",
)
NAMED_PAIRS: tuple[tuple[str, str, str], ...] = (
    ("Lachnoclostridium", "Macrophages.M1", "lachnoclostridium_m1"),
    ("Acinetobacter", "Macrophages.M1", "acinetobacter_m1"),
    ("Paenibacillus", "Macrophages.M1", "paenibacillus_m1"),
    ("Aeromonas", "T.cells.regulatory..Tregs.", "aeromonas_tregs"),
    ("Vibrio", "T.cells.regulatory..Tregs.", "vibrio_tregs"),
)
TIERS: tuple[tuple[str, str, str], ...] = (
    ("Raw", "raw", "Kraken-TCGA-Raw-Data-17625-Samples.csv"),
    ("Voom-SNM-Full", "voom_full", "Kraken-TCGA-Voom-SNM-Full-Data.csv"),
    ("Likely-Contaminants-Removed", "likely", "Kraken-TCGA-Voom-SNM-Likely-Contaminants-Removed-Data.csv"),
    ("All-Putative-Contaminants-Removed", "all_putative", "Kraken-TCGA-Voom-SNM-All-Putative-Contaminants-Removed-Data.csv"),
    ("Plate-Center-Filtering", "plate_center", "Kraken-TCGA-Voom-SNM-Plate-Center-Filtering-Data.csv"),
    ("Most-Stringent-Filtering", "most_stringent", "Kraken-TCGA-Voom-SNM-Most-Stringent-Filtering-Data.csv"),
)

IMMUNE_PREFIXES: tuple[str, ...] = (
    "CD", "HLA-", "IL", "CCL", "CXCL", "CCR", "CXCR", "TLR", "IFN", "TNF",
    "GZM", "PRF", "FOXP", "FCGR", "LILR", "MS4A", "IRF", "CLEC", "SIGLEC",
    "KIR", "NKG", "KLR", "PDCD", "CTLA", "LAG3", "TIGIT", "HAVCR",
)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_03 data directory respecting DATA_DIR and published/workspace fallbacks."""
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


def _load_core_tables(data_dir: Path | None = None) -> dict[str, Any]:
    d = resolve_data_dir(data_dir)
    gdc = pd.read_csv(d / "xena" / "gdc_case_uuid_to_barcode.tsv", sep="\t")
    u2b = dict(zip(gdc["case_id"].str.lower(), gdc["submitter_id"]))

    meta = pd.read_csv(d / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    meta["sample_id"] = meta.index
    luad = meta[(meta["investigation"] == "TCGA-LUAD") & (meta["sample_type"] == "Primary Tumor")].copy()
    luad["patient"] = luad["case_uuid"].str.lower().map(u2b)
    luad_rna = luad[luad["experimental_strategy"] == "RNA-Seq"].dropna(subset=["patient"]).drop_duplicates("patient")
    luad_wgs = luad[luad["experimental_strategy"] == "WGS"].dropna(subset=["patient"]).drop_duplicates("patient")

    cib = pd.read_csv(d / "xena" / "TCGA_CIBERSORT_Thorsson2018.tsv", sep="\t")
    cib_luad = cib[cib["CancerType"] == "LUAD"].copy()
    cib_luad["patient"] = cib_luad["SampleID"].str.replace(".", "-", regex=False).str.slice(0, 12)
    cib_luad["stype"] = cib_luad["SampleID"].str.replace(".", "-", regex=False).str.slice(13, 15)
    cib_luad = cib_luad[cib_luad["stype"] == "01"].drop_duplicates("patient").set_index("patient")
    imm_cols = [
        c for c in cib_luad.columns
        if c not in ("SampleID", "CancerType", "patient", "stype", "P.value", "Correlation", "RMSE")
    ]

    surv = pd.read_csv(d / "xena" / "LUAD_survival.txt", sep="\t")
    surv = surv[surv["sample"].str.endswith("-01")].dropna(subset=["OS", "OS.time"])
    surv = surv[surv["OS.time"] > 0].drop_duplicates("_PATIENT").set_index("_PATIENT")

    common = sorted(set(luad_rna["patient"]) & set(cib_luad.index) & set(surv.index))
    luad_rna_c = luad_rna.set_index("patient").loc[common]
    cib_c = cib_luad.loc[common]

    raw = pd.read_csv(d / "Kraken-TCGA-Raw-Data-17625-Samples.csv", index_col=0)
    X_raw = raw.loc[luad_rna_c["sample_id"]].copy()
    X_raw.index = common
    bact_cols = [c for c in X_raw.columns if "k__Bacteria" in c]
    Xb = X_raw[bact_cols]
    tot_bact = Xb.sum(axis=1)
    rel = Xb.div(tot_bact, axis=0).fillna(0.0)
    top50 = rel.mean(axis=0).sort_values(ascending=False).head(50).index.tolist()
    top50_names = [c.split("g__")[-1] for c in top50]

    return {
        "data_dir": d,
        "luad_rna": luad_rna,
        "luad_wgs": luad_wgs,
        "cib_luad": cib_luad,
        "imm_cols": imm_cols,
        "surv": surv,
        "common": common,
        "luad_rna_c": luad_rna_c,
        "cib_c": cib_c,
        "raw": raw,
        "bact_cols": bact_cols,
        "tot_bact": tot_bact,
        "rel": rel,
        "top50": top50,
        "top50_names": top50_names,
    }


def _compute_cox_survival_internal(t: dict[str, Any]) -> tuple[dict[str, Any], dict[str, bool]]:
    d = t["data_dir"]
    surv = t["surv"]
    expr = pd.read_csv(d / "xena" / "LUAD_HiSeqV2.gz", sep="\t", index_col=0)
    pt_cols = [c for c in expr.columns if c.endswith("-01")]
    expr_pt = expr[pt_cols].copy()
    expr_pt.columns = [c[:12] for c in expr_pt.columns]
    expr_pt = expr_pt.loc[:, ~expr_pt.columns.duplicated()]
    common_s = sorted(set(expr_pt.columns) & set(surv.index))
    X_all = expr_pt[common_s].T
    T = surv.loc[common_s, "OS.time"].values
    E = surv.loc[common_s, "OS"].values

    imm_genes = [g for g in X_all.columns if g.startswith(IMMUNE_PREFIXES) and X_all[g].std() > 0.1]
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

    metrics = {
        "luad_rnaseq_os_n": int(len(common_s)),
        "luad_os_events": int(E.sum()),
        "n_immune_genes": int(len(imm_genes)),
        "in_sample_univariate_sig": int(n_sig_in),
        "in_sample_c_index": round(float(ci_in), 4),
        "in_sample_logrank_p": float(f"{lr_in.p_value:.3e}"),
        "oof_5fold_cv_c_index": round(float(ci_oof), 4),
        "oof_5fold_cv_logrank_p": float(f"{lr_oof.p_value:.3e}"),
    }
    oof_map = {p: bool(h) for p, h in zip(common_s, oof_high)}
    return metrics, oof_map


def audit_decontamination_tiers(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit retention of the 9 headline genera and top-50 LUAD genera across all 6 Poore tiers."""
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    d = t["data_dir"]
    top50_names = t["top50_names"]

    out: dict[str, Any] = {}
    for _, slug, fname in TIERS:
        with open(d / fname, encoding="utf-8") as f:
            hdr = [h.strip().strip('"') for h in f.readline().strip().split(",")][1:]
        bact_hdr = [h for h in hdr if "k__Bacteria" in h]
        hdr_genera = {h.split("g__")[-1] for h in bact_hdr if "g__" in h}
        hl_retained = sum(1 for g in HEADLINE_GENERA if g in hdr_genera)
        top50_retained = sum(1 for g in top50_names if g in hdr_genera)
        out[f"tier_{slug}_total_genera"] = int(len(bact_hdr))
        out[f"tier_{slug}_headline_retained"] = int(hl_retained)
        out[f"tier_{slug}_top50_retained"] = int(top50_retained)
    return out


def audit_cibersort_and_paired_wgs(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit 22-cell CIBERSORT microbe-immune network, TSS/depth partial correlations, and paired RNA-vs-WGS DNA."""
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    common = t["common"]
    luad_rna = t["luad_rna"]
    luad_wgs = t["luad_wgs"]
    luad_rna_c = t["luad_rna_c"]
    cib_luad = t["cib_luad"]
    cib_c = t["cib_c"]
    imm_cols = t["imm_cols"]
    raw = t["raw"]
    bact_cols = t["bact_cols"]
    tot_bact = t["tot_bact"]
    rel = t["rel"]
    top50 = t["top50"]
    top50_names = t["top50_names"]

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

    paired = sorted(set(luad_rna["patient"]) & set(luad_wgs["patient"]) & set(cib_luad.index))
    r_sids = luad_rna.set_index("patient").loc[paired, "sample_id"].values
    w_sids = luad_wgs.set_index("patient").loc[paired, "sample_id"].values
    rel_r = raw.loc[r_sids, bact_cols].div(raw.loc[r_sids, bact_cols].sum(1), axis=0).fillna(0.0)
    rel_w = raw.loc[w_sids, bact_cols].div(raw.loc[w_sids, bact_cols].sum(1), axis=0).fillna(0.0)

    # 1,000 random half-split network edge-count permutation test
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

    out: dict[str, Any] = {
        "matched_luad_rna_cibersort_os_n": int(len(common)),
        "paired_luad_rna_wgs_cibersort_n": int(len(paired)),
        "raw_p_lt_005_edges": int((p_raw < 0.05).sum()),
        "raw_fdr_lt_005_edges": int((fdr_raw < 0.05).sum()),
        "partial_tss_reads_p_lt_005_edges": int((p_part < 0.05).sum()),
        "partial_tss_reads_fdr_lt_005_edges": int((fdr_part < 0.05).sum()),
        "halfsplit_1000perm_sd": round(float(half_diffs_arr.std()), 2),
        "halfsplit_1000perm_p_abs_ge_27": round(float((np.abs(half_diffs_arr) >= 27).mean()), 4),
    }

    for g, ic, pfx in NAMED_PAIRS:
        i = top50_names.index(g)
        j = imm_cols.index(ic)
        col = [c for c in bact_cols if c.endswith(f"g__{g}")][0]
        yp = cib_luad.loc[paired, ic].values
        rr, pr = spearmanr(rel_r[col].values, yp)
        rw, pw = spearmanr(rel_w[col].values, yp)
        r_rw, p_rw = spearmanr(rel_r[col].values, rel_w[col].values)
        out[f"{pfx}_full_rna_rho"] = round(float(rho_raw[i, j]), 4)
        out[f"{pfx}_full_rna_fdr"] = float(f"{fdr_raw[i, j]:.3e}")
        out[f"{pfx}_partial_rho"] = round(float(rho_part[i, j]), 4)
        out[f"{pfx}_partial_fdr"] = float(f"{fdr_part[i, j]:.3e}")
        out[f"{pfx}_paired_rna_rho"] = round(float(rr), 4)
        out[f"{pfx}_paired_rna_p"] = float(f"{pr:.3e}")
        out[f"{pfx}_paired_wgs_rho"] = round(float(rw), 4)
        out[f"{pfx}_paired_wgs_p"] = float(f"{pw:.3e}")
        out[f"{pfx}_rna_vs_wgs_rho"] = round(float(r_rw), 4)
        out[f"{pfx}_rna_vs_wgs_p"] = float(f"{p_rw:.3e}")

    return out


def audit_luad_cox_survival(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit independently constructed TCGA-LUAD 297-immune-gene proxy Cox survival model (in-sample vs 5-fold OOF CV)."""
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    metrics, _ = _compute_cox_survival_internal(t)
    return metrics


def audit_beta_diversity_and_shannon(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
    _oof_map: dict[str, bool] | None = None,
) -> dict[str, Any]:
    """Audit N=491 Bray-Curtis PERMANOVA (TSS vs binary OS status) and N=490 scored OOF risk-group Shannon diversity."""
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    common = t["common"]
    luad_rna_c = t["luad_rna_c"]
    surv = t["surv"]
    rel = t["rel"]

    oof_map = _oof_map
    if oof_map is None:
        _, oof_map = _compute_cox_survival_internal(t)

    n_c = len(common)
    rng = np.random.default_rng(42)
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

    shannon_by_patient = {
        p: float(-(row[row > 0] * np.log(row[row > 0])).sum())
        for p, row in zip(common, rel.values)
    }
    scored_patients = [p for p in common if p in oof_map]
    missing_oof_patients = [p for p in common if p not in oof_map]
    if len(missing_oof_patients) != 1:
        raise AssertionError(f"Expected 1 diversity patient missing OOF risk score, found {len(missing_oof_patients)}")

    shannon_vals = np.array([shannon_by_patient[p] for p in scored_patients], dtype=float)
    risk_flags = np.array([bool(oof_map[p]) for p in scored_patients], dtype=bool)
    shannon_high_n = int(risk_flags.sum())
    shannon_low_n = int((~risk_flags).sum())
    if len(scored_patients) != 490 or shannon_high_n != 242 or shannon_low_n != 248:
        raise AssertionError(
            f"Unexpected scored Shannon group counts: scored={len(scored_patients)}, "
            f"high={shannon_high_n}, low={shannon_low_n}"
        )

    u_sh, p_sh = mannwhitneyu(shannon_vals[risk_flags], shannon_vals[~risk_flags], alternative="two-sided")

    return {
        "permanova_tss_r2": tss_bc_r2,
        "permanova_tss_p": tss_bc_p,
        "permanova_os_r2": os_bc_r2,
        "permanova_os_p": os_bc_p,
        "shannon_scored_n": int(len(scored_patients)),
        "shannon_missing_oof_n": int(len(missing_oof_patients)),
        "shannon_high_n": shannon_high_n,
        "shannon_low_n": shannon_low_n,
        "shannon_mwu_u": round(float(u_sh), 1),
        "high_risk_median_shannon": round(float(np.median(shannon_vals[risk_flags])), 4),
        "low_risk_median_shannon": round(float(np.median(shannon_vals[~risk_flags])), 4),
        "shannon_mwu_p": round(float(p_sh), 6),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    tables = _load_core_tables(data_dir)
    m_tiers = audit_decontamination_tiers(_tables=tables)
    m_cib = audit_cibersort_and_paired_wgs(_tables=tables)
    m_cox, oof_map = _compute_cox_survival_internal(tables)
    m_div = audit_beta_diversity_and_shannon(_tables=tables, _oof_map=oof_map)

    metrics: dict[str, Any] = {}
    for block in (m_tiers, m_cib, m_cox, m_div):
        metrics.update(block)

    surv_c = tables["surv"].loc[tables["common"], "OS"]
    cib_os_events = int(surv_c.sum())
    cib_n = int(m_cib["matched_luad_rna_cibersort_os_n"])
    cox_n = int(m_cox["luad_rnaseq_os_n"])
    cox_events = int(m_cox["luad_os_events"])

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "luad_rna_cibersort_os": {
                "eligible_n": cib_n,
                "evaluated_n": cib_n,
                "events": cib_os_events,
                "non_events": cib_n - cib_os_events,
                "note": "Unique TCGA-LUAD primary tumor patients joined across Poore RNA-Seq Kraken, Thorsson 2018 CIBERSORT, and Xena OS (OS.time > 0) via GDC case_uuid mapping.",
            },
            "luad_paired_rna_wgs_cibersort": {
                "eligible_n": int(m_cib["paired_luad_rna_wgs_cibersort_n"]),
                "evaluated_n": int(m_cib["paired_luad_rna_wgs_cibersort_n"]),
                "note": "TCGA-LUAD primary tumors joined across RNA-Seq, WGS DNA, and CIBERSORT via GDC case_uuid (distinct RNA/WGS aliquots; 136 of these 138 patients overlap the 491-patient RNA+CIBERSORT+OS cohort).",
            },
            "luad_rnaseq_cox_survival": {
                "eligible_n": cox_n,
                "evaluated_n": cox_n,
                "events": cox_events,
                "non_events": cox_n - cox_events,
                "note": "TCGA-LUAD primary tumor patients with UCSC Xena HiSeqV2 RNA-Seq expression and OS.time > 0 evaluated in an independently constructed 297-gene immune-prefix proxy Cox model (gene-name prefix + SD > 0.1 + top 297 variances, standardized before splitting; outcome screening and Cox fitting inside 5-fold CV; published study used CellMarker 2.0 on 478 patients).",
            },
            "luad_shannon_scored": {
                "eligible_n": cib_n,
                "evaluated_n": int(m_div["shannon_scored_n"]),
                "note": f"Explicit intersection of the {cib_n} diversity records with scored patients from the 502-patient proxy Cox model ({int(m_div['shannon_missing_oof_n'])} patient lacked expression-based risk assignment and is excluded; high_risk={int(m_div['shannon_high_n'])}, low_risk={int(m_div['shannon_low_n'])}; PERMANOVA retains N={cib_n}).",
            },
            "poore_headline_genera_tiers": {
                "eligible_n": 9,
                "evaluated_n": 9,
                "note": "9 headline bacterial genera evaluated across all 6 Poore et al. (2020) Kraken decontamination tiers.",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_splits": 5,
            "n_permutations": 1000,
            "alpha": 0.05,
            "estimator": "Spearman rank correlation + BH-FDR (1,100 pairs), approximate OLS rank-residualized partial Spearman (31 sites as 30 dummy columns + intercept + log1p bacterial reads, unadjusted correlation df before BH), proxy CoxPHFitter (pre-split prefix/SD>0.1/top-297 variance + standardization; within-fold univariate pen=0.01 + multivariate pen=0.1, 5-fold KFold CV), Bray-Curtis PERMANOVA (499 perms, TSS and binary OS status), Mann-Whitney U (N=490 scored)",
            "notes": "All random number generators seeded at 42 (KFold random_state=42, numpy default_rng(42) for 1,000 random 245-vs-245 half-split permutations and 499 PERMANOVA permutations).",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_LACHNO_M1_RNA_VS_WGS",
                "label": "Lachnoclostridium x M1 macrophages: Paired RNA-Seq vs matched WGS DNA (n=138)",
                "assumption_changed": "Evaluate the 138 matched TCGA-LUAD patients (distinct RNA/WGS aliquots) using WGS DNA Kraken relative abundance instead of RNA-Seq Kraken",
                "baseline_value": m_cib["lachnoclostridium_m1_paired_rna_rho"],
                "perturbed_value": m_cib["lachnoclostridium_m1_paired_wgs_rho"],
                "delta": round(m_cib["lachnoclostridium_m1_paired_wgs_rho"] - m_cib["lachnoclostridium_m1_paired_rna_rho"], 6),
                "baseline_metric_key": "lachnoclostridium_m1_paired_rna_rho",
                "perturbed_metric_key": "lachnoclostridium_m1_paired_wgs_rho",
                "p_value": m_cib["lachnoclostridium_m1_paired_wgs_p"],
                "p_value_metric_key": "lachnoclostridium_m1_paired_wgs_p",
                "n_evaluated": int(m_cib["paired_luad_rna_wgs_cibersort_n"]),
                "direction_preserved": False,
                "note": "Flagship RNA-Seq correlation (+0.3065, p=2.56e-4) is near zero (+0.0012, p=0.9891) in paired WGS DNA of the 138 matched patients (no direct assay-difference test performed; does not prove bacterial absence).",
            },
            {
                "check_id": "S2_CIBERSORT_EDGES_TSS_DEPTH_CONTROL",
                "label": "CIBERSORT microbe-immune edges (BH-FDR < 0.05): Raw vs approximate TSS + depth partial Spearman",
                "assumption_changed": "Rank-residualize microbial relative abundances and CIBERSORT fractions on 31 Tissue Source Sites (30 dummy columns + intercept) and log1p(total bacterial reads), then apply Spearman with approximate unadjusted df before BH across 1,100 pairs",
                "baseline_value": float(m_cib["raw_fdr_lt_005_edges"]),
                "perturbed_value": float(m_cib["partial_tss_reads_fdr_lt_005_edges"]),
                "delta": round(float(m_cib["partial_tss_reads_fdr_lt_005_edges"]) - float(m_cib["raw_fdr_lt_005_edges"]), 6),
                "baseline_metric_key": "raw_fdr_lt_005_edges",
                "perturbed_metric_key": "partial_tss_reads_fdr_lt_005_edges",
                "p_value": None,
                "n_evaluated": cib_n,
                "direction_preserved": True,
                "note": "Approximate BH-FDR < 0.05 discoveries drop from 57 to 23 (59.6% reduction) after rank-residual adjustment for 31 Tissue Source Sites (30 dummies + intercept) and log1p bacterial read depth.",
            },
            {
                "check_id": "S3_DECONTAMINATION_HEADLINE_ATTRITION",
                "label": "Headline genera retention: Raw Kraken vs Poore All-Putative-Contaminants-Removed",
                "assumption_changed": "Switch from un-decontaminated Raw Kraken matrix to Poore All-Putative-Contaminants-Removed tier",
                "baseline_value": float(m_tiers["tier_raw_headline_retained"]),
                "perturbed_value": float(m_tiers["tier_all_putative_headline_retained"]),
                "delta": round(float(m_tiers["tier_all_putative_headline_retained"]) - float(m_tiers["tier_raw_headline_retained"]), 6),
                "baseline_metric_key": "tier_raw_headline_retained",
                "perturbed_metric_key": "tier_all_putative_headline_retained",
                "p_value": None,
                "n_evaluated": 9,
                "direction_preserved": False,
                "note": "5 of 9 headline genera (Pseudomonas, Acinetobacter, Paenibacillus, Streptococcus, Escherichia) are flagged as candidate contaminants and removed by All-Putative and Plate-Center filters (9/9, 9/9, 8/9, 4/9, 4/9, 0/9 across tiers).",
            },
            {
                "check_id": "S4_COX_INSAMPLE_VS_OOF_CV",
                "label": "Independently constructed 297-immune-gene proxy Cox C-index: In-sample vs within-fold 5-fold OOF CV",
                "assumption_changed": "Perform univariate gene screening and multivariate Cox fitting inside 5-fold CV training splits (gene-name prefix/SD>0.1/top-297 variance selection and standardization occur before splitting)",
                "baseline_value": m_cox["in_sample_c_index"],
                "perturbed_value": m_cox["oof_5fold_cv_c_index"],
                "delta": round(m_cox["oof_5fold_cv_c_index"] - m_cox["in_sample_c_index"], 6),
                "baseline_metric_key": "in_sample_c_index",
                "perturbed_metric_key": "oof_5fold_cv_c_index",
                "p_value": None,
                "n_evaluated": cox_n,
                "direction_preserved": True,
                "note": "For this independently constructed proxy model (502 patients, 182 deaths), in-sample C-index (0.7853) exceeds internal 5-fold OOF CV (0.6578) by +0.1275; median-split OOF risk-group separation gives log-rank p=1.85e-7.",
            },
            {
                "check_id": "S5_PERMANOVA_TSS_VS_OS",
                "label": "Bray-Curtis beta-diversity PERMANOVA R2: Hospital TSS vs binary death status (n=491)",
                "assumption_changed": "Compare Bray-Curtis variance associated with binary overall survival status (without follow-up time adjustment) against Tissue Source Site (499 permutations)",
                "baseline_value": m_div["permanova_tss_r2"],
                "perturbed_value": m_div["permanova_os_r2"],
                "delta": round(m_div["permanova_os_r2"] - m_div["permanova_tss_r2"], 6),
                "baseline_metric_key": "permanova_tss_r2",
                "perturbed_metric_key": "permanova_os_r2",
                "p_value": m_div["permanova_os_p"],
                "p_value_metric_key": "permanova_os_p",
                "n_evaluated": cib_n,
                "direction_preserved": False,
                "note": "Hospital Tissue Source Site accounts for 12.59% of Bray-Curtis variance (p=0.002) versus 0.25% for binary death status (p=0.250, 499 permutations; observational association without causal site attribution or survival-effect exclusion).",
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
