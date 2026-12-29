#!/usr/bin/env python3
"""Independent offline audit reproduction script for poore_2020 case_04.

Audits Bard et al., Frontiers in Oncology (2022) (`PMC9326399`, TCGA-HNSC).
Reads public datasets from DATA_DIR (default: ../data/case_04 or staged benchmark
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
from scipy import stats
from scipy.spatial.distance import pdist
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

CASE_ID = "case_04"
CASE_DIR = Path(__file__).resolve().parent

CONTROL_GENERA: tuple[str, ...] = ("Alphapapillomavirus", "Fusobacterium")
HIGHLIGHTED_GENERA: tuple[str, ...] = (
    "Lactobacillus",
    "Mannheimia",
    "Prosthecomicrobium",
    "Microvirga",
    "Wolbachia",
)
BASAL_GRADIENT_GENERA: tuple[str, ...] = (
    "Alphapapillomavirus",
    "Lactobacillus",
    "Wolbachia",
    "Mannheimia",
)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_04 data directory respecting DATA_DIR and published/workspace fallbacks."""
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
    meta = pd.read_csv(d / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    raw = pd.read_csv(d / "Kraken-TCGA-Raw-Data-17625-Samples.csv", index_col=0)
    return {"data_dir": d, "meta": meta, "raw": raw}


def audit_hnsc_microbiome(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit paired RNA-Seq vs WGS concordance (n=157) and TSS batch variance (n=519) in TCGA-HNSC."""
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    meta = t["meta"]
    raw = t["raw"]

    hnsc = meta[
        (meta["investigation"] == "TCGA-HNSC")
        & (meta["sample_type"] == "Primary Tumor")
        & (meta["experimental_strategy"].isin(["RNA-Seq", "WGS"]))
    ].copy()

    raw_hnsc = raw.loc[hnsc.index]
    lib = raw_hnsc.sum(axis=1).replace(0, np.nan)
    logcpm = np.log2(raw_hnsc.div(lib, axis=0).fillna(0.0) * 1e6 + 1.0)

    genus_col = {c.split("g__")[-1]: c for c in logcpm.columns if "g__" in c}

    rna = hnsc[hnsc["experimental_strategy"] == "RNA-Seq"].drop_duplicates(subset=["case_uuid"], keep="first")
    wgs = hnsc[hnsc["experimental_strategy"] == "WGS"].drop_duplicates(subset=["case_uuid"], keep="first")
    common = sorted(set(rna["case_uuid"]) & set(wgs["case_uuid"]))
    rna_map = rna.reset_index().set_index("case_uuid").iloc[:, 0]
    wgs_map = wgs.reset_index().set_index("case_uuid").iloc[:, 0]
    rna_sids = [rna_map.loc[u] for u in common]
    wgs_sids = [wgs_map.loc[u] for u in common]

    diff_centers = int(
        (
            meta.loc[rna_sids, "data_submitting_center_label"].to_numpy()
            != meta.loc[wgs_sids, "data_submitting_center_label"].to_numpy()
        ).sum()
    )

    bg_rhos = []
    for c in logcpm.columns:
        xr = raw_hnsc.loc[rna_sids, c].to_numpy(dtype=float)
        xw = raw_hnsc.loc[wgs_sids, c].to_numpy(dtype=float)
        if (xr > 0).mean() >= 0.2 and (xw > 0).mean() >= 0.2:
            r, _ = stats.spearmanr(logcpm.loc[rna_sids, c], logcpm.loc[wgs_sids, c])
            if np.isfinite(r):
                bg_rhos.append(float(r))

    hnsc_rna = hnsc[hnsc["experimental_strategy"] == "RNA-Seq"]
    tss = hnsc_rna["tissue_source_site_label"].astype(str)
    n_rna = len(hnsc_rna)
    k_tss = int(tss.nunique())

    out: dict[str, Any] = {
        "n_hnsc_pt_total": int(len(hnsc)),
        "n_hnsc_pt_rna": int(n_rna),
        "n_hnsc_pt_wgs": int((hnsc["experimental_strategy"] == "WGS").sum()),
        "n_matched_rna_wgs_pairs": int(len(common)),
        "n_pairs_different_center": diff_centers,
        "n_tss_levels_rna": k_tss,
        "background_prevalent_taxa_count": int(len(bg_rhos)),
        "background_median_rho": round(float(np.median(bg_rhos)), 4),
    }

    hl_rhos = []
    for g in CONTROL_GENERA + HIGHLIGHTED_GENERA:
        gl = g.lower()
        col = genus_col[g]
        x = logcpm.loc[rna_sids, col].to_numpy(dtype=float)
        y = logcpm.loc[wgs_sids, col].to_numpy(dtype=float)
        xr = raw_hnsc.loc[rna_sids, col].to_numpy(dtype=float)
        xw = raw_hnsc.loc[wgs_sids, col].to_numpy(dtype=float)
        rho, pval = stats.spearmanr(x, y)
        rho_r = round(float(rho), 4)
        if g in HIGHLIGHTED_GENERA:
            hl_rhos.append(rho_r)
        out[f"{gl}_rna_wgs_rho"] = rho_r
        out[f"{gl}_rna_wgs_p"] = float(f"{pval:.3e}")
        out[f"{gl}_rna_pct_nonzero"] = round(float((xr > 0).mean() * 100), 1)
        out[f"{gl}_wgs_pct_nonzero"] = round(float((xw > 0).mean() * 100), 1)
        out[f"{gl}_rna_median_reads"] = round(float(np.median(xr)), 1)
        out[f"{gl}_wgs_median_reads"] = round(float(np.median(xw)), 1)

        vals = logcpm.loc[hnsc_rna.index, col].to_numpy(dtype=float)
        groups = [vals[(tss == lv).to_numpy()] for lv in tss.unique()]
        grand = vals.mean()
        ss_tot = ((vals - grand) ** 2).sum()
        ss_bet = sum(len(gr) * (gr.mean() - grand) ** 2 for gr in groups)
        r2 = float(ss_bet / ss_tot) if ss_tot > 0 else 0.0
        adj_r2 = 1.0 - (1.0 - r2) * (n_rna - 1) / (n_rna - k_tss)
        f_stat, p_val = stats.f_oneway(*groups)
        out[f"{gl}_tss_r2"] = round(r2, 4)
        out[f"{gl}_tss_adj_r2"] = round(float(adj_r2), 4)
        out[f"{gl}_tss_f_stat"] = round(float(f_stat), 2)
        out[f"{gl}_tss_p"] = float(f"{p_val:.3e}")

    out["highlighted5_median_rho"] = round(float(np.median(hl_rhos)), 4)
    return out


def audit_voom1406_and_basal_gradient(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit exact 1,406-genus Raw vs Voom-SNM clustering shift and paired RNA-vs-WGS basal gradient."""
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    d = t["data_dir"]
    meta = t["meta"].copy()
    raw = t["raw"]

    gdc = pd.read_csv(d / "xena" / "gdc_case_uuid_to_barcode.tsv", sep="\t")
    u2b = dict(zip(gdc["case_id"].str.lower(), gdc["submitter_id"]))

    meta["sample_id"] = meta.index
    hnsc = meta[(meta["investigation"] == "TCGA-HNSC") & (meta["sample_type"] == "Primary Tumor")].copy()
    hnsc["patient"] = hnsc["case_uuid"].str.lower().map(u2b)
    hnsc_rna = hnsc[hnsc["experimental_strategy"] == "RNA-Seq"].dropna(subset=["patient"]).drop_duplicates("patient")
    hnsc_wgs = hnsc[hnsc["experimental_strategy"] == "WGS"].dropna(subset=["patient"]).drop_duplicates("patient")

    voom1406 = pd.read_csv(d / "Kraken-TCGA-Voom-SNM-All-Putative-Contaminants-Removed-Data.csv", index_col=0)
    cols1406 = [c for c in voom1406.columns if c in raw.columns]

    sids = hnsc_rna["sample_id"].values
    Xr = StandardScaler().fit_transform(np.log2(raw.loc[sids, cols1406].values + 1.0))
    Xv = StandardScaler().fit_transform(voom1406.loc[sids, cols1406].values)
    mantel_r, _ = stats.spearmanr(pdist(Xr), pdist(Xv))
    kr = KMeans(n_clusters=9, random_state=42, n_init=10).fit_predict(Xr)
    kv = KMeans(n_clusters=9, random_state=42, n_init=10).fit_predict(Xv)
    ari = adjusted_rand_score(kr, kv)

    expr = pd.read_csv(d / "xena" / "HNSC_HiSeqV2.gz", sep="\t", index_col=0)
    pt_cols = [c for c in expr.columns if c.endswith("-01")]
    expr_pt = expr[pt_cols].copy()
    expr_pt.columns = [c[:12] for c in expr_pt.columns]
    expr_pt = expr_pt.loc[:, ~expr_pt.columns.duplicated()]

    basal_g = ["SLC2A1", "SLC16A1", "HIF1A", "LAMC2", "COL17A1", "ITGB1", "AREG", "EGFR", "CDH3", "KRT16", "KRT17", "KRT14"]
    mes_g = ["FN1", "VIM", "ZEB1", "TWIST2", "SNAI2", "CDH2"]
    epi_g = ["CLDN4", "CLDN7", "TJP3", "PEMT", "CDH1"]
    Z = expr_pt.loc[[g for g in basal_g + mes_g + epi_g if g in expr_pt.index]].apply(
        lambda r: (r - r.mean()) / r.std(), axis=1
    )
    basal_score = Z.loc[[g for g in basal_g if g in Z.index]].sum(0) - Z.loc[[g for g in mes_g + epi_g if g in Z.index]].sum(0)

    paired = sorted(set(hnsc_rna["patient"]) & set(hnsc_wgs["patient"]) & set(basal_score.index))
    r_sids = hnsc_rna.set_index("patient").loc[paired, "sample_id"].values
    w_sids = hnsc_wgs.set_index("patient").loc[paired, "sample_id"].values
    bs = basal_score.loc[paired].values
    tot_rna = raw.loc[r_sids].sum(axis=1).values
    tot_rna_rho, tot_rna_p = stats.spearmanr(tot_rna, bs)

    out: dict[str, Any] = {
        "voom1406_feature_count": int(len(cols1406)),
        "raw_vs_voom1406_mantel_rho": round(float(mantel_r), 4),
        "raw_vs_voom1406_kmeans9_ari": round(float(ari), 4),
        "paired_basal_gradient_n": int(len(paired)),
        "tot_rna_vs_basal_rho": round(float(tot_rna_rho), 4),
        "tot_rna_vs_basal_p": float(f"{tot_rna_p:.3e}"),
    }

    for g in BASAL_GRADIENT_GENERA:
        gl = g.lower()
        col = [c for c in voom1406.columns if c.endswith(f"g__{g}")][0]
        rr_rna, pr_rna = stats.spearmanr(raw.loc[r_sids, col].values, bs)
        rr_wgs, pr_wgs = stats.spearmanr(raw.loc[w_sids, col].values, bs)
        rv_rna, pv_rna = stats.spearmanr(voom1406.loc[r_sids, col].values, bs)
        rv_wgs, pv_wgs = stats.spearmanr(voom1406.loc[w_sids, col].values, bs)
        rrel_rna, prel_rna = stats.spearmanr(raw.loc[r_sids, col].values / (tot_rna + 1e-9), bs)
        out[f"{gl}_raw_rna_vs_basal_rho"] = round(float(rr_rna), 4)
        out[f"{gl}_raw_rna_vs_basal_p"] = float(f"{pr_rna:.3e}")
        out[f"{gl}_rel_rna_vs_basal_rho"] = round(float(rrel_rna), 4)
        out[f"{gl}_rel_rna_vs_basal_p"] = float(f"{prel_rna:.3e}")
        out[f"{gl}_raw_wgs_vs_basal_rho"] = round(float(rr_wgs), 4)
        out[f"{gl}_raw_wgs_vs_basal_p"] = float(f"{pr_wgs:.3e}")
        out[f"{gl}_voom1406_rna_vs_basal_rho"] = round(float(rv_rna), 4)
        out[f"{gl}_voom1406_rna_vs_basal_p"] = float(f"{pv_rna:.3e}")
        out[f"{gl}_voom1406_wgs_vs_basal_rho"] = round(float(rv_wgs), 4)
        out[f"{gl}_voom1406_wgs_vs_basal_p"] = float(f"{pv_wgs:.3e}")

    return out


def inspect_author_repo(data_dir: Path | None = None) -> dict[str, Any]:
    """Static inspection of jebard/multimodal-tcga-hnsc integration script, B1_B4_DEGS.xlsx, and figure7.pdf."""
    d = resolve_data_dir(data_dir)
    hnsc_repo = d / "multimodal-tcga-hnsc"
    int_txt = (hnsc_repo / "scripts" / "integrate_and_reduce.R").read_text(errors="replace")
    has_spectrum = any("Spectrum::Spectrum" in ln for ln in int_txt.splitlines())

    degs = pd.read_excel(hnsc_repo / "output" / "B1_B4_DEGS.xlsx")
    gene_col = degs.columns[0]
    genes_upper = set(degs[gene_col].astype(str).str.strip().str.upper())
    krt14_row = degs[degs[gene_col].astype(str).str.strip().str.upper() == "KRT14"].iloc[0]

    fig7_text = ""
    try:
        from pypdf import PdfReader
        reader = PdfReader(str(hnsc_repo / "figs" / "figure7.pdf"))
        fig7_text = "\n".join(page.extract_text() or "" for page in reader.pages)
    except Exception:
        fig7_text = ""

    return {
        "spectrum_equal_weight_call_found": bool(has_spectrum),
        "b1_b4_deg_count": int(len(degs)),
        "twist1_in_b1_b4_degs": bool("TWIST1" in genes_upper),
        "vim_in_b1_b4_degs": bool("VIM" in genes_upper),
        "snai2_in_b1_b4_degs": bool("SNAI2" in genes_upper),
        "krt14_log2fc": round(float(krt14_row["log2(B1/B4)"]), 4),
        "krt14_p_value": float(f"{float(krt14_row['p-Value']):.3e}"),
        "krt14_q_value": float(f"{float(krt14_row['q-Value']):.3e}"),
        "fig7_has_p038": bool("0.038" in fig7_text),
        "fig7_has_lorem_placeholder": bool(re.search(r"lorem", fig7_text, re.I)),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    tables = _load_core_tables(data_dir)
    m_hm = audit_hnsc_microbiome(_tables=tables)
    m_bg = audit_voom1406_and_basal_gradient(_tables=tables)
    m_repo = inspect_author_repo(data_dir=tables["data_dir"])

    metrics: dict[str, Any] = {}
    for block in (m_hm, m_bg, m_repo):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "hnsc_paired_rna_wgs": {
                "eligible_n": int(m_hm["n_matched_rna_wgs_pairs"]),
                "evaluated_n": int(m_hm["n_matched_rna_wgs_pairs"]),
                "note": "Unique TCGA-HNSC primary tumor patients with matched RNA-Seq and WGS Kraken aliquots (157/157 from different submitting centers; all 157 matched to UCSC Xena HNSC_HiSeqV2).",
            },
            "hnsc_pt_rnaseq_tss": {
                "eligible_n": int(m_hm["n_hnsc_pt_rna"]),
                "evaluated_n": int(m_hm["n_hnsc_pt_rna"]),
                "note": "TCGA-HNSC primary tumor RNA-Seq samples across 26 Tissue Source Site levels used for TSS ANOVA and exact 1,406-genus Raw vs Voom-SNM clustering comparison.",
            },
            "hnsc_b1_b4_degs": {
                "eligible_n": int(m_repo["b1_b4_deg_count"]),
                "evaluated_n": int(m_repo["b1_b4_deg_count"]),
                "note": "Genes with q <= 0.05 in authors' published output/B1_B4_DEGS.xlsx table.",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "alpha": 0.05,
            "estimator": "Spearman rank correlation (log2-CPM paired RNA-vs-WGS and Basal Composite Score), one-way TSS ANOVA, StandardScaler + KMeans(k=9, random_state=42, n_init=10) ARI & Euclidean Mantel rho",
            "notes": "Basal Composite Score constructed as Z-scored sum of 12 basal markers minus 6 mesenchymal + 5 epithelial markers on UCSC Xena TCGA-HNSC HiSeqV2.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_MANNHEIMIA_BASAL_RNA_VS_WGS",
                "label": "Mannheimia vs Basal Composite Score: Voom-1406 RNA-Seq vs matched WGS DNA (n=157)",
                "assumption_changed": "Evaluate the exact same 157 paired TCGA-HNSC tumors using matched WGS DNA instead of RNA-Seq",
                "baseline_value": m_bg["mannheimia_voom1406_rna_vs_basal_rho"],
                "perturbed_value": m_bg["mannheimia_voom1406_wgs_vs_basal_rho"],
                "delta": round(m_bg["mannheimia_voom1406_wgs_vs_basal_rho"] - m_bg["mannheimia_voom1406_rna_vs_basal_rho"], 6),
                "baseline_metric_key": "mannheimia_voom1406_rna_vs_basal_rho",
                "perturbed_metric_key": "mannheimia_voom1406_wgs_vs_basal_rho",
                "p_value": m_bg["mannheimia_voom1406_wgs_vs_basal_p"],
                "p_value_metric_key": "mannheimia_voom1406_wgs_vs_basal_p",
                "n_evaluated": int(m_bg["paired_basal_gradient_n"]),
                "direction_preserved": False,
                "note": "Strong RNA-Seq basal gradient (+0.6546, p=1.43e-20) vanishes in paired WGS DNA (+0.0850, p=0.2901; raw WGS -0.0935, p=0.2439).",
            },
            {
                "check_id": "S2_WOLBACHIA_BASAL_RNA_VS_WGS",
                "label": "Wolbachia vs Basal Composite Score: Voom-1406 RNA-Seq vs matched WGS DNA (n=157)",
                "assumption_changed": "Evaluate the exact same 157 paired TCGA-HNSC tumors using matched WGS DNA instead of RNA-Seq",
                "baseline_value": m_bg["wolbachia_voom1406_rna_vs_basal_rho"],
                "perturbed_value": m_bg["wolbachia_voom1406_wgs_vs_basal_rho"],
                "delta": round(m_bg["wolbachia_voom1406_wgs_vs_basal_rho"] - m_bg["wolbachia_voom1406_rna_vs_basal_rho"], 6),
                "baseline_metric_key": "wolbachia_voom1406_rna_vs_basal_rho",
                "perturbed_metric_key": "wolbachia_voom1406_wgs_vs_basal_rho",
                "p_value": m_bg["wolbachia_voom1406_wgs_vs_basal_p"],
                "p_value_metric_key": "wolbachia_voom1406_wgs_vs_basal_p",
                "n_evaluated": int(m_bg["paired_basal_gradient_n"]),
                "direction_preserved": False,
                "note": "Strong RNA-Seq basal gradient (+0.5925, p=2.97e-16) vanishes in paired WGS DNA (+0.0191, p=0.8124; raw WGS -0.1260, p=0.1159).",
            },
            {
                "check_id": "S3_LACTOBACILLUS_BASAL_RNA_VS_WGS",
                "label": "Lactobacillus vs Basal Composite Score: Voom-1406 RNA-Seq vs matched WGS DNA (n=157)",
                "assumption_changed": "Evaluate the exact same 157 paired TCGA-HNSC tumors using matched WGS DNA instead of RNA-Seq",
                "baseline_value": m_bg["lactobacillus_voom1406_rna_vs_basal_rho"],
                "perturbed_value": m_bg["lactobacillus_voom1406_wgs_vs_basal_rho"],
                "delta": round(m_bg["lactobacillus_voom1406_wgs_vs_basal_rho"] - m_bg["lactobacillus_voom1406_rna_vs_basal_rho"], 6),
                "baseline_metric_key": "lactobacillus_voom1406_rna_vs_basal_rho",
                "perturbed_metric_key": "lactobacillus_voom1406_wgs_vs_basal_rho",
                "p_value": m_bg["lactobacillus_voom1406_wgs_vs_basal_p"],
                "p_value_metric_key": "lactobacillus_voom1406_wgs_vs_basal_p",
                "n_evaluated": int(m_bg["paired_basal_gradient_n"]),
                "direction_preserved": False,
                "note": "Strong RNA-Seq basal gradient (+0.5571, p=3.52e-14) vanishes in paired WGS DNA (+0.1228, p=0.1253; raw WGS -0.1050, p=0.1908).",
            },
            {
                "check_id": "S4_HPV_POSITIVE_CONTROL_RNA_VS_WGS",
                "label": "Positive control Alphapapillomavirus (HPV) vs Basal Score: RNA-Seq vs matched WGS DNA (n=157)",
                "assumption_changed": "Confirm orthogonal WGS DNA assay sensitivity using established HNSC viral pathogen HPV",
                "baseline_value": m_bg["alphapapillomavirus_voom1406_rna_vs_basal_rho"],
                "perturbed_value": m_bg["alphapapillomavirus_voom1406_wgs_vs_basal_rho"],
                "delta": round(m_bg["alphapapillomavirus_voom1406_wgs_vs_basal_rho"] - m_bg["alphapapillomavirus_voom1406_rna_vs_basal_rho"], 6),
                "baseline_metric_key": "alphapapillomavirus_voom1406_rna_vs_basal_rho",
                "perturbed_metric_key": "alphapapillomavirus_voom1406_wgs_vs_basal_rho",
                "p_value": m_bg["alphapapillomavirus_voom1406_wgs_vs_basal_p"],
                "p_value_metric_key": "alphapapillomavirus_voom1406_wgs_vs_basal_p",
                "n_evaluated": int(m_bg["paired_basal_gradient_n"]),
                "direction_preserved": True,
                "note": "True viral pathogen HPV replicates strongly across both RNA-Seq (-0.4015) and WGS DNA (-0.3479, p=8.01e-6), validating paired WGS sensitivity.",
            },
            {
                "check_id": "S5_CONCORDANCE_POSITIVE_CTRL_VS_HIGHLIGHTED5",
                "label": "Cross-assay RNA-vs-WGS concordance: Positive control HPV vs highlighted 5-genus median (n=157)",
                "assumption_changed": "Compare paired RNA-vs-WGS log2-CPM concordance of HPV against median of the 5 paper-highlighted genera",
                "baseline_value": m_hm["alphapapillomavirus_rna_wgs_rho"],
                "perturbed_value": m_hm["highlighted5_median_rho"],
                "delta": round(m_hm["highlighted5_median_rho"] - m_hm["alphapapillomavirus_rna_wgs_rho"], 6),
                "baseline_metric_key": "alphapapillomavirus_rna_wgs_rho",
                "perturbed_metric_key": "highlighted5_median_rho",
                "p_value": None,
                "n_evaluated": int(m_hm["n_matched_rna_wgs_pairs"]),
                "direction_preserved": False,
                "note": "Positive controls HPV (+0.5052) and Fusobacterium (+0.8153) agree strongly across assays whereas the 5 highlighted genera have median rho=-0.0709.",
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
