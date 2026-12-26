#!/usr/bin/env python3
"""Independent verification script for PMC9326399 (10.3389/fonc.2022.892207).

1. Cross-assay (RNA-Seq vs. WGS, n=157 matched same-tumor TCGA-HNSC pairs) concordance,
   prevalence, median read counts, and submitting-center discordance for positive controls,
   paper-highlighted genera, and the prevalent background.
2. Genus-level Tissue Source Site (TSS) batch variance in TCGA-HNSC RNA-Seq (n=519).
3. Direct audit of the authors' public GitHub repo (jebard/multimodal-tcga-hnsc).
"""
from __future__ import annotations

import json
import re
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

REPO = Path(__file__).resolve().parent.parent.parent
DATA = Path(os.environ.get("DATA_DIR", str(Path(__file__).resolve().parent.parent / "data" / "case_04")))
HNSC_REPO = DATA / "multimodal-tcga-hnsc"
OUT_DIR = Path(__file__).resolve().parent


def audit_hnsc_microbiome() -> dict:
    meta = pd.read_csv(DATA / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    hnsc = meta[
        (meta["investigation"] == "TCGA-HNSC")
        & (meta["sample_type"] == "Primary Tumor")
        & (meta["experimental_strategy"].isin(["RNA-Seq", "WGS"]))
    ].copy()

    raw = pd.read_csv(DATA / "Kraken-TCGA-Raw-Data-17625-Samples.csv", index_col=0)
    raw_hnsc = raw.loc[hnsc.index]
    lib = raw_hnsc.sum(axis=1).replace(0, np.nan)
    logcpm = np.log2(raw_hnsc.div(lib, axis=0).fillna(0.0) * 1e6 + 1.0)

    genus_col = {}
    for c in logcpm.columns:
        if "g__" in c:
            genus_col[c.split("g__")[-1]] = c

    rna = hnsc[hnsc["experimental_strategy"] == "RNA-Seq"].drop_duplicates(subset=["case_uuid"], keep="first")
    wgs = hnsc[hnsc["experimental_strategy"] == "WGS"].drop_duplicates(subset=["case_uuid"], keep="first")
    common = sorted(set(rna["case_uuid"]) & set(wgs["case_uuid"]))
    rna_map = rna.reset_index().set_index("case_uuid").iloc[:, 0]
    wgs_map = wgs.reset_index().set_index("case_uuid").iloc[:, 0]
    rna_sids = [rna_map.loc[u] for u in common]
    wgs_sids = [wgs_map.loc[u] for u in common]

    # Check how many matched pairs came from different sequencing centers
    diff_centers = int(
        (meta.loc[rna_sids, "data_submitting_center_label"].to_numpy()
         != meta.loc[wgs_sids, "data_submitting_center_label"].to_numpy()).sum()
    )

    # Prevalent background (>=20% non-zero in both assays)
    bg_rhos = []
    for c in logcpm.columns:
        xr = raw_hnsc.loc[rna_sids, c].to_numpy(dtype=float)
        xw = raw_hnsc.loc[wgs_sids, c].to_numpy(dtype=float)
        if (xr > 0).mean() >= 0.2 and (xw > 0).mean() >= 0.2:
            r, _ = stats.spearmanr(logcpm.loc[rna_sids, c], logcpm.loc[wgs_sids, c])
            if np.isfinite(r):
                bg_rhos.append(float(r))

    controls = ["Alphapapillomavirus", "Fusobacterium"]
    highlighted = ["Lactobacillus", "Mannheimia", "Prosthecomicrobium", "Microvirga", "Wolbachia"]

    cross_assay = {}
    for g in controls + highlighted:
        col = genus_col.get(g)
        if col is None:
            cross_assay[g] = {"present_in_raw": False}
            continue
        x = logcpm.loc[rna_sids, col].to_numpy(dtype=float)
        y = logcpm.loc[wgs_sids, col].to_numpy(dtype=float)
        xr = raw_hnsc.loc[rna_sids, col].to_numpy(dtype=float)
        xw = raw_hnsc.loc[wgs_sids, col].to_numpy(dtype=float)
        rho, pval = stats.spearmanr(x, y)
        cross_assay[g] = {
            "spearman_rho": round(float(rho), 4),
            "p_value": float(f"{pval:.3e}"),
            "rna_pct_nonzero": round(float((xr > 0).mean() * 100), 1),
            "wgs_pct_nonzero": round(float((xw > 0).mean() * 100), 1),
            "rna_median_reads": round(float(np.median(xr)), 1),
            "wgs_median_reads": round(float(np.median(xw)), 1),
        }

    hnsc_rna = hnsc[hnsc["experimental_strategy"] == "RNA-Seq"]
    tss = hnsc_rna["tissue_source_site_label"].astype(str)
    n_rna = len(hnsc_rna)
    k_tss = tss.nunique()
    tss_stats = {}
    for g in controls + highlighted:
        col = genus_col.get(g)
        if col is None:
            continue
        vals = logcpm.loc[hnsc_rna.index, col].to_numpy(dtype=float)
        groups = [vals[(tss == lv).to_numpy()] for lv in tss.unique()]
        grand = vals.mean()
        ss_tot = ((vals - grand) ** 2).sum()
        ss_bet = sum(len(gr) * (gr.mean() - grand) ** 2 for gr in groups)
        r2 = float(ss_bet / ss_tot) if ss_tot > 0 else 0.0
        adj_r2 = 1.0 - (1.0 - r2) * (n_rna - 1) / (n_rna - k_tss)
        f_stat, p_val = stats.f_oneway(*groups)
        tss_stats[g] = {
            "r2": round(r2, 4),
            "adj_r2": round(float(adj_r2), 4),
            "f_stat": round(float(f_stat), 2),
            "p_value": float(f"{p_val:.3e}"),
        }

    hl_rhos = [cross_assay[g]["spearman_rho"] for g in highlighted if "spearman_rho" in cross_assay[g]]
    return {
        "n_hnsc_pt_total": int(len(hnsc)),
        "n_hnsc_pt_rna": int(n_rna),
        "n_hnsc_pt_wgs": int((hnsc["experimental_strategy"] == "WGS").sum()),
        "n_matched_rna_wgs_pairs": int(len(common)),
        "n_pairs_different_center": diff_centers,
        "n_tss_levels_rna": int(k_tss),
        "background_prevalent_taxa_count": len(bg_rhos),
        "background_median_rho": round(float(np.median(bg_rhos)), 4),
        "cross_assay_concordance": cross_assay,
        "highlighted5_median_rho": round(float(np.median(hl_rhos)), 4),
        "tss_batch_variance_rna": tss_stats,
    }


def audit_author_repo() -> dict:
    int_txt = (HNSC_REPO / "scripts" / "integrate_and_reduce.R").read_text(errors="replace")
    spec_lines = [
        (i, ln.strip())
        for i, ln in enumerate(int_txt.splitlines(), 1)
        if "Spectrum::Spectrum" in ln
    ]
    degs = pd.read_excel(HNSC_REPO / "output" / "B1_B4_DEGS.xlsx")
    gene_col = degs.columns[0]
    genes_upper = set(degs[gene_col].astype(str).str.strip().str.upper())
    krt14_rows = degs[degs[gene_col].astype(str).str.strip().str.upper() == "KRT14"]
    krt14_info = krt14_rows.iloc[0].to_dict() if len(krt14_rows) else None

    fig7_text = ""
    try:
        from pypdf import PdfReader
        reader = PdfReader(str(HNSC_REPO / "figs" / "figure7.pdf"))
        fig7_text = "\n".join(page.extract_text() or "" for page in reader.pages)
    except Exception as exc:
        fig7_text = f"ERROR: {exc}"

    return {
        "spectrum_integration_lines": spec_lines,
        "b1_b4_deg_count": int(len(degs)),
        "twist1_in_b1_b4_degs": "TWIST1" in genes_upper,
        "vim_in_b1_b4_degs": "VIM" in genes_upper,
        "snai2_in_b1_b4_degs": "SNAI2" in genes_upper,
        "krt14_row": {str(k): (None if pd.isna(v) else v) for k, v in krt14_info.items()} if krt14_info else None,
        "fig7_has_p038": "0.038" in fig7_text,
        "fig7_has_lorem_placeholder": bool(re.search(r"lorem", fig7_text, re.I)),
    }


def audit_voom1406_and_basal_gradient() -> dict:
    from scipy.spatial.distance import pdist
    from sklearn.cluster import KMeans
    from sklearn.metrics import adjusted_rand_score
    from sklearn.preprocessing import StandardScaler

    gdc = pd.read_csv(DATA / "xena" / "gdc_case_uuid_to_barcode.tsv", sep="\t")
    u2b = dict(zip(gdc["case_id"].str.lower(), gdc["submitter_id"]))

    meta = pd.read_csv(DATA / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    meta["sample_id"] = meta.index
    hnsc = meta[(meta["investigation"] == "TCGA-HNSC") & (meta["sample_type"] == "Primary Tumor")].copy()
    hnsc["patient"] = hnsc["case_uuid"].str.lower().map(u2b)
    hnsc_rna = hnsc[hnsc["experimental_strategy"] == "RNA-Seq"].dropna(subset=["patient"]).drop_duplicates("patient")
    hnsc_wgs = hnsc[hnsc["experimental_strategy"] == "WGS"].dropna(subset=["patient"]).drop_duplicates("patient")

    raw = pd.read_csv(DATA / "Kraken-TCGA-Raw-Data-17625-Samples.csv", index_col=0)
    voom1406 = pd.read_csv(DATA / "Kraken-TCGA-Voom-SNM-All-Putative-Contaminants-Removed-Data.csv", index_col=0)
    cols1406 = [c for c in voom1406.columns if c in raw.columns]

    sids = hnsc_rna["sample_id"].values
    Xr = StandardScaler().fit_transform(np.log2(raw.loc[sids, cols1406].values + 1.0))
    Xv = StandardScaler().fit_transform(voom1406.loc[sids, cols1406].values)
    mantel_r, _ = stats.spearmanr(pdist(Xr), pdist(Xv))
    kr = KMeans(n_clusters=9, random_state=42, n_init=10).fit_predict(Xr)
    kv = KMeans(n_clusters=9, random_state=42, n_init=10).fit_predict(Xv)
    ari = adjusted_rand_score(kr, kv)

    # Real HNSC Basal Composite Score (paper.md line 28) on UCSC Xena HNSC_HiSeqV2.gz
    expr = pd.read_csv(DATA / "xena" / "HNSC_HiSeqV2.gz", sep="\t", index_col=0)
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

    basal_grad = {}
    for g in ["Alphapapillomavirus", "Lactobacillus", "Wolbachia", "Mannheimia"]:
        matches = [c for c in voom1406.columns if c.endswith(f"g__{g}")]
        if not matches:
            continue
        col = matches[0]
        rr_rna, pr_rna = stats.spearmanr(raw.loc[r_sids, col].values, bs)
        rr_wgs, pr_wgs = stats.spearmanr(raw.loc[w_sids, col].values, bs)
        rv_rna, pv_rna = stats.spearmanr(voom1406.loc[r_sids, col].values, bs)
        rv_wgs, pv_wgs = stats.spearmanr(voom1406.loc[w_sids, col].values, bs)
        rrel_rna, prel_rna = stats.spearmanr(raw.loc[r_sids, col].values / (tot_rna + 1e-9), bs)
        basal_grad[g] = {
            "raw_rna_vs_basal_rho": round(float(rr_rna), 4),
            "raw_rna_vs_basal_p": float(f"{pr_rna:.3e}"),
            "rel_rna_vs_basal_rho": round(float(rrel_rna), 4),
            "rel_rna_vs_basal_p": float(f"{prel_rna:.3e}"),
            "raw_wgs_vs_basal_rho": round(float(rr_wgs), 4),
            "raw_wgs_vs_basal_p": float(f"{pr_wgs:.3e}"),
            "voom1406_rna_vs_basal_rho": round(float(rv_rna), 4),
            "voom1406_rna_vs_basal_p": float(f"{pv_rna:.3e}"),
            "voom1406_wgs_vs_basal_rho": round(float(rv_wgs), 4),
            "voom1406_wgs_vs_basal_p": float(f"{pv_wgs:.3e}"),
        }

    return {
        "voom1406_feature_count": int(len(cols1406)),
        "raw_vs_voom1406_mantel_rho": round(float(mantel_r), 4),
        "raw_vs_voom1406_kmeans9_ari": round(float(ari), 4),
        "paired_basal_gradient_n": int(len(paired)),
        "tot_rna_vs_basal_rho": round(float(tot_rna_rho), 4),
        "tot_rna_vs_basal_p": float(f"{tot_rna_p:.3e}"),
        "basal_gradient_paired_rna_vs_wgs": basal_grad,
    }


def main() -> None:
    res = {
        "hnsc_microbiome_audit": audit_hnsc_microbiome(),
        "voom1406_and_basal_gradient_audit": audit_voom1406_and_basal_gradient(),
        "author_repo_audit": audit_author_repo(),
    }
    (OUT_DIR / "audit_metrics.json").write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
