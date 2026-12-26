#!/usr/bin/env python3
"""Generate 300-DPI tiered audit figures for Case 03 (Microbial Cell 2024, TCGA-LUAD)."""
from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

CASE_DIR = Path(__file__).resolve().parent
METRICS_PATH = CASE_DIR / "audit_metrics.json"
FIGURES_DIR = CASE_DIR / "figures"


def _apply_style() -> None:
    plt.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.alpha": 0.25,
            "grid.linestyle": "--",
            "font.size": 9.8,
            "axes.titlesize": 10.2,
            "axes.labelsize": 9.4,
            "xtick.labelsize": 8.8,
            "ytick.labelsize": 8.8,
        }
    )


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): Flagship RNA-Seq microbe-immune links vanish in paired DNA."""
    _apply_style()
    pairs = metrics["real_cibersort_network"]["named_pairs"][:3]
    fig, ax = plt.subplots(figsize=(8.0, 3.2), constrained_layout=True)

    labels = [f"{p['genus']}\nvs. M1 Macrophages" for p in pairs]
    rna_r = [p["paired_rna_rho"] for p in pairs]
    wgs_r = [p["paired_wgs_rho"] for p in pairs]
    y = np.arange(len(labels))[::-1]
    h = 0.34
    ax.barh(y + h / 2, rna_r, height=h, color="#0f766e", label="RNA Sequencing (same 138 tumors)")
    ax.barh(y - h / 2, wgs_r, height=h, color="#b91c1c", label="DNA Sequencing (same 138 tumors)")
    ax.axvline(0, color="#334155", linewidth=0.8)
    for yi, vr, vw in zip(y, rna_r, wgs_r):
        ax.text(vr + 0.010, yi + h / 2, f"+{vr:.3f}", va="center", fontsize=8.8, fontweight="bold", color="#115e59")
        ax.text(vw + 0.010, yi - h / 2, f"+{vw:.3f}", va="center", fontsize=8.8, fontweight="bold", color="#7f1d1d")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.8)
    ax.set_xlim(0, 0.40)
    ax.set_xlabel("Correlation Between Microbe Abundance & M1 Macrophages (n=138 Paired Lung Tumors)")
    ax.legend(frameon=False, loc="lower right", fontsize=8.5)
    return fig


def plot_layer2_tiers_and_paired_wgs(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Decontamination attrition & all 5 paired RNA-vs-WGS links."""
    _apply_style()
    tiers = metrics["decontamination_tiers"]
    pairs = metrics["real_cibersort_network"]["named_pairs"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.9), constrained_layout=True)

    t_labels = [t["tier"].replace("-Contaminants-Removed", "\nContam. Rem.").replace("-Filtering", "\nFiltering") for t in tiers]
    t_vals = [t["headline_retained_count"] for t in tiers]
    t_cols = ["#64748b" if v >= 8 else ("#d97706" if v > 0 else "#b91c1c") for v in t_vals]
    y_t = np.arange(len(t_labels))[::-1]
    ax1.barh(y_t, t_vals, color=t_cols, height=0.58)
    for y, v in zip(y_t, t_vals):
        ax1.text(v + 0.22, y, f"{v}/9", va="center", fontweight="bold", fontsize=8.6, color="#0f172a")
    ax1.set_yticks(y_t)
    ax1.set_yticklabels(t_labels, fontsize=8.2)
    ax1.set_xlim(0, 11.0)
    ax1.set_xlabel("Headline Genera Retained (of 9)")
    ax1.set_title("A. Decontamination Attrition", fontweight="bold", pad=8)

    p_labels = [f"{p['genus']}\n× {p['immune_cell'].replace('Macrophages.M1', 'M1').replace('T.cells.regulatory..Tregs.', 'Tregs')}" for p in pairs]
    rna_r = [p["paired_rna_rho"] for p in pairs]
    wgs_r = [p["paired_wgs_rho"] for p in pairs]
    y_p = np.arange(len(p_labels))[::-1]
    h = 0.34
    ax2.barh(y_p + h / 2, rna_r, height=h, color="#0f766e", label="RNA-Seq (n=138)")
    ax2.barh(y_p - h / 2, wgs_r, height=h, color="#b91c1c", label="WGS DNA (n=138)")
    ax2.axvline(0, color="#334155", linewidth=0.8)
    for y, vr, vw in zip(y_p, rna_r, wgs_r):
        ax2.text(vr + (0.012 if vr >= 0 else -0.012), y + h / 2, f"{vr:+.2f}", va="center", ha="left" if vr >= 0 else "right", fontsize=7.8, fontweight="bold", color="#115e59")
        ax2.text(vw + (0.012 if vw >= 0 else -0.012), y - h / 2, f"{vw:+.2f}", va="center", ha="left" if vw >= 0 else "right", fontsize=7.8, fontweight="bold", color="#7f1d1d")
    ax2.set_yticks(y_p)
    ax2.set_yticklabels(p_labels, fontsize=8.2)
    ax2.set_xlim(-0.28, 0.42)
    ax2.set_xlabel("Spearman ρ (Paired Tumors)")
    ax2.set_title("B. RNA-Seq vs. Paired WGS", fontweight="bold", pad=8)
    ax2.legend(frameon=False, loc="lower right", fontsize=8.0)
    return fig


def plot_layer3_permanova_and_cox(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 3 (Technical): Bray-Curtis PERMANOVA & In-Sample vs. OOF Cox C-Index."""
    _apply_style()
    perm = metrics["bray_curtis_permanova_n491"]
    cox = metrics["real_tcga_luad_cox_survival"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.5), constrained_layout=True)

    ax1.bar(["Tissue Source Site\n(p = 0.002)", "Overall Survival\n(p = 0.258)"], [perm["tss_r2"], perm["os_r2"]], color=["#b91c1c", "#64748b"], width=0.45)
    for idx, v in enumerate([perm["tss_r2"], perm["os_r2"]]):
        ax1.text(idx, v + 0.004, f"R² = {v:.4f}", ha="center", va="bottom", fontweight="bold", fontsize=8.8)
    ax1.set_ylim(0, 0.16)
    ax1.set_ylabel("Bray-Curtis PERMANOVA R² (n=491)")
    ax1.set_title("A. Beta Diversity: Batch vs. OS", fontweight="bold", pad=8)

    ax2.bar(["In-Sample Cox\n(Optimistic)", "5-Fold OOF CV\n(Leak-Free)"], [cox["in_sample_c_index"], cox["oof_5fold_cv_c_index"]], color=["#94a3b8", "#0f766e"], width=0.45)
    ax2.axhline(0.5, color="#475569", linestyle=":", linewidth=1.0)
    for idx, v in enumerate([cox["in_sample_c_index"], cox["oof_5fold_cv_c_index"]]):
        ax2.text(idx, v + 0.018, f"C = {v:.3f}", ha="center", va="bottom", fontweight="bold", fontsize=8.8)
    ax2.set_ylim(0, 0.94)
    ax2.set_ylabel("Concordance Index (C-index)")
    ax2.set_title("B. Host Immune-Gene Cox Model", fontweight="bold", pad=8)
    return fig


def table_summary(metrics: dict[str, Any]) -> pd.DataFrame:
    net = metrics["real_cibersort_network"]
    cox = metrics["real_tcga_luad_cox_survival"]
    sh = metrics["risk_group_shannon_diversity"]
    return pd.DataFrame(
        [
            {"Metric": "CIBERSORT Edges (FDR < 0.05) Raw vs Partial (TSS+Reads)", "Value": f"{net['raw_fdr_lt_005_edges']} -> {net['partial_tss_reads_fdr_lt_005_edges']}"},
            {"Metric": "Risk-Group Shannon Diversity MWU p-value", "Value": f"{sh['mwu_p']:.4f} (High {sh['high_risk_median_shannon']:.3f} vs Low {sh['low_risk_median_shannon']:.3f})"},
            {"Metric": "OOF 5-Fold Cox Log-Rank p-value", "Value": f"{cox['oof_5fold_cv_logrank_p']:.2e} (vs in-sample {cox['in_sample_logrank_p']:.2e})"},
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: RNA-Seq Microbe–Immune Links Vanish in DNA",
        "caption": "Across 138 lung tumors sequenced by both RNA and DNA, the study's flagship Lachnoclostridium–M1 macrophage link (+0.307 in RNA) drops to +0.001 in paired DNA from the exact same tumors.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_tiers_and_paired_wgs.png",
        "title": "Figure 2 · Decontamination Attrition & Paired RNA-vs-WGS Correlation Check",
        "caption": "All 9/9 headline genera are removed under Poore's Most-Stringent filter (only 4/9 survive All-Putative), and paired RNA-Seq microbe–immune correlations fail to replicate in WGS DNA.",
        "func": "plot_layer2_tiers_and_paired_wgs",
    },
    {
        "layer": 3,
        "filename": "fig3_layer3_permanova_and_cox.png",
        "title": "Figure 3 · Hospital-Driven Beta Diversity & In-Sample vs. OOF Cox Survival",
        "caption": "Bray-Curtis beta diversity is driven by Tissue Source Site (R²=0.126, p=0.002) rather than OS (R²=0.0025, p=0.258); host immune-gene Cox drops from C=0.785 in-sample to 0.658 under 5-fold OOF CV.",
        "func": "plot_layer3_permanova_and_cox",
        "table_func": "table_summary",
    },
]


def main() -> None:
    os.environ.setdefault("MPLBACKEND", "Agg")
    os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="mpl_fig_"))
    plt.switch_backend("Agg")

    metrics = json.loads(METRICS_PATH.read_text(encoding="utf-8"))
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    manifest = []
    for spec in FIGURES:
        fig = globals()[spec["func"]](metrics)
        fig.savefig(FIGURES_DIR / spec["filename"], dpi=300, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        manifest.append({k: spec.get(k, "") for k in ("layer", "filename", "title", "caption", "func", "table_func")})
    (FIGURES_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Generated {len(manifest)} 300-DPI tiered figure(s) in {FIGURES_DIR}")


if __name__ == "__main__":
    main()
