#!/usr/bin/env python3
"""Generate 300-DPI tiered audit figures for Case 04 (Frontiers in Oncology 2022, TCGA-HNSC)."""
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
    """Layer 1 (Plain-English): Real HPV replicates in DNA; highlighted bacteria vanish."""
    _apply_style()
    bg_map = metrics["voom1406_and_basal_gradient_audit"]["basal_gradient_paired_rna_vs_wgs"]
    fig, ax = plt.subplots(figsize=(8.0, 3.3), constrained_layout=True)

    g_order = ["Alphapapillomavirus", "Lactobacillus", "Wolbachia", "Mannheimia"]
    g_labels = [
        "HPV (Known Pathogen)\nReplicates in RNA & DNA",
        "Lactobacillus (Paper Highlight)\nRNA-only artifact",
        "Wolbachia (Paper Highlight)\nRNA-only artifact",
        "Mannheimia (Paper Highlight)\nRNA-only artifact",
    ]
    rna_vals = [bg_map[g]["voom1406_rna_vs_basal_rho"] for g in g_order]
    wgs_vals = [bg_map[g]["voom1406_wgs_vs_basal_rho"] for g in g_order]
    y = np.arange(len(g_order))[::-1]
    h = 0.34
    ax.barh(y + h / 2, rna_vals, height=h, color="#0f766e", label="RNA Sequencing (same 157 tumors)")
    ax.barh(y - h / 2, wgs_vals, height=h, color="#b91c1c", label="DNA Sequencing (same 157 tumors)")
    ax.axvline(0, color="#334155", linewidth=0.8)
    for yi, vr, vw in zip(y, rna_vals, wgs_vals):
        ax.text(vr + (0.02 if vr >= 0 else -0.02), yi + h / 2, f"{vr:+.2f}", va="center", ha="left" if vr >= 0 else "right", fontsize=8.6, fontweight="bold", color="#115e59")
        ax.text(vw + (0.02 if vw >= 0 else -0.02), yi - h / 2, f"{vw:+.2f}", va="center", ha="left" if vw >= 0 else "right", fontsize=8.6, fontweight="bold", color="#7f1d1d")
    ax.set_yticks(y)
    ax.set_yticklabels(g_labels, fontsize=8.5)
    ax.set_xlim(-0.58, 0.84)
    ax.set_xlabel("Correlation With Basal Tumor Subtype (n=157 Paired Head & Neck Tumors)")
    ax.legend(frameon=False, loc="lower left", fontsize=8.2)
    return fig


def plot_layer2_basal_and_concordance(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Paired RNA-vs-WGS basal gradient & direct concordance."""
    _apply_style()
    hm = metrics["hnsc_microbiome_audit"]
    bg_map = metrics["voom1406_and_basal_gradient_audit"]["basal_gradient_paired_rna_vs_wgs"]
    ca = hm["cross_assay_concordance"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    g_order = ["Alphapapillomavirus", "Lactobacillus", "Wolbachia", "Mannheimia"]
    g_labels = ["HPV\n(Pos. Ctrl)", "Lactobacillus\n(Highlighted)", "Wolbachia\n(Highlighted)", "Mannheimia\n(Highlighted)"]
    rna_vals = [bg_map[g]["voom1406_rna_vs_basal_rho"] for g in g_order]
    wgs_vals = [bg_map[g]["voom1406_wgs_vs_basal_rho"] for g in g_order]
    y1 = np.arange(len(g_order))[::-1]
    h = 0.34
    ax1.barh(y1 + h / 2, rna_vals, height=h, color="#0f766e", label="Voom-1406 RNA")
    ax1.barh(y1 - h / 2, wgs_vals, height=h, color="#b91c1c", label="Voom-1406 WGS")
    ax1.axvline(0, color="#334155", linewidth=0.8)
    for y, vr, vw in zip(y1, rna_vals, wgs_vals):
        ax1.text(vr + (0.025 if vr >= 0 else -0.025), y + h / 2, f"{vr:+.2f}", va="center", ha="left" if vr >= 0 else "right", fontsize=8.0, fontweight="bold", color="#115e59")
        ax1.text(vw + (0.025 if vw >= 0 else -0.025), y - h / 2, f"{vw:+.2f}", va="center", ha="left" if vw >= 0 else "right", fontsize=8.0, fontweight="bold", color="#7f1d1d")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(g_labels, fontsize=8.2)
    ax1.set_xlim(-0.62, 0.88)
    ax1.set_xlabel("Spearman ρ vs. Basal Score")
    ax1.set_title("A. Basal Gradient: RNA vs. WGS", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="lower left", fontsize=7.8)

    ca_order = ["Fusobacterium", "Alphapapillomavirus", "Microvirga", "Mannheimia", "Lactobacillus", "Wolbachia", "Prosthecomicrobium"]
    ca_vals = [ca[g]["spearman_rho"] for g in ca_order]
    ca_cols = ["#0f766e" if g in ("Fusobacterium", "Alphapapillomavirus") else "#b91c1c" for g in ca_order]
    y2 = np.arange(len(ca_order))[::-1]
    ax2.barh(y2, ca_vals, color=ca_cols, height=0.58)
    ax2.axvline(0, color="#334155", linewidth=0.8)
    for y, v in zip(y2, ca_vals):
        ax2.text(v + (0.025 if v >= 0 else -0.025), y, f"{v:+.2f}", va="center", ha="left" if v >= 0 else "right", fontsize=8.0, fontweight="bold")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(ca_order, fontsize=8.2)
    ax2.set_xlim(-0.36, 1.02)
    ax2.set_xlabel("Paired RNA vs. WGS ρ (n=157)")
    ax2.set_title("B. Direct Assay Concordance", fontweight="bold", pad=8)
    return fig


def table_tss_and_concordance(metrics: dict[str, Any]) -> pd.DataFrame:
    hm = metrics["hnsc_microbiome_audit"]
    ca = hm["cross_assay_concordance"]
    tss = hm["tss_batch_variance_rna"]
    ca_order = ["Fusobacterium", "Alphapapillomavirus", "Microvirga", "Mannheimia", "Lactobacillus", "Wolbachia", "Prosthecomicrobium"]
    return pd.DataFrame(
        [
            {
                "Genus": g,
                "Role": "Positive Control" if g in ("Fusobacterium", "Alphapapillomavirus") else "Highlighted",
                "RNA vs WGS ρ": ca[g]["spearman_rho"],
                "RNA TSS R²": tss[g]["r2"],
                "RNA TSS p": f"{tss[g]['p_value']:.2e}",
            }
            for g in ca_order
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Highlighted Basal Gradient Vanishes in DNA",
        "caption": "In 157 head-and-neck tumors with both RNA and DNA sequencing, HPV replicates cleanly in both assays (−0.40 RNA, −0.35 DNA), whereas Lactobacillus, Wolbachia, and Mannheimia vanish in paired DNA (+0.02 to +0.12).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_basal_and_concordance.png",
        "title": "Figure 2 · Paired RNA-vs-WGS Basal Gradient & Direct Taxon Concordance",
        "caption": "Positive controls Fusobacterium (+0.815) and HPV (+0.505) replicate strongly between paired RNA-Seq and WGS, whereas all 5 highlighted genera have median concordance ρ=−0.071.",
        "func": "plot_layer2_basal_and_concordance",
        "table_func": "table_tss_and_concordance",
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
