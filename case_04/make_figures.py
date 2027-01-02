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
            "font.size": 10.0,
            "axes.titlesize": 10.4,
            "axes.labelsize": 9.6,
            "xtick.labelsize": 9.4,
            "ytick.labelsize": 9.4,
        }
    )


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): HPV replicates in DNA; highlighted RNA gradients do not."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.7), constrained_layout=True)

    g_order = ["alphapapillomavirus", "lactobacillus", "wolbachia", "mannheimia"]
    g_labels = [
        "HPV (Positive Control)\nConsistent in RNA & DNA",
        "Lactobacillus (Highlighted)\nNot reproduced in DNA",
        "Wolbachia (Highlighted)\nNot reproduced in DNA",
        "Mannheimia (Highlighted)\nNot reproduced in DNA",
    ]
    rna_vals = [float(metrics[f"{g}_voom1406_rna_vs_basal_rho"]) for g in g_order]
    wgs_vals = [float(metrics[f"{g}_voom1406_wgs_vs_basal_rho"]) for g in g_order]
    y = np.arange(len(g_order))[::-1]
    h = 0.34
    ax.barh(y + h / 2, rna_vals, height=h, color="#0f766e", edgecolor="white", label="RNA Sequencing (157 paired tumors)")
    ax.barh(y - h / 2, wgs_vals, height=h, color="#b91c1c", hatch="///", edgecolor="white", label="DNA Sequencing (157 paired tumors)")
    ax.axvline(0, color="#334155", linewidth=0.8)
    for yi, vr, vw in zip(y, rna_vals, wgs_vals):
        ax.text(vr + (0.02 if vr >= 0 else -0.02), yi + h / 2, f"{vr:+.2f}", va="center", ha="left" if vr >= 0 else "right", fontsize=9.4, fontweight="bold", color="#115e59")
        ax.text(vw + (0.02 if vw >= 0 else -0.02), yi - h / 2, f"{vw:+.2f}", va="center", ha="left" if vw >= 0 else "right", fontsize=9.4, fontweight="bold", color="#7f1d1d")
    ax.set_yticks(y)
    ax.set_yticklabels(g_labels, fontsize=9.4)
    ax.set_xlim(-0.64, 0.90)
    ax.set_xlabel("Correlation With Basal Tumor Subtype (n=157 Paired Head & Neck Tumors)")
    ax.legend(frameon=False, loc="upper right", fontsize=9.4)
    return fig


def plot_layer2_basal_and_concordance(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Paired RNA-vs-WGS basal gradient & direct concordance."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 4.1), constrained_layout=True)

    g_order = ["alphapapillomavirus", "lactobacillus", "wolbachia", "mannheimia"]
    g_labels = ["HPV\n(Pos. Ctrl)", "Lactobacillus\n(Highlighted)", "Wolbachia\n(Highlighted)", "Mannheimia\n(Highlighted)"]
    rna_vals = [float(metrics[f"{g}_voom1406_rna_vs_basal_rho"]) for g in g_order]
    wgs_vals = [float(metrics[f"{g}_voom1406_wgs_vs_basal_rho"]) for g in g_order]
    y1 = np.arange(len(g_order))[::-1]
    h = 0.34
    ax1.barh(y1 + h / 2, rna_vals, height=h, color="#0f766e", edgecolor="white", label="Voom-1406 RNA")
    ax1.barh(y1 - h / 2, wgs_vals, height=h, color="#b91c1c", hatch="///", edgecolor="white", label="Voom-1406 WGS")
    ax1.axvline(0, color="#334155", linewidth=0.8)
    for y, vr, vw in zip(y1, rna_vals, wgs_vals):
        ax1.text(vr + (0.025 if vr >= 0 else -0.025), y + h / 2, f"{vr:+.2f}", va="center", ha="left" if vr >= 0 else "right", fontsize=9.4, fontweight="bold", color="#115e59")
        ax1.text(vw + (0.025 if vw >= 0 else -0.025), y - h / 2, f"{vw:+.2f}", va="center", ha="left" if vw >= 0 else "right", fontsize=9.4, fontweight="bold", color="#7f1d1d")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(g_labels, fontsize=9.4)
    ax1.set_xlim(-0.74, 0.98)
    ax1.set_xlabel("Spearman ρ vs. Basal Score")
    ax1.set_title("A. Basal Gradient: RNA vs. WGS", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="upper right", fontsize=9.4)

    ca_order = ["Fusobacterium", "Alphapapillomavirus", "Microvirga", "Mannheimia", "Lactobacillus", "Wolbachia", "Prosthecomicrobium"]
    ca_vals = [float(metrics[f"{g.lower()}_rna_wgs_rho"]) for g in ca_order]
    ca_cols = ["#0f766e" if g in ("Fusobacterium", "Alphapapillomavirus") else "#b91c1c" for g in ca_order]
    y2 = np.arange(len(ca_order))[::-1]
    ax2.barh(y2, ca_vals, color=ca_cols, height=0.58)
    ax2.axvline(0, color="#334155", linewidth=0.8)
    for y, v in zip(y2, ca_vals):
        if v >= 0.70:
            ax2.text(v - 0.028, y, f"{v:+.2f}", va="center", ha="right", fontsize=9.4, fontweight="bold", color="white")
        else:
            ax2.text(v + (0.025 if v >= 0 else -0.025), y, f"{v:+.2f}", va="center", ha="left" if v >= 0 else "right", fontsize=9.4, fontweight="bold")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(ca_order, fontsize=9.4)
    ax2.set_xlim(-0.46, 1.00)
    ax2.set_xticks([-0.4, 0.0, 0.4, 0.8, 1.0])
    ax2.set_xlabel("Paired RNA vs. WGS ρ (n=157)")
    ax2.set_title("B. Direct Assay Concordance", fontweight="bold", pad=8)
    return fig


def table_tss_and_concordance(metrics: dict[str, Any]) -> pd.DataFrame:
    ca_order = ["Fusobacterium", "Alphapapillomavirus", "Microvirga", "Mannheimia", "Lactobacillus", "Wolbachia", "Prosthecomicrobium"]
    return pd.DataFrame(
        [
            {
                "Genus": g,
                "Role": "Positive Control" if g in ("Fusobacterium", "Alphapapillomavirus") else "Highlighted",
                "RNA vs WGS ρ": metrics[f"{g.lower()}_rna_wgs_rho"],
                "RNA TSS R²": metrics[f"{g.lower()}_tss_r2"],
                "RNA TSS p": f"{metrics[f'{g.lower()}_tss_p']:.2e}",
            }
            for g in ca_order
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Highlighted Basal Gradients Do Not Reproduce in DNA",
        "caption": "Across 157 paired head-and-neck tumor samples (157/157 same sample UUID; 0/157 same aliquot or center), positive-control HPV tracks the basal score in both assays (−0.40 RNA, −0.35 DNA), whereas Lactobacillus, Wolbachia, and Mannheimia do not reproduce their positive RNA gradients in paired DNA (+0.02 to +0.12, p ≥ 0.1253; raw DNA −0.13 to −0.09, minimum p = 0.1159).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_basal_and_concordance.png",
        "title": "Figure 2 · Paired RNA-vs-WGS Basal Gradients & Direct Taxon Concordance",
        "caption": "A: Voom-1406 Spearman ρ vs. Basal Composite Score across 157 paired tumors (157/157 same sample UUID; 0/157 same aliquot or submitting center); raw WGS correlations are −0.1260 to −0.0935 (minimum p = 0.1159). B: Direct RNA-vs-WGS log2-CPM concordance: positive controls Fusobacterium (+0.8153) and HPV (+0.5052) replicate strongly, whereas the 5 highlighted genera show weak/negative concordance (median ρ = −0.0709; Wolbachia −0.1583, nominal p = 0.04767).",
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
