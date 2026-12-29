#!/usr/bin/env python3
"""Generate 300-DPI tiered audit figures for Case 10 (Kartal et al., Gut 2022 — Non-TCGA PDAC Control)."""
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
    """Layer 1 (Plain-English): Core PDAC signal replicates, but drops sharply without jaundice."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.0, 3.3), constrained_layout=True)

    strata = [
        "Jaundiced PDAC vs. Controls",
        "Full Spanish Cohort (n=107)",
        "German External Cohort (n=76)",
        "Non-Jaundiced Patients (n=73)",
        "Early Non-Jaundiced (n=55)",
    ]
    m1_vals = [metrics["m1_jaundiced_pdac_vs_ctr_auc"], metrics["es_m1_strict_10x10_c01_auc"], metrics["de_m1_transfer_auc"], metrics["m1_non_jaundiced_auc"], metrics["m1_early_non_jaundiced_auc"]]
    m2_vals = [metrics["m2_jaundiced_pdac_vs_ctr_auc"], metrics["es_m2_strict_10x10_auc"], metrics["de_m2_transfer_auc"], metrics["m2_non_jaundiced_auc"], metrics["m2_early_non_jaundiced_auc"]]
    y = np.arange(len(strata))[::-1]
    h = 0.34
    ax.barh(y + h / 2, m1_vals, height=h, color="#0f766e", label="Model 1 (Unconstrained)")
    ax.barh(y - h / 2, m2_vals, height=h, color="#b91c1c", label="Model 2 (Specificity-Enriched)")
    ax.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    for yi, v1, v2 in zip(y, m1_vals, m2_vals):
        ax.text(v1 + 0.014, yi + h / 2, f"{v1:.3f}", va="center", fontsize=8.4, fontweight="bold", color="#115e59")
        ax.text(v2 + 0.014, yi - h / 2, f"{v2:.3f}", va="center", fontsize=8.4, fontweight="bold", color="#7f1d1d")
    ax.set_yticks(y)
    ax.set_yticklabels(strata, fontsize=8.5)
    ax.set_xlim(0, 1.18)
    ax.set_xlabel("Pancreatic Cancer Classification AUC (0.50 = Coin Flip, 1.00 = Perfect)")
    ax.legend(frameon=False, loc="lower right", fontsize=8.2)
    return fig


def plot_layer2_jaundice_and_ca19(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Jaundice stratification & binary vs. continuous CA19-9 DeLong audit."""
    _apply_style()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    strata = ["Jaundiced", "ES (10x10)", "DE Valid.", "Non-Jaund.", "Early Non-J."]
    m1_vals = [metrics["m1_jaundiced_pdac_vs_ctr_auc"], metrics["es_m1_strict_10x10_c01_auc"], metrics["de_m1_transfer_auc"], metrics["m1_non_jaundiced_auc"], metrics["m1_early_non_jaundiced_auc"]]
    m2_vals = [metrics["m2_jaundiced_pdac_vs_ctr_auc"], metrics["es_m2_strict_10x10_auc"], metrics["de_m2_transfer_auc"], metrics["m2_non_jaundiced_auc"], metrics["m2_early_non_jaundiced_auc"]]
    y1 = np.arange(len(strata))[::-1]
    h = 0.34
    ax1.barh(y1 + h / 2, m1_vals, height=h, color="#0f766e", label="Model 1")
    ax1.barh(y1 - h / 2, m2_vals, height=h, color="#b91c1c", label="Model 2")
    ax1.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    for y, v1, v2 in zip(y1, m1_vals, m2_vals):
        ax1.text(v1 + 0.015, y + h / 2, f"{v1:.2f}", va="center", fontsize=7.8, fontweight="bold", color="#115e59", bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
        ax1.text(v2 + 0.015, y - h / 2, f"{v2:.2f}", va="center", fontsize=7.8, fontweight="bold", color="#7f1d1d", bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax1.set_yticks(y1)
    ax1.set_yticklabels(strata, fontsize=8.2)
    ax1.set_xlim(0, 1.06)
    ax1.set_xlabel("ROC AUC")
    ax1.set_title("A. Jaundice Stratification", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="lower right", fontsize=8.0)

    ca_labels = ["Bin.\nCA19", "Bin.+M1\np=.001", "Cont.\nCA19", "Cont.+M1\np=.169", "Cont.+M2\np=.938"]
    ca_vals = [metrics["binary_ca19_alone_auc"], metrics["binary_ca19_plus_m1_auc"], metrics["continuous_log1p_ca19_alone_auc"], metrics["continuous_ca19_plus_m1_auc"], metrics["continuous_ca19_plus_m2_auc"]]
    x2 = np.arange(len(ca_labels))
    bars = ax2.bar(x2, ca_vals, color=["#64748b", "#0f766e", "#475569", "#d97706", "#b91c1c"], width=0.56)
    for r, v in zip(bars, ca_vals):
        ax2.text(r.get_x() + r.get_width() / 2, v + 0.012, f"{v:.3f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(ca_labels, fontsize=7.8)
    ax2.set_ylim(0.70, 1.05)
    ax2.set_ylabel("ROC AUC (ES Complete, n=77)")
    ax2.set_title("B. Binary vs. Continuous CA19-9", fontweight="bold", pad=8)
    return fig


def table_external_specificity(metrics: dict[str, Any]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"External Specificity Metric (25 Studies)": "External Controls FPR (n=3,703)", "Model 1": f"{metrics['ext_m1_control_fpr']*100:.1f}%", "Model 2": f"{metrics['ext_m2_control_fpr']*100:.2f}%"},
            {"External Specificity Metric (25 Studies)": "External T2D FPR (n=382)", "Model 1": f"{metrics['ext_m1_t2d_fpr']*100:.1f}%", "Model 2": f"{metrics['ext_m2_t2d_fpr']*100:.2f}%"},
            {"External Specificity Metric (25 Studies)": "ES Sensitivity at 90% Specificity", "Model 1": f"{metrics['es_m1_sens_at_90spec']*100:.1f}%", "Model 2": f"{metrics['es_m2_sens_at_90spec']*100:.1f}%"},
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Signal Replicates Externally, Drops Without Jaundice",
        "caption": "Unlike the Poore TCGA papers, the core fecal signal replicates in an independent German cohort (AUC 0.784), but excluding jaundiced patients drops early-stage performance sharply (Model 2 drops to 0.476, below a coin flip). Plotted bars show the strict Python L1 10×10 nested-CV replication (0.820 ES, 0.696 non-jaundiced, 0.476 early M2) alongside the saved SIAMCAT ensemble values quoted in Layer 1 prose (0.836 ES, 0.711 non-jaundiced, 0.446 early M2).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_jaundice_and_ca19.png",
        "title": "Figure 2 · Obstructive Jaundice Confounding & Continuous vs. Binary CA19-9",
        "caption": "Left: Model 1 & Model 2 AUCs across jaundice strata. Right: Adding Model 1 to dichotomized CA19-9 is significant (p=0.0014), but against continuous log1p(CA19-9) neither Model 1 (p=0.169) nor Model 2 (p=0.938) reaches significance.",
        "func": "plot_layer2_jaundice_and_ca19",
        "table_func": "table_external_specificity",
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
