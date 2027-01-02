#!/usr/bin/env python3
"""Generate 300-DPI tiered audit figures for Case 10 (Kartal et al., Gut 2022)."""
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
            "grid.alpha": 0.28,
            "grid.linestyle": "--",
            "font.size": 9.8,
            "axes.titlesize": 10.2,
            "axes.labelsize": 9.4,
            "xtick.labelsize": 9.2,
            "ytick.labelsize": 9.2,
        }
    )


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1: Reconstructed repeated 10x10 CV & German transfer across jaundice strata."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.2, 3.9), constrained_layout=True)

    strata = [
        "Jaundiced PDAC vs.\nNon-Jaundiced Controls",
        "Full Spanish Cohort\n(Reconstructed, n=107)",
        "German External Cohort\n(Fresh-Fit, n=76)",
        "Non-Jaundiced Subset\n(Reconstructed, n=73)",
        "Early Non-Jaundiced\n(7 Cases, 48 Controls)",
    ]
    m1_vals = [
        metrics["m1_jaundiced_pdac_vs_ctr_auc"],
        metrics["es_m1_strict_10x10_c01_auc"],
        metrics["de_m1_transfer_auc"],
        metrics["m1_non_jaundiced_auc"],
        metrics["m1_early_non_jaundiced_auc"],
    ]
    m2_vals = [
        metrics["m2_jaundiced_pdac_vs_ctr_auc"],
        metrics["es_m2_strict_10x10_auc"],
        metrics["de_m2_transfer_auc"],
        metrics["m2_non_jaundiced_auc"],
        metrics["m2_early_non_jaundiced_auc"],
    ]
    y = np.arange(len(strata))[::-1]
    h = 0.35
    b1 = ax.barh(
        y + h / 2,
        m1_vals,
        height=h,
        color="#0f766e",
        edgecolor="#0f172a",
        linewidth=0.75,
        label="Model 1 (Unconstrained)",
    )
    b2 = ax.barh(
        y - h / 2,
        m2_vals,
        height=h,
        color="#b91c1c",
        edgecolor="#0f172a",
        linewidth=0.75,
        hatch="///",
        label="Model 2 (Enrichment-Constrained)",
    )
    ax.axvline(0.5, color="#334155", linestyle=":", linewidth=1.1)
    for yi, v1, v2 in zip(y, m1_vals, m2_vals):
        if v1 >= 0.75:
            ax.text(
                v1 - 0.018,
                yi + h / 2,
                f"{v1:.3f}",
                va="center",
                ha="right",
                fontsize=9.2,
                fontweight="bold",
                color="white",
            )
        else:
            ax.text(
                v1 + 0.015,
                yi + h / 2,
                f"{v1:.3f}",
                va="center",
                ha="left",
                fontsize=9.2,
                fontweight="bold",
                color="#115e59",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.6),
            )
        if v2 >= 0.75:
            ax.text(
                v2 - 0.018,
                yi - h / 2,
                f"{v2:.3f}",
                va="center",
                ha="right",
                fontsize=9.2,
                fontweight="bold",
                color="#7f1d1d",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.92),
            )
        else:
            ax.text(
                v2 + 0.015,
                yi - h / 2,
                f"{v2:.3f}",
                va="center",
                ha="left",
                fontsize=9.2,
                fontweight="bold",
                color="#7f1d1d",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.6),
            )
    ax.set_yticks(y)
    ax.set_yticklabels(strata, fontsize=9.2)
    ax.set_xlim(0.0, 1.00)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Ranking Score (AUROC: 0–1 Scale; 0.50 = Chance)")
    ax.legend(
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.02),
        ncol=2,
        fontsize=9.0,
    )
    return fig


def plot_layer2_jaundice_and_ca19(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2: Reconstructed jaundice stratification & binary vs. continuous blood-marker checks."""
    _apply_style()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.3, 4.1), constrained_layout=True)

    strata = [
        "Jaund. vs\nNon-J. Ctr",
        "ES 10×10\n(n=107)",
        "DE Fresh\n(n=76)",
        "Non-Jaund.\n(n=73)",
        "Early Non-J.\n(7 vs 48)",
    ]
    m1_vals = [
        metrics["m1_jaundiced_pdac_vs_ctr_auc"],
        metrics["es_m1_strict_10x10_c01_auc"],
        metrics["de_m1_transfer_auc"],
        metrics["m1_non_jaundiced_auc"],
        metrics["m1_early_non_jaundiced_auc"],
    ]
    m2_vals = [
        metrics["m2_jaundiced_pdac_vs_ctr_auc"],
        metrics["es_m2_strict_10x10_auc"],
        metrics["de_m2_transfer_auc"],
        metrics["m2_non_jaundiced_auc"],
        metrics["m2_early_non_jaundiced_auc"],
    ]
    y1 = np.arange(len(strata))[::-1]
    h = 0.35
    ax1.barh(
        y1 + h / 2,
        m1_vals,
        height=h,
        color="#0f766e",
        edgecolor="#0f172a",
        linewidth=0.7,
        label="Model 1",
    )
    ax1.barh(
        y1 - h / 2,
        m2_vals,
        height=h,
        color="#b91c1c",
        edgecolor="#0f172a",
        linewidth=0.7,
        hatch="///",
        label="Model 2",
    )
    ax1.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    for y, v1, v2 in zip(y1, m1_vals, m2_vals):
        if v1 >= 0.72:
            ax1.text(
                v1 - 0.020,
                y + h / 2,
                f"{v1:.2f}",
                va="center",
                ha="right",
                fontsize=9.0,
                fontweight="bold",
                color="white",
            )
        else:
            ax1.text(
                v1 + 0.015,
                y + h / 2,
                f"{v1:.2f}",
                va="center",
                ha="left",
                fontsize=9.0,
                fontweight="bold",
                color="#115e59",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.6),
            )
        if v2 >= 0.72:
            ax1.text(
                v2 - 0.020,
                y - h / 2,
                f"{v2:.2f}",
                va="center",
                ha="right",
                fontsize=9.0,
                fontweight="bold",
                color="#7f1d1d",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.92),
            )
        else:
            ax1.text(
                v2 + 0.015,
                y - h / 2,
                f"{v2:.2f}",
                va="center",
                ha="left",
                fontsize=9.0,
                fontweight="bold",
                color="#7f1d1d",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.6),
            )
    ax1.set_yticks(y1)
    ax1.set_yticklabels(strata, fontsize=9.0)
    ax1.set_xlim(0.0, 1.00)
    ax1.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax1.set_xlabel("AUROC (0–1 Scale)")
    ax1.set_title("A. Reconstructed Strata", fontweight="bold", pad=24)
    ax1.legend(
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=2,
        fontsize=9.0,
    )

    ca_labels = ["Bin.\nCA19", "Bin.\n+M1\np=.001", "Cont.\nCA19", "Cont.\n+M1\np=.169", "Cont.\n+M2\np=.938"]
    ca_vals = [
        metrics["binary_ca19_alone_auc"],
        metrics["binary_ca19_plus_m1_auc"],
        metrics["continuous_log1p_ca19_alone_auc"],
        metrics["continuous_ca19_plus_m1_auc"],
        metrics["continuous_ca19_plus_m2_auc"],
    ]
    ca_cols = ["#64748b", "#0f766e", "#475569", "#d97706", "#b91c1c"]
    ca_mks = ["s", "^", "D", "o", "v"]
    x2 = np.arange(len(ca_labels))
    for xi, v, col, mk in zip(x2, ca_vals, ca_cols, ca_mks):
        ax2.vlines(xi, 0.72, v, color="#cbd5e1", linewidth=1.4, linestyle=":", zorder=1)
        ax2.scatter([xi], [v], color=col, marker=mk, s=74, zorder=3, edgecolors="#0f172a", linewidth=0.6)
        if v >= 0.93:
            ax2.text(
                xi,
                v - 0.014,
                f"{v:.3f}",
                ha="center",
                va="top",
                fontsize=9.0,
                fontweight="bold",
                color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.92),
            )
        else:
            ax2.text(
                xi,
                v + 0.012,
                f"{v:.3f}",
                ha="center",
                va="bottom",
                fontsize=9.0,
                fontweight="bold",
                color="#0f172a",
            )
    ax2.set_xticks(x2)
    ax2.set_xticklabels(ca_labels, fontsize=9.0)
    ax2.set_xlim(-0.55, len(ca_labels) - 0.45)
    ax2.set_ylim(0.72, 1.00)
    ax2.set_yticks([0.75, 0.80, 0.85, 0.90, 0.95, 1.00])
    ax2.set_ylabel("AUROC (Restricted: 0.72–1.00; Full 0–1)")
    ax2.set_title("B. Blood-Marker Rule (n=77)", fontweight="bold", pad=24)
    return fig


def table_external_specificity(metrics: dict[str, Any]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "External Specificity Metric (25 Studies)": "External Controls Flagged (n=3,703)",
                "Model 1": f"497 ({metrics['ext_m1_control_fpr']*100:.2f}%)",
                "Model 2": f"25 ({metrics['ext_m2_control_fpr']*100:.2f}%)",
            },
            {
                "External Specificity Metric (25 Studies)": "External T2D Flagged (n=382)",
                "Model 1": f"{metrics['ext_m1_t2d_fpr']*100:.2f}%",
                "Model 2": f"{metrics['ext_m2_t2d_fpr']*100:.2f}%",
            },
            {
                "External Specificity Metric (25 Studies)": "ES Sensitivity at >=90% Specificity",
                "Model 1": f"{metrics['es_m1_sens_at_90spec']*100:.1f}%",
                "Model 2": f"{metrics['es_m2_sens_at_90spec']*100:.1f}%",
            },
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Reconstructed Stool-Model Ranking Across Jaundice Subgroups",
        "caption": "Bars show the fold-local Python repeated 10×10 CV reconstruction (Model 1 solid teal, Model 2 hatched red; fixed settings) and fresh-fit German transfer (n=76). Jaundiced PDAC vs. non-jaundiced controls scores 0.906/0.831 vs. 0.696/0.598 in non-jaundiced subjects (n=73) and 0.664/0.476 in early non-jaundiced subjects (7 cases, 48 controls). Separately, saved Spanish SIAMCAT ensembles score 0.836/0.711 overall, 0.711/0.566 non-jaundiced, and 0.637/0.446 early non-jaundiced.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_jaundice_and_ca19.png",
        "title": "Figure 2 · Reconstructed Subgroup Stratification and CA19-9 Combination Rules",
        "caption": "Left (0–1 scale): Reconstructed Model 1 (solid) and Model 2 (hatched) AUROCs across subgroups. Right (restricted y-axis 0.72–1.00; full scale 0–1; 77 complete Spanish cases: 44 cancer, 33 controls): Adding raw scores to a binary CA19-9 indicator is significant (p=0.0014), whereas summing standardized scores with continuous log1p(CA19-9) shows no clear incremental gain (p=0.169 M1, p=0.938 M2).",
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
