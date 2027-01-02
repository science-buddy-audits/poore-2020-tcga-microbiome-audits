#!/usr/bin/env python3
"""Generate 300-DPI tiered audit figures for Case 11 (The ISME Journal 2021 — Graves' Disease Control)."""
from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np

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
            "axes.edgecolor": "#cbd5e1",
            "axes.linewidth": 0.9,
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": "#e2e8f0",
            "grid.linestyle": "--",
            "grid.linewidth": 0.65,
            "font.size": 9.8,
            "axes.titlesize": 10.2,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 9.2,
            "ytick.labelsize": 9.2,
        }
    )


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1: Dot plot on 0.50–1.00 AUROC scale (chance baseline = 0.50) comparing negative controls vs. GD-vs-PD."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.8), constrained_layout=True)

    labels = [
        "Negative Control: Healthy Hainan\nvs. External Parkinson's (n = 125)",
        "Negative Control: Healthy Hainan\nvs. External Healthy HB (n = 92)",
        "Reconstructed: Graves' (GR)\nvs. External Parkinson's (n = 99)",
        "Published Fig. S7 Reference:\nGraves' vs. Parkinson's (paper)",
        "Within-Hainan Reference:\nGraves' (GR) vs. Healthy (n = 98)",
    ]
    vals = [
        metrics["clr_neg_hainan_co_vs_pd_rf_auc"],
        metrics["clr_neg_hainan_co_vs_ext_hb_rf_auc"],
        metrics["clr_gd_vs_pd_rf_auc"],
        0.9731,
        metrics["clr_within_hainan_gd_vs_co_rf_auc"],
    ]
    colors = ["#b91c1c", "#dc2626", "#d97706", "#64748b", "#0f766e"]
    markers = ["D", "X", "o", "s", "^"]
    y = np.arange(len(labels))[::-1]

    ax.axvline(0.50, color="#334155", linestyle="--", linewidth=1.0, zorder=1, label="Random chance (AUROC = 0.50)")
    for yi, v, c, m in zip(y, vals, colors, markers):
        ax.hlines(yi, 0.50, v, color=c, linewidth=2.0, alpha=0.75, zorder=2)
        ax.scatter([v], [yi], color=c, marker=m, s=62, edgecolor="#0f172a", linewidth=0.7, zorder=3, clip_on=False)
        ax.text(1.015, yi, f"{v:.4f}", va="center", ha="left", fontweight="bold", fontsize=9.2, color="#0f172a", clip_on=False)

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.2)
    ax.set_xlim(0.50, 1.00)
    ax.set_xticks(np.arange(0.50, 1.01, 0.10))
    ax.set_xlabel("5-MAG CLR Random Forest AUROC (Axis: 0.50 Chance to 1.00)")
    ax.legend(frameon=True, facecolor="white", edgecolor="#cbd5e1", loc="lower center", bbox_to_anchor=(0.50, 1.02), fontsize=9.2)
    return fig


def plot_layer2_batch_negative_control(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2: Dot plots (0.50–1.00) for cross-cohort negative controls vs. within-Hainan & saved models."""
    _apply_style()

    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        figsize=(7.4, 4.2),
        constrained_layout=True,
        gridspec_kw={"width_ratios": [1.0, 1.08]},
    )

    # Panel A: Cross-cohort negative controls vs GD-vs-PD
    labels_a = [
        "Neg. Ctrl: Healthy\nvs. Ext. PD (n = 125)",
        "Neg. Ctrl: Healthy\nvs. Ext. HB (n = 92)",
        "Reconstructed:\nGR vs. Ext. PD (n = 99)",
        "Published Fig. S7:\nGD vs. PD (paper)",
        "Within-Hainan:\nGR vs. CO (n = 98)",
    ]
    rf_vals = [
        metrics["clr_neg_hainan_co_vs_pd_rf_auc"],
        metrics["clr_neg_hainan_co_vs_ext_hb_rf_auc"],
        metrics["clr_gd_vs_pd_rf_auc"],
        0.9731,
        metrics["clr_within_hainan_gd_vs_co_rf_auc"],
    ]
    cols_a = ["#b91c1c", "#dc2626", "#d97706", "#64748b", "#0f766e"]
    marks_a = ["D", "X", "o", "s", "^"]
    y1 = np.arange(len(labels_a))[::-1]
    ax1.axvline(0.50, color="#334155", linestyle="--", linewidth=1.0, zorder=1)
    for y, v, c, m in zip(y1, rf_vals, cols_a, marks_a):
        ax1.hlines(y, 0.50, v, color=c, linewidth=1.8, alpha=0.75, zorder=2)
        ax1.scatter([v], [y], color=c, marker=m, s=54, edgecolor="#0f172a", linewidth=0.7, zorder=3, clip_on=False)
        ax1.text(v - 0.025, y + 0.24, f"{v:.4f}", va="bottom", ha="right", fontweight="bold", fontsize=9.0, color="#0f172a")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(labels_a, fontsize=9.0)
    ax1.set_ylim(-0.5, len(labels_a) - 0.15)
    ax1.set_xlim(0.50, 1.00)
    ax1.set_xticks(np.arange(0.50, 1.01, 0.10))
    ax1.set_xlabel("5-MAG CLR AUROC (0.50–1.00)")
    ax1.set_title("A. Cross-Cohort Negative Controls", fontweight="bold", pad=8, fontsize=9.8)

    # Panel B: Separate binary AUROC (top 4 rows, 0.50 chance) from 3-class ordinary accuracy (bottom row, 0.333 uniform chance)
    labels_b = [
        "Nested 5×3 CV:\nSpecies AUROC (n = 98)",
        "Nested 5×3 CV:\nMAGs AUROC (n = 98)",
        "Saved MAGs .RData\nAUROC (5-fold, n = 84)",
        "Saved Comb. .RData\nAUROC (2-fold, n = 98)",
        "Saved Comb. 3-Class\nAccuracy (chance 0.333)",
    ]
    vals_b = [
        metrics["nested_species_top32_infold_auc"],
        metrics["nested_mags_top32_infold_auc"],
        metrics["saved_bins_mags_health_vs_gr_auc"],
        metrics["saved_combined_health_vs_gr_auc"],
        metrics["saved_combined_accuracy"],
    ]
    cols_b = ["#0f766e", "#0d9488", "#475569", "#7c3aed", "#b45309"]
    marks_b = ["o", "^", "s", "D", "P"]
    y2 = np.array([4.2, 3.2, 2.2, 1.2, -0.1])

    # Binary AUROC 0.50 chance line applies ONLY to top 4 rows
    ax2.plot([0.50, 0.50], [0.65, 4.75], color="#334155", linestyle="--", linewidth=1.1, zorder=1)
    # Horizontal divider separating binary AUROC from 3-class ordinary accuracy
    ax2.axhline(0.55, color="#94a3b8", linestyle="-", linewidth=0.9, zorder=1)
    ax2.text(
        0.515,
        0.42,
        "3-class accuracy (chance 0.333)",
        va="top",
        ha="left",
        fontsize=9.0,
        style="italic",
        color="#475569",
    )

    for idx, (y, v, c, m) in enumerate(zip(y2, vals_b, cols_b, marks_b)):
        if idx < 4:
            ax2.hlines(y, 0.50, v, color=c, linewidth=1.8, alpha=0.75, zorder=2)
        else:
            ax2.hlines(y, 0.50, v, color=c, linewidth=1.8, linestyle=":", alpha=0.85, zorder=2)
        ax2.scatter([v], [y], color=c, marker=m, s=54, edgecolor="#0f172a", linewidth=0.7, zorder=3, clip_on=False)
        ax2.text(v - 0.025, y + 0.22 if idx < 4 else y - 0.16, f"{v:.3f}", va="bottom" if idx < 4 else "top", ha="right", fontweight="bold", fontsize=9.0, color="#0f172a")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(labels_b, fontsize=9.0)
    ax2.set_ylim(-0.75, 4.85)
    ax2.set_xlim(0.50, 1.00)
    ax2.set_xticks(np.arange(0.50, 1.01, 0.10))
    ax2.set_xlabel("Binary AUROC (top 4) / 3-Class Acc.")
    ax2.set_title("B. Within-Cohort & Saved .RData", fontweight="bold", pad=8, fontsize=9.8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Cross-Cohort Negative Controls vs. Graves' Disease Discrimination (5-MAG CLR AUROC)",
        "caption": "Dot plot from 0.50 (random chance) to 1.00: using the exact same 5 MAGs in CLR space, healthy Hainan controls separate external Parkinson's (0.9992) and external healthy controls (HB, 0.9990) at AUROCs exceeding both reconstructed GR-vs-PD (0.9948) and published Fig. S7 (0.9731), undermining disease-specific interpretation.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_batch_negative_control.png",
        "title": "Figure 2 · Cross-Cohort Negative Controls vs. Within-Hainan Nested CV & Saved .RData Models",
        "caption": "Left (0.50–1.00 AUROC): Cross-cohort negative controls reach AUROC ~0.999 in scale-invariant CLR space, alongside published Fig. S7 (0.9731) and reconstructed GR-vs-PD (0.9948). Right (0.50–1.00): Top 4 rows show binary severe-vs-healthy AUROC (0.50 = chance), where within-Hainan 5×3 nested CV holds (0.949–0.950) and saved .RData files differ in design (MAGs 5-fold n = 84 AUROC 0.947 vs. combined 2-fold n = 98 8,044-feature AUROC 0.926). Separated below the divider is ordinary 3-class accuracy for the saved combined model (0.704; uniform 3-class chance = 0.333, not 0.50).",
        "func": "plot_layer2_batch_negative_control",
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
