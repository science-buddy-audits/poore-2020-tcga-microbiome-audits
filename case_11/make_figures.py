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
    """Layer 1 (Plain-English): Healthy Hainan controls separate external cohorts at AUC 0.999."""
    _apply_style()
    pairs = metrics["cross_disease_5mag_batch_audit"]["cv_5x5_pairs"]
    fig, ax = plt.subplots(figsize=(8.0, 3.2), constrained_layout=True)

    labels = [
        "Negative Control: Healthy Hainan\nvs. External Parkinson's (n=125)",
        "Negative Control: Healthy Hainan\nvs. External Hepatitis B (n=92)",
        "Paper Claim: Graves' Disease (GR)\nvs. External Parkinson's (n=99)",
        "Within-Hainan Reference\nGraves' (GR) vs. Healthy (n=98)",
    ]
    vals = [
        pairs["clr_neg_hainan_co_vs_pd"]["rf_auc"],
        pairs["clr_neg_hainan_co_vs_ext_hb"]["rf_auc"],
        pairs["clr_gd_vs_pd"]["rf_auc"],
        pairs["clr_within_hainan_gd_vs_co"]["rf_auc"],
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#b91c1c", "#dc2626", "#d97706", "#0f766e"], height=0.56)
    for yi, v in zip(y, vals):
        ax.text(v + 0.008, yi, f"AUC {v:.4f}", va="center", fontweight="bold", fontsize=9.0, color="#0f172a")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlim(0.70, 1.09)
    ax.set_xticks(np.arange(0.70, 1.01, 0.05))
    ax.set_xlabel("5-MAG CLR Random Forest ROC AUC (5×5 CV)")
    return fig


def plot_layer2_batch_negative_control(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Cross-disease batch separation vs. genuine within-Hainan signal."""
    _apply_style()
    pairs = metrics["cross_disease_5mag_batch_audit"]["cv_5x5_pairs"]
    nest = metrics["nested_cv_5x3_within_hainan"]
    saved = metrics["authors_saved_rdata_models"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    labels_a = [
        "Neg Ctrl: Healthy\nvs. Ext. PD (n=125)",
        "Neg Ctrl: Healthy\nvs. Ext. HB (n=92)",
        "Claim: Graves (GR)\nvs. Ext. PD (n=99)",
        "Within-Hainan:\nGR vs. CO (n=98)",
    ]
    rf_vals = [
        pairs["clr_neg_hainan_co_vs_pd"]["rf_auc"],
        pairs["clr_neg_hainan_co_vs_ext_hb"]["rf_auc"],
        pairs["clr_gd_vs_pd"]["rf_auc"],
        pairs["clr_within_hainan_gd_vs_co"]["rf_auc"],
    ]
    y1 = np.arange(len(labels_a))[::-1]
    ax1.barh(y1, rf_vals, color=["#b91c1c", "#dc2626", "#d97706", "#0f766e"], height=0.54)
    for y, v in zip(y1, rf_vals):
        ax1.text(v + 0.008, y, f"{v:.4f}", va="center", fontweight="bold", fontsize=8.2, color="#0f172a")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(labels_a, fontsize=8.2)
    ax1.set_xlim(0.70, 1.09)
    ax1.set_xticks(np.arange(0.70, 1.01, 0.05))
    ax1.set_xlabel("5-MAG CLR 5×5 CV AUC")
    ax1.set_title("A. Cross-Cohort Batch Artifact", fontweight="bold", pad=8)

    labels_b = [
        "Nested CV: Species\n(GR vs. CO)",
        "Nested CV: MAGs\n(GR vs. CO)",
        "Saved RData: MAGs\n(GR vs. CO)",
        "Saved RData: Comb.\n(GR vs. CO)",
        "Saved RData: MAGs\n(Mild GS vs. CO)",
    ]
    vals_b = [
        nest["species_clr_gr_vs_co"]["full_auc"],
        nest["mags_clr_gr_vs_co"]["full_auc"],
        saved["bins_mags"]["health_vs_gr_auc"],
        saved["combined"]["health_vs_gr_auc"],
        saved["bins_mags"]["health_vs_gs_auc"],
    ]
    y2 = np.arange(len(labels_b))[::-1]
    ax2.barh(y2, vals_b, color=["#0f766e", "#0d9488", "#475569", "#64748b", "#94a3b8"], height=0.56)
    for y, v in zip(y2, vals_b):
        ax2.text(v + 0.012, y, f"{v:.3f}", va="center", fontweight="bold", fontsize=8.2, color="#0f172a")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(labels_b, fontsize=8.2)
    ax2.set_xlim(0.60, 1.08)
    ax2.set_xlabel("Within-Hainan ROC AUC")
    ax2.set_title("B. Within-Cohort Signal Holds", fontweight="bold", pad=8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Healthy Controls Separate External Cohorts at AUC 0.999",
        "caption": "Using the exact same 5 MAGs, healthy Hainan controls separate external Parkinson's (0.9992) and Hepatitis B (0.9990) cohorts even better than Graves' disease (0.9948), proving the cross-disease specificity claim is pure cohort/batch separation.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_batch_negative_control.png",
        "title": "Figure 2 · Cross-Cohort Batch Separation vs. Genuine Within-Hainan Signal",
        "caption": "Left: 87,233× raw cohort scale ratio drives AUC ~0.999 even on healthy controls. Right: Within-Hainan strict nested CV (AUC 0.94–0.96) holds cleanly, showing the defect is specifically the cross-disease specificity claim.",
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
