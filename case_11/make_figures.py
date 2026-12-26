#!/usr/bin/env python3
"""Generate audit figures for Case 11 (The ISME Journal 2021 — Graves' Disease Control)."""
from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path
from typing import Any

os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="mpl_fig_"))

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
            "font.size": 10,
        }
    )


def plot_batch_negative_control(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    pairs = metrics["cross_disease_5mag_batch_audit"]["cv_5x5_pairs"]
    nest = metrics["nested_cv_5x3_within_hainan"]
    saved = metrics["authors_saved_rdata_models"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 4.7), constrained_layout=True)

    labels_a = [
        "NEG CONTROL: Healthy Hainan\nvs. External PD (n=125)",
        "NEG CONTROL: Healthy Hainan\nvs. External HB (n=92)",
        "Paper Claim: Graves (GR)\nvs. External PD (n=99)",
        "Within-Hainan Reference:\nGraves (GR) vs Healthy (n=98)",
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
        ax1.text(v + 0.008, y, f"AUC {v:.4f}", va="center", fontweight="bold", color="#0f172a")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(labels_a, fontsize=8.6)
    ax1.set_xlim(0.70, 1.09)
    ax1.set_xlabel("5-MAG CLR 5×5 CV Random Forest ROC AUC")
    ax1.set_title("A. Healthy Controls Separate External Cohorts at AUC 0.999", fontweight="bold", pad=10)

    labels_b = [
        "Strict Nested CV:\nSpecies CLR (GR vs CO)",
        "Strict Nested CV:\nMAGs CLR (GR vs CO)",
        "Saved RData:\nMAGs (GR vs CO)",
        "Saved RData:\nCombined (GR vs CO)",
        "Saved RData:\nMAGs (Mild GS vs CO)",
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
        ax2.text(v + 0.010, y, f"AUC {v:.3f}", va="center", fontweight="bold", color="#0f172a")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(labels_b, fontsize=8.6)
    ax2.set_xlim(0.60, 1.08)
    ax2.set_xlabel("Within-Hainan Cohort ROC AUC")
    ax2.set_title("B. Within-Cohort Signal Holds (Does Not Prove Specificity)", fontweight="bold", pad=10)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "filename": "fig1_batch_negative_control.png",
        "title": "1. Negative-Control Proof of Batch Separation (AUC 0.999) vs. Within-Hainan Signal",
        "caption": "Healthy Hainan controls separate external PD and HB cohorts at AUC 0.999 using the exact same 5 MAGs (87,233× raw cohort scale ratio), proving cross-disease separation is pure cohort/batch effect despite genuine within-Hainan signal.",
        "func": "plot_batch_negative_control",
    },
]


def main() -> None:
    metrics = json.loads(METRICS_PATH.read_text(encoding="utf-8"))
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    manifest = []
    for spec in FIGURES:
        fig = globals()[spec["func"]](metrics)
        fig.savefig(FIGURES_DIR / spec["filename"], dpi=150, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        manifest.append({k: spec.get(k, "") for k in ("filename", "title", "caption", "func", "table_func")})
    (FIGURES_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Generated {len(manifest)} figure(s) in {FIGURES_DIR}")


if __name__ == "__main__":
    main()
