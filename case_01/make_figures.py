#!/usr/bin/env python3
"""Generate 300-DPI tiered audit figures for Case 01 (Chen et al., Front. Mol. Biosci. 2020)."""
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
    """Layer 1 (Plain-English): SHOGUN & Kraken headline claims vs. leak-free real-world tests."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.0, 3.3), constrained_layout=True)
    labels = [
        "Published #1 Model (SHOGUN kNN)\nTable 2 claim (pre-CV SMOTE)",
        "Same Model Without Leakage\n3-fold patient-grouped CV (no SMOTE)",
        "Empty Raw-Zero Cells Only (85.9%)\nSHOGUN-Voom leakage check",
        "New-Hospital Test (SHOGUN RF)\nHeld-out WGS centers (N=3,426)",
        "Same Patients: RNA → DNA\nSHOGUN-Voom RF (N=2,976)",
        "Total Read-Count Only (UNC)\nBaseline floor (N=10,835)",
    ]
    vals = [
        metrics["paper_shogun_knn_top277_mcc"],
        metrics["shogun_voom_knn_mcc"],
        metrics["shogun_voom_raw_zeros_rf_mcc"],
        metrics["shogun_voom_wgs_loco_rf_mcc"],
        metrics["shogun_voom_r2w_rf_mcc"],
        metrics["unc_libsize_rf_mcc"],
    ]
    cols = ["#64748b", "#d97706", "#b91c1c", "#991b1b", "#7f1d1d", "#0f766e"]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=cols, height=0.58)
    for yi, v in zip(y, vals):
        ax.text(v + 0.018, yi, f"{v:.2f}", va="center", fontweight="bold", fontsize=9.2, color="#0f172a")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.4)
    ax.set_xlim(0, 1.04)
    ax.set_xlabel("Classification Skill Above Random Chance (MCC: 0.00 = Random Guess, 1.00 = Perfect)")
    return fig


def plot_layer2_smote_and_zero_leakage(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Table 2 SMOTE inflation & SHOGUN raw-zero leakage."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    models = ["Kraken\nRF (582)", "Kraken\nkNN (682)", "SHOGUN\nRF (146)", "SHOGUN\nkNN (277)"]
    paper_vals = [
        metrics["paper_kraken_rf_top582_mcc"],
        metrics["paper_kraken_knn_top682_mcc"],
        metrics["paper_shogun_rf_top146_mcc"],
        metrics["paper_shogun_knn_top277_mcc"],
    ]
    audit_vals = [
        metrics["kraken_raw_rf_mcc"],
        metrics["kraken_raw_knn_mcc"],
        metrics["shogun_voom_rf_mcc"],
        metrics["shogun_voom_knn_mcc"],
    ]
    x = np.arange(len(models))
    w = 0.36
    b1 = ax1.bar(x - w / 2, paper_vals, width=w, color="#94a3b8", label="Paper Table 2 (SMOTE)")
    b2 = ax1.bar(x + w / 2, audit_vals, width=w, color="#b91c1c", label="Leak-Free 3-Fold CV")
    for rect, v in zip(b1, paper_vals):
        ax1.text(rect.get_x() + rect.get_width() / 2, v + 0.016, f"{v:.2f}", ha="center", va="bottom", fontsize=8.0, color="#334155", fontweight="bold")
    for rect, v in zip(b2, audit_vals):
        ax1.text(rect.get_x() + rect.get_width() / 2, v + 0.016, f"{v:.2f}", ha="center", va="bottom", fontsize=8.0, color="#7f1d1d", fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(models, fontsize=8.4)
    ax1.set_ylim(0, 1.12)
    ax1.set_ylabel("MCC (Exact Table S1/S2)")
    ax1.set_title("A. Table 2 Inflation & Reversal", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="upper right", fontsize=8.0)

    labels_b = [
        f"SHOGUN-Voom\nRaw Zeros ({metrics['shogun_raw_zero_fraction']*100:.1f}%)",
        "SHOGUN-Raw\nBinary Presence",
        "Within-UNC\nRead-Count Floor",
    ]
    vals_b = [
        metrics["shogun_voom_raw_zeros_rf_mcc"],
        metrics["shogun_raw_binary_presence_rf_mcc"],
        metrics["unc_libsize_rf_mcc"],
    ]
    y_b = np.arange(len(labels_b))[::-1]
    ax2.barh(y_b, vals_b, color=["#b91c1c", "#64748b", "#0f766e"], height=0.52)
    for y, v in zip(y_b, vals_b):
        ax2.text(v + 0.018, y, f"{v:.3f}", va="center", fontweight="bold", fontsize=8.6, color="#0f172a")
    ax2.set_yticks(y_b)
    ax2.set_yticklabels(labels_b, fontsize=8.4)
    ax2.set_xlim(0, 0.96)
    ax2.set_xlabel("3-Fold GroupCase CV RF MCC")
    ax2.set_title("B. Zero-Cell Target Leakage", fontweight="bold", pad=8)
    return fig


def plot_layer3_transfer_collapse(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 3 (Technical): Exact Table S1/S2 cross-center & cross-assay transfer collapse."""
    _apply_style()
    regimes = ["In-Dist\nGroupCase CV", "WGS-Only LOCO\n(New Center)", "Same-Patient\nRNA → WGS", "Disjoint\nWGS → RNA"]
    series = [
        (
            "Kraken-Raw (Table S1)",
            [
                metrics["kraken_raw_rf_mcc"],
                metrics["kraken_raw_wgs_loco_rf_mcc"],
                metrics["kraken_raw_r2w_rf_mcc"],
                metrics["kraken_raw_w2r_rf_mcc"],
            ],
            "#475569",
        ),
        (
            "SHOGUN-Voom (Table S2)",
            [
                metrics["shogun_voom_rf_mcc"],
                metrics["shogun_voom_wgs_loco_rf_mcc"],
                metrics["shogun_voom_r2w_rf_mcc"],
                metrics["shogun_voom_w2r_rf_mcc"],
            ],
            "#b91c1c",
        ),
        (
            "SHOGUN-Raw (Sensitivity)",
            [
                metrics["shogun_raw_rf_mcc"],
                metrics["shogun_raw_wgs_loco_rf_mcc"],
                metrics["shogun_raw_r2w_rf_mcc"],
                metrics["shogun_raw_w2r_rf_mcc"],
            ],
            "#d97706",
        ),
    ]
    fig, ax = plt.subplots(figsize=(8.2, 3.4), constrained_layout=True)
    x = np.arange(len(regimes))
    w = 0.25
    for idx, (lbl, vals, col) in enumerate(series):
        bars = ax.bar(x + (idx - 1) * w, vals, width=w, color=col, label=lbl)
        for rect, v in zip(bars, vals):
            yt = (v + 0.018) if v >= 0 else (v - 0.050)
            ax.text(rect.get_x() + rect.get_width() / 2, yt, f"{v:.3f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax.axhline(0, color="#334155", linewidth=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(regimes, fontsize=8.8)
    ax.set_ylim(-0.11, 0.96)
    ax.set_ylabel("Random Forest MCC")
    ax.legend(frameon=False, loc="upper right", fontsize=8.5)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Leakage Inflation & Real-World Collapse",
        "caption": "Chen et al.'s #1 SHOGUN model drops from 0.89 to 0.56 once pre-CV oversampling is removed; empty raw-zero cells alone score 0.77, while held-out hospitals (0.07) and same-patient RNA → DNA (0.03) collapse near the read-count floor (0.01).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_smote_and_zero_leakage.png",
        "title": "Figure 2 · Pre-CV SMOTE Inflation & SHOGUN-Voom Raw-Zero Leakage",
        "caption": "Left: Leak-free 3-fold GroupCase CV drops Table 2 kNN by −0.441 (Kraken-Raw) and −0.327 (SHOGUN-Voom), reversing SHOGUN's winning algorithm. Right: Voom values at exact raw-zero cells (85.9% of cells) score MCC 0.774 vs. 0.558 for raw binary presence.",
        "func": "plot_layer2_smote_and_zero_leakage",
    },
    {
        "layer": 3,
        "filename": "fig3_layer3_transfer_collapse.png",
        "title": "Figure 3 · Cross-Center (WGS LOCO) & Cross-Assay Transfer Across All 3 Matrices",
        "caption": "Both Kraken-Raw (Table S1) and SHOGUN-Voom / SHOGUN-Raw (Table S2) collapse from in-distribution MCC 0.74–0.82 to near-chance across held-out WGS centers and across RNA-Seq vs. WGS of the exact same patients.",
        "func": "plot_layer3_transfer_collapse",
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
