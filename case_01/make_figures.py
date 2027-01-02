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
            "font.size": 10.0,
            "axes.titlesize": 10.4,
            "axes.labelsize": 9.6,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
        }
    )


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): SHOGUN & Kraken headline claims vs. independent real-world tests."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.2, 3.8), constrained_layout=True)
    labels = [
        "Published #1 Model (SHOGUN kNN)\nTable 2 (Weka 10-fold + SMOTE)",
        "Independent 5-NN Alternative Fit\n3-fold patient-grouped (no SMOTE)",
        "Nonzero-Masked Voom (85.9% raw zeros)\nNonzeros → fold median (vs. 0.56 bin.)",
        "Held-Out Seq. Centers (SHOGUN RF)\nPatient-disjoint WGS (N=3,426)",
        "Same Patients: RNA → DNA\nSHOGUN-Voom RF (2,976 / 1,381 ppl)",
        "Total Read-Count Only (UNC)\nSeparate-cohort floor (N=10,835)",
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
        if v >= 0.75:
            ax.text(v - 0.020, yi, f"{v:.2f}", va="center", ha="right", fontweight="bold", fontsize=9.5, color="white")
        else:
            ax.text(v + 0.018, yi, f"{v:.2f}", va="center", ha="left", fontweight="bold", fontsize=9.5, color="#0f172a")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.5)
    ax.set_xlim(0, 1.00)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Chance-Corrected Classification Score (MCC: 0 = Chance, <0 Possible, 1 = Perfect)")
    return fig


def plot_layer2_smote_and_zero_leakage(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Table 2 SMOTE inflation & SHOGUN raw-zero leakage."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(7.45, 4.0), gridspec_kw={"width_ratios": [1.45, 1.0]}, constrained_layout=True
    )

    models = ["Kraken\nRF\n(582)", "Kraken\nkNN\n(682)", "SHOGUN\nRF\n(146)", "SHOGUN\nkNN\n(277)"]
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
    b1 = ax1.bar(x - w / 2, paper_vals, width=w, color="#94a3b8", hatch="///", edgecolor="white", label="Paper Table 2 (SMOTE)")
    b2 = ax1.bar(x + w / 2, audit_vals, width=w, color="#b91c1c", edgecolor="white", label="Indep. Grouped 3-Fold")
    for rect, v in zip(b1, paper_vals):
        ax1.text(rect.get_x() + rect.get_width() / 2, v + 0.014, f"{v:.2f}", ha="center", va="bottom", fontsize=9.2, color="#334155", fontweight="bold")
    for rect, v in zip(b2, audit_vals):
        ax1.text(rect.get_x() + rect.get_width() / 2, v + 0.014, f"{v:.2f}", ha="center", va="bottom", fontsize=9.2, color="#7f1d1d", fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(models, fontsize=9.2)
    ax1.set_ylim(0, 1.00)
    ax1.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax1.set_ylabel("MCC (Exact Table S1/S2)")
    ax1.set_title("A. Table 2 vs. Independent Fit", fontweight="bold", pad=26)
    ax1.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=2, fontsize=9.0)

    labels_b = [
        f"Nonzero-Masked Voom\n({metrics['shogun_raw_zero_fraction']*100:.1f}% raw zeros kept)",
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
        if v >= 0.70:
            ax2.text(v - 0.022, y, f"{v:.3f}", va="center", ha="right", fontweight="bold", fontsize=9.5, color="white")
        else:
            ax2.text(v + 0.018, y, f"{v:.3f}", va="center", ha="left", fontweight="bold", fontsize=9.5, color="#0f172a")
    ax2.set_yticks(y_b)
    ax2.set_yticklabels(labels_b, fontsize=9.5)
    ax2.set_xlim(0, 1.00)
    ax2.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.set_xlabel("3-Fold GroupCase CV RF MCC")
    ax2.set_title("B. Nonzero-Masked vs. Binary", fontweight="bold", pad=24)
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
    fig, ax = plt.subplots(figsize=(7.5, 3.8), constrained_layout=True)
    x = np.arange(len(regimes))
    w = 0.26
    hatches = ["", "///", "..."]
    for idx, (lbl, vals, col) in enumerate(series):
        bars = ax.bar(x + (idx - 1) * w, vals, width=w, color=col, hatch=hatches[idx], edgecolor="white", label=lbl)
        for rect, v in zip(bars, vals):
            yt = (v + 0.018) if v >= 0 else (v - 0.064)
            ax.text(rect.get_x() + rect.get_width() / 2, yt, f"{v:.2f}", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    ax.axhline(0, color="#334155", linewidth=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(regimes, fontsize=9.5)
    ax.set_ylim(-0.14, 1.00)
    ax.set_ylabel("Random Forest MCC")
    ax.legend(frameon=False, loc="upper right", fontsize=9.5)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Independent Refit, Nonzero-Masked Voom & Collapse",
        "caption": "Chance-corrected classification scores (MCC: 0 = chance, <0 possible, 1 = perfect). Chen et al.'s #1 SHOGUN model drops from 0.89 to 0.56 (−37% relative MCC) under our independent patient-grouped 5-NN fit without oversampling; replacing nonzero positions with training-fold medians while retaining SHOGUN-Voom values at the 85.9% raw-zero positions in top-277 scores 0.77 (vs. 0.56 raw binary presence, which preserves the detection pattern), while patient-disjoint held-out WGS centers (0.02) and same-patient RNA → DNA (0.03) fall near the UNC read-count floor (0.01).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_smote_and_zero_leakage.png",
        "title": "Figure 2 · Independent Alternative Fit & Nonzero-Masked Voom vs. Binary Presence",
        "caption": "Left: Independent unshuffled 3-fold patient-grouped CV without oversampling lowers Table 2 kNN MCC by −0.441 (Kraken-Raw) and −0.327 (SHOGUN-Voom, trailing RF). Right: Replacing nonzero positions with training-fold medians in both partitions while retaining SHOGUN-Voom values at raw-zero positions (85.9% of top-277; 97.3% full table; detection pattern preserved) scores MCC 0.773 (78.6% ACC) vs. 0.558 for raw binary presence (+0.214).",
        "func": "plot_layer2_smote_and_zero_leakage",
    },
    {
        "layer": 3,
        "filename": "fig3_layer3_transfer_collapse.png",
        "title": "Figure 3 · Patient-Disjoint Cross-Center (WGS LOCO) & Cross-Assay Transfer",
        "caption": "Both Kraken-Raw (Table S1) and SHOGUN-Voom / SHOGUN-Raw (Table S2) collapse from pooled GroupCase CV (MCC 0.74–0.82) to near-chance across patient-disjoint held-out WGS centers (24 WGS cancer types; RF MCC 0.010, 0.016, 0.055) and across RNA-Seq vs. WGS of the same patients (4,473 rows / 1,979 people Kraken; 2,976 rows / 1,381 people SHOGUN).",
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
