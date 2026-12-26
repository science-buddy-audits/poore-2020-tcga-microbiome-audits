#!/usr/bin/env python3
"""Generate audit figures for Case 01 (Chen et al., Front. Mol. Biosci. 2020)."""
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


def plot_smote_and_zero_leakage(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    kr = metrics["kraken_raw_exact_mrmr_groupcase_cv"]
    sh = metrics["shogun_voom_exact_mrmr_groupcase_cv"]
    zl = metrics["shogun_voom_raw_zeros_only_leakage"]
    unc = metrics["within_unc_groupcase_libsize_baseline"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 4.6), constrained_layout=True)

    models = ["Kraken-Raw\nRF (top-582)", "Kraken-Raw\nkNN (top-682)", "SHOGUN-Voom\nRF (top-146)", "SHOGUN-Voom\nkNN (top-277)"]
    paper_vals = [kr["paper_rf_top582_mcc"], kr["paper_knn_top682_mcc"], sh["paper_rf_top146_mcc"], sh["paper_knn_top277_mcc"]]
    audit_vals = [kr["rf_mcc"], kr["knn_mcc"], sh["rf_mcc"], sh["knn_mcc"]]
    x = np.arange(len(models))
    w = 0.34
    b1 = ax1.bar(x - w / 2, paper_vals, width=w, color="#94a3b8", label="Paper Table 2 (Pre-CV SMOTE)")
    b2 = ax1.bar(x + w / 2, audit_vals, width=w, color="#b91c1c", label="Leak-Free 3-Fold GroupCase CV")
    for rect, v in zip(b1, paper_vals):
        ax1.text(rect.get_x() + rect.get_width() / 2, v + 0.015, f"{v:.3f}", ha="center", va="bottom", fontsize=8.5, color="#334155", fontweight="bold")
    for rect, v in zip(b2, audit_vals):
        ax1.text(rect.get_x() + rect.get_width() / 2, v + 0.015, f"{v:.3f}", ha="center", va="bottom", fontsize=8.5, color="#7f1d1d", fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(models, fontsize=8.8)
    ax1.set_ylim(0, 1.05)
    ax1.set_ylabel("Matthews Correlation Coefficient (MCC)")
    ax1.set_title("A. Table 2 Inflation & SHOGUN Algorithm Reversal", fontweight="bold", pad=10)
    ax1.legend(frameon=False, loc="upper right", fontsize=8.5)

    labels_b = [
        f"SHOGUN-Voom\nRaw Zeros Only ({zl['raw_zero_fraction']*100:.1f}%)",
        "SHOGUN-Raw\nBinary Presence",
        "Within-UNC Control\nLibrary Size Only",
    ]
    vals_b = [zl["voom_at_raw_zeros_rf_mcc"], zl["raw_binary_presence_rf_mcc"], unc["rf_mcc"]]
    y_b = np.arange(len(labels_b))[::-1]
    ax2.barh(y_b, vals_b, color=["#b91c1c", "#64748b", "#0f766e"], height=0.52)
    for y, v in zip(y_b, vals_b):
        ax2.text(v + 0.018, y, f"MCC {v:.3f}", va="center", fontweight="bold", color="#0f172a")
    ax2.set_yticks(y_b)
    ax2.set_yticklabels(labels_b, fontsize=9)
    ax2.set_xlim(0, 0.98)
    ax2.set_xlabel("3-Fold GroupCase CV RF MCC")
    ax2.set_title("B. Target Leakage Into Exact Raw-Zero Cells", fontweight="bold", pad=10)
    return fig


def plot_transfer_collapse(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    kr = metrics["kraken_raw_exact_mrmr_groupcase_cv"]
    sh = metrics["shogun_voom_exact_mrmr_groupcase_cv"]
    sr_cv = metrics["shogun_raw_sensitivity_groupcase_cv"]
    kr_t = metrics["kraken_raw_exact_mrmr_transfer"]
    sh_t = metrics["shogun_voom_exact_mrmr_transfer"]
    sr_t = metrics["shogun_raw_sensitivity_transfer"]

    regimes = ["In-Dist\nGroupCase CV", "WGS-Only LOCO\n(New Center)", "Same-Patient\nRNA → WGS", "Disjoint\nWGS → RNA"]
    series = [
        ("Kraken-Raw (Table S1)", [kr["rf_mcc"], kr_t["wgs_only_loco_rf_mcc"], kr_t["rna_to_wgs_rf_mcc"], kr_t["disjoint_wgs_to_rna_rf_mcc"]], "#475569"),
        ("SHOGUN-Voom (Table S2)", [sh["rf_mcc"], sh_t["wgs_only_loco_rf_mcc"], sh_t["rna_to_wgs_rf_mcc"], sh_t["disjoint_wgs_to_rna_rf_mcc"]], "#b91c1c"),
        ("SHOGUN-Raw (Sensitivity)", [sr_cv["rf_mcc"], sr_t["wgs_only_loco_rf_mcc"], sr_t["rna_to_wgs_rf_mcc"], sr_t["disjoint_wgs_to_rna_rf_mcc"]], "#d97706"),
    ]
    fig, ax = plt.subplots(figsize=(10.5, 4.4), constrained_layout=True)
    x = np.arange(len(regimes))
    w = 0.25
    for idx, (lbl, vals, col) in enumerate(series):
        bars = ax.bar(x + (idx - 1) * w, vals, width=w, color=col, label=lbl)
        for rect, v in zip(bars, vals):
            yt = (v + 0.018) if v >= 0 else (v - 0.045)
            ax.text(rect.get_x() + rect.get_width() / 2, yt, f"{v:.3f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax.axhline(0, color="#334155", linewidth=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(regimes, fontsize=9.2)
    ax.set_ylim(-0.10, 0.96)
    ax.set_ylabel("Random Forest MCC")
    ax.set_title("Exact Table S1/S2 Classifiers Collapse Across Centers & Assays", fontweight="bold", pad=10)
    ax.legend(frameon=False, loc="upper right")
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "filename": "fig1_smote_and_zero_leakage.png",
        "title": "1. Pre-CV SMOTE Inflation & SHOGUN Voom Raw-Zero Leakage",
        "caption": "Removing pre-CV SMOTE collapses Table 2 kNN (0.804→0.363 Kraken-Raw; 0.889→0.562 SHOGUN-Voom), while Voom values at exact raw-zero cells alone achieve MCC 0.774.",
        "func": "plot_smote_and_zero_leakage",
    },
    {
        "filename": "fig2_transfer_collapse.png",
        "title": "2. Cross-Center (WGS LOCO) & Same-Patient Cross-Assay Collapse",
        "caption": "Both Kraken-Raw and SHOGUN-Voom collapse to near-chance across held-out sequencing centers and across RNA-Seq vs. WGS DNA of the exact same patients.",
        "func": "plot_transfer_collapse",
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
