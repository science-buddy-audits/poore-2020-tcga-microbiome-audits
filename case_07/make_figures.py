#!/usr/bin/env python3
"""Generate 300-DPI tiered audit figures for Case 07 (Zhou et al., Microbiology Spectrum 2023, LUSC)."""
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
    """Layer 1 (Plain-English): Leaky pre-selection makes random labels score 0.856."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.0, 3.2), constrained_layout=True)

    labels = [
        "Random Shuffled Labels (20x)\nWith leaky pre-selection (n=105)",
        "Real Recurrence Labels\nWith leaky pre-selection (n=105)",
        "Real Recurrence Labels\nStrict leak-free nested CV (n=105)",
        "Published 19 Available Features\nLeak-free 5-fold CV (n=105)",
    ]
    vals = [
        metrics["dfi3y_ml_random_label_20perm_leaky_auc"],
        metrics["dfi3y_ml_leaky_global_preselect_auc"],
        metrics["dfi3y_ml_strict_nested_5fold_auc"],
        metrics["dfi3y_ml_available_pub19_5fold_auc"],
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#d97706", "#64748b", "#b91c1c", "#991b1b"], height=0.56)
    ax.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    for yi, v in zip(y, vals):
        ax.text(v + 0.015, yi, f"AUC {v:.3f}", va="center", fontweight="bold", fontsize=9.2, color="#0f172a")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlim(0, 1.04)
    ax.set_xlabel("Recurrence / Metastasis Classification AUC (0.50 = Coin Flip, 1.00 = Perfect)")
    return fig


def plot_layer2_preselection_and_cox_overfit(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): DFI/PFI pre-selection leakage & 34-feature Cox overfitting."""
    _apply_style()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    ml_labels = ["Random (20x)\nLeaky Pre-Sel.", "Real Labels\nLeaky Pre-Sel.", "Real Labels\nNested 5-Fold", "Pub. 19 Feats\n5-Fold CV"]
    dfi_ml = [
        metrics["dfi3y_ml_random_label_20perm_leaky_auc"],
        metrics["dfi3y_ml_leaky_global_preselect_auc"],
        metrics["dfi3y_ml_strict_nested_5fold_auc"],
        metrics["dfi3y_ml_available_pub19_5fold_auc"],
    ]
    pfi_ml = [
        metrics["pfi3y_ml_random_label_20perm_leaky_auc"],
        metrics["pfi3y_ml_leaky_global_preselect_auc"],
        metrics["pfi3y_ml_strict_nested_5fold_auc"],
        metrics["pfi3y_ml_available_pub19_5fold_auc"],
    ]
    y1 = np.arange(len(ml_labels))[::-1]
    h = 0.34
    ax1.barh(y1 + h / 2, dfi_ml, height=h, color="#b91c1c", label="DFI-3yr (n=105)")
    ax1.barh(y1 - h / 2, pfi_ml, height=h, color="#d97706", label="PFI-3yr (n=182)")
    ax1.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    for y, v1, v2 in zip(y1, dfi_ml, pfi_ml):
        ax1.text(v1 + 0.015, y + h / 2, f"{v1:.2f}", va="center", fontsize=8.0, fontweight="bold", color="#7f1d1d")
        ax1.text(v2 + 0.015, y - h / 2, f"{v2:.2f}", va="center", fontsize=8.0, fontweight="bold", color="#92400e")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(ml_labels, fontsize=8.2)
    ax1.set_xlim(0, 1.04)
    ax1.set_xlabel("ROC AUC (0.50 = Chance)")
    ax1.set_title("A. Pre-Selection Leakage Audit", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="lower right", fontsize=8.0)

    eps = ["OS\n(EPV=0.74)", "DSS\n(EPV=0.41)", "DFI\n(EPV=1.06)"]
    ep_keys = ["os", "dss", "dfi"]
    x2 = np.arange(3)
    w = 0.25
    noise_in = [metrics[f"dfi3y_cox_{k}_noise34_insample_4yr_km_auc"] for k in ep_keys]
    pub_in = [metrics[f"dfi3y_cox_{k}_pub19_insample_4yr_km_auc"] for k in ep_keys]
    pub_oof = [metrics[f"dfi3y_cox_{k}_pub19_oof_4yr_km_auc"] for k in ep_keys]
    for idx, (vals, col, lbl) in enumerate([(noise_in, "#d97706", "34 Noise (In-Sample)"), (pub_in, "#64748b", "Pub-19 (In-Sample)"), (pub_oof, "#b91c1c", "Pub-19 (OOF)")]):
        bars = ax2.bar(x2 + (idx - 1) * w, vals, width=w, color=col, label=lbl)
        for r, v in zip(bars, vals):
            ax2.text(r.get_x() + r.get_width() / 2, v + 0.018, f"{v:.2f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax2.axhline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    ax2.set_xticks(x2)
    ax2.set_xticklabels(eps, fontsize=8.4)
    ax2.set_ylim(0, 1.24)
    ax2.set_ylabel("4-Year KM ROC AUC")
    ax2.set_title("B. Overparameterized Cox (34 Feats)", fontweight="bold", pad=8)
    ax2.legend(frameon=False, loc="upper right", fontsize=7.8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Random Labels Beat Leak-Free Models",
        "caption": "Because the authors' ML pipeline selects features before cross-validation, 20 random-label shuffles achieve AUC 0.856—higher than real labels (0.835)—while leak-free nested CV drops to 0.587 (published 19 features: 0.375).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_preselection_and_cox_overfit.png",
        "title": "Figure 2 · Pre-Selection Leakage Across DFI/PFI & Overparameterized Cox Survival",
        "caption": "Left: Leaky pre-selection inflates random labels to 0.856 (DFI) and 0.786 (PFI). Right: 34 Gaussian noise features hit 4-year in-sample KM AUCs of 0.82–0.97 while leak-free OOF collapses to 0.38–0.53.",
        "func": "plot_layer2_preselection_and_cox_overfit",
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
