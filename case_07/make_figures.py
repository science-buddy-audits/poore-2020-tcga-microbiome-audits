#!/usr/bin/env python3
"""Generate 300-DPI tiered audit figures for Case 07 (Zhou et al., Microbiology Spectrum 2023, LUSC)."""
from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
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
            "xtick.labelsize": 9.4,
            "ytick.labelsize": 9.4,
        }
    )


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): Global pre-selection lets shuffled labels score 0.856."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.8), constrained_layout=True)

    labels = [
        "Shuffled Labels (20x stress)\nGlobal pre-selection (n=105)",
        "Real Recurrence Labels\nGlobal pre-selection (n=105)",
        "Real Recurrence Labels\nTraining-fold selection (n=105)",
        "Available 19 Published Features\n5-fold cross-validation (n=105)",
    ]
    vals = [
        metrics["dfi3y_ml_random_label_20perm_leaky_auc"],
        metrics["dfi3y_ml_leaky_global_preselect_auc"],
        metrics["dfi3y_ml_strict_nested_5fold_auc"],
        metrics["dfi3y_ml_available_pub19_5fold_auc"],
    ]
    colors = ["#d97706", "#64748b", "#b91c1c", "#991b1b"]
    hatches = ["///", "", "", ""]
    y = np.arange(len(labels))[::-1]
    for yi, v, c, ht in zip(y, vals, colors, hatches):
        ax.barh(yi, v, color=c, hatch=ht, edgecolor="white", height=0.56)
        if v >= 0.70:
            if ht:
                ax.text(
                    v - 0.020, yi, f"AUROC {v:.3f}", va="center", ha="right",
                    fontweight="bold", fontsize=9.4, color="#0f172a",
                    bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.92),
                )
            else:
                ax.text(v - 0.020, yi, f"AUROC {v:.3f}", va="center", ha="right", fontweight="bold", fontsize=9.4, color="white")
        else:
            ax.text(
                v + 0.015, yi, f"AUROC {v:.3f}", va="center", ha="left", fontweight="bold", fontsize=9.4, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.5, alpha=0.90),
            )
    ax.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.4)
    ax.set_xlim(0, 1.00)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Pairwise Ranking Score (AUROC: 0.50 = Chance, <0.50 Possible, 1.00 = Perfect)")
    legend_handles = [
        Patch(facecolor="#d97706", edgecolor="white", hatch="///", label="Shuffled-label stress (hatched)"),
        Patch(facecolor="#64748b", edgecolor="white", label="Real-label global selection"),
        Patch(facecolor="#b91c1c", edgecolor="white", label="Real-label training-fold / fixed-19 CV"),
    ]
    ax.legend(handles=legend_handles, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=2, fontsize=9.0)
    return fig


def plot_layer2_preselection_and_cox_overfit(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): DFI/PFI pre-selection reconstruction & penalized Cox survival stress."""
    _apply_style()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 4.4), constrained_layout=True)

    ml_labels = [
        "Shuffled (20x)\nGlobal Pre-Sel.",
        "Real Labels\nGlobal Pre-Sel.",
        "Real Labels\nTrain-Fold Sel.",
        "Avail. 19 Feats\n5-Fold CV",
    ]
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
    for idx, (y, v1, v2) in enumerate(zip(y1, dfi_ml, pfi_ml)):
        ht = "///" if idx == 0 else ""
        ax1.barh(y + h / 2, v1, height=h, color="#b91c1c", hatch=ht, edgecolor="white")
        ax1.barh(y - h / 2, v2, height=h, color="#2563eb", hatch=ht, edgecolor="white")
        if v1 >= 0.70:
            if ht:
                ax1.text(
                    v1 - 0.020, y + h / 2, f"{v1:.2f}", va="center", ha="right",
                    fontsize=9.2, fontweight="bold", color="#0f172a",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.92),
                )
            else:
                ax1.text(v1 - 0.020, y + h / 2, f"{v1:.2f}", va="center", ha="right", fontsize=9.2, fontweight="bold", color="white")
        else:
            ax1.text(v1 + 0.015, y + h / 2, f"{v1:.2f}", va="center", ha="left", fontsize=9.2, fontweight="bold", color="#7f1d1d")
        if v2 >= 0.70:
            if ht:
                ax1.text(
                    v2 - 0.020, y - h / 2, f"{v2:.2f}", va="center", ha="right",
                    fontsize=9.2, fontweight="bold", color="#0f172a",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.92),
                )
            else:
                ax1.text(v2 - 0.020, y - h / 2, f"{v2:.2f}", va="center", ha="right", fontsize=9.2, fontweight="bold", color="white")
        else:
            ax1.text(v2 + 0.015, y - h / 2, f"{v2:.2f}", va="center", ha="left", fontsize=9.2, fontweight="bold", color="#1e3a8a")

    ax1.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    ax1.set_yticks(y1)
    ax1.set_yticklabels(ml_labels, fontsize=9.2)
    ax1.set_xlim(0, 1.00)
    ax1.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax1.set_ylim(-0.6, 3.6)
    ax1.set_xlabel("AUROC (0.50 = Chance)")
    ax1.set_title("A. Feature-Selection Audit", fontweight="bold", pad=42)
    h1 = [
        Patch(facecolor="#b91c1c", edgecolor="white", label="DFI-3yr (n=105)"),
        Patch(facecolor="#2563eb", edgecolor="white", label="PFI-3yr (n=182)"),
        Patch(facecolor="#94a3b8", edgecolor="white", hatch="///", label="Shuffled stress (hatched)"),
    ]
    ax1.legend(handles=h1, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=8.8)

    eps = ["OS\n(104/25)", "DSS\n(98/14)", "DFI\n(105/36)"]
    ep_keys = ["os", "dss", "dfi"]
    x2 = np.arange(3)
    w = 0.26
    noise_in = [metrics[f"dfi3y_cox_{k}_noise34_insample_4yr_km_auc"] for k in ep_keys]
    noise_oof = [metrics[f"dfi3y_cox_{k}_noise34_oof_4yr_km_auc"] for k in ep_keys]
    pub_oof = [metrics[f"dfi3y_cox_{k}_pub19_oof_4yr_km_auc"] for k in ep_keys]
    series = [
        (noise_in, "#d97706", "///", "34 Noise (Fitted)"),
        (noise_oof, "#64748b", "...", "34 Noise (Held-Out)"),
        (pub_oof, "#b91c1c", "", "Pub-19 (Held-Out)"),
    ]
    for idx, (vals, col, ht, lbl) in enumerate(series):
        bars = ax2.bar(x2 + (idx - 1) * w, vals, width=w, color=col, hatch=ht, edgecolor="white", label=lbl)
        for r, v in zip(bars, vals):
            cx = r.get_x() + r.get_width() / 2
            if v >= 0.70:
                ax2.text(
                    cx, v - 0.03, f"{v:.2f}", ha="center", va="top",
                    fontsize=9.0, fontweight="bold", color="#0f172a",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.92),
                )
            else:
                ax2.text(
                    cx, v + 0.02, f"{v:.2f}", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#0f172a",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.4, alpha=0.90),
                )
    ax2.axhline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    ax2.set_xticks(x2)
    ax2.set_xticklabels(eps, fontsize=9.2)
    ax2.set_ylim(0, 1.00)
    ax2.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.set_ylabel("4-Year KM AUROC")
    ax2.set_title("B. Penalized Cox Survival (DFI-3yr)", fontweight="bold", pad=42)
    ax2.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=8.8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Shuffled Labels Score 0.856 Under Global Pre-Selection",
        "caption": "In our Python reconstruction on the 105-patient DFI-3yr cohort, picking features across all patients before splitting lets 20 shuffled-label stress runs (hatched) average AUROC 0.856 (vs. real-label global selection 0.835). Restricting selection to training folds drops AUROC to 0.587, and the 19 available published features score 0.375.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_preselection_and_cox_overfit.png",
        "title": "Figure 2 · Feature-Selection Audit (DFI/PFI) & Penalized Cox 4-Year Survival (DFI-3yr)",
        "caption": "Left: Global pre-selection inflates 20 shuffled-label runs (hatched) to 0.856 (DFI-3yr) and 0.786 (PFI-3yr), whereas training-fold selection drops to 0.587 / 0.566 and available Pub-19 scores 0.375 / 0.536. Right: On DFI-3yr (OS 104/25, DSS 98/14, DFI 105/36), 34 Gaussian noise variables average 0.86 / 0.97 / 0.82 fitted but 0.44 / 0.52 / 0.46 held-out; separately, available Pub-19 held-out scores are 0.53 / 0.41 / 0.38.",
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
