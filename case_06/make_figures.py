#!/usr/bin/env python3
"""Generate audit figures for Case 06 (J. Transl. Med. 2023, NSCLC Blood MAPS)."""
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


def plot_noise_vs_nested_cv(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    ins = metrics["insample_reproduction"]
    perm = metrics["null_permutation_100"]
    cv = metrics["nested_cv_5x5_patient_grouped"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 4.7), constrained_layout=True)

    labels_a = [
        "100x Pure Noise Perm\n(Same Pipeline, p=0.604)",
        "Published MAPS\n(In-Sample Fit)",
        "Leaked Fixed-14 CV\n(Pre-Selected Features)",
        "Leak-Free Nested CV\n(Author Pipeline)",
        "Leak-Free Nested CV\n(Exact p<0.05 Screen)",
        "Leak-Free Nested CV\n(Ridge Top-50)",
    ]
    vals_a = [
        perm["median_c_index"],
        ins["c_index"],
        cv["leaked_fixed14_cv"]["c_mean"],
        cv["author_pipeline_leak_free"]["c_mean"],
        cv["exact_p05_leak_free"]["c_mean"],
        cv["ridge_top50_leak_free"]["c_mean"],
    ]
    y_a = np.arange(len(labels_a))[::-1]
    ax1.barh(y_a, vals_a, color=["#d97706", "#64748b", "#94a3b8", "#b91c1c", "#dc2626", "#991b1b"], height=0.58)
    ax1.axvline(0.5, color="#334155", linestyle=":", linewidth=1.1)
    for y, v in zip(y_a, vals_a):
        ax1.text(v + 0.015, y, f"C = {v:.3f}", va="center", fontweight="bold", color="#0f172a")
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=8.6)
    ax1.set_xlim(0, 1.06)
    ax1.set_xlabel("Concordance Index (0.50 = Coin Flip)")
    ax1.set_title("A. Pure Noise Beats MAPS; Leak-Free CV Collapses Below 0.50", fontweight="bold", pad=10)

    horizons = ["1-Year AUC", "3-Year AUC", "5-Year AUC"]
    x = np.arange(3)
    w = 0.26
    s1 = [perm["median_auc_1y"], perm["median_auc_3y"], perm["median_auc_5y"]]
    s2 = [ins["auc_1y"], ins["auc_3y"], ins["auc_5y"]]
    s3 = [cv["author_pipeline_leak_free"]["auc1"], cv["author_pipeline_leak_free"]["auc3"], cv["author_pipeline_leak_free"]["auc5"]]
    for idx, (vals, col, lbl) in enumerate([(s1, "#d97706", "Pure Noise Median"), (s2, "#64748b", "In-Sample MAPS"), (s3, "#b91c1c", "Leak-Free Nested CV")]):
        bars = ax2.bar(x + (idx - 1) * w, vals, width=w, color=col, label=lbl)
        for r, v in zip(bars, vals):
            ax2.text(r.get_x() + r.get_width() / 2, v + 0.018, f"{v:.2f}", ha="center", va="bottom", fontsize=8.2, fontweight="bold")
    ax2.axhline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    ax2.set_xticks(x)
    ax2.set_xticklabels(horizons, fontsize=9.2)
    ax2.set_ylim(0, 1.20)
    ax2.set_ylabel("Time-Dependent ROC AUC")
    ax2.set_title("B. Time-Dependent AUCs: Noise vs In-Sample vs Nested CV", fontweight="bold", pad=10)
    ax2.legend(frameon=False, loc="upper right", fontsize=8.4)
    return fig


def plot_raw_sparsity(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    sp = metrics["raw_sparsity_and_decontamination"]
    ordered = sorted(sp["raw_zero_fractions"].items(), key=lambda kv: kv[1], reverse=True)
    fig, ax = plt.subplots(figsize=(10.2, 4.6), constrained_layout=True)
    y = np.arange(len(ordered))[::-1]
    vals = [v * 100 for _, v in ordered]
    cols = ["#b91c1c" if v >= 50 else "#64748b" for v in vals]
    ax.barh(y, vals, color=cols, height=0.62)
    ax.axvline(50, color="#334155", linestyle="--", linewidth=0.9)
    for yi, v in zip(y, vals):
        ax.text(v + 1.2, yi, f"{v:.1f}%", va="center", fontsize=8.4, fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels([k.replace("g__", "") for k, _ in ordered], fontsize=8.8)
    ax.set_xlim(0, 108)
    ax.set_xlabel("% Exact Zero Reads in Raw Kraken Counts (Red = ≥50% Zero)")
    ax.set_title(
        f"Raw Sparsity of 14 MAPS Genera (Plate-Center Retained: {sp['plate_center_retained']}/14; Most-Stringent: {sp['most_stringent_retained']}/14)",
        fontweight="bold",
        pad=10,
    )
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "filename": "fig1_noise_vs_nested_cv.png",
        "title": "1. Pure-Noise Permutation Ceiling vs. Leak-Free Nested CV Collapse",
        "caption": "100 random survival permutations through the exact same pipeline achieve median C=0.886 (empirical p=0.604 vs published 0.878), while leak-free 5×5 patient-grouped nested CV collapses to C=0.462–0.473.",
        "func": "plot_noise_vs_nested_cv",
    },
    {
        "filename": "fig2_raw_sparsity.png",
        "title": "2. Raw-Read Sparsity of the 14 MAPS Blood Genera",
        "caption": "6 of 14 MAPS signature genera are ≥50% exact zeros in raw Kraken counts (Andromedalikevirus 93.6%, Kozakia 90.8%); only 1/14 survives Most-Stringent filtering.",
        "func": "plot_raw_sparsity",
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
