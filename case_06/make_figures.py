#!/usr/bin/env python3
"""Generate 300-DPI tiered audit figures for Case 06 (J. Transl. Med. 2023, NSCLC Blood MAPS)."""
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
    """Layer 1 (Plain-English): Random noise beats MAPS; leak-free CV falls below coin flip."""
    _apply_style()
    ins = metrics["insample_reproduction"]
    perm = metrics["null_permutation_100"]
    cv = metrics["nested_cv_5x5_patient_grouped"]

    fig, ax = plt.subplots(figsize=(8.0, 3.2), constrained_layout=True)
    labels = [
        "100x Shuffled Random Outcomes\nSame screening pipeline (p = 0.604)",
        "Published MAPS Blood Signature\nIn-sample fit (98 patients, 32 deaths)",
        "Leak-Free Cross-Validation\nAuthor pipeline (held-out patients)",
        "Leak-Free Cross-Validation\nRidge top-50 (held-out patients)",
    ]
    vals = [
        perm["median_c_index"],
        ins["c_index"],
        cv["author_pipeline_leak_free"]["c_mean"],
        cv["ridge_top50_leak_free"]["c_mean"],
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#d97706", "#64748b", "#b91c1c", "#991b1b"], height=0.56)
    ax.axvline(0.5, color="#334155", linestyle=":", linewidth=1.1)
    for yi, v in zip(y, vals):
        ax.text(
            v + 0.015, yi, f"C = {v:.3f}", va="center", fontweight="bold", fontsize=9.2, color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlim(0, 1.05)
    ax.set_xlabel("Survival Concordance Index (0.50 = Coin Flip, 1.00 = Perfect)")
    return fig


def plot_layer2_noise_vs_nested_cv(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Full C-index & 1y/3y/5y time-dependent AUC audit."""
    _apply_style()
    ins = metrics["insample_reproduction"]
    perm = metrics["null_permutation_100"]
    cv = metrics["nested_cv_5x5_patient_grouped"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    labels_a = [
        "100x Pure Noise\n(p=0.604)",
        "Published MAPS\n(In-Sample)",
        "Leaked Fixed-14\nCV",
        "Leak-Free CV\n(Author)",
        "Leak-Free CV\n(Exact p<0.05)",
        "Leak-Free CV\n(Ridge Top-50)",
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
    ax1.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    for y, v in zip(y_a, vals_a):
        ax1.text(v + 0.018, y, f"{v:.3f}", va="center", fontweight="bold", fontsize=8.2, color="#0f172a")
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=8.0)
    ax1.set_xlim(0, 1.06)
    ax1.set_xlabel("Concordance Index (0.50 = Chance)")
    ax1.set_title("A. Noise vs. Leak-Free Nested CV", fontweight="bold", pad=8)

    horizons = ["1-Year", "3-Year", "5-Year"]
    x = np.arange(3)
    w = 0.26
    s1 = [perm["median_auc_1y"], perm["median_auc_3y"], perm["median_auc_5y"]]
    s2 = [ins["auc_1y"], ins["auc_3y"], ins["auc_5y"]]
    s3 = [cv["author_pipeline_leak_free"]["auc1"], cv["author_pipeline_leak_free"]["auc3"], cv["author_pipeline_leak_free"]["auc5"]]
    for idx, (vals, col, lbl) in enumerate([(s1, "#d97706", "Pure Noise Median"), (s2, "#64748b", "In-Sample MAPS"), (s3, "#b91c1c", "Leak-Free Nested CV")]):
        bars = ax2.bar(x + (idx - 1) * w, vals, width=w, color=col, label=lbl)
        for r, v in zip(bars, vals):
            ax2.text(
                r.get_x() + r.get_width() / 2, v + 0.018, f"{v:.2f}", ha="center", va="bottom",
                fontsize=7.8, fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
            )
    ax2.axhline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    ax2.set_xticks(x)
    ax2.set_xticklabels(horizons, fontsize=8.8)
    ax2.set_ylim(0, 1.24)
    ax2.set_ylabel("Time-Dependent ROC AUC")
    ax2.set_title("B. 1/3/5-Year Survival AUCs", fontweight="bold", pad=8)
    ax2.legend(frameon=False, loc="upper right", fontsize=8.0)
    return fig


def plot_layer3_raw_sparsity(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 3 (Technical): Raw-read exact-zero sparsity across all 14 MAPS blood genera."""
    _apply_style()
    sp = metrics["raw_sparsity_and_decontamination"]
    ordered = sorted(sp["raw_zero_fractions"].items(), key=lambda kv: kv[1], reverse=True)
    fig, ax = plt.subplots(figsize=(8.2, 4.0), constrained_layout=True)
    y = np.arange(len(ordered))[::-1]
    vals = [v * 100 for _, v in ordered]
    cols = ["#b91c1c" if v >= 50 else "#64748b" for v in vals]
    ax.barh(y, vals, color=cols, height=0.62)
    ax.axvline(50, color="#334155", linestyle="--", linewidth=0.9)
    for yi, v in zip(y, vals):
        ax.text(
            v + 1.4, yi, f"{v:.1f}%", va="center", fontsize=8.2, fontweight="bold",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )
    ax.set_yticks(y)
    ax.set_yticklabels([k.replace("g__", "") for k, _ in ordered], fontsize=8.4)
    ax.set_xlim(0, 108)
    ax.set_xlabel("% Exact Zero Reads in Raw Kraken Counts (Red = ≥50% Zero; Plate-Center: 5/14, Most-Stringent: 1/14)")
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Pure Random Noise Beats the Blood Signature",
        "caption": "Running 100 random survival shuffles through the exact same screening pipeline yields median C=0.886 (higher than the published 0.878, p=0.604), while leak-free cross-validation on held-out patients falls below a coin flip (C=0.41–0.47).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_noise_vs_nested_cv.png",
        "title": "Figure 2 · Permutation Null Ceiling vs. 5×5 Patient-Grouped Nested CV",
        "caption": "Across both overall C-index (left) and 1-, 3-, and 5-year survival AUCs (right), pure random noise matches or exceeds in-sample MAPS while leak-free nested CV collapses to chance.",
        "func": "plot_layer2_noise_vs_nested_cv",
    },
    {
        "layer": 3,
        "filename": "fig3_layer3_raw_sparsity.png",
        "title": "Figure 3 · Raw-Read Zero Sparsity Across All 14 MAPS Blood Genera",
        "caption": "Six of 14 MAPS blood genera are ≥50% exact zeros in raw Kraken counts (Andromedalikevirus 93.6%, Kozakia 90.8%); only 5/14 survive Plate-Center filtering and 1/14 survives Most-Stringent.",
        "func": "plot_layer3_raw_sparsity",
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
