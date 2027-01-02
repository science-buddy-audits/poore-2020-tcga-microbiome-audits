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

RAW_ZERO_LABELS: list[tuple[str, str]] = [
    ("raw_zero_frac_andromedalikevirus", "Andromedalikevirus"),
    ("raw_zero_frac_kozakia", "Kozakia"),
    ("raw_zero_frac_anaerobacillus", "Anaerobacillus"),
    ("raw_zero_frac_parascardovia", "Parascardovia"),
    ("raw_zero_frac_demequina", "Demequina"),
    ("raw_zero_frac_ewingella", "Ewingella"),
    ("raw_zero_frac_hirschia", "Hirschia"),
    ("raw_zero_frac_candidatus_babela", "Candidatus_Babela"),
    ("raw_zero_frac_desulfuromonas", "Desulfuromonas"),
    ("raw_zero_frac_agreia", "Agreia"),
    ("raw_zero_frac_methanotorris", "Methanotorris"),
    ("raw_zero_frac_blastococcus", "Blastococcus"),
    ("raw_zero_frac_anaeromusa", "Anaeromusa"),
    ("raw_zero_frac_natronococcus", "Natronococcus"),
]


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
    """Layer 1 (Plain-English): Shuffled stress test vs. in-sample MAPS and grouped 5x5 CV refits."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.7), constrained_layout=True)
    labels = [
        "100× Shuffled Stress Test\nModified pipeline (60/100 ≥ obs.)",
        "Published MAPS Blood Score\nIn-sample (28 unique deaths,\n32 event rows / 109 aliquots)",
        "Grouped 5×5 CV (Audit Refit)\n≤36→14 in-fold selection",
        "Grouped 5×5 CV (Ridge Top-50)\nL2-penalized in-fold selection",
    ]
    vals = [
        metrics["null_perm_median_c_index"],
        metrics["insample_c_index"],
        metrics["cv_author_c_mean"],
        metrics["cv_ridge_top50_c_mean"],
    ]
    y = np.arange(len(labels))[::-1]
    colors = ["#d97706", "#64748b", "#b91c1c", "#991b1b"]
    hatches = ["///", "", "", ""]
    edgecolors = ["#78350f", "#334155", "#7f1d1d", "#450a0a"]
    bars = ax.barh(y, vals, color=colors, edgecolor=edgecolors, linewidth=0.8, height=0.56)
    for bar, h in zip(bars, hatches):
        if h:
            bar.set_hatch(h)
    ax.axvline(0.5, color="#334155", linestyle=":", linewidth=1.1)
    for yi, v, h in zip(y, vals, hatches):
        if v >= 0.70:
            if h:
                ax.text(
                    v - 0.020, yi, f"C = {v:.3f}", va="center", ha="right", fontweight="bold",
                    fontsize=9.4, color="#0f172a",
                    bbox=dict(facecolor="white", edgecolor="none", pad=1.2, alpha=0.92),
                )
            else:
                ax.text(v - 0.020, yi, f"C = {v:.3f}", va="center", ha="right", fontweight="bold", fontsize=9.4, color="white")
        else:
            ax.text(
                v + 0.015, yi, f"C = {v:.3f}", va="center", ha="left", fontweight="bold", fontsize=9.4, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
            )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.2)
    ax.set_xlim(0, 1.00)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Survival Concordance Index (0.50 = Chance, 1.00 = Perfect)")
    return fig


def plot_layer2_noise_vs_nested_cv(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Full C-index & 1y/3y/5y time-dependent AUC audit."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 4.1), constrained_layout=True)

    labels_a = [
        "100× Shuffled Stress\n(60/100 ≥ obs.)",
        "Published MAPS\n(In-Sample)",
        "Pre-Selected 14\nCV (Leaked)",
        "Grouped CV\n(Audit ≤36→14)",
        "Grouped CV\n(p<0.05 Refit)",
        "Grouped CV\n(Ridge Top-50)",
    ]
    vals_a = [
        metrics["null_perm_median_c_index"],
        metrics["insample_c_index"],
        metrics["cv_leaked_fixed14_c_mean"],
        metrics["cv_author_c_mean"],
        metrics["cv_exact_p05_c_mean"],
        metrics["cv_ridge_top50_c_mean"],
    ]
    y_a = np.arange(len(labels_a))[::-1]
    bar_cols_a = ["#d97706", "#64748b", "#94a3b8", "#b91c1c", "#dc2626", "#991b1b"]
    edge_cols_a = ["#78350f", "#334155", "#475569", "#7f1d1d", "#991b1b", "#450a0a"]
    hatches_a = ["///", "", "", "", "", ""]
    bars_a = ax1.barh(y_a, vals_a, color=bar_cols_a, edgecolor=edge_cols_a, linewidth=0.8, height=0.58)
    for bar, h in zip(bars_a, hatches_a):
        if h:
            bar.set_hatch(h)
    ax1.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    for y, v, c, h in zip(y_a, vals_a, bar_cols_a, hatches_a):
        if v >= 0.70:
            if h:
                ax1.text(
                    v - 0.022, y, f"{v:.3f}", va="center", ha="right", fontweight="bold",
                    fontsize=9.4, color="#0f172a",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.92),
                )
            else:
                txt_col = "#0f172a" if c == "#94a3b8" else "white"
                ax1.text(v - 0.022, y, f"{v:.3f}", va="center", ha="right", fontweight="bold", fontsize=9.4, color=txt_col)
        else:
            ax1.text(
                v + 0.018, y, f"{v:.3f}", va="center", ha="left", fontweight="bold", fontsize=9.4, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.8),
            )
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=9.2)
    ax1.set_xlim(0, 1.00)
    ax1.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax1.set_xlabel("Concordance Index (0.50 = Chance)")
    ax1.set_title("A. Shuffled Stress vs. Grouped CV", fontweight="bold", pad=28)

    horizons = ["1-Year", "3-Year", "5-Year"]
    x = np.arange(3)
    w = 0.27
    s1 = [metrics["null_perm_median_auc_1y"], metrics["null_perm_median_auc_3y"], metrics["null_perm_median_auc_5y"]]
    s2 = [metrics["insample_auc_1y"], metrics["insample_auc_3y"], metrics["insample_auc_5y"]]
    s3 = [metrics["cv_author_auc_1y"], metrics["cv_author_auc_3y"], metrics["cv_author_auc_5y"]]
    hatches = ["...", "///", ""]
    for idx, (vals, col, lbl) in enumerate([(s1, "#d97706", "Shuffled Stress"), (s2, "#64748b", "In-Sample"), (s3, "#b91c1c", "Grouped CV")]):
        bars = ax2.bar(x + (idx - 1) * w, vals, width=w, color=col, hatch=hatches[idx], edgecolor="white", label=lbl)
        for r, v in zip(bars, vals):
            if v >= 0.72:
                y_pos = v - 0.14 if idx == 0 else v - 0.035
                ax2.text(
                    r.get_x() + r.get_width() / 2, y_pos, f"{v:.2f}", ha="center", va="top",
                    fontsize=9.0, fontweight="bold", color="#0f172a",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.5, alpha=0.92),
                )
            else:
                ax2.text(
                    r.get_x() + r.get_width() / 2, v + 0.02, f"{v:.2f}", ha="center", va="bottom",
                    fontsize=9.0, fontweight="bold",
                )
    ax2.axhline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    ax2.set_xticks(x)
    ax2.set_xticklabels(horizons, fontsize=9.4)
    ax2.set_ylim(0, 1.00)
    ax2.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.set_ylabel("Time-Dependent ROC AUC")
    ax2.set_title("B. 1/3/5-Year Survival AUCs", fontweight="bold", pad=28)
    ax2.legend(
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=3,
        fontsize=9.0,
        columnspacing=0.5,
        handletextpad=0.3,
    )
    return fig


def plot_layer3_raw_sparsity(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 3 (Technical): Raw-read exact-zero sparsity across all 14 MAPS blood genera."""
    _apply_style()
    ordered = sorted(
        [(lbl, metrics[k]) for k, lbl in RAW_ZERO_LABELS],
        key=lambda kv: kv[1],
        reverse=True,
    )
    fig, ax = plt.subplots(figsize=(7.2, 4.2), constrained_layout=True)
    y = np.arange(len(ordered))[::-1]
    vals = [v * 100 for _, v in ordered]
    cols = ["#b91c1c" if v >= 50 else "#64748b" for v in vals]
    ax.barh(y, vals, color=cols, height=0.62)
    ax.axvline(50, color="#334155", linestyle="--", linewidth=0.9)
    for yi, v in zip(y, vals):
        if v >= 82.0:
            ax.text(
                v - 1.8, yi, f"{v:.1f}%", va="center", ha="right", fontsize=9.4, fontweight="bold", color="white",
            )
        else:
            ax.text(
                v + 1.4, yi, f"{v:.1f}%", va="center", ha="left", fontsize=9.4, fontweight="bold",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
            )
    ax.set_yticks(y)
    ax.set_yticklabels([lbl for lbl, _ in ordered], fontsize=9.4)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("% Exact Zero Reads in Raw Kraken Counts (Red = ≥50% Zero; Plate-Center: 5/14, Most-Stringent: 1/14)")
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Shuffled Stress Test vs. In-Sample MAPS & Grouped CV",
        "caption": "In a 100-run modified shuffled-outcome stress test (hatched bar), median in-sample C is 0.886 (60/100 ≥ published 0.878 across 109 aliquots / 32 event rows / 28 unique deaths), while 5×5 patient-grouped nested CV refits fall below 0.50 (C = 0.41–0.47).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_noise_vs_nested_cv.png",
        "title": "Figure 2 · Modified Shuffled Stress Test vs. 5×5 Patient-Grouped Nested CV Refits",
        "caption": "Across overall C-index (left; shuffled bar hatched) and 1-, 3-, and 5-year survival AUCs (right), the modified shuffled-outcome stress test matches or exceeds in-sample MAPS while leak-free patient-grouped CV refits drop below 0.50.",
        "func": "plot_layer2_noise_vs_nested_cv",
    },
    {
        "layer": 3,
        "filename": "fig3_layer3_raw_sparsity.png",
        "title": "Figure 3 · Raw-Read Zero Sparsity Across All 14 MAPS Blood Microbial Groups",
        "caption": "Six of 14 MAPS microbial groups (including viral and archaeal labels) are ≥50% exact zeros in raw Kraken counts (Andromedalikevirus 93.6%, Kozakia 90.8%); 5/14 survive Plate-Center filtering and 1/14 survives Most-Stringent.",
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
