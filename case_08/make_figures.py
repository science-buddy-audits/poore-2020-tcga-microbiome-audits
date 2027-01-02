#!/usr/bin/env python3
"""Generate 300-DPI tiered audit figures for Case 08 (Xu et al., Frontiers in Microbiology 2023, TCGA-CRC)."""
from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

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
    """Layer 1 (Plain-English): Compositional correction flips co-occurrence networks from positive to negative."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.6), constrained_layout=True)

    subsets = ["All 37 Phyla\n(n=575)", "33 Bacterial Phyla\n(n=575)", "Cluster 0\n(n=473)", "Cluster 1\n(n=102)"]
    keys = ["pooled_all", "pooled_bact33", "cluster0_bact33", "cluster1_bact33"]
    raw_neg = [metrics[f"net_{k}_raw_pearson_neg_prop"] * 100 for k in keys]
    clr_neg = [metrics[f"net_{k}_clr_pearson_neg_prop"] * 100 for k in keys]
    x = np.arange(len(subsets))
    w = 0.34
    b1 = ax.bar(x - w / 2, raw_neg, width=w, color="#64748b", hatch="///", edgecolor="white", label="Uncorrected Relative Percentages")
    b2 = ax.bar(x + w / 2, clr_neg, width=w, color="#b91c1c", edgecolor="white", label="Compositionally Valid (CLR)")
    for r, v in zip(b1, raw_neg):
        ax.text(r.get_x() + r.get_width() / 2, v + 1.4, f"{v:.1f}%", ha="center", va="bottom", fontsize=9.4, fontweight="bold")
    for r, v in zip(b2, clr_neg):
        ax.text(r.get_x() + r.get_width() / 2, v + 1.4, f"{v:.1f}%", ha="center", va="bottom", fontsize=9.4, fontweight="bold", color="#7f1d1d")
    ax.set_xticks(x)
    ax.set_xticklabels(subsets, fontsize=9.4)
    ax.set_ylim(0, 88)
    ax.set_ylabel("% Negative Microbe–Microbe Links")
    ax.legend(frameon=False, loc="upper center", ncol=2, fontsize=9.4)
    return fig


def plot_layer2_clr_and_biomarkers(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): CLR sign flip & biomarker attrition with null PAM-2 survival."""
    _apply_style()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 4.0), constrained_layout=True)

    subsets = ["All 37", "Bact. 33", "Clust. 0", "Clust. 1"]
    keys = ["pooled_all", "pooled_bact33", "cluster0_bact33", "cluster1_bact33"]
    raw_neg = [metrics[f"net_{k}_raw_pearson_neg_prop"] * 100 for k in keys]
    clr_neg = [metrics[f"net_{k}_clr_pearson_neg_prop"] * 100 for k in keys]
    x1 = np.arange(len(subsets))
    w = 0.35
    b1 = ax1.bar(x1 - w / 2, raw_neg, width=w, color="#64748b", hatch="///", edgecolor="white", label="Raw Rel. %")
    b2 = ax1.bar(x1 + w / 2, clr_neg, width=w, color="#b91c1c", edgecolor="white", label="CLR Pearson")
    for r, v in zip(b1, raw_neg):
        ax1.text(r.get_x() + r.get_width() / 2, v + 1.4, f"{v:.0f}%", ha="center", va="bottom", fontsize=9.4, fontweight="bold")
    for r, v in zip(b2, clr_neg):
        ax1.text(r.get_x() + r.get_width() / 2, v + 1.4, f"{v:.0f}%", ha="center", va="bottom", fontsize=9.4, fontweight="bold", color="#7f1d1d")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(subsets, fontsize=9.4)
    ax1.set_ylim(0, 86)
    ax1.set_ylabel("% Negative Edges")
    ax1.set_title("A. Network Sign Flip Under CLR", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="upper right", fontsize=9.4)

    t_order = [
        ("Voom-Full", "voom_full"),
        ("Likely Rem.", "voom_likely"),
        ("Plate-Center", "voom_plate_center"),
        ("All-Putative", "voom_all_putative"),
        ("Most-Stringent", "voom_most_stringent"),
    ]
    y2 = np.arange(len(t_order))[::-1]
    t_vals = [metrics[f"{k}_named_biomarker_genera_retained_of_9"] for _, k in t_order]
    t_ps = [metrics[f"{k}_pam2_logrank_p"] for _, k in t_order]
    t_cols = ["#64748b" if v >= 8 else ("#d97706" if v > 1 else "#b91c1c") for v in t_vals]
    ax2.barh(y2, t_vals, color=t_cols, height=0.56)
    for y, v, p in zip(y2, t_vals, t_ps):
        ax2.text(v + 0.22, y, f"{v}/9 (p={p:.2f})", va="center", fontsize=9.4, fontweight="bold")
    ax2.set_yticks(y2)
    ax2.set_yticklabels([lbl for lbl, _ in t_order], fontsize=9.4)
    ax2.set_xlim(0, 16.0)
    ax2.set_xticks([0, 3, 6, 9])
    ax2.set_xlabel("Biomarkers Retained (of 9)")
    ax2.set_title("B. Attrition & Null PAM-2 OS", fontweight="bold", pad=8)
    return fig


def table_three_cohorts(metrics: dict[str, Any]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "Cohort": "Filename-Only (n=267)",
                "PAM-2 Unadj p": round(metrics["fn267_pam2_logrank_p"], 3),
                "PAM-2 Adj p": round(metrics["fn267_pam2_full_adj_p"], 3),
                "Best-15 Perm p": round(metrics["fn267_best_merge15_perm_snoop_p"], 3),
                "PAM-2 vs Strategy/Platform χ²": round(metrics["fn267_chi2_pam2_vs_strategy"], 1),
            },
            {
                "Cohort": "All-PT Unique (n=577)",
                "PAM-2 Unadj p": round(metrics["all577_pam2_logrank_p"], 3),
                "PAM-2 Adj p": round(metrics["all577_pam2_full_adj_p"], 3),
                "Best-15 Perm p": round(metrics["all577_best_merge15_perm_snoop_p"], 3),
                "PAM-2 vs Strategy/Platform χ²": round(metrics["all577_chi2_pam2_vs_strategy"], 1),
            },
            {
                "Cohort": "RNA-Seq Unique (n=575)",
                "PAM-2 Unadj p": round(metrics["rna575_pam2_logrank_p"], 3),
                "PAM-2 Adj p": round(metrics["rna575_pam2_full_adj_p"], 3),
                "Best-15 Perm p": round(metrics["rna575_best_merge15_perm_snoop_p"], 3),
                "PAM-2 vs Strategy/Platform χ²": round(metrics["rna575_chi2_pam2_vs_platform"], 1),
            },
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Raw 575-RNA Microbial Networks Are Mostly Positive",
        "caption": "In the 575-patient RNA-Seq cohort, contrary to the paper's 87%–88% negative claim, uncorrected relative percentages yield only 5.6%–12.3% negative links (88%–94% positive), whereas compositionally valid CLR alters the retained edge sets and shifts networks to 53.2%–62.9% negative links.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_clr_and_biomarkers.png",
        "title": "Figure 2 · CLR Network Sign Flip & Biomarker Attrition (575-Patient RNA Cohort)",
        "caption": "Left: In the 575-patient RNA cohort, CLR alters retained edge sets (Cluster 0: 171→159; Cluster 1: 122→126) and shifts negative edge share from 5.6%–12.3% to 53.2%–62.9%. Right: Only 1/9 named biomarkers survives Most-Stringent filtering, and PAM-2 detects no survival gap (p=0.18–0.84) at any tier.",
        "func": "plot_layer2_clr_and_biomarkers",
        "table_func": "table_three_cohorts",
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
