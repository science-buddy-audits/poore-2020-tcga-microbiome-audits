#!/usr/bin/env python3
"""Generate audit figures for Case 08 (Xu et al., Frontiers in Microbiology 2023, TCGA-CRC)."""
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
            "font.size": 10,
        }
    )


def plot_clr_flip_and_biomarkers(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    net = metrics["cooccurrence_network_n575"]
    decon = metrics["voom_snm_decontamination_n575"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 4.6), constrained_layout=True)

    subsets = ["Pooled All\n(37 Phyla)", "Pooled Bact.\n(33 Phyla)", "Cluster 0\n(n=473)", "Cluster 1\n(n=102)"]
    keys = ["pooled_all_phyla", "pooled_bacteria_33phyla", "cluster_0_bacteria_33phyla", "cluster_1_bacteria_33phyla"]
    raw_neg = [net[k]["raw_rel_pearson"]["neg_prop"] * 100 for k in keys]
    clr_neg = [net[k]["clr_pearson"]["neg_prop"] * 100 for k in keys]
    x1 = np.arange(len(subsets))
    w = 0.34
    b1 = ax1.bar(x1 - w / 2, raw_neg, width=w, color="#64748b", label="Raw Relative Abundance (Pearson)")
    b2 = ax1.bar(x1 + w / 2, clr_neg, width=w, color="#b91c1c", label="Compositional CLR (Pearson)")
    for r, v in zip(b1, raw_neg):
        ax1.text(r.get_x() + r.get_width() / 2, v + 1.2, f"{v:.1f}%", ha="center", va="bottom", fontsize=8.2, fontweight="bold")
    for r, v in zip(b2, clr_neg):
        ax1.text(r.get_x() + r.get_width() / 2, v + 1.2, f"{v:.1f}%", ha="center", va="bottom", fontsize=8.2, fontweight="bold", color="#7f1d1d")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(subsets, fontsize=8.8)
    ax1.set_ylim(0, 76)
    ax1.set_ylabel("% Negative Co-Occurrence Edges")
    ax1.set_title("A. Compositional CLR Flips Network From Positive to Negative", fontweight="bold", pad=10)
    ax1.legend(frameon=False, loc="upper right", fontsize=8.4)

    t_order = [("Voom-Full", "voom_full"), ("Likely Contam. Rem.", "voom_likely_contaminants_removed"), ("Plate-Center Filt.", "voom_plate_center_filtering"), ("All-Putative Rem.", "voom_all_putative_removed"), ("Most-Stringent", "voom_most_stringent")]
    y2 = np.arange(len(t_order))[::-1]
    t_vals = [decon[k]["named_biomarker_genera_retained_of_9"] for _, k in t_order]
    t_ps = [decon[k]["pam2_logrank_p"] for _, k in t_order]
    t_cols = ["#64748b" if v >= 8 else ("#d97706" if v > 1 else "#b91c1c") for v in t_vals]
    ax2.barh(y2, t_vals, color=t_cols, height=0.56)
    for y, v, p in zip(y2, t_vals, t_ps):
        ax2.text(v + 0.18, y, f"{v}/9 (PAM-2 p={p:.2f})", va="center", fontsize=8.4, fontweight="bold")
    ax2.set_yticks(y2)
    ax2.set_yticklabels([lbl for lbl, _ in t_order], fontsize=8.8)
    ax2.set_xlim(0, 12.8)
    ax2.set_xlabel("Named Biomarker Genera Retained (out of 9)")
    ax2.set_title("B. Biomarker Attrition & Null Survival Across All Tiers", fontweight="bold", pad=10)
    return fig


def table_three_cohorts(metrics: dict[str, Any]) -> pd.DataFrame:
    c267 = metrics["cohort_filename_only"]
    c577 = metrics["cohort_all_pt_unique_wgs_pref"]
    c575 = metrics["cohort_rnaseq_unique"]
    return pd.DataFrame(
        [
            {"Cohort": "Filename-Only (n=267)", "PAM-2 Unadj p": round(c267["pam2_logrank_p"], 3), "PAM-2 Adj p": round(c267["pam2_full_adj_p"], 3), "Best-15 Perm p": round(c267["best_merge15_perm_snoop_p"], 3), "PAM-2 vs Strategy/Platform χ²": round(c267["chi2_pam2_vs_strategy"], 1)},
            {"Cohort": "All-PT Unique (n=577)", "PAM-2 Unadj p": round(c577["pam2_logrank_p"], 3), "PAM-2 Adj p": round(c577["pam2_full_adj_p"], 3), "Best-15 Perm p": round(c577["best_merge15_perm_snoop_p"], 3), "PAM-2 vs Strategy/Platform χ²": round(c577["chi2_pam2_vs_strategy"], 1)},
            {"Cohort": "RNA-Seq Unique (n=575)", "PAM-2 Unadj p": round(c575["pam2_logrank_p"], 3), "PAM-2 Adj p": round(c575["pam2_full_adj_p"], 3), "Best-15 Perm p": round(c575["best_merge15_perm_snoop_p"], 3), "PAM-2 vs Strategy/Platform χ²": round(c575["chi2_pam2_vs_platform"], 1)},
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "filename": "fig1_clr_flip_and_biomarkers.png",
        "title": "1. Compositional CLR Sign Flip & Biomarker Attrition (Null Survival Across All Tiers)",
        "caption": "Negative co-occurrence edges jump from 5.6%–12.3% (raw relative) to 53.2%–62.9% under CLR; only 1/9 named biomarkers survives Most-Stringent filtering, and PAM-2 survival is null across every cohort and tier.",
        "func": "plot_clr_flip_and_biomarkers",
        "table_func": "table_three_cohorts",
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
