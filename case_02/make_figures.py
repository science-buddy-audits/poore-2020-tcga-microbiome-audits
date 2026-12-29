#!/usr/bin/env python3
"""Generate 300-DPI tiered audit figures for Case 02 (Microbiology Spectrum 2023, TCGA-STAD)."""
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
            "font.size": 9.8,
            "axes.titlesize": 10.2,
            "axes.labelsize": 9.4,
            "xtick.labelsize": 8.8,
            "ytick.labelsize": 8.8,
        }
    )


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): Cross-hospital diagnostic drop & pure-noise leakage."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.0, 3.2), constrained_layout=True)

    labels = [
        f"Same-Hospital Test (Stratified CV)\nN={metrics['n_total']} ({metrics['n_pt']} tumor, {metrics['n_nt']} normal)",
        "New-Hospital Test (Hospital-Grouped CV)\nHeld-out tissue source sites",
        "Pure Random Noise With Pre-Split Leakage\nDemonstrates pipeline inflation",
        "Pure Random Noise (Clean CV)\nExpected chance floor (0.50)",
    ]
    vals = [
        metrics["auc_stratified5f_rf"],
        metrics["auc_tss_groupkfold_rf"],
        metrics["noise_sim_presplit_leaked_auc"],
        metrics["noise_sim_clean_auc"],
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#64748b", "#b91c1c", "#d97706", "#0f766e"], height=0.56)
    ax.axvline(0.5, color="#475569", linestyle=":", linewidth=1.0)
    for yi, v in zip(y, vals):
        ax.text(v + 0.015, yi, f"AUC {v:.3f}", va="center", fontweight="bold", fontsize=9.2, color="#0f172a")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlim(0, 0.98)
    ax.set_xlabel("Tumor vs. Normal Classification AUC (0.50 = Coin Flip, 1.00 = Perfect)")
    return fig


def plot_layer2_tss_and_auc(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Hospital batch variance (24.2x) & cross-hospital AUC."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.7), constrained_layout=True)

    labels_a = [
        "Tissue Source Site\n(Mean R²)",
        "Tissue Source Site\n(Mean Adj. R²)",
        "Tumor vs. Normal\n(Mean R²)",
        "Tumor vs. Normal\n(Mean Adj. R²)",
    ]
    vals_a = [
        metrics["tss_mean_r2"],
        metrics["tss_mean_adj_r2"],
        metrics["ptnt_mean_r2"],
        metrics["ptnt_mean_adj_r2"],
    ]
    y_a = np.arange(len(labels_a))[::-1]
    ax1.barh(y_a, vals_a, color=["#b91c1c", "#dc2626", "#0f766e", "#0d9488"], height=0.55)
    for y, v in zip(y_a, vals_a):
        ax1.text(v + 0.005, y, f"{v:.4f}", va="center", fontweight="bold", fontsize=8.6, color="#0f172a")
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=8.4)
    ax1.set_xlim(0, 0.225)
    ax1.set_xticks([0.0, 0.05, 0.10, 0.15, 0.20])
    ax1.set_xlabel("Mean Variance Across 1,524 Genera")
    ax1.set_title(f"A. TSS Exceeds Tumor/Normal by {metrics['tss_to_ptnt_adj_r2_ratio']:.1f}×", fontweight="bold", pad=8)

    labels_b = [
        "Stratified 5-Fold\n(Leaks Hospital)",
        "TSS-Grouped\n5-Fold CV",
        "Pure Noise\n(Pre-Split Leak)",
        "Pure Noise\n(Clean CV)",
    ]
    vals_b = [
        metrics["auc_stratified5f_rf"],
        metrics["auc_tss_groupkfold_rf"],
        metrics["noise_sim_presplit_leaked_auc"],
        metrics["noise_sim_clean_auc"],
    ]
    y_b = np.arange(len(labels_b))[::-1]
    ax2.barh(y_b, vals_b, color=["#64748b", "#b91c1c", "#d97706", "#0f766e"], height=0.55)
    ax2.axvline(0.5, color="#475569", linestyle=":", linewidth=1.0)
    for y, v in zip(y_b, vals_b):
        ax2.text(v + 0.015, y, f"{v:.3f}", va="center", fontweight="bold", fontsize=8.6, color="#0f172a")
    ax2.set_yticks(y_b)
    ax2.set_yticklabels(labels_b, fontsize=8.4)
    ax2.set_xlim(0, 0.98)
    ax2.set_xlabel("ROC AUC (0.50 = Coin Flip)")
    ax2.set_title("B. Cross-Hospital & Leakage Audit", fontweight="bold", pad=8)
    return fig


def table_code_defects(metrics: dict[str, Any]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "Audit Check": "Diagnostic SNM + Boruta + Fold Cherry-Pick",
                "Script": "model-impor-tvsn-07-logcpm-voom.R",
                "Verified Evidence": (
                    f"{metrics['code_diag_snm_boruta_fold_hits']} lines matched "
                    f"(L{metrics['code_diag_snm_bio_var_line']} bio.var=~sample_type, "
                    f"L{metrics['code_diag_boruta_global_line']} global Boruta, "
                    f"L{metrics['code_diag_fold5_hardcoded_line']} fold[[5]])"
                ),
            },
            {
                "Audit Check": "Survival SNM Label Leakage + R Assignment Bug",
                "Script": "10-model-lasso-cox-micro-os.R",
                "Verified Evidence": (
                    f"L{metrics['code_surv_snm_bio_var_line']} bio.var=~os+ostime; "
                    f"L{metrics['code_surv_change_typo_line']} change<-0.5; "
                    f"L{metrics['code_surv_seed1046_line']} fixed seed 1046"
                ),
            },
            {
                "Audit Check": "Decontamination Trailing-e Typos",
                "Script": "decontaminant-stad-01.R",
                "Verified Evidence": (
                    f"{metrics['code_trailing_e_typo_count']} of {metrics['code_blank_list_count']} "
                    "blank genera misspelled (e.g. g__Aquabacteriume, g__Hoefleae, g__Azoarcuse)"
                ),
            },
            {
                "Audit Check": "Hardcoded Mediation Loop Indices",
                "Script": "13-micro-methy-rna-mediation-os-m.R",
                "Verified Evidence": (
                    f"L{metrics['code_mediation_loop1_x_line']} x <- data_all[,1], "
                    f"L{metrics['code_mediation_loop1_m_line']} m <- data_all[,65] (never updates loop variables)"
                ),
            },
            {
                "Audit Check": "Observed Richness: Unpaired vs Paired",
                "Script": f"TCGA-STAD empirical (n={metrics['n_total']} vs {metrics['n_pairs']} pairs)",
                "Verified Evidence": (
                    f"Unpaired p={metrics['unpaired_obs_p']:.4f} -> Paired p={metrics['paired_obs_p']:.4f} "
                    f"(Shannon paired p={metrics['paired_shannon_p']:.4f})"
                ),
            },
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Hospital Confounding & Leakage Drop",
        "caption": "Tumor-vs-normal accuracy drops from AUC 0.802 when hospitals overlap across splits to 0.625 on held-out hospitals, barely above the 0.608 AUC produced by pre-split leakage on pure random noise.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_tss_and_auc.png",
        "title": "Figure 2 · Tissue Source Site Variance Dominance (24.2×) & Cross-Hospital AUC",
        "caption": "Across 1,524 TCGA-STAD bacterial genera, Tissue Source Site explains 24.2× more adjusted variance (0.1290) than Tumor vs. Normal (0.0053), driving diagnostic collapse across held-out hospitals.",
        "func": "plot_layer2_tss_and_auc",
        "table_func": "table_code_defects",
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
