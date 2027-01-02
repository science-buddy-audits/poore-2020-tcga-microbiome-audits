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
            "font.size": 10.0,
            "axes.titlesize": 10.4,
            "axes.labelsize": 9.6,
            "xtick.labelsize": 9.4,
            "ytick.labelsize": 9.4,
        }
    )


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): Visually separate observed genus models from shuffled-label simulations."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.55), constrained_layout=True)

    # Panel A: Observed genus-level RF models on real labels
    obs_labels = [
        "Stratified 5-Fold\n(Sites Overlap)",
        "Site-Grouped\n5-Fold (6 Normal Sites)",
    ]
    obs_vals = [
        metrics["auc_stratified5f_rf"],
        metrics["auc_tss_groupkfold_rf"],
    ]
    x1 = np.arange(len(obs_labels))
    bars1 = ax1.bar(x1, obs_vals, color=["#0f766e", "#b91c1c"], edgecolor="#1e293b", linewidth=0.7, width=0.52)
    ax1.axhline(0.5, color="#475569", linestyle=":", linewidth=1.0, label="Chance (0.50)")
    for b, v in zip(bars1, obs_vals):
        ax1.text(b.get_x() + b.get_width() / 2.0, v + 0.025, f"{v:.3f}", ha="center", va="bottom",
                 fontweight="bold", fontsize=9.5, color="#0f172a")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(obs_labels, fontsize=9.2)
    ax1.set_ylim(0, 1.00)
    ax1.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax1.set_ylabel("Pooled Out-of-Fold AUROC (0–1)")
    ax1.set_title("A. Observed Genus Models\n(Real Labels, N=448)", fontweight="bold", pad=8)
    ax1.legend(frameon=True, facecolor="white", edgecolor="#cbd5e1", loc="upper right", fontsize=9.0)

    # Panel B: Separate shuffled-label permutation experiment (10 permutations on real features)
    sim_labels = [
        "Pre-Split Top-16\n(Shuffled Labels)",
        "Within-Fold Top-16\n(Shuffled Labels)",
    ]
    sim_vals = [
        metrics["noise_sim_presplit_leaked_auc"],
        metrics["noise_sim_clean_auc"],
    ]
    x2 = np.arange(len(sim_labels))
    bars2 = ax2.bar(x2, sim_vals, color=["#d97706", "#64748b"], edgecolor="#1e293b", linewidth=0.7, width=0.52)
    for b, h in zip(bars2, ["///", "..."]):
        b.set_hatch(h)
    ax2.axhline(0.5, color="#475569", linestyle=":", linewidth=1.0, label="Chance (0.50)")
    for b, v in zip(bars2, sim_vals):
        ax2.text(b.get_x() + b.get_width() / 2.0, v + 0.025, f"{v:.3f}", ha="center", va="bottom",
                 fontweight="bold", fontsize=9.5, color="#0f172a")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(sim_labels, fontsize=9.2)
    ax2.set_ylim(0, 1.00)
    ax2.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.set_ylabel("Mean AUROC Across 10 Permutations")
    ax2.set_title("B. Simulated Label-Shuffle Experiment\n(Hatched = Permuted Labels)", fontweight="bold", pad=8)
    ax2.legend(frameon=True, facecolor="white", edgecolor="#cbd5e1", loc="upper right", fontsize=9.0)
    return fig


def plot_layer2_tss_and_auc(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Separate-model adjusted R² ratio (24.2×) & observed vs. simulated CV."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 4.1), constrained_layout=True)

    labels_a = [
        "Collection Site\n(Mean R²)",
        "Collection Site\n(Mean Adj. R²)",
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
    ax1.barh(y_a, vals_a, color=["#b91c1c", "#dc2626", "#0f766e", "#0d9488"], edgecolor="#1e293b", linewidth=0.6, height=0.54)
    for y, v in zip(y_a, vals_a):
        ax1.text(v + 0.005, y, f"{v:.4f}", va="center", fontweight="bold", fontsize=9.3, color="#0f172a")
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=9.2)
    ax1.set_xlim(0, 0.255)
    ax1.set_xticks([0.0, 0.05, 0.10, 0.15, 0.20])
    ax1.set_xlabel("Mean One-Way R² (1,524 Genera)")
    ax1.set_title(f"A. Separate-Model R² Ratio ({metrics['tss_to_ptnt_adj_r2_ratio']:.1f}×)", fontweight="bold", pad=8)

    # Panel B: Visually separated observed models (top) vs shuffled-label permutations (bottom)
    y_pos = np.array([3.3, 2.3, 1.0, 0.0])
    labels_b = [
        "Stratified 5-Fold RF\n(Observed)",
        "Site-Grouped RF\n(Observed)",
        "Pre-Split Top-16\n(Shuffled Labels)",
        "Within-Fold Top-16\n(Shuffled Labels)",
    ]
    vals_b = [
        metrics["auc_stratified5f_rf"],
        metrics["auc_tss_groupkfold_rf"],
        metrics["noise_sim_presplit_leaked_auc"],
        metrics["noise_sim_clean_auc"],
    ]
    colors_b = ["#0f766e", "#b91c1c", "#d97706", "#64748b"]
    hatches_b = ["", "", "///", "..."]
    bars_b = ax2.barh(y_pos, vals_b, color=colors_b, edgecolor="#1e293b", linewidth=0.6, height=0.58)
    for bar, h in zip(bars_b, hatches_b):
        if h:
            bar.set_hatch(h)
    ax2.axvline(0.5, color="#475569", linestyle=":", linewidth=1.0)
    ax2.axhline(1.65, color="#334155", linestyle="--", linewidth=1.0)
    ax2.text(0.03, 3.82, "OBSERVED (Real Labels, N=448)", fontsize=8.9, fontweight="bold", color="#0f172a")
    ax2.text(0.03, 1.44, "SIMULATED (10 Label Permutations)", fontsize=8.9, fontweight="bold", color="#92400e")
    for y, v in zip(y_pos, vals_b):
        if v >= 0.75:
            ax2.text(v - 0.025, y, f"{v:.3f}", va="center", ha="right", fontweight="bold", fontsize=9.3, color="white")
        else:
            ax2.text(v + 0.018, y, f"{v:.3f}", va="center", ha="left", fontweight="bold", fontsize=9.3, color="#0f172a")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels_b, fontsize=9.1)
    ax2.set_xlim(0, 1.00)
    ax2.set_ylim(-0.55, 4.15)
    ax2.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.set_xlabel("AUROC (0–1; 0.50 = Chance)")
    ax2.set_title("B. Observed Models vs. Simulation", fontweight="bold", pad=8)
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
        "title": "Figure 1 · Plain-English Summary: Observed Cross-Site Drop vs. Separate Label-Shuffle Experiment",
        "caption": "Left (observed genus-level random forests on 448 specimens): pooled out-of-fold AUROC is 0.802 with stratified splits vs. 0.625 when holding out collection sites (only 6 sites had normal tissue; 1 fold had 0 normals). Right (separate simulation with 10 shuffled-label permutations on real features): pre-split top-16 selection averages 0.608 vs. 0.504 for within-fold selection.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_tss_and_auc.png",
        "title": "Figure 2 · Collection-Site Association Ratio (24.2×) & Observed vs. Shuffled-Label CV",
        "caption": "Left: Across 1,524 TCGA-STAD bacterial genera from separate one-way analyses, mean adjusted R² is 0.1290 for collection site vs. 0.0053 for tumor status (unrounded ratio 24.2×). Right: Solid bars show observed genus-level random forests (stratified 0.802; site-grouped 0.625); hatched bars below the divider show a separate 10-permutation shuffled-label experiment (pre-split 0.608; within-fold 0.504).",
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
