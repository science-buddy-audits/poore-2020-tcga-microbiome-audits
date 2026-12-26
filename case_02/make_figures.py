#!/usr/bin/env python3
"""Generate audit figures for Case 02 (Microbiology Spectrum 2023, TCGA-STAD)."""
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


def plot_tss_confounding_and_auc(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    emp = metrics["tcga_stad_empirical_audit"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 4.4), constrained_layout=True)

    labels_a = ["Tissue Source Site\n(Mean R²)", "Tissue Source Site\n(Mean Adj. R²)", "Tumor vs. Normal\n(Mean R²)", "Tumor vs. Normal\n(Mean Adj. R²)"]
    vals_a = [emp["tss_mean_r2"], emp["tss_mean_adj_r2"], emp["ptnt_mean_r2"], emp["ptnt_mean_adj_r2"]]
    y_a = np.arange(len(labels_a))[::-1]
    ax1.barh(y_a, vals_a, color=["#b91c1c", "#dc2626", "#0f766e", "#0d9488"], height=0.55)
    for y, v in zip(y_a, vals_a):
        ax1.text(v + 0.004, y, f"{v:.4f}", va="center", fontweight="bold", color="#0f172a")
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=9)
    ax1.set_xlim(0, 0.215)
    ax1.set_xlabel("Mean Variance Explained Across 1,524 Genera")
    ax1.set_title(f"A. TSS Exceeds Tumor/Normal by {emp['tss_to_ptnt_adj_r2_ratio']:.1f}x (Adj. R²)", fontweight="bold", pad=10)

    labels_b = [
        "Stratified 5-Fold RF\n(Leaks TSS Across Folds)",
        "TSS-Grouped 5-Fold RF\n(Held-Out Hospital)",
        "Pure Noise Simulation\nPre-Split Leaked",
        "Pure Noise Simulation\nClean CV Control",
    ]
    vals_b = [emp["auc_stratified5f_rf"], emp["auc_tss_groupkfold_rf"], emp["noise_sim_presplit_leaked_auc"], emp["noise_sim_clean_auc"]]
    y_b = np.arange(len(labels_b))[::-1]
    ax2.barh(y_b, vals_b, color=["#64748b", "#b91c1c", "#d97706", "#0f766e"], height=0.55)
    ax2.axvline(0.5, color="#475569", linestyle=":", linewidth=1.0)
    for y, v in zip(y_b, vals_b):
        ax2.text(v + 0.015, y, f"AUC {v:.3f}", va="center", fontweight="bold", color="#0f172a")
    ax2.set_yticks(y_b)
    ax2.set_yticklabels(labels_b, fontsize=9)
    ax2.set_xlim(0, 0.98)
    ax2.set_xlabel("ROC AUC")
    ax2.set_title("B. Diagnostic AUC Collapses Across Hospitals", fontweight="bold", pad=10)
    return fig


def table_code_defects(metrics: dict[str, Any]) -> pd.DataFrame:
    gh = metrics["github_code_audit"]
    emp = metrics["tcga_stad_empirical_audit"]
    return pd.DataFrame(
        [
            {"Audit Check": "Diagnostic SNM + Boruta + Fold Cherry-Pick", "Script": "model-impor-tvsn-07-logcpm-voom.R", "Verified Evidence": f"{len(gh['diagnostic_snm_boruta_fold_lines'])} lines matched (L34 bio.var=~sample_type, L117 global Boruta, L263/L313 best fold)"},
            {"Audit Check": "Survival SNM Label Leakage + R Assignment Bug", "Script": "10-model-lasso-cox-micro-os.R", "Verified Evidence": "L210 bio.var=~os+ostime; L281 change<-0.5 (assigns 0.5 instead of < -0.5); L304 fixed seed 1046"},
            {"Audit Check": "Decontamination Trailing-e Typos", "Script": "decontaminant-stad-01.R", "Verified Evidence": f"{len(gh['trailing_e_typos'])} of {gh['blank_list_count']} blank genera misspelled (e.g. {', '.join(gh['trailing_e_typos'][:3])})"},
            {"Audit Check": "Hardcoded Mediation Loop Indices", "Script": "13-micro-methy-rna-mediation-os-m.R", "Verified Evidence": "L37 x <- data_all[,1], L39 m <- data_all[,65] (never updates loop variables)"},
            {"Audit Check": "Observed Richness: Unpaired vs Paired", "Script": "TCGA-STAD empirical (n=448 vs 34 pairs)", "Verified Evidence": f"Unpaired p={emp['unpaired_obs_p']:.4f} -> Paired p={emp['paired_obs_p']:.4f} (Shannon paired p={emp['paired_shannon_p']:.4f})"},
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "filename": "fig1_tss_confounding_and_auc.png",
        "title": "1. Tissue Source Site Confounding (24.2×) & Cross-Hospital AUC Collapse",
        "caption": "TSS explains 24.2× more adjusted variance than Tumor vs. Normal; grouping CV by TSS drops diagnostic AUC from 0.802 to 0.625, while pre-split leakage inflates pure noise from 0.504 to 0.608.",
        "func": "plot_tss_confounding_and_auc",
        "table_func": "table_code_defects",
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
