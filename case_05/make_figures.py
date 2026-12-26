#!/usr/bin/env python3
"""Generate 300-DPI tiered audit figures for Case 05 (Li et al., iMeta 2023, TCGA-ACC)."""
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
    """Layer 1 (Plain-English): Absent microbes drive clusters; raw counts fall to coin flip."""
    _apply_style()
    ac = metrics["author_clusters_and_zero_read_artifact"]
    sig = metrics["fifteen_genus_signature"]

    fig, ax = plt.subplots(figsize=(8.0, 3.3), constrained_layout=True)
    labels = [
        "105 Completely Absent Microbes\nReproduce MS1/MS2 clusters (0 raw reads!)",
        "Random Shuffled Outcomes (50x)\nSame in-sample 15-genus pipeline",
        "Published Voom 15-Genus Model\nIn-sample fit (n=77, 27 events)",
        "Leak-Free Raw Counts (AFT)\n10×5 cross-validation",
        "Leak-Free Raw Counts (LogReg)\n10×5 cross-validation",
    ]
    vals = [
        ac["zb_pr_auc_vs_ms1_putative"],
        sig["perm_null_50_insample_aft_full_top15_auc"],
        sig["insample_aft_voom_pr_auc"],
        sig["cv_10x5_aft_raw_lcpm_auc"],
        sig["cv_10x5_logreg_raw_lcpm_auc"],
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#b91c1c", "#d97706", "#64748b", "#0f766e", "#0d9488"], height=0.56)
    ax.axvline(0.5, color="#475569", linestyle=":", linewidth=1.0)
    for yi, v in zip(y, vals):
        ax.text(v + 0.015, yi, f"AUC {v:.3f}", va="center", fontweight="bold", fontsize=9.0, color="#0f172a")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.4)
    ax.set_xlim(0, 1.16)
    ax.set_xlabel("ROC AUC (0.50 = Coin Flip, 1.00 = Perfect)")
    return fig


def plot_layer2_signature_and_cox(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): 15-genus CV collapse & MS1 multivariate Cox attenuation."""
    _apply_style()
    ac = metrics["author_clusters_and_zero_read_artifact"]
    sig = metrics["fifteen_genus_signature"]
    mc = metrics["multivariate_cox_ms1_pc"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    labels_a = [
        "Null Perm (50x)\nIn-Sample Top-15",
        "Voom-PR\nIn-Sample AFT",
        "Voom-PR 10×5 CV\n(Zero-Read Shift)",
        "Raw log-CPM\n10×5 CV (AFT)",
        "Raw log-CPM\n10×5 CV (LogReg)",
    ]
    vals_a = [
        sig["perm_null_50_insample_aft_full_top15_auc"],
        sig["insample_aft_voom_pr_auc"],
        sig["cv_10x5_aft_voom_pr_auc"],
        sig["cv_10x5_aft_raw_lcpm_auc"],
        sig["cv_10x5_logreg_raw_lcpm_auc"],
    ]
    y_a = np.arange(len(labels_a))[::-1]
    ax1.barh(y_a, vals_a, color=["#d97706", "#94a3b8", "#dc2626", "#0f766e", "#0d9488"], height=0.56)
    ax1.axvline(0.5, color="#475569", linestyle=":", linewidth=1.0)
    for y, v in zip(y_a, vals_a):
        ax1.text(v + 0.018, y, f"{v:.3f}", va="center", fontweight="bold", fontsize=8.4, color="#0f172a")
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=8.2)
    ax1.set_xlim(0, 1.12)
    ax1.set_xlabel("ROC AUC (0.50 = Chance)")
    ax1.set_title("A. 15-Genus Signature Collapse", fontweight="bold", pad=8)

    cox_rows = [
        ("Univariate MS1", ac["ms1_pc_univariate_hr"], ac["ms1_pc_univariate_cox_p"]),
        ("+ Tumor Stage", mc["plus_stage"]["hr"], mc["plus_stage"]["p"]),
        ("+ Zero-Read (zb_pr)", mc["plus_zb_pr"]["hr"], mc["plus_zb_pr"]["p"]),
        ("+ Stage + C1A", mc["plus_stage_and_c1a"]["hr"], mc["plus_stage_and_c1a"]["p"]),
        ("+ zb_pr + Stage", mc["plus_zb_pr_and_stage"]["hr"], mc["plus_zb_pr_and_stage"]["p"]),
    ]
    y_b = np.arange(len(cox_rows))[::-1]
    hrs = [r[1] for r in cox_rows]
    ps = [r[2] for r in cox_rows]
    cols_b = ["#b91c1c" if p < 0.05 else "#94a3b8" for p in ps]
    ax2.barh(y_b, hrs, color=cols_b, height=0.55)
    ax2.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0)
    for y, hr, p in zip(y_b, hrs, ps):
        ax2.text(hr + 0.25, y, f"{hr:.2f} (p={p:.3f})", va="center", fontsize=8.0, fontweight="bold")
    ax2.set_yticks(y_b)
    ax2.set_yticklabels([r[0] for r in cox_rows], fontsize=8.2)
    ax2.set_xlim(0, 15.8)
    ax2.set_xlabel("Cox HR (Grey = NS, p ≥ 0.05)")
    ax2.set_title("B. MS1 Cox Attenuation", fontweight="bold", pad=8)
    return fig


def table_zero_read_diagnostics(metrics: dict[str, Any]) -> pd.DataFrame:
    ac = metrics["author_clusters_and_zero_read_artifact"]
    raw_pam = metrics["raw_kraken_pam_15_specs"]
    sig = metrics["fifteen_genus_signature"]
    return pd.DataFrame(
        [
            {"Diagnostic": "105 Completely Absent Genera PAM Agreement w/ MS1", "Result": f"{ac['pam_105_absent_genera_agree_ms1_putative']*100:.1f}% (OS logrank p={ac['pam_105_absent_genera_os_logrank_p']:.4f})"},
            {"Diagnostic": "Raw-Kraken PAM Specs Null (p ≥ 0.05)", "Result": f"{raw_pam['n_null_author_cm_p_ge_005']} / {raw_pam['n_specs']} ({raw_pam['prop_null_author_cm']*100:.1f}%)"},
            {"Diagnostic": "15 Signature Genera Significant on Raw Median Split", "Result": f"{sig['raw_median_split_logrank_sig_count']} / 15 (min p={sig['raw_median_split_logrank_min_p']:.4f})"},
            {"Diagnostic": "15 Signature Genera Significant After Adjusting for zb_pr", "Result": f"{sig['voom_pr_adj_zb_pr_cox_sig_count']} / 15 (median p={sig['voom_pr_adj_zb_pr_median_p']:.3f})"},
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Absent Microbes Drive Clusters; Raw Counts Fail",
        "caption": "105 genera with zero raw reads across all 77 TCGA-ACC patients reproduce MS1/MS2 at AUC 1.000, while leak-free cross-validation on raw counts collapses to AUC 0.529–0.530 (near a coin flip).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_signature_and_cox.png",
        "title": "Figure 2 · 15-Genus Signature Collapse & Multivariate Cox Attenuation",
        "caption": "Left: 50 random permutations hit in-sample AUC 0.921 vs. leak-free raw CV 0.529. Right: MS1 survival attenuates to non-significance (p=0.09–0.25) once adjusted for the zero-read shift (zb_pr) or Stage + C1A.",
        "func": "plot_layer2_signature_and_cox",
        "table_func": "table_zero_read_diagnostics",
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
