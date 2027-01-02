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
            "font.size": 10.0,
            "axes.titlesize": 10.4,
            "axes.labelsize": 9.6,
            "xtick.labelsize": 9.4,
            "ytick.labelsize": 9.4,
        }
    )


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1: Separate cluster-label artifact (Panel A) from death-status ranking & stress tests (Panel B)."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 3.8), constrained_layout=True)

    # Panel A: Cluster-label ranking & PAM agreement from 105 zero-raw-read columns
    labels_a = [
        "Zero-Read Mean\nvs. Putative\n(ROC AUC)",
        "PAM (105 Zeros)\nvs. Putative\n(73 / 77)",
        "PAM (105 Zeros)\nvs. Plate-Center\n(71 / 77)",
    ]
    vals_a = [
        float(metrics["zb_pr_auc_vs_ms1_putative"]),
        float(metrics["pam_105_absent_genera_agree_ms1_putative"]),
        float(metrics["pam_105_absent_genera_agree_ms1_pc"]),
    ]
    y_a = np.arange(len(labels_a))[::-1]
    ax1.barh(
        y_a,
        vals_a,
        color=["#b91c1c", "#dc2626", "#ef4444"],
        edgecolor="#1e293b",
        linewidth=0.6,
        height=0.52,
    )
    ax1.axvline(0.5, color="#475569", linestyle=":", linewidth=1.0)
    for yi, v in zip(y_a, vals_a):
        ax1.text(
            v - 0.03,
            yi,
            f"{v:.3f}",
            ha="right",
            va="center",
            fontweight="bold",
            fontsize=9.4,
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.92),
        )
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=9.4)
    ax1.set_xlim(0.0, 1.00)
    ax1.set_xticks([0.0, 0.25, 0.5, 0.75, 1.0])
    ax1.set_xlabel("AUC / Agreement (0–1)")
    ax1.set_title("A. Zero-Read Label Artifact", fontweight="bold", pad=8)

    # Panel B: Prognosis (death-status ROC AUC) vs. 50-permutation shuffled-outcome stress tests
    labels_b = [
        "50-Perm Full\nTop-15*",
        "50-Perm Top-35\nTop-15*",
        "Voom-PR\nIn-Sample",
        "Voom-PR\n10×5 CV",
        "Raw log-CPM\n10×5 CV",
    ]
    vals_b = [
        float(metrics["perm_null_50_insample_aft_full_top15_auc"]),
        float(metrics["perm_null_50_insample_aft_35cand_top15_auc"]),
        float(metrics["insample_aft_voom_pr_auc"]),
        float(metrics["cv_10x5_aft_voom_pr_auc"]),
        float(metrics["cv_10x5_aft_raw_lcpm_auc"]),
    ]
    cols_b = ["#f59e0b", "#fbbf24", "#64748b", "#2563eb", "#0f766e"]
    hatches_b = ["///", "///", "", "", ""]
    y_b = np.arange(len(labels_b))[::-1]
    bars_b = ax2.barh(y_b, vals_b, color=cols_b, edgecolor="#1e293b", linewidth=0.6, height=0.56)
    for bar, h in zip(bars_b, hatches_b):
        if h:
            bar.set_hatch(h)
    ax2.axvline(0.5, color="#475569", linestyle=":", linewidth=1.0)
    ax2.axhline(2.5, color="#94a3b8", linestyle="-", linewidth=0.8)
    for yi, v in zip(y_b, vals_b):
        ax2.text(
            v - 0.03,
            yi,
            f"{v:.3f}",
            ha="right",
            va="center",
            fontweight="bold",
            fontsize=9.4,
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.92),
        )
    ax2.set_yticks(y_b)
    ax2.set_yticklabels(labels_b, fontsize=9.4)
    ax2.set_xlim(0.0, 1.00)
    ax2.set_xticks([0.0, 0.25, 0.5, 0.75, 1.0])
    ax2.set_xlabel("Death-Status AUC (*Shuffled)")
    ax2.set_title("B. Prognosis vs. Shuffles", fontweight="bold", pad=8)
    return fig


def plot_layer2_signature_and_cox(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): 15-genus prognosis attenuation & explicit-tier Cox adjustment."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 4.1), constrained_layout=True)

    labels_a = [
        "50-Perm Full\nTop-15*",
        "50-Perm 35-Cand\nTop-15*",
        "Voom-PR\nIn-Sample AFT",
        "Voom-PR CV\nAFT (C=0.686)",
        "Raw CV AFT\n(C=0.538)",
        "Raw CV\nLogReg",
    ]
    vals_a = [
        float(metrics["perm_null_50_insample_aft_full_top15_auc"]),
        float(metrics["perm_null_50_insample_aft_35cand_top15_auc"]),
        float(metrics["insample_aft_voom_pr_auc"]),
        float(metrics["cv_10x5_aft_voom_pr_auc"]),
        float(metrics["cv_10x5_aft_raw_lcpm_auc"]),
        float(metrics["cv_10x5_logreg_raw_lcpm_auc"]),
    ]
    cols_a = ["#f59e0b", "#fbbf24", "#94a3b8", "#dc2626", "#0f766e", "#0d9488"]
    hatches_a = ["///", "///", "", "", "", ""]
    y_a = np.arange(len(labels_a))[::-1]
    bars_a = ax1.barh(y_a, vals_a, color=cols_a, edgecolor="#1e293b", linewidth=0.6, height=0.58)
    for bar, h in zip(bars_a, hatches_a):
        if h:
            bar.set_hatch(h)
    ax1.axvline(0.5, color="#475569", linestyle=":", linewidth=1.0)
    ax1.axhline(3.5, color="#94a3b8", linestyle="-", linewidth=0.8)
    for y, v in zip(y_a, vals_a):
        ax1.text(
            v - 0.03,
            y,
            f"{v:.3f}",
            ha="right",
            va="center",
            fontweight="bold",
            fontsize=9.4,
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.9, alpha=0.92),
        )
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=9.4)
    ax1.set_xlim(0.0, 1.00)
    ax1.set_xticks([0.0, 0.25, 0.5, 0.75, 1.0])
    ax1.set_xlabel("Death-Status AUC (*Shuffled)")
    ax1.set_title("A. 15-Genus Prognosis", fontweight="bold", pad=8)

    cox_rows = [
        ("MS1_PC Univ.", float(metrics["ms1_pc_univariate_hr"]), float(metrics["ms1_pc_univariate_cox_p"])),
        ("+ Stage", float(metrics["ms1_pc_plus_stage_hr"]), float(metrics["ms1_pc_plus_stage_p"])),
        ("+ zb_CR (PC)", float(metrics["ms1_pc_plus_zb_cr_hr"]), float(metrics["ms1_pc_plus_zb_cr_p"])),
        ("+ zb_CR+Stg", float(metrics["ms1_pc_plus_zb_cr_stage_hr"]), float(metrics["ms1_pc_plus_zb_cr_stage_p"])),
        ("+ Stg+C1A", float(metrics["ms1_pc_plus_stage_c1a_hr"]), float(metrics["ms1_pc_plus_stage_c1a_p"])),
        ("+ zb_PR+Stg", float(metrics["ms1_pc_plus_zb_pr_stage_hr"]), float(metrics["ms1_pc_plus_zb_pr_stage_p"])),
    ]
    y_b = np.arange(len(cox_rows))[::-1]
    hrs = [r[1] for r in cox_rows]
    ps = [r[2] for r in cox_rows]
    cols_b = ["#b91c1c" if p < 0.05 else "#94a3b8" for p in ps]
    ax2.barh(y_b, hrs, color=cols_b, edgecolor="#1e293b", linewidth=0.6, height=0.56)
    ax2.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0)
    for y, hr, p in zip(y_b, hrs, ps):
        ax2.text(hr + 0.25, y, f"{hr:.2f} (p={p:.3f})", va="center", fontsize=9.4, fontweight="bold")
    ax2.set_yticks(y_b)
    ax2.set_yticklabels([r[0] for r in cox_rows], fontsize=9.4)
    ax2.set_xlim(0, 19.6)
    ax2.set_xlabel("Cox HR (Grey = p ≥ 0.05)")
    ax2.set_title("B. MS1_PC Cox Tiers", fontweight="bold", pad=8)
    return fig


def table_zero_read_diagnostics(metrics: dict[str, Any]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"Diagnostic": "105 Zero-Read Columns PAM Agreement w/ MS1_Putative", "Result": f"73/77 ({metrics['pam_105_absent_genera_agree_ms1_putative']*100:.1f}%; OS log-rank p={metrics['pam_105_absent_genera_os_logrank_p']:.4f})"},
            {"Diagnostic": "Raw-Kraken PAM Specs Null (p ≥ 0.05)", "Result": f"{metrics['raw_pam_n_null_author_cm_p_ge_005']} / {metrics['raw_pam_n_specs']} ({metrics['raw_pam_prop_null_author_cm']*100:.1f}%)"},
            {"Diagnostic": "15 Signature Genera Significant on Raw Split Log-Rank", "Result": f"{metrics['raw_median_split_logrank_sig_count']} / 15 median (min p={metrics['raw_median_split_logrank_min_p']:.4f}); {metrics['raw_log1pcpm_cox_sig_count']}/15 continuous Cox"},
            {"Diagnostic": "15 Signature Genera Significant After Adjusting for zb_PR", "Result": f"{metrics['voom_pr_adj_zb_pr_cox_sig_count']} / 15 (median p={metrics['voom_pr_adj_zb_pr_median_p']:.3f})"},
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Cluster-Label Artifact vs. Prognostic Ranking & Shuffled-Outcome Stress Tests",
        "caption": "Left: 105 genera with zero raw detections in all 77 tumors rank MS1_Putative perfectly (AUC 1.000) and agree on 73/77 Putative (0.948) and 71/77 Plate-Center (0.922) labels under clipped Bray-Curtis PAM. Right: Binary death-status ROC AUC (27 deaths, 50 censored) for the fixed 15-genus signature drops from 0.833 (adjusted in-sample) to 0.710 (adjusted 10×5 CV) and 0.529 (raw-derived 10×5 CV), while hatched 50-permutation shuffled-outcome in-sample stress tests (reselecting top-15 features per draw) average 0.921 (full matrix) and 0.804 (top-35-variance pool).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_signature_and_cox.png",
        "title": "Figure 2 · 15-Genus Death-Status Ranking & Explicit-Tier MS1_PC Cox Attenuation",
        "caption": "Left: Hatched 50-permutation shuffled-outcome in-sample stress tests (reselecting top-15 features per draw) average 0.921 (full matrix) and 0.804 (35-candidate pool), compared against fixed-15-feature AFT in-sample (0.833), Voom-PR 10×5 CV (0.710, C=0.686), and raw log-CPM 10×5 CV (0.529, C=0.538; LogReg 0.530). Right: MS1_PC Cox hazard ratios attenuate with wide uncertainty across explicit adjustment tiers (tier-matched zb_CR, zb_PR, Stage, and host C1A).",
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
