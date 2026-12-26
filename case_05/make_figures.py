#!/usr/bin/env python3
"""Generate audit figures for Case 05 (Li et al., iMeta 2023, TCGA-ACC)."""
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


def plot_signature_and_cox_attenuation(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    ac = metrics["author_clusters_and_zero_read_artifact"]
    sig = metrics["fifteen_genus_signature"]
    mc = metrics["multivariate_cox_ms1_pc"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 4.6), constrained_layout=True)

    labels_a = [
        "Pure Null Perm (50x)\nIn-Sample Top-15 AFT",
        "Published Voom-PR\nIn-Sample AFT",
        "Voom-PR 10x5 CV\n(Carries Zero-Read Shift)",
        "Raw log-CPM 10x5 CV\n(AFT, Leak-Free)",
        "Raw log-CPM 10x5 CV\n(LogReg, Leak-Free)",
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
        ax1.text(v + 0.015, y, f"AUC {v:.3f}", va="center", fontweight="bold", color="#0f172a")
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=8.6)
    ax1.set_xlim(0, 1.08)
    ax1.set_xlabel("ROC AUC")
    ax1.set_title("A. 15-Genus Signature Collapses on Raw Counts", fontweight="bold", pad=10)

    cox_rows = [
        ("Univariate MS1 (PC)", ac["ms1_pc_univariate_hr"], ac["ms1_pc_univariate_cox_p"]),
        ("+ Tumor Stage", mc["plus_stage"]["hr"], mc["plus_stage"]["p"]),
        ("+ Zero-Read Baseline (zb_pr)", mc["plus_zb_pr"]["hr"], mc["plus_zb_pr"]["p"]),
        ("+ Stage + C1A Subtype", mc["plus_stage_and_c1a"]["hr"], mc["plus_stage_and_c1a"]["p"]),
        ("+ zb_pr + Tumor Stage", mc["plus_zb_pr_and_stage"]["hr"], mc["plus_zb_pr_and_stage"]["p"]),
    ]
    y_b = np.arange(len(cox_rows))[::-1]
    hrs = [r[1] for r in cox_rows]
    ps = [r[2] for r in cox_rows]
    cols_b = ["#b91c1c" if p < 0.05 else "#94a3b8" for p in ps]
    ax2.barh(y_b, hrs, color=cols_b, height=0.55)
    ax2.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0)
    for y, hr, p in zip(y_b, hrs, ps):
        ax2.text(hr + 0.25, y, f"HR {hr:.2f} (p={p:.3f})", va="center", fontsize=8.4, fontweight="bold")
    ax2.set_yticks(y_b)
    ax2.set_yticklabels([r[0] for r in cox_rows], fontsize=8.6)
    ax2.set_xlim(0, 14.5)
    ax2.set_xlabel("Cox Hazard Ratio (Grey = Non-Significant p ≥ 0.05)")
    ax2.set_title("B. MS1 Survival Attenuates Once Adjusted for Zero-Read Shift", fontweight="bold", pad=10)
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
        "filename": "fig1_signature_and_cox_attenuation.png",
        "title": "1. 15-Genus Signature Collapse on Raw Counts & MS1 Cox Attenuation",
        "caption": "105 genera with zero raw reads across all 77 ACC patients reproduce MS1/MS2 at AUC 1.000; raw log-CPM 10×5 CV drops to AUC 0.529, and MS1 survival attenuates to non-significance once adjusted for the zero-read shift.",
        "func": "plot_signature_and_cox_attenuation",
        "table_func": "table_zero_read_diagnostics",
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
