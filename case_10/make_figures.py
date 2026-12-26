#!/usr/bin/env python3
"""Generate audit figures for Case 10 (Kartal et al., Gut 2022 — Non-TCGA PDAC Control)."""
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


def plot_jaundice_and_ca19(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    es = metrics["es_discovery"]
    jc = metrics["jaundice_confounding"]
    de = metrics["de_validation"]
    ca = metrics["ca19_9_incremental_es_complete_cases"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 4.7), constrained_layout=True)

    strata = ["Jaundiced PDAC\nvs Controls", "Overall ES\n(Strict 10x10 CV)", "DE External\nValidation", "Non-Jaundiced\n(n=73)", "Early Non-Jaundiced\n(n=55)"]
    m1_vals = [jc["m1_jaundiced_pdac_vs_ctr_auc"], es["m1_strict_10x10_c01_auc"], de["m1_transfer_auc"], jc["m1_non_jaundiced_auc"], jc["m1_early_non_jaundiced_auc"]]
    m2_vals = [jc["m2_jaundiced_pdac_vs_ctr_auc"], es["m2_strict_10x10_auc"], de["m2_transfer_auc"], jc["m2_non_jaundiced_auc"], jc["m2_early_non_jaundiced_auc"]]
    y1 = np.arange(len(strata))[::-1]
    h = 0.34
    ax1.barh(y1 + h / 2, m1_vals, height=h, color="#0f766e", label="Model 1 (Unconstrained)")
    ax1.barh(y1 - h / 2, m2_vals, height=h, color="#b91c1c", label="Model 2 (Specificity-Enriched)")
    ax1.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    for y, v1, v2 in zip(y1, m1_vals, m2_vals):
        ax1.text(v1 + 0.012, y + h / 2, f"{v1:.3f}", va="center", fontsize=8.2, fontweight="bold", color="#115e59")
        ax1.text(v2 + 0.012, y - h / 2, f"{v2:.3f}", va="center", fontsize=8.2, fontweight="bold", color="#7f1d1d")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(strata, fontsize=8.6)
    ax1.set_xlim(0, 1.06)
    ax1.set_xlabel("ROC AUC")
    ax1.set_title("A. Core Signal Replicates, But Drops Sharply Without Jaundice", fontweight="bold", pad=10)
    ax1.legend(frameon=False, loc="lower right", fontsize=8.2)

    ca_labels = ["Binary CA19-9\nAlone", "Binary + M1\n(p=0.0014)", "Continuous CA19-9\nAlone", "Cont. + M1\n(p=0.169 NS)", "Cont. + M2\n(p=0.938 NS)"]
    ca_vals = [ca["binary_ca19_alone_auc"], ca["binary_ca19_plus_m1_auc"], ca["continuous_log1p_ca19_alone_auc"], ca["continuous_ca19_plus_m1_auc"], ca["continuous_ca19_plus_m2_auc"]]
    x2 = np.arange(len(ca_labels))
    bars = ax2.bar(x2, ca_vals, color=["#64748b", "#0f766e", "#475569", "#d97706", "#b91c1c"], width=0.56)
    for r, v in zip(bars, ca_vals):
        ax2.text(r.get_x() + r.get_width() / 2, v + 0.012, f"{v:.3f}", ha="center", va="bottom", fontsize=8.4, fontweight="bold")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(ca_labels, fontsize=8.2)
    ax2.set_ylim(0.70, 1.04)
    ax2.set_ylabel("ROC AUC (ES Complete Cases, n=77)")
    ax2.set_title("B. CA19-9 Gain Disappears When CA19-9 Is Continuous", fontweight="bold", pad=10)
    return fig


def table_external_specificity(metrics: dict[str, Any]) -> pd.DataFrame:
    ext = metrics["external_25_study_specificity"]
    es = metrics["es_discovery"]
    return pd.DataFrame(
        [
            {"External Specificity Metric (25 Studies)": "External Controls FPR (n=3,703)", "Model 1": f"{ext['m1_control_fpr']*100:.1f}%", "Model 2": f"{ext['m2_control_fpr']*100:.2f}%"},
            {"External Specificity Metric (25 Studies)": "External T2D FPR (n=382)", "Model 1": f"{ext['m1_t2d_fpr']*100:.1f}%", "Model 2": f"{ext['m2_t2d_fpr']*100:.2f}%"},
            {"External Specificity Metric (25 Studies)": "ES Sensitivity at 90% Specificity", "Model 1": f"{es['m1_sens_at_90spec']*100:.1f}%", "Model 2": f"{es['m2_sens_at_90spec']*100:.1f}%"},
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "filename": "fig1_jaundice_and_ca19.png",
        "title": "1. Obstructive Jaundice Stratification Drop & Continuous vs. Binary CA19-9",
        "caption": "Core fecal signal replicates externally (DE AUC 0.784), but excluding jaundiced patients drops M1/M2 sharply (early non-jaundiced M2=0.476), and incremental value over continuous log1p(CA19-9) is non-significant (p=0.169 / 0.938).",
        "func": "plot_jaundice_and_ca19",
        "table_func": "table_external_specificity",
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
