#!/usr/bin/env python3
"""Generate tiered audit figures for Case 00 (Poore et al., Nature 2020 — Retracted Seed).

Produces print-legible (300 DPI) figures tailored to each layer of the 3-layer brief:
  - Layer 1 (Plain-English): consistent Kraken-Voom All-Putative apples-to-apples skill chart
  - Layer 2 (Methodological): Voom-SNM leakage, batch Adjusted R² (with df), and 3-matrix collapse
  - Layer 3 (Technical): per-center WGS LOCO breakdown and paired HNSC positive controls

Reads flat ./audit_metrics.json (no raw data required) and writes PNGs + figures/manifest.json.
"""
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
    """Layer 1 (Plain-English): Apples-to-apples Voom-SNM skill above random chance."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.2, 3.7), constrained_layout=True)

    labels = [
        f"Grouped WGS Refit (All-Put.)\nN={metrics['kraken_allput_wgs_indist_n']:,}, {metrics['kraken_allput_wgs_indist_classes']} cancers",
        f"3 Adjusted Fake Controls (Voom)\nN={metrics['leak_spikes_all_n']:,}, {metrics['leak_spikes_all_classes']} cancers — should fail",
        f"Held-Out Seq. Centers (All-Put.)\nN={metrics['kraken_allput_wgs_loco_n']:,}, {metrics['kraken_allput_wgs_loco_classes']} cancers",
        f"Same-Specimen RNA → DNA (All-Put.)\nN={metrics['kraken_allput_r2w_specimen_n']:,} rows ({metrics['kraken_allput_shared_specimens']:,} IDs)",
        f"Total Read-Count Only (Baseline)\nN={metrics['leak_libsize_unc_n']:,}, {metrics['leak_libsize_unc_classes']} cancers (UNC)",
    ]
    vals = [
        metrics["kraken_allput_wgs_indist_mcc"],
        metrics["leak_spikes_all_mcc"],
        metrics["kraken_allput_wgs_loco_mcc"],
        metrics["kraken_allput_r2w_specimen_mcc"],
        metrics["leak_libsize_unc_mcc"],
    ]
    cols = ["#64748b", "#d97706", "#b91c1c", "#991b1b", "#0f766e"]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=cols, height=0.58)
    for yi, v in zip(y, vals):
        ax.text(v + 0.018, yi, f"{v:.2f}", va="center", fontweight="bold", fontsize=9.5, color="#0f172a")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.4)
    ax.set_xlim(0, 0.84)
    ax.set_xlabel("Chance-Corrected Classification Score (MCC: 0 = Chance, <0 Possible, 1 = Perfect)")
    return fig


def plot_layer2_leakage_and_batch(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Supervised Voom-SNM leakage & batch Adjusted R²."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 4.0), constrained_layout=True)

    labels_a = [
        "SHOGUN-Voom\nRaw Zeros Only (97.3%)",
        "SHOGUN-Raw\nBinary Presence",
        "Kraken-Voom-Full\nRaw Zeros Only (55.7%)",
        "3 Spike-Ins Only\n(Within UNC)",
        "Total Read-Count\nBaseline (UNC)",
    ]
    vals_a = [
        metrics["leak_shogun_zeros_mcc"],
        metrics["leak_shogun_binary_mcc"],
        metrics["leak_kraken_zeros_mcc"],
        metrics["leak_spikes_unc_mcc"],
        metrics["leak_libsize_unc_mcc"],
    ]
    y_a = np.arange(len(labels_a))[::-1]
    ax1.barh(y_a, vals_a, color=["#b91c1c", "#64748b", "#dc2626", "#d97706", "#0f766e"], height=0.56)
    for y, v in zip(y_a, vals_a):
        ax1.text(v + 0.018, y, f"{v:.3f}", va="center", fontweight="bold", fontsize=9.4, color="#0f172a")
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=9.4)
    ax1.set_xlim(0, 1.00)
    ax1.set_xlabel("3-Fold GroupCase CV MCC")
    ax1.set_title("A. Voom-SNM Target Leakage", fontweight="bold", pad=8)

    x = np.arange(2)
    w = 0.34
    batch_r2 = [metrics["wgs_median_adj_r2_center"], metrics["all_samples_median_adj_r2_batch_combo"]]
    cancer_r2 = [metrics["wgs_median_adj_r2_cancer"], metrics["all_samples_median_adj_r2_cancer"]]
    b1 = ax2.bar(x - w / 2, batch_r2, width=w, color="#b91c1c", hatch="///", edgecolor="white", label="Batch / Center (Adj. R²)")
    b2 = ax2.bar(x + w / 2, cancer_r2, width=w, color="#0f766e", edgecolor="white", label="Cancer Type (Adj. R²)")
    for rect in b1:
        h = rect.get_height()
        ax2.text(rect.get_x() + rect.get_width() / 2, h + 0.008, f"{h:.3f}", ha="center", va="bottom", fontweight="bold", fontsize=9.4, color="#7f1d1d")
    for rect in b2:
        h = rect.get_height()
        ax2.text(rect.get_x() + rect.get_width() / 2, h + 0.008, f"{h:.3f}", ha="center", va="bottom", fontweight="bold", fontsize=9.4, color="#115e59")
    ax2.set_xticks(x)
    ax2.set_xticklabels(
        [
            f"WGS (N={metrics['wgs_only_n_samples']:,})\n{metrics['wgs_n_centers']} Centers (5 df) vs.\n{metrics['wgs_n_cancers']} Cancers (23 df)",
            f"All (N=17,625)\n{metrics['all_samples_n_batch_combos']} Batches (17 df) vs.\n{metrics['all_samples_n_cancers']} Cancers (31 df)",
        ],
        fontsize=9.2,
    )
    ax2.set_ylim(0, 0.48)
    ax2.set_ylabel("Median One-Way ANOVA Adj. R²")
    ax2.set_title("B. Marginal Batch vs. Cancer Adj. R²", fontweight="bold", pad=8)
    ax2.legend(frameon=False, loc="upper left", fontsize=9.4)
    return fig


def plot_layer2_transfer_collapse(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Cross-center (WGS LOCO) & cross-assay collapse."""
    _apply_style()
    matrices = [
        ("Kraken-Raw", "kraken_raw", "#475569"),
        ("Kraken-Voom All-Putative", "kraken_allput", "#d97706"),
        ("SHOGUN-Voom Quantile", "shogun_voom", "#b91c1c"),
    ]
    regimes = [
        ("WGS In-Dist\n(3-Fold CV)", "wgs_indist_mcc"),
        ("WGS LOCO\n(New Center)", "wgs_loco_mcc"),
        ("Same-Patient\nRNA → WGS", "r2w_patient_mcc"),
        ("Same-Specimen\nRNA → WGS", "r2w_specimen_mcc"),
        ("Disjoint\nWGS → RNA", "w2r_disjoint_mcc"),
    ]

    fig, ax = plt.subplots(figsize=(7.5, 3.8), constrained_layout=True)
    x = np.arange(len(regimes))
    w = 0.26
    hatches = ["", "///", "..."]
    for idx, (lbl, prefix, col) in enumerate(matrices):
        vals = [metrics[f"{prefix}_{suffix}"] for _, suffix in regimes]
        bars = ax.bar(x + (idx - 1) * w, vals, width=w, color=col, hatch=hatches[idx], edgecolor="white", label=lbl)
        for rect, v in zip(bars, vals):
            y_txt = (v + 0.018) if v >= 0 else (v - 0.062)
            ax.text(rect.get_x() + rect.get_width() / 2, y_txt, f"{v:.2f}", ha="center", va="bottom", fontsize=9.4, fontweight="bold")
    ax.axhline(0, color="#334155", linewidth=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([r[0] for r in regimes], fontsize=9.4)
    ax.set_ylim(-0.14, 0.96)
    ax.set_ylabel("Matthews Correlation Coefficient (MCC)")
    ax.legend(frameon=False, loc="upper right", fontsize=9.4)
    return fig


def plot_layer3_technical_diagnostics(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 3 (Technical): Per-center WGS LOCO breakdown & paired HNSC positive controls."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 4.1), constrained_layout=True)

    centers = [
        ("harvard", "Harvard (n=2,027)"),
        ("broad", "Broad (n=759)"),
        ("washu", "WashU (n=458)"),
        ("mda_iacs", "MD Anderson IACS\n(n=425)"),
        ("baylor", "Baylor (n=389)"),
        ("mda_rppa", "MD Anderson RPPA\n(n=11, 5 cancers*)"),
    ]
    y_c = np.arange(len(centers))[::-1]
    c_vals = [metrics[f"kraken_allput_loco_{slug}_mcc"] for slug, _ in centers]
    c_cols = ["#94a3b8" if metrics[f"kraken_allput_loco_{slug}_n"] < 50 else "#dc2626" for slug, _ in centers]
    ax1.barh(y_c, c_vals, color=c_cols, height=0.58)
    for y, v in zip(y_c, c_vals):
        ax1.text(v + 0.015, y, f"{v:.3f}", va="center", fontsize=9.4, fontweight="bold")
    ax1.set_yticks(y_c)
    ax1.set_yticklabels([lbl for _, lbl in centers], fontsize=9.4)
    ax1.set_xlim(0, 0.74)
    ax1.set_xlabel("Held-Out Center MCC (All-Putative)")
    ax1.set_title("A. Per-Center WGS LOCO", fontweight="bold", pad=8)

    labels_p = [
        "Fusobacterium\n(Positive Control, Raw)",
        "HPV / Alphapapillomavirus\n(Positive Control, Raw)",
        "1,406 Biological Genera\n(Voom-SNM, inflated)",
        "1,351 Non-Zero Raw Genera\n(55 all-zero excluded)",
    ]
    vals_p = [
        metrics["hnsc_fuso_raw_rho"],
        metrics["hnsc_hpv_raw_rho"],
        metrics["hnsc_voom_allput_median_rho"],
        metrics["hnsc_raw_median_rho"],
    ]
    y_p = np.arange(len(labels_p))[::-1]
    ax2.barh(y_p, vals_p, color=["#0f766e", "#0d9488", "#d97706", "#b91c1c"], height=0.55)
    for y, v in zip(y_p, vals_p):
        if v >= 0.65:
            ax2.text(v - 0.025, y, f"ρ = +{v:.4f}", va="center", ha="right", fontweight="bold", fontsize=9.4, color="white")
        else:
            ax2.text(v + 0.020, y, f"ρ = +{v:.4f}", va="center", ha="left", fontweight="bold", fontsize=9.4, color="#0f172a")
    ax2.set_yticks(y_p)
    ax2.set_yticklabels(labels_p, fontsize=9.4)
    ax2.set_xlim(0, 1.00)
    ax2.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.set_xlabel(f"Paired RNA vs. WGS ρ (HNSC, n={metrics['hnsc_n_paired_tumors']})")
    ax2.set_title("B. Pathogens vs. Pan-Cancer Median", fontweight="bold", pad=8)
    return fig


def table_decontamination_tiers(metrics: dict[str, Any]) -> pd.DataFrame:
    tier_specs = [
        ("Kraken-Raw", "kraken_raw"),
        ("Voom-SNM-Full", "voom_snm_full"),
        ("Likely-Contaminants-Removed", "likely_removed"),
        ("All-Putative-Contaminants-Removed", "all_putative_removed"),
        ("Plate-Center-Filtering", "plate_center_filtering"),
        ("Most-Stringent-Filtering", "most_stringent_filtering"),
    ]
    return pd.DataFrame(
        [
            {
                "Decontamination Tier": label,
                "Features": metrics[f"tier_{slug}_n_features"],
                "% of Raw": metrics[f"tier_{slug}_pct_of_raw"],
                "Synthetic Spike-Ins Kept": metrics[f"tier_{slug}_n_spike_ins"],
                "Retains HPV": "YES" if metrics[f"tier_{slug}_retains_hpv"] else "DROPPED",
                "Retains Fusobacterium": "YES" if metrics[f"tier_{slug}_retains_fuso"] else "DROPPED",
            }
            for label, slug in tier_specs
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Independent Refit vs. Adjusted Fake Controls",
        "caption": "Chance-corrected classification scores (MCC: 0 = chance, <0 possible, 1 = perfect) from our independent Random Forest refit on Poore et al.'s Voom-SNM tables. Grouped WGS testing (4,649 rows, 24 cancers) scores 0.67 (68.96% accuracy), yet 3 adjusted fake control columns alone score 0.55 (57.44% accuracy). Held-out sequencing centers (4,069 eligible rows, 18 multi-center cancers: MCC 0.02, 7.82% accuracy) and same-specimen RNA → DNA (2,382 rows from 2,143 shared specimen IDs: MCC 0.02, 6.72% accuracy) fall to the total read-count floor (0.01).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_leakage_and_batch.png",
        "title": "Figure 2 · Supervised Voom-SNM Leakage & Marginal Technical Batch Variance",
        "caption": "Left: Median-masked Voom values at raw-zero cells (which still retain where detections occurred) exceed raw binary presence/absence (+0.210 on SHOGUN, +0.103 on Kraken-Full), and 3 synthetic spike-ins score MCC 0.468 even within a single sequencing center (UNC). Right: Median one-way ANOVA adjusted R² for marginal batch vs. cancer type (0.279 vs. 0.159 in WGS across 6 center levels / 5 df vs. 24 cancer levels / 23 df; 0.351 vs. 0.101 overall across 18 center-assay-platform levels / 17 df vs. 32 cancer levels / 31 df). Ordinary one-way R² is higher for batch in 78.8% (1,543/1,958) of WGS genera and 92.2% (1,837/1,993) overall (adjusted R² wins: 84.8% and 94.4%).",
        "func": "plot_layer2_leakage_and_batch",
    },
    {
        "layer": 2,
        "filename": "fig3_layer2_transfer_collapse.png",
        "title": "Figure 3 · Cross-Center (WGS LOCO) & Cross-Assay Collapse Across All 3 Matrices",
        "caption": "In-distribution WGS CV (MCC 0.67–0.76) collapses to near-zero under patient-disjoint WGS LOCO and same-patient/same-specimen RNA → WGS across Kraken-Raw, Kraken-Voom All-Putative, and SHOGUN-Voom.",
        "func": "plot_layer2_transfer_collapse",
    },
    {
        "layer": 3,
        "filename": "fig4_layer3_technical_diagnostics.png",
        "title": "Figure 4 · Per-Center WGS LOCO & Paired HNSC Positive Controls",
        "caption": "Left: Held-out center MCC collapses across every major TCGA WGS center (Harvard, Broad, WashU, MD Anderson IACS, Baylor); note that MD Anderson RPPA (marked *) is a tiny 11-sample, 5-cancer subset. Right: Known pathogens (Fusobacterium ρ=+0.811, HPV ρ=+0.506) replicate across paired RNA-Seq & WGS while the 1,351 non-zero raw genera have a median of +0.0033 (55 genera are all-zero in HNSC).",
        "func": "plot_layer3_technical_diagnostics",
        "table_func": "table_decontamination_tiers",
    },
]


def main() -> None:
    os.environ.setdefault("MPLBACKEND", "Agg")
    os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="mpl_fig_"))
    plt.switch_backend("Agg")

    metrics = json.loads(METRICS_PATH.read_text(encoding="utf-8"))
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    manifest: list[dict[str, Any]] = []
    for spec in FIGURES:
        fig = globals()[spec["func"]](metrics)
        fig.savefig(FIGURES_DIR / spec["filename"], dpi=300, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        manifest.append(
            {
                "layer": spec.get("layer", 2),
                "filename": spec["filename"],
                "title": spec["title"],
                "caption": spec["caption"],
                "func": spec["func"],
                "table_func": spec.get("table_func", ""),
            }
        )
    (FIGURES_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Generated {len(manifest)} 300-DPI tiered figure(s) in {FIGURES_DIR}")


if __name__ == "__main__":
    main()
