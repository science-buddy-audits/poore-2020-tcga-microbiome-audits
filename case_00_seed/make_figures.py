#!/usr/bin/env python3
"""Generate audit figures for Case 00 (Poore et al., Nature 2020 — Retracted Seed).

Reads ./audit_metrics.json (no raw data required) and writes PNG charts +
figures/manifest.json into ./figures/.
"""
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


def plot_voom_leakage(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    leak = metrics["voom_snm_leakage"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 4.5), constrained_layout=True)

    labels_a = [
        "3 Synthetic Spike-Ins Only\n(All 17,625 samples, 32 cancers)",
        "3 Synthetic Spike-Ins Only\n(Within UNC only, 28 cancers)",
        "Control: Library Size Only\n(Within UNC only, 28 cancers)",
    ]
    vals_a = [
        leak["spike_ins_only_all_samples_groupcase_cv"]["mcc"],
        leak["spike_ins_only_within_unc_groupcase_cv"]["mcc"],
        leak["within_unc_library_size_only_groupcase_cv"]["mcc"],
    ]
    y_a = np.arange(len(labels_a))[::-1]
    ax1.barh(y_a, vals_a, color=["#b91c1c", "#dc2626", "#64748b"], height=0.55)
    for y, v in zip(y_a, vals_a):
        ax1.text(v + 0.015, y, f"MCC {v:.3f}", va="center", fontweight="bold", color="#0f172a")
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=9)
    ax1.set_xlim(0, 0.74)
    ax1.set_xlabel("3-Fold Patient-Grouped CV MCC")
    ax1.set_title("A. Synthetic Spike-In Controls Alone Classify Cancer", fontweight="bold", pad=10)

    labels_b = [
        "SHOGUN-Voom\nRaw Zeros Only (97.3%)",
        "SHOGUN-Raw\nBinary Presence",
        "Kraken-Voom-Full\nRaw Zeros Only (55.7%)",
        "Kraken-Raw\nBinary Presence",
    ]
    vals_b = [
        leak["shogun_voom_all_1594_exact_raw_zeros_only"]["mcc"],
        leak["shogun_raw_all_1594_binary_presence"]["mcc"],
        leak["kraken_voom_full_exact_raw_zeros_only"]["mcc"],
        leak["kraken_raw_full_binary_presence"]["mcc"],
    ]
    y_b = np.arange(len(labels_b))[::-1]
    ax2.barh(y_b, vals_b, color=["#b91c1c", "#64748b", "#dc2626", "#94a3b8"], height=0.55)
    for y, v in zip(y_b, vals_b):
        ax2.text(v + 0.015, y, f"MCC {v:.3f}", va="center", fontweight="bold", color="#0f172a")
    ax2.set_yticks(y_b)
    ax2.set_yticklabels(labels_b, fontsize=9)
    ax2.set_xlim(0, 0.96)
    ax2.set_xlabel("3-Fold Patient-Grouped CV MCC")
    ax2.set_title("B. Voom Values at Raw-Zero Cells Beat True Presence", fontweight="bold", pad=10)
    return fig


def table_voom_leakage(metrics: dict[str, Any]) -> pd.DataFrame:
    leak = metrics["voom_snm_leakage"]
    return pd.DataFrame(
        [
            {"Test": "3 Spike-Ins Only (All Samples)", "N": leak["spike_ins_only_all_samples_groupcase_cv"]["n_samples"], "Accuracy": leak["spike_ins_only_all_samples_groupcase_cv"]["accuracy"], "MCC": leak["spike_ins_only_all_samples_groupcase_cv"]["mcc"]},
            {"Test": "3 Spike-Ins Only (Within UNC)", "N": leak["spike_ins_only_within_unc_groupcase_cv"]["n_samples"], "Accuracy": leak["spike_ins_only_within_unc_groupcase_cv"]["accuracy"], "MCC": leak["spike_ins_only_within_unc_groupcase_cv"]["mcc"]},
            {"Test": "Library-Size Baseline (Within UNC)", "N": leak["within_unc_library_size_only_groupcase_cv"]["n_samples"], "Accuracy": leak["within_unc_library_size_only_groupcase_cv"]["accuracy"], "MCC": leak["within_unc_library_size_only_groupcase_cv"]["mcc"]},
            {"Test": "SHOGUN-Voom Exact Raw Zeros Only", "N": leak["shogun_voom_all_1594_exact_raw_zeros_only"]["n_samples"], "Accuracy": leak["shogun_voom_all_1594_exact_raw_zeros_only"]["accuracy"], "MCC": leak["shogun_voom_all_1594_exact_raw_zeros_only"]["mcc"]},
            {"Test": "SHOGUN-Raw Binary Presence", "N": leak["shogun_raw_all_1594_binary_presence"]["n_samples"], "Accuracy": leak["shogun_raw_all_1594_binary_presence"]["accuracy"], "MCC": leak["shogun_raw_all_1594_binary_presence"]["mcc"]},
            {"Test": "Kraken-Voom-Full Exact Raw Zeros Only", "N": leak["kraken_voom_full_exact_raw_zeros_only"]["n_samples"], "Accuracy": leak["kraken_voom_full_exact_raw_zeros_only"]["accuracy"], "MCC": leak["kraken_voom_full_exact_raw_zeros_only"]["mcc"]},
            {"Test": "Kraken-Raw Binary Presence", "N": leak["kraken_raw_full_binary_presence"]["n_samples"], "Accuracy": leak["kraken_raw_full_binary_presence"]["accuracy"], "MCC": leak["kraken_raw_full_binary_presence"]["mcc"]},
        ]
    )


def plot_batch_variance(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    bv = metrics["batch_variance"]
    fig, ax = plt.subplots(figsize=(8.8, 3.9), constrained_layout=True)
    x = np.arange(2)
    w = 0.32
    batch_r2 = [bv["wgs_median_r2_center"], bv["all_samples_median_r2_batch_combo"]]
    cancer_r2 = [bv["wgs_median_r2_cancer"], bv["all_samples_median_r2_cancer"]]
    b1 = ax.bar(x - w / 2, batch_r2, width=w, color="#b91c1c", label="Technical Batch / Sequencing Center (Median R²)")
    b2 = ax.bar(x + w / 2, cancer_r2, width=w, color="#0f766e", label="Cancer Type (Median R²)")
    for rect in b1:
        h = rect.get_height()
        ax.text(rect.get_x() + rect.get_width() / 2, h + 0.008, f"{h:.3f}", ha="center", va="bottom", fontweight="bold", color="#7f1d1d")
    for rect in b2:
        h = rect.get_height()
        ax.text(rect.get_x() + rect.get_width() / 2, h + 0.008, f"{h:.3f}", ha="center", va="bottom", fontweight="bold", color="#115e59")
    ax.set_xticks(x)
    ax.set_xticklabels(
        [
            f"WGS Only (N={bv['wgs_only_n_samples']:,})\n{bv['wgs_pct_genera_center_gt_cancer']:.1f}% genera: Center > Cancer",
            f"All Samples (N=17,625)\n{bv['all_samples_pct_genera_batch_gt_cancer']:.1f}% genera: Batch > Cancer",
        ],
        fontsize=9.5,
    )
    ax.set_ylim(0, 0.44)
    ax.set_ylabel("Median One-Way ANOVA R² (Kraken-Raw log1p)")
    ax.set_title("Technical Batch Explains Far More Microbial Variance Than Cancer Type", fontweight="bold", pad=10)
    ax.legend(frameon=False, loc="upper left")
    return fig


def plot_transfer_collapse(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    tt = metrics["transfer_tests"]
    matrices = [
        ("Kraken-Raw", "kraken_raw", "#475569"),
        ("Kraken-Voom\nAll-Putative", "kraken_voom_snm_all_putative", "#d97706"),
        ("SHOGUN-Voom\nQuantile", "shogun_voom_snm_quantile", "#b91c1c"),
    ]
    regimes = [
        ("WGS In-Dist\n(3-Fold CV)", lambda m: m["wgs_loco"]["wgs_in_dist_groupcase_cv"]["mcc"]),
        ("WGS LOCO\n(New Center)", lambda m: m["wgs_loco"]["wgs_loco_pooled"]["mcc"]),
        ("Same-Patient\nRNA → WGS", lambda m: m["cross_assay"]["rna_to_wgs_same_patient"]["mcc"]),
        ("Same-Specimen\nRNA → WGS", lambda m: m["cross_assay"]["rna_to_wgs_same_specimen"]["mcc"]),
        ("Disjoint\nWGS → RNA", lambda m: m["cross_assay"]["wgs_to_rna_disjoint_patient"]["mcc"]),
    ]

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(14.8, 4.8), gridspec_kw={"width_ratios": [1.45, 1.0]}, constrained_layout=True
    )
    x = np.arange(len(regimes))
    w = 0.26
    for idx, (lbl, key, col) in enumerate(matrices):
        vals = [fn(tt[key]) for _, fn in regimes]
        bars = ax1.bar(x + (idx - 1) * w, vals, width=w, color=col, label=lbl.replace("\n", " "))
        for rect, v in zip(bars, vals):
            y_txt = (v + 0.018) if v >= 0 else (v - 0.042)
            ax1.text(rect.get_x() + rect.get_width() / 2, y_txt, f"{v:.2f}", ha="center", va="bottom", fontsize=7.4, fontweight="bold")
    ax1.axhline(0, color="#334155", linewidth=0.8)
    ax1.set_xticks(x)
    ax1.set_xticklabels([r[0] for r in regimes], fontsize=8.8)
    ax1.set_ylim(-0.10, 0.90)
    ax1.set_ylabel("Matthews Correlation Coefficient (MCC)")
    ax1.set_title("A. In-Distribution vs. Cross-Center & Cross-Assay Collapse", fontweight="bold", pad=10)
    ax1.legend(frameon=False, loc="upper right", fontsize=8.8)

    by_ctr = tt["kraken_voom_snm_all_putative"]["wgs_loco"]["wgs_loco_by_center"]
    short_names = {
        "Harvard Medical School": "Harvard (n=2,027)",
        "Broad Institute of MIT and Harvard": "Broad (n=759)",
        "Washington University School of Medicine": "WashU (n=458)",
        "MD Anderson - Institute for Applied Cancer Science": "MD Anderson IACS\n(n=425)",
        "Baylor College of Medicine": "Baylor (n=389)",
        "MD Anderson - RPPA Core Facility (Proteomics)": "MD Anderson RPPA\n(n=11*)",
    }
    ordered_ctrs = sorted(by_ctr.keys(), key=lambda c: by_ctr[c]["n_eval"], reverse=True)
    y_c = np.arange(len(ordered_ctrs))[::-1]
    c_vals = [by_ctr[c]["mcc"] for c in ordered_ctrs]
    c_cols = ["#94a3b8" if by_ctr[c]["n_eval"] < 50 else "#dc2626" for c in ordered_ctrs]
    ax2.barh(y_c, c_vals, color=c_cols, height=0.58)
    for y, v in zip(y_c, c_vals):
        ax2.text(v + 0.015, y, f"{v:.3f}", va="center", fontsize=8.5, fontweight="bold")
    ax2.set_yticks(y_c)
    ax2.set_yticklabels([short_names.get(c, c) for c in ordered_ctrs], fontsize=8.8)
    ax2.set_xlim(0, 0.65)
    ax2.set_xlabel("Held-Out Center MCC (Kraken-Voom All-Putative)")
    ax2.set_title("B. Per-Center WGS LOCO (*n=11 tiny outlier)", fontweight="bold", pad=10)
    return fig


def plot_positive_controls(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    ph = metrics["paired_hnsc_concordance"]
    pc = ph["positive_controls"]
    fig, ax = plt.subplots(figsize=(9.2, 3.8), constrained_layout=True)
    labels_p = [
        "Fusobacterium (Positive Control)\nRaw log-CPM",
        "Alphapapillomavirus / HPV (Positive Control)\nRaw log-CPM",
        "All 1,406 Genera Median\nVoom-SNM All-Putative (inflated)",
        "All 1,351 Finite Genera Median\nRaw log-CPM (genome-wide)",
    ]
    vals_p = [
        pc["Fusobacterium"]["raw_logcpm_rho"],
        pc["Alphapapillomavirus"]["raw_logcpm_rho"],
        ph["voom_allput_median_rho"],
        ph["raw_logcpm_median_rho"],
    ]
    y_p = np.arange(len(labels_p))[::-1]
    ax.barh(y_p, vals_p, color=["#0f766e", "#0d9488", "#d97706", "#b91c1c"], height=0.55)
    for y, v in zip(y_p, vals_p):
        ax.text(v + 0.015, y, f"ρ = +{v:.4f}", va="center", fontweight="bold", color="#0f172a")
    ax.set_yticks(y_p)
    ax.set_yticklabels(labels_p, fontsize=9)
    ax.set_xlim(0, 0.98)
    ax.set_xlabel(f"Paired Same-Tumor RNA-Seq vs. WGS Spearman ρ (TCGA-HNSC, n = {ph['n_paired_primary_tumors']})")
    ax.set_title("Real Pathogens Replicate Cleanly Across Assays; Pan-Cancer Matrix Does Not", fontweight="bold", pad=10)
    return fig


def table_decontamination_tiers(metrics: dict[str, Any]) -> pd.DataFrame:
    inv = metrics["inventory"]
    return pd.DataFrame(
        [
            {
                "Decontamination Tier": tier_name,
                "Features": td["n_features"],
                "% of Raw": td["pct_of_raw"],
                "Synthetic Spike-Ins Kept": td["n_synthetic_spike_ins"],
                "Retains HPV (Alphapapillomavirus)": "YES" if td["retains_Alphapapillomavirus"] else "DROPPED",
                "Retains Fusobacterium": "YES" if td["retains_Fusobacterium"] else "DROPPED",
            }
            for tier_name, td in inv["decontamination_tiers"].items()
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "filename": "fig1_voom_leakage.png",
        "title": "1. Supervised Voom-SNM Target Leakage (Spike-Ins & Raw-Zero Cells)",
        "caption": "3 synthetic spike-in controls alone classify 32 cancers (MCC 0.553; UNC 0.468 vs library-size 0.011), and Voom values at exact raw-zero cells beat true binary presence/absence.",
        "func": "plot_voom_leakage",
        "table_func": "table_voom_leakage",
    },
    {
        "filename": "fig2_batch_variance.png",
        "title": "2. Sequencing-Center & Assay Batch Dominance",
        "caption": "Median one-way ANOVA R² on Kraken-Raw log1p counts: technical batch exceeds cancer type for 78.8% of genera within WGS and 92.2% across all 17,625 samples.",
        "func": "plot_batch_variance",
    },
    {
        "filename": "fig3_transfer_collapse.png",
        "title": "3. Cross-Center (WGS LOCO) & Same-Patient Cross-Assay Collapse",
        "caption": "In-distribution WGS CV (MCC 0.67–0.76) collapses to near-zero when holding out sequencing centers or transferring from RNA-Seq to WGS DNA of the exact same patients.",
        "func": "plot_transfer_collapse",
    },
    {
        "filename": "fig4_positive_controls.png",
        "title": "4. Paired HNSC Positive Controls vs. Pan-Cancer Median & Filtering Inversion",
        "caption": "Real pathogens (Fusobacterium ρ=+0.811, HPV ρ=+0.506) replicate across paired RNA-Seq & WGS in raw counts, yet the genome-wide median is +0.0033 and stringent tiers drop both pathogens while keeping synthetic spike-ins.",
        "func": "plot_positive_controls",
        "table_func": "table_decontamination_tiers",
    },
]


def main() -> None:
    metrics = json.loads(METRICS_PATH.read_text(encoding="utf-8"))
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    manifest: list[dict[str, str]] = []
    for spec in FIGURES:
        fn = globals()[spec["func"]]
        fig = fn(metrics)
        out_path = FIGURES_DIR / spec["filename"]
        fig.savefig(out_path, dpi=150, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        manifest.append(
            {
                "filename": spec["filename"],
                "title": spec["title"],
                "caption": spec["caption"],
                "func": spec["func"],
                "table_func": spec.get("table_func", ""),
            }
        )
    (FIGURES_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Generated {len(manifest)} figure(s) in {FIGURES_DIR}")


if __name__ == "__main__":
    main()
