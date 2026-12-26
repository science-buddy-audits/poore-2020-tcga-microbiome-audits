#!/usr/bin/env python3
"""Generate tiered audit figures for Case 00 (Poore et al., Nature 2020 — Retracted Seed).

Produces print-legible (300 DPI) figures tailored to each layer of the 3-layer brief:
  - Layer 1 (Plain-English): consistent Kraken-Voom All-Putative apples-to-apples skill chart
  - Layer 2 (Methodological): Voom-SNM leakage, batch Adjusted R² (with df), and 3-matrix collapse
  - Layer 3 (Technical): per-center WGS LOCO breakdown and paired HNSC positive controls

Reads ./audit_metrics.json (no raw data required) and writes PNGs + figures/manifest.json.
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
            "font.size": 9.8,
            "axes.titlesize": 10.2,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 9.0,
            "ytick.labelsize": 9.0,
        }
    )


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): Apples-to-apples Voom-SNM skill above random chance."""
    _apply_style()
    leak = metrics["voom_snm_leakage"]
    ap = metrics["transfer_tests"]["kraken_voom_snm_all_putative"]

    fig, ax = plt.subplots(figsize=(8.0, 3.4), constrained_layout=True)
    in_dist = ap["wgs_loco"]["wgs_in_dist_groupcase_cv"]
    loco = ap["wgs_loco"]["wgs_loco_pooled"]
    spec_t = ap["cross_assay"]["rna_to_wgs_same_specimen"]
    spikes = leak["spike_ins_only_all_samples_groupcase_cv"]
    floor = leak["within_unc_library_size_only_groupcase_cv"]

    labels = [
        f"Same-Hospital Test (Voom All-Putative)\nN={in_dist['n_samples']:,}, {in_dist['n_classes']} cancers",
        f"3 Fake Control Columns Alone (Voom)\nN={spikes['n_samples']:,}, {spikes['n_classes']} cancers — should fail",
        f"New-Hospital Test (Voom All-Putative)\nN={loco['n_eval']:,}, {loco['n_classes_eval']} cancers",
        f"Same-Tissue RNA → DNA (Voom All-Putative)\nN={spec_t['n_test_wgs']:,}, {spec_t['n_classes_test']} cancers",
        f"Total Read-Count Only (Baseline Floor)\nN={floor['n_samples']:,}, {floor['n_classes']} cancers (UNC)",
    ]
    vals = [in_dist["mcc"], spikes["mcc"], loco["mcc"], spec_t["mcc"], floor["mcc"]]
    cols = ["#64748b", "#d97706", "#b91c1c", "#991b1b", "#0f766e"]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=cols, height=0.58)
    for yi, v in zip(y, vals):
        ax.text(v + 0.018, yi, f"{v:.2f}", va="center", fontweight="bold", fontsize=9.5, color="#0f172a")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.8)
    ax.set_xlim(0, 0.82)
    ax.set_xlabel("Classification Skill Above Random Chance (MCC: 0.00 = Random Guess, 1.00 = Perfect)")
    return fig


def plot_layer2_leakage_and_batch(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Supervised Voom-SNM leakage & batch Adjusted R²."""
    _apply_style()
    leak = metrics["voom_snm_leakage"]
    bv = metrics["batch_variance"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    labels_a = [
        "SHOGUN-Voom\nRaw Zeros Only (97.3%)",
        "SHOGUN-Raw\nBinary Presence",
        "Kraken-Voom-Full\nRaw Zeros Only (55.7%)",
        "3 Spike-Ins Only\n(Within UNC)",
        "Total Read-Count\nBaseline (UNC)",
    ]
    vals_a = [
        leak["shogun_voom_all_1594_exact_raw_zeros_only"]["mcc"],
        leak["shogun_raw_all_1594_binary_presence"]["mcc"],
        leak["kraken_voom_full_exact_raw_zeros_only"]["mcc"],
        leak["spike_ins_only_within_unc_groupcase_cv"]["mcc"],
        leak["within_unc_library_size_only_groupcase_cv"]["mcc"],
    ]
    y_a = np.arange(len(labels_a))[::-1]
    ax1.barh(y_a, vals_a, color=["#b91c1c", "#64748b", "#dc2626", "#d97706", "#0f766e"], height=0.56)
    for y, v in zip(y_a, vals_a):
        ax1.text(v + 0.018, y, f"{v:.3f}", va="center", fontweight="bold", fontsize=8.8, color="#0f172a")
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=8.5)
    ax1.set_xlim(0, 0.96)
    ax1.set_xlabel("3-Fold GroupCase CV MCC")
    ax1.set_title("A. Voom-SNM Target Leakage", fontweight="bold", pad=8)

    x = np.arange(2)
    w = 0.34
    batch_r2 = [bv["wgs_median_adj_r2_center"], bv["all_samples_median_adj_r2_batch_combo"]]
    cancer_r2 = [bv["wgs_median_adj_r2_cancer"], bv["all_samples_median_adj_r2_cancer"]]
    b1 = ax2.bar(x - w / 2, batch_r2, width=w, color="#b91c1c", label="Batch / Center (Adj. R²)")
    b2 = ax2.bar(x + w / 2, cancer_r2, width=w, color="#0f766e", label="Cancer Type (Adj. R²)")
    for rect in b1:
        h = rect.get_height()
        ax2.text(rect.get_x() + rect.get_width() / 2, h + 0.008, f"{h:.3f}", ha="center", va="bottom", fontweight="bold", fontsize=8.8, color="#7f1d1d")
    for rect in b2:
        h = rect.get_height()
        ax2.text(rect.get_x() + rect.get_width() / 2, h + 0.008, f"{h:.3f}", ha="center", va="bottom", fontweight="bold", fontsize=8.8, color="#115e59")
    ax2.set_xticks(x)
    ax2.set_xticklabels(
        [
            f"WGS (N={bv['wgs_only_n_samples']:,})\n{bv['wgs_n_centers']} Centers vs. {bv['wgs_n_cancers']} Cancers",
            f"All (N=17,625)\n{bv['all_samples_n_batch_combos']} Batches vs. {bv['all_samples_n_cancers']} Cancers",
        ],
        fontsize=8.4,
    )
    ax2.set_ylim(0, 0.44)
    ax2.set_ylabel("Median One-Way ANOVA Adj. R²")
    ax2.set_title("B. Batch Exceeds Cancer (Fewer df)", fontweight="bold", pad=8)
    ax2.legend(frameon=False, loc="upper left", fontsize=8.2)
    return fig


def plot_layer2_transfer_collapse(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): Cross-center (WGS LOCO) & cross-assay collapse."""
    _apply_style()
    tt = metrics["transfer_tests"]
    matrices = [
        ("Kraken-Raw", "kraken_raw", "#475569"),
        ("Kraken-Voom All-Putative", "kraken_voom_snm_all_putative", "#d97706"),
        ("SHOGUN-Voom Quantile", "shogun_voom_snm_quantile", "#b91c1c"),
    ]
    regimes = [
        ("WGS In-Dist\n(3-Fold CV)", lambda m: m["wgs_loco"]["wgs_in_dist_groupcase_cv"]["mcc"]),
        ("WGS LOCO\n(New Center)", lambda m: m["wgs_loco"]["wgs_loco_pooled"]["mcc"]),
        ("Same-Patient\nRNA → WGS", lambda m: m["cross_assay"]["rna_to_wgs_same_patient"]["mcc"]),
        ("Same-Specimen\nRNA → WGS", lambda m: m["cross_assay"]["rna_to_wgs_same_specimen"]["mcc"]),
        ("Disjoint\nWGS → RNA", lambda m: m["cross_assay"]["wgs_to_rna_disjoint_patient"]["mcc"]),
    ]

    fig, ax = plt.subplots(figsize=(8.4, 3.4), constrained_layout=True)
    x = np.arange(len(regimes))
    w = 0.26
    for idx, (lbl, key, col) in enumerate(matrices):
        vals = [fn(tt[key]) for _, fn in regimes]
        bars = ax.bar(x + (idx - 1) * w, vals, width=w, color=col, label=lbl)
        for rect, v in zip(bars, vals):
            y_txt = (v + 0.018) if v >= 0 else (v - 0.048)
            ax.text(rect.get_x() + rect.get_width() / 2, y_txt, f"{v:.2f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax.axhline(0, color="#334155", linewidth=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([r[0] for r in regimes], fontsize=8.6)
    ax.set_ylim(-0.11, 0.90)
    ax.set_ylabel("Matthews Correlation Coefficient (MCC)")
    ax.legend(frameon=False, loc="upper right", fontsize=8.5)
    return fig


def plot_layer3_technical_diagnostics(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 3 (Technical): Per-center WGS LOCO breakdown & paired HNSC positive controls."""
    _apply_style()
    by_ctr = metrics["transfer_tests"]["kraken_voom_snm_all_putative"]["wgs_loco"]["wgs_loco_by_center"]
    ph = metrics["paired_hnsc_concordance"]
    pc = ph["positive_controls"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    short_names = {
        "Harvard Medical School": "Harvard (n=2,027)",
        "Broad Institute of MIT and Harvard": "Broad (n=759)",
        "Washington University School of Medicine": "WashU (n=458)",
        "MD Anderson - Institute for Applied Cancer Science": "MD Anderson IACS\n(n=425)",
        "Baylor College of Medicine": "Baylor (n=389)",
        "MD Anderson - RPPA Core Facility (Proteomics)": "MD Anderson RPPA\n(n=11, 5 cancers*)",
    }
    ordered_ctrs = sorted(by_ctr.keys(), key=lambda c: by_ctr[c]["n_eval"], reverse=True)
    y_c = np.arange(len(ordered_ctrs))[::-1]
    c_vals = [by_ctr[c]["mcc"] for c in ordered_ctrs]
    c_cols = ["#94a3b8" if by_ctr[c]["n_eval"] < 50 else "#dc2626" for c in ordered_ctrs]
    ax1.barh(y_c, c_vals, color=c_cols, height=0.58)
    for y, v in zip(y_c, c_vals):
        ax1.text(v + 0.015, y, f"{v:.3f}", va="center", fontsize=8.5, fontweight="bold")
    ax1.set_yticks(y_c)
    ax1.set_yticklabels([short_names.get(c, c) for c in ordered_ctrs], fontsize=8.2)
    ax1.set_xlim(0, 0.66)
    ax1.set_xlabel("Held-Out Center MCC (All-Putative)")
    ax1.set_title("A. Per-Center WGS LOCO", fontweight="bold", pad=8)

    labels_p = [
        "Fusobacterium\n(Positive Control, Raw)",
        "HPV / Alphapapillomavirus\n(Positive Control, Raw)",
        "1,406 Biological Genera\n(Voom-SNM, inflated)",
        "1,351 Non-Zero Raw Genera\n(55 all-zero excluded)",
    ]
    vals_p = [
        pc["Fusobacterium"]["raw_logcpm_rho"],
        pc["Alphapapillomavirus"]["raw_logcpm_rho"],
        ph["voom_allput_median_rho"],
        ph["raw_logcpm_median_rho"],
    ]
    y_p = np.arange(len(labels_p))[::-1]
    ax2.barh(y_p, vals_p, color=["#0f766e", "#0d9488", "#d97706", "#b91c1c"], height=0.55)
    for y, v in zip(y_p, vals_p):
        ax2.text(v + 0.020, y, f"ρ = +{v:.4f}", va="center", fontweight="bold", fontsize=8.4, color="#0f172a")
    ax2.set_yticks(y_p)
    ax2.set_yticklabels(labels_p, fontsize=8.2)
    ax2.set_xlim(0, 1.08)
    ax2.set_xlabel(f"Paired RNA vs. WGS ρ (HNSC, n={ph['n_paired_primary_tumors']})")
    ax2.set_title("B. Pathogens vs. Pan-Cancer Median", fontweight="bold", pad=8)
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
                "Retains HPV": "YES" if td["retains_Alphapapillomavirus"] else "DROPPED",
                "Retains Fusobacterium": "YES" if td["retains_Fusobacterium"] else "DROPPED",
            }
            for tier_name, td in inv["decontamination_tiers"].items()
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Normalized Kraken-Voom Model vs. Fake Controls",
        "caption": "All bars show skill above random chance (MCC, 0 = random guess, 1 = perfect) on Poore et al.'s normalized Voom-SNM tables. Same-hospital testing scores 0.67, yet 3 fake synthetic control columns alone score 0.55. Testing on held-out hospitals (0.02) or on DNA from the exact same physical tissue specimen (0.02) collapses to the total read-count floor (0.01).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_leakage_and_batch.png",
        "title": "Figure 2 · Supervised Voom-SNM Target Leakage & Technical Batch Dominance",
        "caption": "Left: In-fold Voom values at exact raw-zero cells alone beat true binary presence/absence, and 3 synthetic spike-ins score MCC 0.468 even within a single center (UNC). Right: Technical batch Adjusted R² exceeds cancer type for 78.8% of genera in WGS (6 centers vs. 24 cancers) and 92.2% overall (18 batches vs. 32 cancers).",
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
