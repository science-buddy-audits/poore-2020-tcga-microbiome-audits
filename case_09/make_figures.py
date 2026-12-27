#!/usr/bin/env python3
"""Generate 300-DPI tiered audit figures for Case 09 (Kim et al., Cancer Cell Int. 2022, TCGA-HNSC)."""
from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np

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
    """Layer 1 (Plain-English): Oral host-pathway links hold (100%); non-oral links collapse (98% -> 3-5%)."""
    _apply_style()
    hp = metrics["host_pathway_correlations"]
    fig, ax = plt.subplots(figsize=(8.0, 3.2), constrained_layout=True)

    sets = ["Oral Tumor Genes\n(12 Highlighted)", "Non-Oral Pos. Genes\n(56 Highlighted)", "Non-Oral Neg. Genes\n(97 Highlighted)"]
    raw_frac = [hp["oral_pos_12_raw"]["fdr_frac"] * 100, hp["non_oral_pos_56_raw"]["fdr_frac"] * 100, hp["non_oral_neg_97_raw"]["fdr_frac"] * 100]
    adj_frac = [hp["oral_pos_12_clr_adj"]["fdr_frac"] * 100, hp["non_oral_pos_56_clr_adj"]["fdr_frac"] * 100, hp["non_oral_neg_97_clr_adj"]["fdr_frac"] * 100]
    x = np.arange(3)
    w = 0.34
    b1 = ax.bar(x - w / 2, raw_frac, width=w, color="#94a3b8", label="Before Adjusting for HPV & Lab Center")
    b2 = ax.bar(x + w / 2, adj_frac, width=w, color="#b91c1c", label="After Adjusting for HPV & Lab Center")
    for r, v in zip(b1, raw_frac):
        ax.text(r.get_x() + r.get_width() / 2, v + 2.0, f"{v:.0f}%", ha="center", va="bottom", fontsize=8.8, fontweight="bold")
    for r, v in zip(b2, adj_frac):
        lbl = f"{v:.0f}%" if v >= 99.5 else f"{v:.1f}%"
        ax.text(r.get_x() + r.get_width() / 2, v + 2.0, lbl, ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#7f1d1d")
    ax.set_xticks(x)
    ax.set_xticklabels(sets, fontsize=8.8)
    ax.set_ylim(0, 134)
    ax.set_ylabel("% of Highlighted Host Genes Remaining Significant")
    ax.legend(frameon=False, loc="upper center", ncol=2, fontsize=8.4)
    return fig


def plot_layer2_oral_vs_nonoral_collapse(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): CLR+HPV+Center adjusted microbial effects & host pathway FDR hits."""
    _apply_style()
    mm = metrics["microbial_models_adjusted"]
    hp = metrics["host_pathway_correlations"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    genera = ["Fusobacterium", "Leptotrichia", "Treponema", "Selenomonas", "Pseudoalteromonas", "Clostridium"]
    rna_b = [mm["RNA-Seq"][g]["clr_hct_beta"] for g in genera]
    wgs_b = [mm["WGS"][g]["clr_hct_beta"] for g in genera]
    y1 = np.arange(len(genera))[::-1]
    h = 0.34
    ax1.barh(y1 + h / 2, rna_b, height=h, color="#0f766e", label="RNA-Seq (Adj.)")
    ax1.barh(y1 - h / 2, wgs_b, height=h, color="#2563eb", label="WGS (Adj.)")
    ax1.axvline(0, color="#334155", linewidth=0.9)
    for y, vr, vw in zip(y1, rna_b, wgs_b):
        ax1.text(vr + (0.05 if vr >= 0 else -0.05), y + h / 2, f"{vr:+.2f}", va="center", ha="left" if vr >= 0 else "right", fontsize=7.8, fontweight="bold")
        ax1.text(vw + (0.05 if vw >= 0 else -0.05), y - h / 2, f"{vw:+.2f}", va="center", ha="left" if vw >= 0 else "right", fontsize=7.8, fontweight="bold")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(genera, fontsize=8.2)
    ax1.set_xlim(-0.65, 2.35)
    ax1.set_xlabel("Oral vs. Non-Oral β (CLR+HPV+Center)")
    ax1.set_title("A. Oral Hold; Non-Oral WGS Collapse", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="lower right", fontsize=8.0)

    sets = ["Oral Pos.\n(12)", "Non-Oral +\n(56)", "Non-Oral −\n(97)"]
    raw_frac = [hp["oral_pos_12_raw"]["fdr_frac"] * 100, hp["non_oral_pos_56_raw"]["fdr_frac"] * 100, hp["non_oral_neg_97_raw"]["fdr_frac"] * 100]
    adj_frac = [hp["oral_pos_12_clr_adj"]["fdr_frac"] * 100, hp["non_oral_pos_56_clr_adj"]["fdr_frac"] * 100, hp["non_oral_neg_97_clr_adj"]["fdr_frac"] * 100]
    x2 = np.arange(3)
    w = 0.34
    b1 = ax2.bar(x2 - w / 2, raw_frac, width=w, color="#94a3b8", label="Raw Unadjusted")
    b2 = ax2.bar(x2 + w / 2, adj_frac, width=w, color="#b91c1c", label="CLR+HPV/Center Adj.")
    for r, v in zip(b1, raw_frac):
        ax2.text(r.get_x() + r.get_width() / 2, v + 2.0, f"{v:.0f}%", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    for r, v in zip(b2, adj_frac):
        lbl = f"{v:.0f}%" if v >= 99.5 else f"{v:.1f}%"
        ax2.text(r.get_x() + r.get_width() / 2, v + 2.0, lbl, ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#7f1d1d")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(sets, fontsize=8.4)
    ax2.set_ylim(0, 122)
    ax2.set_ylabel("% Genes Passing FDR < 0.05")
    ax2.set_title("B. Non-Oral Pathway Collapse", fontweight="bold", pad=8)
    ax2.legend(frameon=False, loc="upper right", fontsize=7.8)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Oral Signals Hold; Non-Oral Pathways Collapse",
        "caption": "All 12 oral-tumor host gene correlations survive HPV and lab-center adjustment (100%), while 95%–97% of highlighted non-oral pathway genes disappear once HPV and lab batch are controlled.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_oral_vs_nonoral_collapse.png",
        "title": "Figure 2 · Adjusted Oral vs. Non-Oral Microbial Effects & Pathway FDR Collapse",
        "caption": "Four oral anaerobes replicate across RNA-Seq and deduplicated WGS after CLR+HPV+center adjustment, while Clostridium (HPV r=0.775) and Pseudoalteromonas (center R²=0.426) collapse alongside non-oral host pathways.",
        "func": "plot_layer2_oral_vs_nonoral_collapse",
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
