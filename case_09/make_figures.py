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
            "font.size": 10.0,
            "axes.titlesize": 10.4,
            "axes.labelsize": 9.6,
            "xtick.labelsize": 9.4,
            "ytick.labelsize": 9.4,
        }
    )


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 1 (Plain-English): Oral host gene hits hold (12/12); non-oral gene hits drop (55/56->3/56, 95/97->3/97)."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.6), constrained_layout=True)

    sets = [
        "Oral Tumor Genes\n(12 Highlighted)",
        "Non-Oral Pos. Genes\n(56 Highlighted)",
        "Non-Oral Neg. Genes\n(97 Highlighted)",
    ]
    raw_frac = [
        metrics["oral_pos_12_raw_fdr_frac"] * 100,
        metrics["non_oral_pos_56_raw_fdr_frac"] * 100,
        metrics["non_oral_neg_97_raw_fdr_frac"] * 100,
    ]
    adj_frac = [
        metrics["oral_pos_12_clr_adj_fdr_frac"] * 100,
        metrics["non_oral_pos_56_clr_adj_fdr_frac"] * 100,
        metrics["non_oral_neg_97_clr_adj_fdr_frac"] * 100,
    ]
    raw_hits = [
        f"{metrics['oral_pos_12_raw_fdr_hits']}/12",
        f"{metrics['non_oral_pos_56_raw_fdr_hits']}/56",
        f"{metrics['non_oral_neg_97_raw_fdr_hits']}/97",
    ]
    adj_hits = [
        f"{metrics['oral_pos_12_clr_adj_fdr_hits']}/12",
        f"{metrics['non_oral_pos_56_clr_adj_fdr_hits']}/56",
        f"{metrics['non_oral_neg_97_clr_adj_fdr_hits']}/97",
    ]
    x = np.arange(3)
    w = 0.34
    b1 = ax.bar(
        x - w / 2,
        raw_frac,
        width=w,
        color="#94a3b8",
        hatch="///",
        edgecolor="white",
        label="Unadjusted Raw Counts",
    )
    b2 = ax.bar(
        x + w / 2,
        adj_frac,
        width=w,
        color="#b91c1c",
        edgecolor="white",
        label="CLR + HPV, Bacterial Load & Hospital Site",
    )
    for r, v, lbl in zip(b1, raw_frac, raw_hits):
        if v >= 80.0:
            ax.text(
                r.get_x() + r.get_width() / 2,
                v - 4.0,
                lbl,
                ha="center",
                va="top",
                fontsize=9.4,
                fontweight="bold",
                color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.92),
            )
        else:
            ax.text(r.get_x() + r.get_width() / 2, v + 2.0, lbl, ha="center", va="bottom", fontsize=9.4, fontweight="bold")
    for r, v, lbl in zip(b2, adj_frac, adj_hits):
        if v >= 80.0:
            ax.text(r.get_x() + r.get_width() / 2, v - 4.0, lbl, ha="center", va="top", fontsize=9.4, fontweight="bold", color="white")
        else:
            ax.text(r.get_x() + r.get_width() / 2, v + 2.0, lbl, ha="center", va="bottom", fontsize=9.4, fontweight="bold", color="#7f1d1d")
    ax.set_xticks(x)
    ax.set_xticklabels(sets, fontsize=9.4)
    ax.set_ylim(0, 100)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel("% of Highlighted Host Genes Passing")
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=2, fontsize=9.2)
    return fig


def plot_layer2_oral_vs_nonoral_collapse(metrics: dict[str, Any]) -> plt.Figure:
    """Layer 2 (Methodological): CLR+HCT microbial effects (RNA N=519, full WGS N=172) & host gene hits (N=314/205)."""
    _apply_style()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 4.1), constrained_layout=True)

    genera = ["Fusobacterium", "Leptotrichia", "Treponema", "Selenomonas", "Pseudoalteromonas", "Clostridium"]
    rna_b = [metrics[f"rna_{g.lower()}_clr_hct_beta"] for g in genera]
    wgs_b = [metrics[f"wgs_{g.lower()}_clr_hct_beta"] for g in genera]
    y1 = np.arange(len(genera))[::-1]
    h = 0.34
    ax1.barh(y1 + h / 2, rna_b, height=h, color="#0f766e", edgecolor="white", label="RNA-Seq (N=519)")
    ax1.barh(y1 - h / 2, wgs_b, height=h, color="#2563eb", hatch="///", edgecolor="white", label="Full WGS (N=172)")
    ax1.axvline(0, color="#334155", linewidth=0.9)
    for y, vr, vw in zip(y1, rna_b, wgs_b):
        ax1.text(vr + (0.05 if vr >= 0 else -0.05), y + h / 2, f"{vr:+.2f}", va="center", ha="left" if vr >= 0 else "right", fontsize=9.2, fontweight="bold")
        ax1.text(vw + (0.05 if vw >= 0 else -0.05), y - h / 2, f"{vw:+.2f}", va="center", ha="left" if vw >= 0 else "right", fontsize=9.2, fontweight="bold")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(genera, fontsize=9.4)
    ax1.set_xlim(-0.90, 2.75)
    ax1.set_xlabel("Oral vs. Non-Oral β (CLR+HPV+Center+TSS)")
    ax1.set_title("A. Adjusted CLR Microbial Contrasts", fontweight="bold", pad=24)
    ax1.legend(frameon=False, loc="lower right", fontsize=9.2)

    sets = ["Oral Pos.\n(12)", "Non-Oral +\n(56)", "Non-Oral −\n(97)"]
    raw_frac = [
        metrics["oral_pos_12_raw_fdr_frac"] * 100,
        metrics["non_oral_pos_56_raw_fdr_frac"] * 100,
        metrics["non_oral_neg_97_raw_fdr_frac"] * 100,
    ]
    adj_frac = [
        metrics["oral_pos_12_clr_adj_fdr_frac"] * 100,
        metrics["non_oral_pos_56_clr_adj_fdr_frac"] * 100,
        metrics["non_oral_neg_97_clr_adj_fdr_frac"] * 100,
    ]
    raw_hits = [
        f"{metrics['oral_pos_12_raw_fdr_hits']}/12",
        f"{metrics['non_oral_pos_56_raw_fdr_hits']}/56",
        f"{metrics['non_oral_neg_97_raw_fdr_hits']}/97",
    ]
    adj_hits = [
        f"{metrics['oral_pos_12_clr_adj_fdr_hits']}/12",
        f"{metrics['non_oral_pos_56_clr_adj_fdr_hits']}/56",
        f"{metrics['non_oral_neg_97_clr_adj_fdr_hits']}/97",
    ]
    x2 = np.arange(3)
    w = 0.38
    b1 = ax2.bar(x2 - w / 2, raw_frac, width=w, color="#94a3b8", hatch="///", edgecolor="white", label="Raw Unadj.")
    b2 = ax2.bar(x2 + w / 2, adj_frac, width=w, color="#b91c1c", edgecolor="white", label="CLR+HPV/Bact/TSS")
    for r, v, lbl in zip(b1, raw_frac, raw_hits):
        if v >= 80.0:
            ax2.text(
                r.get_x() + r.get_width() / 2,
                v - 4.0,
                lbl,
                ha="center",
                va="top",
                fontsize=9.2,
                fontweight="bold",
                color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.7, alpha=0.92),
            )
        else:
            ax2.text(r.get_x() + r.get_width() / 2, v + 2.0, lbl, ha="center", va="bottom", fontsize=9.2, fontweight="bold")
    for r, v, lbl in zip(b2, adj_frac, adj_hits):
        if v >= 80.0:
            ax2.text(
                r.get_x() + r.get_width() / 2,
                v - 18.0,
                lbl,
                ha="center",
                va="top",
                fontsize=9.2,
                fontweight="bold",
                color="white",
                bbox=dict(facecolor="#b91c1c", edgecolor="none", pad=0.5),
            )
        else:
            ax2.text(r.get_x() + r.get_width() / 2, v + 2.0, lbl, ha="center", va="bottom", fontsize=9.2, fontweight="bold", color="#7f1d1d")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(sets, fontsize=9.4)
    ax2.set_ylim(0, 100)
    ax2.set_yticks([0, 25, 50, 75, 100])
    ax2.set_ylabel("% Host Genes (q < 0.05, |r| > 0.15)")
    ax2.set_title("B. Host Gene Hits (RNA N=314/205)", fontweight="bold", pad=24)
    ax2.legend(
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=2,
        fontsize=9.2,
        columnspacing=0.5,
        handletextpad=0.3,
    )
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Oral Host Gene Hits Hold; Non-Oral Hits Drop",
        "caption": "Across 314 oral and 205 non-oral RNA-sequenced tumors, all 12/12 oral-tumor host gene hits pass BH q < 0.05 and expected-direction |r| > 0.15 after CLR transformation and adjustment for HPV load, molecular HPV status, total bacterial burden, and hospital site (no explicit sequencing-center term), whereas non-oral gene hits drop from 55/56 to 3/56 (positive) and from 95/97 to 3/97 under CLR (10/97 under Voom).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_oral_vs_nonoral_collapse.png",
        "title": "Figure 2 · Adjusted Microbial CLR Contrasts (N=519 / 172) & Host Gene Hits (N=314 / 205)",
        "caption": "Panel A plots patient-clustered CLR+HPV+Center+TSS contrasts for RNA-Seq (N=519) and full WGS (N=172; deduplicated WGS N=157 similarly retains 4/4 oral genera, max p=0.0368, and Pseudoalteromonas β=−0.105, p=0.022). WGS Clostridium attenuates (p=0.156), while Pseudoalteromonas retains a modest negative CLR contrast (RNA p=0.0063, WGS p=0.0116) but disappears on WGS log-relative abundance (p=0.838) and Voom (p=0.234). Panel B shows host gene hits (q < 0.05, |r| > 0.15) adjusted for HPV load, molecular HPV status, bacterial burden, and TSS (no explicit center term).",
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
