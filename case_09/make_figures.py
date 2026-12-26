#!/usr/bin/env python3
"""Generate audit figures for Case 09 (Kim et al., Cancer Cell Int. 2022, TCGA-HNSC)."""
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


def plot_oral_vs_nonoral_collapse(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    mm = metrics["microbial_models_adjusted"]
    hp = metrics["host_pathway_correlations"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 4.7), constrained_layout=True)

    genera = ["Fusobacterium", "Leptotrichia", "Treponema", "Selenomonas", "Pseudoalteromonas", "Clostridium"]
    rna_b = [mm["RNA-Seq"][g]["clr_hct_beta"] for g in genera]
    wgs_b = [mm["WGS"][g]["clr_hct_beta"] for g in genera]
    y1 = np.arange(len(genera))[::-1]
    h = 0.34
    ax1.barh(y1 + h / 2, rna_b, height=h, color="#0f766e", label="RNA-Seq (CLR + HPV + Center)")
    ax1.barh(y1 - h / 2, wgs_b, height=h, color="#2563eb", label="WGS (CLR + HPV + Center)")
    ax1.axvline(0, color="#334155", linewidth=0.9)
    for y, vr, vw in zip(y1, rna_b, wgs_b):
        ax1.text(vr + (0.04 if vr >= 0 else -0.04), y + h / 2, f"{vr:+.2f}", va="center", ha="left" if vr >= 0 else "right", fontsize=8.0, fontweight="bold")
        ax1.text(vw + (0.04 if vw >= 0 else -0.04), y - h / 2, f"{vw:+.2f}", va="center", ha="left" if vw >= 0 else "right", fontsize=8.0, fontweight="bold")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(genera, fontsize=8.8)
    ax1.set_xlim(-0.60, 2.25)
    ax1.set_xlabel("Adjusted Oral vs. Non-Oral β (CLR + HPV + Center)")
    ax1.set_title("A. Oral Anaerobes Hold; Non-Oral WGS Effects Collapse", fontweight="bold", pad=10)
    ax1.legend(frameon=False, loc="lower right", fontsize=8.2)

    sets = ["Oral Pos.\n(12 genes)", "Non-Oral Pos.\n(56 genes)", "Non-Oral Neg.\n(97 genes)"]
    raw_frac = [hp["oral_pos_12_raw"]["fdr_frac"] * 100, hp["non_oral_pos_56_raw"]["fdr_frac"] * 100, hp["non_oral_neg_97_raw"]["fdr_frac"] * 100]
    adj_frac = [hp["oral_pos_12_clr_adj"]["fdr_frac"] * 100, hp["non_oral_pos_56_clr_adj"]["fdr_frac"] * 100, hp["non_oral_neg_97_clr_adj"]["fdr_frac"] * 100]
    x2 = np.arange(3)
    w = 0.34
    b1 = ax2.bar(x2 - w / 2, raw_frac, width=w, color="#94a3b8", label="Raw Unadjusted (% FDR < 0.05)")
    b2 = ax2.bar(x2 + w / 2, adj_frac, width=w, color="#b91c1c", label="CLR + HPV/Center Adjusted")
    for r, v in zip(b1, raw_frac):
        ax2.text(r.get_x() + r.get_width() / 2, v + 1.8, f"{v:.0f}%", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    for r, v in zip(b2, adj_frac):
        ax2.text(r.get_x() + r.get_width() / 2, v + 1.8, f"{v:.1f}%", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#7f1d1d")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(sets, fontsize=9)
    ax2.set_ylim(0, 118)
    ax2.set_ylabel("% of Highlighted Host Genes Passing FDR < 0.05")
    ax2.set_title("B. Non-Oral Pathway Hits Collapse 98% → 3–5% Adjusted", fontweight="bold", pad=10)
    ax2.legend(frameon=False, loc="upper right", fontsize=8.3)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "filename": "fig1_oral_vs_nonoral_collapse.png",
        "title": "1. Oral Anaerobes Hold vs. Non-Oral Artifacts & Pathway Collapse",
        "caption": "Four oral anaerobes replicate across RNA-Seq and deduplicated WGS after CLR+HPV+center adjustment, while Clostridium (HPV-confounded, r=0.775) and Pseudoalteromonas (center R²=0.426) collapse alongside non-oral host pathway FDR hits (98% → 3–5%).",
        "func": "plot_oral_vs_nonoral_collapse",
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
