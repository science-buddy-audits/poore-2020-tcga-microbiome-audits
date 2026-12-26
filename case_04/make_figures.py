#!/usr/bin/env python3
"""Generate audit figures for Case 04 (Frontiers in Oncology 2022, TCGA-HNSC)."""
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


def plot_basal_and_concordance(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    hm = metrics["hnsc_microbiome_audit"]
    bg_map = metrics["voom1406_and_basal_gradient_audit"]["basal_gradient_paired_rna_vs_wgs"]
    ca = hm["cross_assay_concordance"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 4.7), constrained_layout=True)

    g_order = ["Alphapapillomavirus", "Lactobacillus", "Wolbachia", "Mannheimia"]
    g_labels = ["Alphapapillomavirus\n(Positive Control)", "Lactobacillus\n(Highlighted)", "Wolbachia\n(Highlighted)", "Mannheimia\n(Highlighted)"]
    rna_vals = [bg_map[g]["voom1406_rna_vs_basal_rho"] for g in g_order]
    wgs_vals = [bg_map[g]["voom1406_wgs_vs_basal_rho"] for g in g_order]
    y1 = np.arange(len(g_order))[::-1]
    h = 0.34
    ax1.barh(y1 + h / 2, rna_vals, height=h, color="#0f766e", label="Voom-1406 RNA-Seq vs Basal")
    ax1.barh(y1 - h / 2, wgs_vals, height=h, color="#b91c1c", label="Voom-1406 WGS DNA vs Basal")
    ax1.axvline(0, color="#334155", linewidth=0.8)
    for y, vr, vw in zip(y1, rna_vals, wgs_vals):
        ax1.text(vr + (0.02 if vr >= 0 else -0.02), y + h / 2, f"{vr:+.2f}", va="center", ha="left" if vr >= 0 else "right", fontsize=8.2, fontweight="bold", color="#115e59")
        ax1.text(vw + (0.02 if vw >= 0 else -0.02), y - h / 2, f"{vw:+.2f}", va="center", ha="left" if vw >= 0 else "right", fontsize=8.2, fontweight="bold", color="#7f1d1d")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(g_labels, fontsize=8.8)
    ax1.set_xlim(-0.60, 0.84)
    ax1.set_xlabel("Spearman ρ with Basal Subtype Score (n=157 pairs)")
    ax1.set_title("A. Highlighted Basal Gradient Vanishes in WGS DNA", fontweight="bold", pad=10)
    ax1.legend(frameon=False, loc="lower right", fontsize=8.2)

    ca_order = ["Fusobacterium", "Alphapapillomavirus", "Microvirga", "Mannheimia", "Lactobacillus", "Wolbachia", "Prosthecomicrobium"]
    ca_vals = [ca[g]["spearman_rho"] for g in ca_order]
    ca_cols = ["#0f766e" if g in ("Fusobacterium", "Alphapapillomavirus") else "#b91c1c" for g in ca_order]
    y2 = np.arange(len(ca_order))[::-1]
    ax2.barh(y2, ca_vals, color=ca_cols, height=0.58)
    ax2.axvline(0, color="#334155", linewidth=0.8)
    for y, v in zip(y2, ca_vals):
        ax2.text(v + (0.02 if v >= 0 else -0.02), y, f"{v:+.3f}", va="center", ha="left" if v >= 0 else "right", fontsize=8.4, fontweight="bold")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(ca_order, fontsize=8.8)
    ax2.set_xlim(-0.34, 0.98)
    ax2.set_xlabel("Paired RNA-Seq vs. WGS Spearman ρ (n=157)")
    ax2.set_title("B. Positive Controls Replicate; Highlighted 5 Do Not", fontweight="bold", pad=10)
    return fig


def table_tss_and_concordance(metrics: dict[str, Any]) -> pd.DataFrame:
    hm = metrics["hnsc_microbiome_audit"]
    ca = hm["cross_assay_concordance"]
    tss = hm["tss_batch_variance_rna"]
    ca_order = ["Fusobacterium", "Alphapapillomavirus", "Microvirga", "Mannheimia", "Lactobacillus", "Wolbachia", "Prosthecomicrobium"]
    return pd.DataFrame(
        [
            {
                "Genus": g,
                "Role": "Positive Control" if g in ("Fusobacterium", "Alphapapillomavirus") else "Highlighted",
                "RNA vs WGS ρ": ca[g]["spearman_rho"],
                "RNA TSS R²": tss[g]["r2"],
                "RNA TSS p": f"{tss[g]['p_value']:.2e}",
            }
            for g in ca_order
        ]
    )


FIGURES: list[dict[str, Any]] = [
    {
        "filename": "fig1_basal_and_concordance.png",
        "title": "1. RNA-Only Basal Gradient Collapse & Direct RNA-vs-WGS Concordance",
        "caption": "Across n=157 paired TCGA-HNSC tumors, HPV replicates its basal gradient in both RNA and WGS, whereas Lactobacillus, Wolbachia, and Mannheimia vanish in WGS DNA and fail cross-assay concordance (median ρ=−0.071).",
        "func": "plot_basal_and_concordance",
        "table_func": "table_tss_and_concordance",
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
