#!/usr/bin/env python3
"""Generate audit figures for Case 07 (Zhou et al., Microbiology Spectrum 2023, LUSC)."""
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


def plot_preselection_and_cox_overfit(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    dfi = metrics["lusc_dfi_3yr"]
    pfi = metrics["lusc_pfi_3yr"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 4.7), constrained_layout=True)

    ml_labels = ["Random Labels (20x)\nLeaky Pre-Select", "Real Labels\nLeaky Pre-Select", "Real Labels\nStrict Nested 5-Fold", "Published 19 Feats\n5-Fold CV"]
    dfi_ml = [dfi["ml_random_label_20perm_leaky_auc"], dfi["ml_leaky_global_preselect_auc"], dfi["ml_strict_nested_5fold_auc"], dfi["ml_available_pub19_5fold_auc"]]
    pfi_ml = [pfi["ml_random_label_20perm_leaky_auc"], pfi["ml_leaky_global_preselect_auc"], pfi["ml_strict_nested_5fold_auc"], pfi["ml_available_pub19_5fold_auc"]]
    y1 = np.arange(len(ml_labels))[::-1]
    h = 0.34
    ax1.barh(y1 + h / 2, dfi_ml, height=h, color="#b91c1c", label="LUSC DFI-3yr (n=105)")
    ax1.barh(y1 - h / 2, pfi_ml, height=h, color="#d97706", label="LUSC PFI-3yr (n=182)")
    ax1.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    for y, v1, v2 in zip(y1, dfi_ml, pfi_ml):
        ax1.text(v1 + 0.012, y + h / 2, f"{v1:.3f}", va="center", fontsize=8.2, fontweight="bold", color="#7f1d1d")
        ax1.text(v2 + 0.012, y - h / 2, f"{v2:.3f}", va="center", fontsize=8.2, fontweight="bold", color="#92400e")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(ml_labels, fontsize=8.6)
    ax1.set_xlim(0, 1.04)
    ax1.set_xlabel("ROC AUC (0.50 = Chance)")
    ax1.set_title("A. Leaky Pre-Selection Makes Random Labels Hit AUC 0.86", fontweight="bold", pad=10)
    ax1.legend(frameon=False, loc="lower right", fontsize=8.4)

    eps = ["OS\n(EPV=0.74)", "DSS\n(EPV=0.41)", "DFI\n(EPV=1.06)"]
    ep_keys = ["OS", "DSS", "DFI"]
    x2 = np.arange(3)
    w = 0.25
    noise_in = [dfi["cox_survival"][k]["noise34_insample_4yr_km_auc"] for k in ep_keys]
    pub_in = [dfi["cox_survival"][k]["pub19_insample_4yr_km_auc"] for k in ep_keys]
    pub_oof = [dfi["cox_survival"][k]["pub19_oof_4yr_km_auc"] for k in ep_keys]
    for idx, (vals, col, lbl) in enumerate([(noise_in, "#d97706", "34 Noise Feats (In-Sample)"), (pub_in, "#64748b", "Pub-19 (In-Sample)"), (pub_oof, "#b91c1c", "Pub-19 (Leak-Free OOF)")]):
        bars = ax2.bar(x2 + (idx - 1) * w, vals, width=w, color=col, label=lbl)
        for r, v in zip(bars, vals):
            ax2.text(r.get_x() + r.get_width() / 2, v + 0.015, f"{v:.2f}", ha="center", va="bottom", fontsize=8.2, fontweight="bold")
    ax2.axhline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    ax2.set_xticks(x2)
    ax2.set_xticklabels(eps, fontsize=9)
    ax2.set_ylim(0, 1.15)
    ax2.set_ylabel("4-Year KM ROC AUC (LUSC DFI-3yr Cohort)")
    ax2.set_title("B. Overparameterized Cox: 34 Noise Feats Hit 0.82–0.97", fontweight="bold", pad=10)
    ax2.legend(frameon=False, loc="upper right", fontsize=8.2)
    return fig


FIGURES: list[dict[str, Any]] = [
    {
        "filename": "fig1_preselection_and_cox_overfit.png",
        "title": "1. Pre-Selection Leakage (Random Labels Hit 0.856) & Overparameterized Cox Collapse",
        "caption": "Global pre-selection before CV inflates random labels to AUC 0.856 (DFI) and 0.786 (PFI); 34 Gaussian noise features hit in-sample 4-year KM AUCs of 0.82–0.97 while leak-free OOF collapses to 0.38–0.53.",
        "func": "plot_preselection_and_cox_overfit",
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
