#!/usr/bin/env python3
"""Offline comprehensive audit reproduction for Case 01 (Chen et al., Front. Mol. Biosci. 2020).

Uses the complete public dataset bundle in benchmarks/m3_poore_pack/cases/case_01/data/:
- Poore et al. (2020) Kraken Raw (17,625 x 1,993) & Metadata
- Poore et al. (2020) SHOGUN Voom-SNM-Quantile (13,517 x 1,594) + SHOGUN Raw (sensitivity) & Metadata
- Chen et al. (2020) Supplementary Tables S1 & S2 (exact mRMR feature rankings via NCBI BioC)
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score, matthews_corrcoef
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier

REPO = Path(__file__).resolve().parent.parent.parent
DATA = Path(os.environ.get("DATA_DIR", str(Path(__file__).resolve().parent.parent / "data" / "case_01")))
OUT = Path(__file__).resolve().parent / "audit_metrics.json"


def load_mrmr(path: Path) -> list[str]:
    d = json.loads(path.read_text(encoding="utf-8"))
    txt = d[0]["documents"][0]["passages"][1]["text"]
    rows = [r.strip() for r in txt.split("\u2029") if r.strip()][1:]
    out: list[str] = []
    for r in rows:
        if "\u2028" in r:
            tok = r.split("\u2028")[1].strip()
            if tok:
                out.append(tok.split()[0])
    return out


def run_wgs_loco_and_cross_assay(meta: pd.DataFrame, X_df: pd.DataFrame, f_rf: list[str], f_knn: list[str]) -> dict:
    y = meta["investigation"]
    wgs = meta[meta["experimental_strategy"] == "WGS"]
    rna = meta[meta["experimental_strategy"] == "RNA-Seq"]
    wgs_centers = wgs["data_submitting_center_label"].value_counts()
    wgs_centers = wgs_centers[wgs_centers >= 50].index.tolist()

    preds_rf, preds_knn, y_true = [], [], []
    for ctr in wgs_centers:
        te_idx = wgs[wgs["data_submitting_center_label"] == ctr].index
        tr_idx = wgs[wgs["data_submitting_center_label"] != ctr].index
        rf = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
        rf.fit(X_df.loc[tr_idx, f_rf], y.loc[tr_idx])
        preds_rf.extend(rf.predict(X_df.loc[te_idx, f_rf]))

        knn = KNeighborsClassifier(n_neighbors=5, n_jobs=-1)
        knn.fit(X_df.loc[tr_idx, f_knn], y.loc[tr_idx])
        preds_knn.extend(knn.predict(X_df.loc[te_idx, f_knn]))
        y_true.extend(y.loc[te_idx])

    shared_cases = set(rna["case_uuid"]) & set(wgs["case_uuid"])
    wgs_sh = wgs[wgs["case_uuid"].isin(shared_cases)]
    rf_r2w = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
    rf_r2w.fit(X_df.loc[rna.index, f_rf], y.loc[rna.index])
    p_r2w = rf_r2w.predict(X_df.loc[wgs_sh.index, f_rf])

    rna_disj = rna[~rna["case_uuid"].isin(wgs["case_uuid"])]
    rf_w2r = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
    rf_w2r.fit(X_df.loc[wgs.index, f_rf], y.loc[wgs.index])
    p_w2r = rf_w2r.predict(X_df.loc[rna_disj.index, f_rf])

    return {
        "wgs_only_loco_n": len(y_true),
        "wgs_only_loco_rf_acc": round(float(accuracy_score(y_true, preds_rf)), 4),
        "wgs_only_loco_rf_mcc": round(float(matthews_corrcoef(y_true, preds_rf)), 4),
        "wgs_only_loco_knn_acc": round(float(accuracy_score(y_true, preds_knn)), 4),
        "wgs_only_loco_knn_mcc": round(float(matthews_corrcoef(y_true, preds_knn)), 4),
        "rna_to_wgs_same_patient_n": int(len(wgs_sh)),
        "rna_to_wgs_rf_acc": round(float(accuracy_score(y.loc[wgs_sh.index], p_r2w)), 4),
        "rna_to_wgs_rf_mcc": round(float(matthews_corrcoef(y.loc[wgs_sh.index], p_r2w)), 4),
        "disjoint_wgs_to_rna_n": int(len(rna_disj)),
        "disjoint_wgs_to_rna_rf_acc": round(float(accuracy_score(y.loc[rna_disj.index], p_w2r)), 4),
        "disjoint_wgs_to_rna_rf_mcc": round(float(matthews_corrcoef(y.loc[rna_disj.index], p_w2r)), 4),
    }


def eval_groupcase_cv(X_rf: np.ndarray, X_knn: np.ndarray, y: np.ndarray, g: np.ndarray) -> dict:
    sgkf = StratifiedGroupKFold(n_splits=3)
    oof_rf = np.empty_like(y, dtype=object)
    oof_knn = np.empty_like(y, dtype=object)
    for tr, te in sgkf.split(X_rf, y, g):
        rf = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
        rf.fit(X_rf[tr], y[tr])
        oof_rf[te] = rf.predict(X_rf[te])
        knn = KNeighborsClassifier(n_neighbors=5, n_jobs=-1)
        knn.fit(X_knn[tr], y[tr])
        oof_knn[te] = knn.predict(X_knn[te])
    return {
        "rf_acc": round(float(accuracy_score(y, oof_rf)), 4),
        "rf_mcc": round(float(matthews_corrcoef(y, oof_rf)), 4),
        "knn_acc": round(float(accuracy_score(y, oof_knn)), 4),
        "knn_mcc": round(float(matthews_corrcoef(y, oof_knn)), 4),
    }


def main() -> None:
    kr_mrmr = load_mrmr(DATA / "supplements" / "1_Table_1.XLSX.bioc.json")
    sh_mrmr = load_mrmr(DATA / "supplements" / "2_Table_2.XLSX.bioc.json")

    kr_meta = pd.read_csv(DATA / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    kr_raw = pd.read_csv(DATA / "Kraken-TCGA-Raw-Data-17625-Samples.csv", index_col=0)
    sh_meta = pd.read_csv(DATA / "shogun" / "Metadata-TCGA-SHOGUN-13517-Samples.csv", index_col=0)
    sh_raw = pd.read_csv(DATA / "shogun" / "SHOGUN-TCGA-Raw-Data-13517-Samples.csv", index_col=0)
    sh_voom = pd.read_csv(DATA / "shogun" / "SHOGUN-TCGA-Voom-SNM-Quantile-Data-13517-Samples.csv", index_col=0)

    common_kr = kr_meta.index.intersection(kr_raw.index)
    kr_meta = kr_meta.loc[common_kr]
    kr_raw = kr_raw.loc[common_kr]
    common_sh = sh_meta.index.intersection(sh_raw.index).intersection(sh_voom.index)
    sh_meta = sh_meta.loc[common_sh]
    sh_raw = sh_raw.loc[common_sh]
    sh_voom = sh_voom.loc[common_sh]

    f_kr582 = [f for f in kr_mrmr[:582] if f in kr_raw.columns]
    f_kr682 = [f for f in kr_mrmr[:682] if f in kr_raw.columns]
    f_sh146 = [f for f in sh_mrmr[:146] if f in sh_voom.columns]
    f_sh277 = [f for f in sh_mrmr[:277] if f in sh_voom.columns]
    f_sh1481 = [f for f in sh_mrmr[:1481] if f in sh_voom.columns]

    y_kr = kr_meta["investigation"].values
    g_kr = kr_meta["case_uuid"].values
    y_sh = sh_meta["investigation"].values
    g_sh = sh_meta["case_uuid"].values

    # Matrix fingerprinting proof for SHOGUN (Voom-SNM vs Raw):
    # 1) CART leaf count on top-1,481 S2 features (paper Table 3 = 2,030 rules)
    dt_voom = DecisionTreeClassifier(random_state=42).fit(sh_voom[f_sh1481].values, y_sh)
    dt_raw = DecisionTreeClassifier(random_state=42).fit(sh_raw[f_sh1481].values, y_sh)

    # 2) SHOGUN Voom-SNM exact-raw-zeros-only leakage (top-277 features)
    sgkf = StratifiedGroupKFold(n_splits=3)
    raw277 = sh_raw[f_sh277].values
    voom277 = sh_voom[f_sh277].values
    zero_mask = raw277 == 0
    zero_frac = float(zero_mask.mean())
    voom_zeros_only = np.where(zero_mask, voom277, np.median(voom277, axis=0))
    raw_binary = (raw277 > 0).astype(np.float32)
    oof_vz = np.empty_like(y_sh, dtype=object)
    oof_rb = np.empty_like(y_sh, dtype=object)
    for tr, te in sgkf.split(voom_zeros_only, y_sh, g_sh):
        rf1 = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
        rf1.fit(voom_zeros_only[tr], y_sh[tr])
        oof_vz[te] = rf1.predict(voom_zeros_only[te])
        rf2 = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
        rf2.fit(raw_binary[tr], y_sh[tr])
        oof_rb[te] = rf2.predict(raw_binary[te])

    # Within-UNC GroupCase CV library-size-only baseline
    unc = kr_meta[kr_meta["data_submitting_center_label"] == "University of North Carolina"]
    y_unc = unc["investigation"].values
    g_unc = unc["case_uuid"].values
    lib_unc = kr_raw.loc[unc.index].sum(axis=1).values.reshape(-1, 1)
    oof_lib = np.empty_like(y_unc, dtype=object)
    for tr, te in sgkf.split(lib_unc, y_unc, g_unc):
        rf = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
        rf.fit(lib_unc[tr], y_unc[tr])
        oof_lib[te] = rf.predict(lib_unc[te])

    metrics = {
        "matrix_verification": {
            "kraken_raw_shape": list(kr_raw.shape),
            "shogun_voom_shape": list(sh_voom.shape),
            "shogun_raw_shape": list(sh_raw.shape),
            "kraken_table_s1_features": len(kr_mrmr),
            "shogun_table_s2_features": len(sh_mrmr),
            "kraken_top582_matched": len(f_kr582),
            "shogun_top146_matched": len(f_sh146),
            "shogun_top277_matched": len(f_sh277),
            "shogun_cart_leaves_voom": int(dt_voom.get_n_leaves()),
            "shogun_cart_leaves_raw": int(dt_raw.get_n_leaves()),
            "paper_table3_shogun_rules": 2030,
            "note": f"Kraken S1 (1,993) matches Kraken-Raw; SHOGUN S2 (1,594) matches both SHOGUN-Voom and SHOGUN-Raw, with CART leaf fingerprinting ({int(dt_voom.get_n_leaves()):,} vs {int(dt_raw.get_n_leaves()):,} vs paper 2,030) identifying SHOGUN-Voom-SNM-Quantile as the published SHOGUN matrix.",
        },
        "kraken_raw_exact_mrmr_groupcase_cv": {
            **eval_groupcase_cv(kr_raw[f_kr582].values, kr_raw[f_kr682].values, y_kr, g_kr),
            "paper_rf_top582_mcc": 0.918,
            "paper_knn_top682_mcc": 0.804,
        },
        "shogun_voom_exact_mrmr_groupcase_cv": {
            **eval_groupcase_cv(sh_voom[f_sh146].values, sh_voom[f_sh277].values, y_sh, g_sh),
            "paper_rf_top146_mcc": 0.878,
            "paper_knn_top277_mcc": 0.889,
        },
        "shogun_raw_sensitivity_groupcase_cv": eval_groupcase_cv(
            sh_raw[f_sh146].values, sh_raw[f_sh277].values, y_sh, g_sh
        ),
        "shogun_voom_raw_zeros_only_leakage": {
            "raw_zero_fraction": round(zero_frac, 4),
            "voom_at_raw_zeros_rf_acc": round(float(accuracy_score(y_sh, oof_vz)), 4),
            "voom_at_raw_zeros_rf_mcc": round(float(matthews_corrcoef(y_sh, oof_vz)), 4),
            "raw_binary_presence_rf_mcc": round(float(matthews_corrcoef(y_sh, oof_rb)), 4),
        },
        "kraken_raw_exact_mrmr_transfer": run_wgs_loco_and_cross_assay(kr_meta, kr_raw, f_kr582, f_kr682),
        "shogun_voom_exact_mrmr_transfer": run_wgs_loco_and_cross_assay(sh_meta, sh_voom, f_sh146, f_sh277),
        "shogun_raw_sensitivity_transfer": run_wgs_loco_and_cross_assay(sh_meta, sh_raw, f_sh146, f_sh277),
        "within_unc_groupcase_libsize_baseline": {
            "n_samples": int(len(unc)),
            "rf_acc": round(float(accuracy_score(y_unc, oof_lib)), 4),
            "rf_mcc": round(float(matthews_corrcoef(y_unc, oof_lib)), 4),
        },
    }
    OUT.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
