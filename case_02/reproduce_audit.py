#!/usr/bin/env python3
"""Independent verification script for Case 02 (Yue et al., Microbiology Spectrum 2023; PMC10434028).

1. Line-level verification of code defects in the authors' public GitHub repo (MicrobiomeXsdu/TCGA_STAD).
2. Independent empirical stress test on public TCGA-STAD RNA-Seq microbiome data (Poore et al. 2020).

All core analytical stages are exposed as modular, callable functions so
`analysis.ipynb` and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
import re
import warnings
from pathlib import Path
from typing import Any

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.preprocessing import StandardScaler

CASE_ID = "case_02"
CASE_DIR = Path(__file__).resolve().parent


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_02 data directory respecting DATA_DIR and published/workspace fallbacks."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    candidates = [CASE_DIR.parent / "data" / CASE_ID]
    for cand in candidates:
        if cand.is_dir():
            return cand
    return candidates[0]


def inspect_github_scripts(data_dir: Path | None = None) -> dict[str, Any]:
    """Perform static line-level inspection of MicrobiomeXsdu/TCGA_STAD analysis scripts."""
    stad_repo = resolve_data_dir(data_dir) / "TCGA_STAD"

    def _find_lines(fname: str, pattern: str) -> list[tuple[int, str]]:
        hits = []
        for idx, line in enumerate((stad_repo / fname).read_text(errors="replace").splitlines(), 1):
            if re.search(pattern, line):
                hits.append((idx, line.strip()))
        return hits

    d_snm = _find_lines(
        "model-impor-tvsn-07-logcpm-voom.R",
        r"bio\.var\s*<-.*sample_type_samples|snm\(|Boruta\(|fold_test_best\s*<-",
    )
    s_snm = _find_lines(
        "10-model-lasso-cox-micro-os.R",
        r"bio\.var\s*<-.*os\+ostime|set\.seed\(1046\)|change<-0\.5",
    )
    decon_txt = (stad_repo / "decontaminant-stad-01.R").read_text(errors="replace")
    m = re.search(r"blank_list_true\s*<-\s*c\((.*?)\)", decon_txt, flags=re.S)
    blank_genera = re.findall(r'"(g__[^"]+)"', m.group(1)) if m else []
    trailing_e_typos = [
        g for g in blank_genera
        if g in {
            "g__Aquabacteriume", "g__Hoefleae", "g__Phyllobacteriume",
            "g__Azoarcuse", "g__Delftiae", "g__Limnobactere",
            "g__Methyloversatilise", "g__Polaromonase", "g__Propionibacteriume",
        }
    ]
    med_bug = _find_lines("13-micro-methy-rna-mediation-os-m.R", r"x <- data_all\[,1\]|m <- data_all\[,65\]")

    rmd_files = sorted(p.name for p in stad_repo.glob("micro*_methy*_mediation-logcpm-snm*.Rmd"))
    rmd_snm_sims100_count = 0
    for rf in rmd_files:
        hits = _find_lines(rf, r"logcpm-snm\.Rdata|sims\s*=\s*100")
        has_snm = any("logcpm-snm.Rdata" in txt for _, txt in hits)
        has_sims = any("sims = 100" in txt or "sims=100" in txt for _, txt in hits)
        if has_snm and has_sims:
            rmd_snm_sims100_count += 1

    diag_bio_lines = [ln for ln, txt in d_snm if "bio.var" in txt]
    diag_boruta_lines = [ln for ln, txt in d_snm if "Boruta(" in txt]
    diag_fold5_lines = [ln for ln, txt in d_snm if "fold[[5]]" in txt]
    surv_bio_lines = [ln for ln, txt in s_snm if "bio.var" in txt]
    surv_typo_lines = [ln for ln, txt in s_snm if "change<-0.5" in txt]
    surv_seed_lines = [ln for ln, txt in s_snm if "set.seed(1046)" in txt]
    med_x_lines = [ln for ln, txt in med_bug if "data_all[,1]" in txt]
    med_m_lines = [ln for ln, txt in med_bug if "data_all[,65]" in txt]

    return {
        "code_diag_snm_boruta_fold_hits": int(len(d_snm)),
        "code_diag_snm_bio_var_line": int(diag_bio_lines[0]) if diag_bio_lines else 0,
        "code_diag_boruta_global_line": int(diag_boruta_lines[0]) if diag_boruta_lines else 0,
        "code_diag_fold5_hardcoded_line": int(diag_fold5_lines[0]) if diag_fold5_lines else 0,
        "code_surv_snm_seed_typo_hits": int(len(s_snm)),
        "code_surv_snm_bio_var_line": int(surv_bio_lines[0]) if surv_bio_lines else 0,
        "code_surv_change_typo_line": int(surv_typo_lines[0]) if surv_typo_lines else 0,
        "code_surv_seed1046_line": int(surv_seed_lines[0]) if surv_seed_lines else 0,
        "code_blank_list_count": int(len(blank_genera)),
        "code_trailing_e_typo_count": int(len(trailing_e_typos)),
        "code_trailing_e_typos_found": bool(len(trailing_e_typos) > 0),
        "code_mediation_loop1_hardcoded_hits": int(len(med_bug)),
        "code_mediation_loop1_hardcoded_found": bool(len(med_bug) > 0),
        "code_mediation_loop1_x_line": int(med_x_lines[0]) if med_x_lines else 0,
        "code_mediation_loop1_m_line": int(med_m_lines[0]) if med_m_lines else 0,
        "code_rmd_mediation_files_count": int(len(rmd_files)),
        "code_rmd_snm_sims100_count": int(rmd_snm_sims100_count),
        "code_rmd_all_load_snm_and_sims100": bool(len(rmd_files) > 0 and rmd_snm_sims100_count == len(rmd_files)),
    }


def audit_tcga_stad_data(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit TCGA-STAD TSS batch variance, outcome confounding, alpha diversity, and cross-site/noise classification."""
    d = resolve_data_dir(data_dir)
    meta = pd.read_csv(d / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    stad = meta[
        (meta["investigation"] == "TCGA-STAD")
        & (meta["experimental_strategy"] == "RNA-Seq")
        & (meta["sample_type"].isin(["Primary Tumor", "Solid Tissue Normal"]))
    ].copy()
    stad["is_hiseq"] = stad["platform"].astype(str).str.contains("HiSeq", case=False, na=False).astype(int)
    stad["_sample_id"] = stad.index.astype(str)
    stad = stad.sort_values(
        ["case_uuid", "sample_type", "is_hiseq", "_sample_id"],
        ascending=[True, True, False, True],
        kind="mergesort",
    )
    stad = stad.drop_duplicates(subset=["case_uuid", "sample_type"], keep="first")

    raw = pd.read_csv(d / "Kraken-TCGA-Raw-Data-17625-Samples.csv", index_col=0)
    raw_stad = raw.loc[stad.index]
    bact_cols = [c for c in raw_stad.columns if "k__Bacteria" in c]
    X_raw = raw_stad[bact_cols]
    lib = X_raw.sum(axis=1).replace(0, np.nan)
    X_logcpm = np.log2(X_raw.div(lib, axis=0).fillna(0.0) * 1e6 + 1.0)

    tss = stad["tissue_source_site_label"].astype(str)
    st = (stad["sample_type"] == "Primary Tumor").astype(int)
    n_obs = len(stad)

    def _oneway_r2_and_adj(X: pd.DataFrame, groups: pd.Series) -> tuple[np.ndarray, np.ndarray]:
        vals = X.to_numpy(dtype=float)
        grand = vals.mean(axis=0)
        ss_tot = ((vals - grand) ** 2).sum(axis=0)
        ss_bet = np.zeros(vals.shape[1], dtype=float)
        k_g = groups.nunique()
        for g in groups.unique():
            mask = (groups == g).to_numpy()
            if mask.sum() == 0:
                continue
            diff = vals[mask].mean(axis=0) - grand
            ss_bet += mask.sum() * (diff ** 2)
        valid = ss_tot > 0
        r2 = ss_bet[valid] / ss_tot[valid]
        adj = 1.0 - (1.0 - r2) * (n_obs - 1) / (n_obs - k_g)
        return r2, adj

    r2_tss, adj_tss = _oneway_r2_and_adj(X_logcpm, tss)
    r2_ptnt, adj_ptnt = _oneway_r2_and_adj(X_logcpm, st)

    gdc = pd.read_csv(d / "xena" / "gdc_case_uuid_to_barcode.tsv", sep="\t")
    u2b = dict(zip(gdc["case_id"].str.lower(), gdc["submitter_id"]))
    surv = pd.read_csv(d / "xena" / "STAD_survival.txt", sep="\t")
    surv_pt = surv[surv["sample"].str.endswith("-01")].dropna(subset=["OS"]).drop_duplicates("_PATIENT").set_index("_PATIENT")

    pt = stad[stad["sample_type"] == "Primary Tumor"].copy()
    pt["patient"] = pt["case_uuid"].str.lower().map(u2b)
    pt["xena_os"] = pt["patient"].map(surv_pt["OS"])
    tss_counts = pt["tissue_source_site_label"].value_counts()
    pt_sub = pt[pt["tissue_source_site_label"].isin(tss_counts[tss_counts >= 5].index)].copy()
    pt_os = pt_sub.dropna(subset=["xena_os"])
    dead_tab = pd.crosstab(pt_os["tissue_source_site_label"], pt_os["xena_os"].astype(int))
    chi2_dead, p_dead, _, _ = stats.chi2_contingency(dead_tab)
    pt_stage = pt_sub[~pt_sub["pathologic_stage_label"].astype(str).str.lower().isin(["not available", "nan", "none", ""])].copy()
    is_s4 = pt_stage["pathologic_stage_label"].astype(str).str.contains("Stage IV", case=False, na=False)
    s4_tab = pd.crosstab(pt_stage["tissue_source_site_label"], is_s4)
    chi2_s4, p_s4, _, _ = stats.chi2_contingency(s4_tab)

    def _alpha_for(idx_list):
        sh, ob = [], []
        for idx in idx_list:
            cnt = X_raw.loc[idx].to_numpy(dtype=float)
            p = cnt[cnt > 0] / cnt.sum() if cnt.sum() > 0 else np.array([1.0])
            sh.append(float(-(p * np.log(p)).sum()))
            ob.append(int((cnt > 0).sum()))
        return sh, ob

    sh_pt_all, ob_pt_all = _alpha_for(stad[st == 1].index)
    sh_nt_all, ob_nt_all = _alpha_for(stad[st == 0].index)
    _, p_sh_unp = stats.mannwhitneyu(sh_pt_all, sh_nt_all, alternative="two-sided")
    _, p_ob_unp = stats.mannwhitneyu(ob_pt_all, ob_nt_all, alternative="two-sided")

    paired_uuids = stad.groupby("case_uuid")["sample_type"].nunique()
    paired_uuids = sorted(paired_uuids[paired_uuids == 2].index)
    pt_pair_idx = [stad[(stad["case_uuid"] == u) & (stad["sample_type"] == "Primary Tumor")].index[0] for u in paired_uuids]
    nt_pair_idx = [stad[(stad["case_uuid"] == u) & (stad["sample_type"] == "Solid Tissue Normal")].index[0] for u in paired_uuids]
    shannon_pt, obs_pt = _alpha_for(pt_pair_idx)
    shannon_nt, obs_nt = _alpha_for(nt_pair_idx)
    _, p_shannon = stats.wilcoxon(shannon_pt, shannon_nt)
    _, p_obs = stats.wilcoxon(obs_pt, obs_nt)

    y = st.to_numpy()
    Xv = X_logcpm.to_numpy(dtype=float)
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    oof_strat = np.zeros(len(y), dtype=float)
    for tr, te in skf.split(Xv, y):
        clf = RandomForestClassifier(n_estimators=200, random_state=42, n_jobs=-1)
        clf.fit(Xv[tr], y[tr])
        oof_strat[te] = clf.predict_proba(Xv[te])[:, 1]
    auc_strat_rf = float(roc_auc_score(y, oof_strat))

    gkf = GroupKFold(n_splits=5)
    oof_tss = np.zeros(len(y), dtype=float)
    nt_per_fold = []
    for tr, te in gkf.split(Xv, y, groups=tss.to_numpy()):
        nt_per_fold.append(int((y[te] == 0).sum()))
        clf = RandomForestClassifier(n_estimators=200, random_state=42, n_jobs=-1)
        clf.fit(Xv[tr], y[tr])
        oof_tss[te] = clf.predict_proba(Xv[te])[:, 1]
    auc_tss_rf = float(roc_auc_score(y, oof_tss))

    pair_idx = pt_pair_idx + nt_pair_idx
    X_pair = X_logcpm.loc[pair_idx].to_numpy(dtype=float)
    y_pair = np.array([1] * len(pt_pair_idx) + [0] * len(nt_pair_idx))
    g_pair = np.array(list(range(len(paired_uuids))) * 2)
    oof_pair = np.zeros(len(y_pair), dtype=float)
    for tr, te in GroupKFold(n_splits=5).split(X_pair, y_pair, groups=g_pair):
        sc = StandardScaler().fit(X_pair[tr])
        lr = LogisticRegression(C=0.1, max_iter=1000, random_state=42).fit(sc.transform(X_pair[tr]), y_pair[tr])
        oof_pair[te] = lr.predict_proba(sc.transform(X_pair[te]))[:, 1]
    auc_paired_lr = float(roc_auc_score(y_pair, oof_pair))

    rng = np.random.default_rng(42)
    clean_aucs, leaked_aucs = [], []
    for _ in range(10):
        y_perm = rng.permutation(y)
        t_full = np.nan_to_num(np.abs(stats.ttest_ind(Xv[y_perm == 1], Xv[y_perm == 0], axis=0, equal_var=False).statistic), nan=0.0)
        top16 = np.argsort(t_full)[-16:]
        oof_l, oof_c = np.zeros(len(y)), np.zeros(len(y))
        for tr, te in skf.split(Xv, y_perm):
            m_l = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1).fit(Xv[tr][:, top16], y_perm[tr])
            oof_l[te] = m_l.predict_proba(Xv[te][:, top16])[:, 1]
            t_tr = np.nan_to_num(np.abs(stats.ttest_ind(Xv[tr][y_perm[tr] == 1], Xv[tr][y_perm[tr] == 0], axis=0, equal_var=False).statistic), nan=0.0)
            top16_tr = np.argsort(t_tr)[-16:]
            m_c = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1).fit(Xv[tr][:, top16_tr], y_perm[tr])
            oof_c[te] = m_c.predict_proba(Xv[te][:, top16_tr])[:, 1]
        leaked_aucs.append(roc_auc_score(y_perm, oof_l))
        clean_aucs.append(roc_auc_score(y_perm, oof_c))

    return {
        "n_total": int(len(stad)),
        "n_pt": int((st == 1).sum()),
        "n_nt": int((st == 0).sum()),
        "n_nt_tss_sites": int(tss[st == 0].nunique()),
        "n_pairs": int(len(paired_uuids)),
        "n_bacteria_genera": int(len(bact_cols)),
        "tss_mean_r2": round(float(r2_tss.mean()), 4),
        "ptnt_mean_r2": round(float(r2_ptnt.mean()), 4),
        "tss_mean_adj_r2": round(float(adj_tss.mean()), 4),
        "ptnt_mean_adj_r2": round(float(adj_ptnt.mean()), 4),
        "tss_to_ptnt_adj_r2_ratio": round(float(adj_tss.mean() / adj_ptnt.mean()), 1),
        "n_pt_tss_ge5": int(len(pt_sub)),
        "n_pt_tss_ge5_os": int(len(pt_os)),
        "n_pt_tss_ge5_stage": int(len(pt_stage)),
        "tss_dead_chi2": round(float(chi2_dead), 2),
        "tss_dead_p": float(f"{p_dead:.3e}"),
        "tss_stage4_chi2": round(float(chi2_s4), 2),
        "tss_stage4_p": float(f"{p_s4:.3e}"),
        "unpaired_shannon_pt_med": round(float(np.median(sh_pt_all)), 3),
        "unpaired_shannon_nt_med": round(float(np.median(sh_nt_all)), 3),
        "unpaired_shannon_p": round(float(p_sh_unp), 4),
        "unpaired_obs_pt_med": round(float(np.median(ob_pt_all)), 1),
        "unpaired_obs_nt_med": round(float(np.median(ob_nt_all)), 1),
        "unpaired_obs_p": round(float(p_ob_unp), 4),
        "paired_shannon_pt_med": round(float(np.median(shannon_pt)), 3),
        "paired_shannon_nt_med": round(float(np.median(shannon_nt)), 3),
        "paired_shannon_p": round(float(p_shannon), 4),
        "paired_obs_pt_med": round(float(np.median(obs_pt)), 1),
        "paired_obs_nt_med": round(float(np.median(obs_nt)), 1),
        "paired_obs_p": round(float(p_obs), 4),
        "auc_stratified5f_rf": round(auc_strat_rf, 3),
        "auc_tss_groupkfold_rf": round(auc_tss_rf, 3),
        "tss_groupkfold_min_nt_fold": int(min(nt_per_fold)),
        "tss_groupkfold_max_nt_fold": int(max(nt_per_fold)),
        "tss_groupkfold_zero_nt_folds": int(sum(1 for c in nt_per_fold if c == 0)),
        "auc_paired_l2_lr": round(auc_paired_lr, 3),
        "noise_sim_clean_auc": round(float(np.mean(clean_aucs)), 3),
        "noise_sim_presplit_leaked_auc": round(float(np.mean(leaked_aucs)), 3),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit stages and return (flat_audit_metrics, intermediate_results)."""
    gh = inspect_github_scripts(data_dir)
    emp = audit_tcga_stad_data(data_dir)

    metrics: dict[str, Any] = {}
    metrics.update(gh)
    metrics.update(emp)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "tcga_stad_rnaseq": {
                "eligible_n": emp["n_total"],
                "evaluated_n": emp["n_total"],
                "events": emp["n_pt"],
                "non_events": emp["n_nt"],
                "note": "Deduplicated Poore TCGA-STAD RNA-Seq cohort (411 Primary Tumor, 37 Solid Tissue Normal across 6 TSS sites; 1,524 bacterial genera).",
            },
            "tcga_stad_paired_pt_nt": {
                "eligible_n": emp["n_pairs"] * 2,
                "evaluated_n": emp["n_pairs"] * 2,
                "events": emp["n_pairs"],
                "non_events": emp["n_pairs"],
                "note": "34 matched within-patient Primary Tumor and Solid Tissue Normal sample pairs (68 samples total).",
            },
            "tcga_stad_pt_tss_ge5": {
                "eligible_n": emp["n_pt"],
                "evaluated_n": emp["n_pt_tss_ge5"],
                "note": "Primary Tumor samples from Tissue Source Sites with >=5 tumors (N=392 of 411) used for Xena OS and Stage IV chi-squared tests.",
            },
            "github_blank_blocklist": {
                "eligible_n": gh["code_blank_list_count"],
                "evaluated_n": gh["code_blank_list_count"],
                "events": gh["code_trailing_e_typo_count"],
                "non_events": gh["code_blank_list_count"] - gh["code_trailing_e_typo_count"],
                "note": "70 contaminant genera in decontaminant-stad-01.R blank_list_true (9 with trailing-'e' typos bypassing exact-match removal).",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_splits": 5,
            "n_permutations": 10,
            "estimator": "RandomForestClassifier (n_estimators=200 for CV, 100 for noise sim, random_state=42), LogisticRegression (C=0.1, StandardScaler), one-way ANOVA R^2, chi-squared contingency, Mann-Whitney U, Wilcoxon signed-rank",
            "notes": "Static line-level inspection verifies MicrobiomeXsdu/TCGA_STAD scripts; empirical stress tests run on deduplicated Poore TCGA-STAD RNA-Seq genus matrix.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_DIAG_TSS_GROUPKFOLD_VS_STRATIFIED",
                "label": "TCGA-STAD diagnostic RF AUC: Stratified 5-fold CV vs. TSS-grouped 5-fold CV",
                "assumption_changed": "Hold out entire Tissue Source Sites (hospitals) across folds instead of allowing hospital overlap",
                "baseline_value": emp["auc_stratified5f_rf"],
                "perturbed_value": emp["auc_tss_groupkfold_rf"],
                "delta": round(emp["auc_tss_groupkfold_rf"] - emp["auc_stratified5f_rf"], 6),
                "baseline_metric_key": "auc_stratified5f_rf",
                "perturbed_metric_key": "auc_tss_groupkfold_rf",
                "p_value": None,
                "n_evaluated": emp["n_total"],
                "direction_preserved": False,
                "note": "Holding out hospital sites drops diagnostic RF AUC by -0.177 (0.802 -> 0.625).",
            },
            {
                "check_id": "S2_NOISE_SIM_PRESPLIT_LEAKAGE",
                "label": "Pure-noise 10-permutation simulation: Clean in-fold top-16 RF vs. pre-split top-16 RF",
                "assumption_changed": "Select top-16 features by two-sample t-test on the full dataset before 5-fold CV on permuted labels",
                "baseline_value": emp["noise_sim_clean_auc"],
                "perturbed_value": emp["noise_sim_presplit_leaked_auc"],
                "delta": round(emp["noise_sim_presplit_leaked_auc"] - emp["noise_sim_clean_auc"], 6),
                "baseline_metric_key": "noise_sim_clean_auc",
                "perturbed_metric_key": "noise_sim_presplit_leaked_auc",
                "p_value": None,
                "n_evaluated": emp["n_total"],
                "direction_preserved": True,
                "note": "Pre-split feature selection alone inflates pure-noise AUC from 0.504 to 0.608 (+0.104), before any SNM leakage.",
            },
            {
                "check_id": "S3_TSS_VS_PTNT_ADJ_R2",
                "label": "TCGA-STAD mean df-adjusted R^2: Tumor vs. Normal vs. Tissue Source Site",
                "assumption_changed": "Compare mean df-adjusted variance explained across 1,524 bacterial genera by hospital site vs. tumor/normal status",
                "baseline_value": emp["ptnt_mean_adj_r2"],
                "perturbed_value": emp["tss_mean_adj_r2"],
                "delta": round(emp["tss_mean_adj_r2"] - emp["ptnt_mean_adj_r2"], 6),
                "baseline_metric_key": "ptnt_mean_adj_r2",
                "perturbed_metric_key": "tss_mean_adj_r2",
                "p_value": None,
                "n_evaluated": emp["n_total"],
                "direction_preserved": True,
                "note": "Hospital-site mean df-adjusted R^2 (0.1290) is 24.2x larger than tumor-vs-normal R^2 (0.0053).",
            },
            {
                "check_id": "S4_OBSERVED_RICHNESS_UNPAIRED_VS_PAIRED",
                "label": "Observed bacterial richness p-value: Unpaired (N=448) vs. within-patient paired (N=34 pairs)",
                "assumption_changed": "Restrict alpha-diversity comparison to 34 matched tumor-normal pairs from the same patients",
                "baseline_value": emp["unpaired_obs_p"],
                "perturbed_value": emp["paired_obs_p"],
                "delta": round(emp["paired_obs_p"] - emp["unpaired_obs_p"], 6),
                "baseline_metric_key": "unpaired_obs_p",
                "perturbed_metric_key": "paired_obs_p",
                "p_value": emp["paired_obs_p"],
                "p_value_metric_key": "paired_obs_p",
                "n_evaluated": emp["n_pairs"] * 2,
                "direction_preserved": False,
                "note": "Unpaired observed richness difference (p=0.0055, higher in PT) disappears in matched within-patient pairs (p=0.8652).",
            },
        ],
        "paired_trials": {},
    }
    return metrics, intermediates


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    """Run the full offline audit and write audit_metrics.json and intermediate_results.json."""
    metrics, intermediates = build_outputs(data_dir)
    (CASE_DIR / "audit_metrics.json").write_text(
        json.dumps(metrics, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    (CASE_DIR / "intermediate_results.json").write_text(
        json.dumps(intermediates, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"Wrote audit_metrics.json ({len(metrics)} flat keys) and intermediate_results.json", flush=True)
    return metrics


def main() -> None:
    run_audit()


if __name__ == "__main__":
    main()
