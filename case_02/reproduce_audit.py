#!/usr/bin/env python3
"""Independent verification script for PMC10434028 (10.1128/spectrum.00904-23).

1. Line-level verification of code defects in the authors' public GitHub repo (MicrobiomeXsdu/TCGA_STAD).
2. Independent empirical stress test on public TCGA-STAD RNA-Seq microbiome data (Poore et al. 2020).
"""
from __future__ import annotations

import json
import re
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parent.parent.parent
DATA = Path(os.environ.get("DATA_DIR", str(Path(__file__).resolve().parent.parent / "data" / "case_02")))
STAD_REPO = DATA / "TCGA_STAD"
OUT_DIR = Path(__file__).resolve().parent


def audit_github_scripts() -> dict:
    def find_lines(fname: str, pattern: str) -> list[tuple[int, str]]:
        hits = []
        for idx, line in enumerate((STAD_REPO / fname).read_text(errors="replace").splitlines(), 1):
            if re.search(pattern, line):
                hits.append((idx, line.strip()))
        return hits

    d_snm = find_lines(
        "model-impor-tvsn-07-logcpm-voom.R",
        r"bio\.var\s*<-.*sample_type_samples|snm\(|Boruta\(|fold_test_best\s*<-",
    )
    s_snm = find_lines(
        "10-model-lasso-cox-micro-os.R",
        r"bio\.var\s*<-.*os\+ostime|set\.seed\(1046\)|change<-0\.5",
    )
    decon_txt = (STAD_REPO / "decontaminant-stad-01.R").read_text(errors="replace")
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
    med_bug = find_lines("13-micro-methy-rna-mediation-os-m.R", r"x <- data_all\[,1\]|m <- data_all\[,65\]")

    rmd_files = sorted(p.name for p in STAD_REPO.glob("micro*_methy*_mediation-logcpm-snm*.Rmd"))
    rmd_checks = {}
    for rf in rmd_files:
        rmd_checks[rf] = find_lines(rf, r"logcpm-snm\.Rdata|sims\s*=\s*100")

    return {
        "diagnostic_snm_boruta_fold_lines": d_snm,
        "survival_snm_seed_typo_lines": s_snm,
        "blank_list_count": len(blank_genera),
        "trailing_e_typos": trailing_e_typos,
        "mediation_loop1_hardcoded_index_lines": med_bug,
        "rmd_mediation_files_checked": rmd_checks,
    }


def audit_tcga_stad_data() -> dict:
    meta = pd.read_csv(DATA / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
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

    raw = pd.read_csv(DATA / "Kraken-TCGA-Raw-Data-17625-Samples.csv", index_col=0)
    raw_stad = raw.loc[stad.index]
    bact_cols = [c for c in raw_stad.columns if "k__Bacteria" in c]
    X_raw = raw_stad[bact_cols]
    lib = X_raw.sum(axis=1).replace(0, np.nan)
    X_logcpm = np.log2(X_raw.div(lib, axis=0).fillna(0.0) * 1e6 + 1.0)

    tss = stad["tissue_source_site_label"].astype(str)
    st = (stad["sample_type"] == "Primary Tumor").astype(int)
    n_obs = len(stad)

    def oneway_r2_and_adj(X: pd.DataFrame, groups: pd.Series) -> tuple[np.ndarray, np.ndarray]:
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

    r2_tss, adj_tss = oneway_r2_and_adj(X_logcpm, tss)
    r2_ptnt, adj_ptnt = oneway_r2_and_adj(X_logcpm, st)

    # TSS confounding with Xena OS mortality and Stage IV among primary tumors (TSS >= 5)
    gdc = pd.read_csv(DATA / "xena" / "gdc_case_uuid_to_barcode.tsv", sep="\t")
    u2b = dict(zip(gdc["case_id"].str.lower(), gdc["submitter_id"]))
    surv = pd.read_csv(DATA / "xena" / "STAD_survival.txt", sep="\t")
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

    # Alpha diversity (unpaired N=448 AND paired N=34)
    def alpha_for(idx_list):
        sh, ob = [], []
        for idx in idx_list:
            cnt = X_raw.loc[idx].to_numpy(dtype=float)
            p = cnt[cnt > 0] / cnt.sum() if cnt.sum() > 0 else np.array([1.0])
            sh.append(float(-(p * np.log(p)).sum()))
            ob.append(int((cnt > 0).sum()))
        return sh, ob

    sh_pt_all, ob_pt_all = alpha_for(stad[st == 1].index)
    sh_nt_all, ob_nt_all = alpha_for(stad[st == 0].index)
    _, p_sh_unp = stats.mannwhitneyu(sh_pt_all, sh_nt_all, alternative="two-sided")
    _, p_ob_unp = stats.mannwhitneyu(ob_pt_all, ob_nt_all, alternative="two-sided")

    paired_uuids = stad.groupby("case_uuid")["sample_type"].nunique()
    paired_uuids = sorted(paired_uuids[paired_uuids == 2].index)
    pt_pair_idx = [stad[(stad["case_uuid"] == u) & (stad["sample_type"] == "Primary Tumor")].index[0] for u in paired_uuids]
    nt_pair_idx = [stad[(stad["case_uuid"] == u) & (stad["sample_type"] == "Solid Tissue Normal")].index[0] for u in paired_uuids]
    shannon_pt, obs_pt = alpha_for(pt_pair_idx)
    shannon_nt, obs_nt = alpha_for(nt_pair_idx)
    _, p_shannon = stats.wilcoxon(shannon_pt, shannon_nt)
    _, p_obs = stats.wilcoxon(obs_pt, obs_nt)

    # Classification: (a) leak-free stratified 5-fold RF, (b) TSS-GroupKFold RF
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

    # Paired within-patient L2 logistic regression (5-fold grouped by patient, N=34 pairs)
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

    # Pure-noise pre-split feature selection leakage check (Stratified 5-fold CV, 10 perms)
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
        "tss_groupkfold_nt_per_fold": nt_per_fold,
        "auc_paired_l2_lr": round(auc_paired_lr, 3),
        "noise_sim_clean_auc": round(float(np.mean(clean_aucs)), 3),
        "noise_sim_presplit_leaked_auc": round(float(np.mean(leaked_aucs)), 3),
    }


def main() -> None:
    res = {
        "github_code_audit": audit_github_scripts(),
        "tcga_stad_empirical_audit": audit_tcga_stad_data(),
    }
    (OUT_DIR / "audit_metrics.json").write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
