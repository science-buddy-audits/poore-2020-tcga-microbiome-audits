#!/usr/bin/env python3
"""Independent offline audit reproduction script for Case 09 (PMC8962034, Cancer Cell Int 2022).

Audits Kim et al., Microbial and molecular differences according to the location of head
and neck cancers (Cancer Cell International, 2022). Reads Poore et al. (2020) TCGA-HNSC
Kraken/Voom-SNM matrices and UCSC Xena TCGA-HNSC clinical/expression data from DATA_DIR
and writes flat deterministic metrics to `audit_metrics.json` and aggregate summaries to
`intermediate_results.json`.

All core analytical stages are exposed as modular, callable functions so `analysis.ipynb`
and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

CASE_ID = "case_09"
CASE_DIR = Path(__file__).resolve().parent
GENERA: tuple[str, ...] = (
    "Fusobacterium",
    "Leptotrichia",
    "Selenomonas",
    "Treponema",
    "Clostridium",
    "Pseudoalteromonas",
)
ORAL_G: tuple[str, ...] = GENERA[:4]
NON_G: tuple[str, ...] = GENERA[4:]


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_09 data directory respecting DATA_DIR and published/workspace fallbacks."""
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


def _r6(x: float | int) -> float | int:
    if isinstance(x, (np.integer, int)):
        return int(x)
    return round(float(x), 6)


def _full_rank_X(df_in: pd.DataFrame) -> pd.DataFrame:
    M = sm.add_constant(df_in.astype(float)).values
    cols = ["const"] + list(df_in.columns)
    keep = [0]
    for j in range(1, M.shape[1]):
        if np.linalg.matrix_rank(M[:, keep + [j]]) > len(keep):
            keep.append(j)
    return pd.DataFrame(M[:, keep], index=df_in.index, columns=[cols[j] for j in keep])


def _load_core_tables(data_dir: Path | None = None) -> dict[str, Any]:
    d = resolve_data_dir(data_dir)
    meta = pd.read_csv(d / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    meta["kraken_id"] = meta.index.astype(str)
    uuid_map = (
        pd.read_csv(d / "xena" / "gdc_case_uuid_to_barcode.tsv", sep="\t")
        .sort_values(["case_id", "submitter_id"], kind="mergesort")
        .drop_duplicates("case_id")
    )
    clin = pd.read_csv(d / "xena" / "HNSC_clinicalMatrix.tsv", sep="\t")

    hnsc = meta[meta["investigation"] == "TCGA-HNSC"].copy()
    prim = (
        hnsc[hnsc["sample_type"] == "Primary Tumor"]
        .merge(uuid_map[["case_id", "submitter_id"]], left_on="case_uuid", right_on="case_id", how="left")
        .rename(columns={"submitter_id": "patient_barcode"})
    )
    cp = clin.copy()
    cp["patient_barcode"] = cp["_PATIENT"] if "_PATIENT" in cp.columns else cp["sampleID"].str[:12]
    cp = (
        cp.assign(is_01=cp["sampleID"].str.endswith("-01").astype(int))
        .sort_values(["is_01", "sampleID"], ascending=[False, True], kind="mergesort")
        .drop_duplicates("patient_barcode", keep="first")
    )
    prim = (
        prim.merge(cp, on="patient_barcode", how="left", suffixes=("", "_clin"))
        .set_index("kraken_id")
        .sort_index(kind="mergesort")
    )

    oral_sites = {
        "alveolar ridge",
        "buccal mucosa",
        "floor of mouth",
        "hard palate",
        "lip",
        "oral cavity",
        "oral tongue",
    }
    prim["subtype"] = (
        prim["anatomic_neoplasm_subdivision"]
        .str.strip()
        .str.lower()
        .map(lambda s: "Oral" if s in oral_sites else "Non-oral")
    )
    prim["is_oral"] = (prim["subtype"] == "Oral").astype(int)
    rna_idx = prim[prim["experimental_strategy"] == "RNA-Seq"].index
    dna_idx = prim[prim["experimental_strategy"] == "WGS"].index
    norm_rna_df = hnsc[
        (hnsc["sample_type"] == "Solid Tissue Normal") & (hnsc["experimental_strategy"] == "RNA-Seq")
    ].sort_index(kind="mergesort")
    norm_dna_df = hnsc[
        (hnsc["sample_type"] == "Solid Tissue Normal") & (hnsc["experimental_strategy"] == "WGS")
    ].sort_index(kind="mergesort")

    raw_path = d / "Kraken-TCGA-Raw-Data-17625-Samples.csv"
    with open(raw_path, encoding="utf-8") as f:
        hdr = [h.strip('"') for h in f.readline().strip().split(",")]
    alpha_col = [c for c in hdr if "g__Alphapapillomavirus" in c][0]
    gmap = {g: [c for c in hdr if c.endswith(f"g__{g}")][0] for g in GENERA}
    bact_cols = [c for c in hdr if c.startswith("k__Bacteria")]

    hnsc_ids = set(prim.index) | set(norm_rna_df.index) | set(norm_dna_df.index)
    h_chunks, k_chunks = [], []
    for ch in pd.read_csv(raw_path, index_col=0, chunksize=3000):
        k_chunks.append(ch[[alpha_col, gmap["Clostridium"]]])
        ix = ch.index.intersection(hnsc_ids)
        if len(ix) > 0:
            h_chunks.append(ch.loc[ix])
    raw_all_k = pd.concat(k_chunks)
    raw_h = pd.concat(h_chunks)
    raw_p = raw_h.reindex(prim.index)

    prim["tot_bact"] = raw_p[bact_cols].sum(axis=1)
    prim["alpha_hpv"] = raw_p[alpha_col]
    prim["log_hpv"] = np.log1p(prim["alpha_hpv"])
    prim["mol_hpv"] = np.where(
        prim["experimental_strategy"] == "RNA-Seq",
        (prim["alpha_hpv"] >= 100).astype(int),
        (prim["alpha_hpv"] >= 10).astype(int),
    )
    log_bh = np.log(raw_h[bact_cols] + 1.0)
    clr_h = log_bh.sub(log_bh.mean(axis=1), axis=0)
    clr_p = clr_h.reindex(prim.index)
    tss_h = raw_h[bact_cols].div(raw_h[bact_cols].sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0) * 1e6
    tss_p = tss_h.reindex(prim.index)

    voom_full_path = d / "Kraken-TCGA-Voom-SNM-Full-Data.csv"
    with open(voom_full_path, encoding="utf-8") as f:
        vhdr = [x.strip('"') for x in f.readline().strip().split(",")]
    vci = [0] + [i for i, c in enumerate(vhdr) if i > 0 and any(c.endswith(f"g__{g}") for g in GENERA)]
    vfull_h = pd.concat(
        [
            ch.loc[ch.index.intersection(hnsc_ids)]
            for ch in pd.read_csv(voom_full_path, index_col=0, usecols=vci, chunksize=3000)
            if len(ch.index.intersection(hnsc_ids)) > 0
        ]
    )
    vfull_p = vfull_h.reindex(prim.index)

    return {
        "data_dir": d,
        "meta": meta,
        "prim": prim,
        "rna_idx": rna_idx,
        "dna_idx": dna_idx,
        "norm_rna_df": norm_rna_df,
        "norm_dna_df": norm_dna_df,
        "alpha_col": alpha_col,
        "gmap": gmap,
        "raw_all_k": raw_all_k,
        "raw_p": raw_p,
        "clr_p": clr_p,
        "tss_h": tss_h,
        "tss_p": tss_p,
        "vfull_h": vfull_h,
        "vfull_p": vfull_p,
    }


def audit_cohort_and_table1(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit TCGA-HNSC cohort counts, 100% RNA/WGS patient overlap, Table 1 chi-square, and Table 3 DAVID % error."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    prim, rna_idx, dna_idx = t["prim"], t["rna_idx"], t["dna_idx"]

    rna_pats, dna_pats = set(prim.loc[rna_idx, "case_uuid"]), set(prim.loc[dna_idx, "case_uuid"])
    overlap_n = len(rna_pats & dna_pats)
    wgs_dup_aliquots = len(dna_idx) - len(dna_pats)

    ct_wgs_g = pd.crosstab(prim.loc[dna_idx, "gender"], prim.loc[dna_idx, "subtype"])
    p_wgs_g = float(stats.chi2_contingency(ct_wgs_g)[1])
    wgs_nonoral_female = int(ct_wgs_g.loc["FEMALE", "Non-oral"])
    p_wgs_g_zero_female = float(stats.chi2_contingency([[41, 0], [74, 51]])[1])

    path_clean = prim["pathologic_stage"].replace("[Discrepancy]", np.nan)
    p_rna_ps_ex = float(
        stats.chi2_contingency(
            pd.crosstab(
                path_clean.loc[rna_idx].dropna(),
                prim.loc[rna_idx].loc[path_clean.loc[rna_idx].notna(), "subtype"],
            )
        )[1]
    )
    p_rna_ps_in = float(
        stats.chi2_contingency(pd.crosstab(path_clean.loc[rna_idx].fillna("NA"), prim.loc[rna_idx, "subtype"]))[1]
    )
    p_wgs_ps_ex = float(
        stats.chi2_contingency(
            pd.crosstab(
                path_clean.loc[dna_idx].dropna(),
                prim.loc[dna_idx].loc[path_clean.loc[dna_idx].notna(), "subtype"],
            )
        )[1]
    )
    p_wgs_ps_in = float(
        stats.chi2_contingency(pd.crosstab(path_clean.loc[dna_idx].fillna("NA"), prim.loc[dna_idx, "subtype"]))[1]
    )

    david_chk = [
        (39, 618, 6.31067961),
        (22, 618, 3.55987055),
        (59, 898, 6.5701559),
        (58, 898, 6.45879733),
        (42, 898, 4.67706013),
        (30, 898, 3.34075724),
        (25, 898, 2.78396437),
    ]
    t3_pval_max_err = float(max(abs(cnt / den * 100.0 - rep) for cnt, den, rep in david_chk))

    return {
        "n_total_primary": int(len(prim)),
        "n_rna": int(len(rna_idx)),
        "n_rna_oral": int((prim.loc[rna_idx, "is_oral"] == 1).sum()),
        "n_rna_non_oral": int((prim.loc[rna_idx, "is_oral"] == 0).sum()),
        "n_wgs": int(len(dna_idx)),
        "n_wgs_oral": int((prim.loc[dna_idx, "is_oral"] == 1).sum()),
        "n_wgs_non_oral": int((prim.loc[dna_idx, "is_oral"] == 0).sum()),
        "wgs_unique_patients": int(len(dna_pats)),
        "wgs_in_rnaseq_overlap_patients": int(overlap_n),
        "wgs_in_rnaseq_overlap_frac": _r6(overlap_n / len(dna_pats)),
        "wgs_duplicate_aliquots": int(wgs_dup_aliquots),
        "wgs_non_oral_female_count": wgs_nonoral_female,
        "wgs_gender_chi2_p": float(f"{p_wgs_g:.6g}"),
        "wgs_gender_zero_female_misprint_chi2_p": float(f"{p_wgs_g_zero_female:.6g}"),
        "rna_path_stage_p_excl_na": _r6(p_rna_ps_ex),
        "rna_path_stage_p_incl_na": float(f"{p_rna_ps_in:.6g}"),
        "wgs_path_stage_p_excl_na": _r6(p_wgs_ps_ex),
        "wgs_path_stage_p_incl_na": float(f"{p_wgs_ps_in:.6g}"),
        "table3_david_pct_as_pvalue_max_abs_err": float(f"{t3_pval_max_err:.6g}"),
    }


def audit_microbial_models_adjusted(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit patient-clustered CLR, log1p(TSS), and Voom-SNM models adjusted for HPV, center, and TSS."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    prim, rna_idx, dna_idx = t["prim"], t["rna_idx"], t["dna_idx"]
    gmap, clr_p, tss_p, vfull_p = t["gmap"], t["clr_p"], t["tss_p"], t["vfull_p"]

    wgs_dedup_idx = (
        prim.loc[dna_idx]
        .assign(_sid=lambda d: d.index)
        .sort_values(["case_uuid", "_sid"], kind="mergesort")
        .drop_duplicates("case_uuid", keep="first")
        .index
    )
    s_wd = prim.loc[wgs_dedup_idx]
    X_wd_hct = _full_rank_X(
        pd.concat(
            [
                s_wd[["is_oral", "log_hpv"]],
                pd.get_dummies(s_wd["data_submitting_center_label"], prefix="c", drop_first=True, dtype=float),
                pd.get_dummies(s_wd["tissue_source_site_label"], prefix="t", drop_first=True, dtype=float),
            ],
            axis=1,
        )
    )

    out: dict[str, Any] = {}
    oral_rna_p: list[float] = []
    oral_wgs_p: list[float] = []
    oral_dedup_p: list[float] = []

    for st_slug, idx in [("rna", rna_idx), ("wgs", dna_idx)]:
        s = prim.loc[idx]
        grps = s["case_uuid"].values
        ctr_d = pd.get_dummies(s["data_submitting_center_label"], prefix="c", drop_first=True, dtype=float)
        tss_d = pd.get_dummies(s["tissue_source_site_label"], prefix="t", drop_first=True, dtype=float)
        X_hc = _full_rank_X(pd.concat([s[["is_oral", "log_hpv"]], ctr_d], axis=1))
        X_hct = _full_rank_X(pd.concat([s[["is_oral", "log_hpv"]], ctr_d, tss_d], axis=1))
        hpv_lo = idx[s["alpha_hpv"] <= 5]

        for g in GENERA:
            gslug = g.lower()
            c = gmap[g]
            m_hc = sm.OLS(clr_p.loc[idx, c].values, X_hc).fit(cov_type="cluster", cov_kwds={"groups": grps})
            m_hct = sm.OLS(clr_p.loc[idx, c].values, X_hct).fit(cov_type="cluster", cov_kwds={"groups": grps})
            m_tss_hct = sm.OLS(np.log1p(tss_p.loc[idx, c].values), X_hct).fit(
                cov_type="cluster", cov_kwds={"groups": grps}
            )
            mv_hct = sm.OLS(vfull_p.loc[idx, c].values, X_hct).fit(cov_type="cluster", cov_kwds={"groups": grps})
            co = clr_p.loc[hpv_lo[prim.loc[hpv_lo, "is_oral"] == 1], c]
            cn = clr_p.loc[hpv_lo[prim.loc[hpv_lo, "is_oral"] == 0], c]
            p_lo = float(stats.mannwhitneyu(co, cn).pvalue)

            p_hct = float(m_hct.pvalues["is_oral"])
            out[f"{st_slug}_{gslug}_clr_hc_beta"] = _r6(m_hc.params["is_oral"])
            out[f"{st_slug}_{gslug}_clr_hc_p"] = float(f"{float(m_hc.pvalues['is_oral']):.6g}")
            out[f"{st_slug}_{gslug}_clr_hct_beta"] = _r6(m_hct.params["is_oral"])
            out[f"{st_slug}_{gslug}_clr_hct_p"] = float(f"{p_hct:.6g}")
            out[f"{st_slug}_{gslug}_log1p_tss_hct_beta"] = _r6(m_tss_hct.params["is_oral"])
            out[f"{st_slug}_{gslug}_log1p_tss_hct_p"] = float(f"{float(m_tss_hct.pvalues['is_oral']):.6g}")
            out[f"{st_slug}_{gslug}_voom_hct_beta"] = _r6(mv_hct.params["is_oral"])
            out[f"{st_slug}_{gslug}_voom_hct_p"] = float(f"{float(mv_hct.pvalues['is_oral']):.6g}")
            out[f"{st_slug}_{gslug}_hpv_le5_p"] = float(f"{p_lo:.6g}")

            if st_slug == "rna" and g in ORAL_G:
                oral_rna_p.append(p_hct)
            if st_slug == "wgs":
                m_wd = sm.OLS(clr_p.loc[wgs_dedup_idx, c].values, X_wd_hct).fit()
                p_wd = float(m_wd.pvalues["is_oral"])
                out[f"wgs_{gslug}_dedup_n157_clr_hct_beta"] = _r6(m_wd.params["is_oral"])
                out[f"wgs_{gslug}_dedup_n157_clr_hct_p"] = float(f"{p_wd:.6g}")
                if g in ORAL_G:
                    oral_wgs_p.append(p_hct)
                    oral_dedup_p.append(p_wd)

    out["oral_rna_clr_hct_sig_count"] = int(sum(p < 0.05 for p in oral_rna_p))
    out["oral_wgs_clr_hct_sig_count"] = int(sum(p < 0.05 for p in oral_wgs_p))
    out["oral_wgs_dedup_clr_hct_sig_count"] = int(sum(p < 0.05 for p in oral_dedup_p))
    out["oral_rna_clr_hct_max_p"] = float(f"{max(oral_rna_p):.6g}")
    out["oral_wgs_clr_hct_max_p"] = float(f"{max(oral_wgs_p):.6g}")
    out["oral_wgs_dedup_clr_hct_max_p"] = float(f"{max(oral_dedup_p):.6g}")
    return out


def audit_artifact_diagnostics(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit Clostridium-HPV correlation, Pseudoalteromonas center batch/duplicates, TvN check, and Voom tier retention."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    d = t["data_dir"]
    meta, prim, rna_idx, dna_idx = t["meta"], t["prim"], t["rna_idx"], t["dna_idx"]
    alpha_col, gmap = t["alpha_col"], t["gmap"]
    raw_all_k, raw_p, tss_p = t["raw_all_k"], t["raw_p"], t["tss_p"]
    norm_rna_df, norm_dna_df = t["norm_rna_df"], t["norm_dna_df"]
    vfull_h, tss_h = t["vfull_h"], t["tss_h"]

    r_cl_hpv_wgs, p_cl_hpv_wgs = [
        float(x) for x in stats.spearmanr(raw_p.loc[dna_idx, gmap["Clostridium"]], prim.loc[dna_idx, "alpha_hpv"])
    ]
    r_cl_hpv_rna, p_cl_hpv_rna = [
        float(x) for x in stats.spearmanr(raw_p.loc[rna_idx, gmap["Clostridium"]], prim.loc[rna_idx, "alpha_hpv"])
    ]
    wgs_all_idx = meta[meta["experimental_strategy"] == "WGS"].index
    wgs_hi = raw_all_k.loc[wgs_all_idx][raw_all_k.loc[wgs_all_idx, alpha_col] >= 100]
    ol_pan = stats.linregress(wgs_hi[alpha_col], wgs_hi[gmap["Clostridium"]])

    X_wgs_ctr = _full_rank_X(
        pd.get_dummies(prim.loc[dna_idx, "data_submitting_center_label"], drop_first=True, dtype=float)
    )
    m_ps_ctr = sm.OLS(np.log1p(tss_p.loc[dna_idx, gmap["Pseudoalteromonas"]].values), X_wgs_ctr).fit()

    wgs_df = prim.loc[dna_idx, ["case_uuid", "data_submitting_center_label"]].copy()
    wgs_df["ps_cpm"] = tss_p.loc[dna_idx, gmap["Pseudoalteromonas"]].values
    dup_pairs = []
    for _, grp in wgs_df.groupby("case_uuid"):
        if grp["data_submitting_center_label"].nunique() >= 2:
            bb = grp[
                grp["data_submitting_center_label"].isin(
                    ["Baylor College of Medicine", "Broad Institute of MIT and Harvard"]
                )
            ]
            oth = grp[
                ~grp["data_submitting_center_label"].isin(
                    ["Baylor College of Medicine", "Broad Institute of MIT and Harvard"]
                )
            ]
            if len(bb) > 0 and len(oth) > 0:
                dup_pairs.append((float(bb["ps_cpm"].mean()), float(oth["ps_cpm"].mean())))

    dup_n_pairs = len(dup_pairs)
    dup_med_bb_cpm = float(np.median([x[0] for x in dup_pairs]))
    dup_med_oth_cpm = float(np.median([x[1] for x in dup_pairs]))
    dup_med_fold_cpm = float(np.median([(x[0] + 1.0) / (x[1] + 1.0) for x in dup_pairs]))
    dup_max_fold_cpm = float(max((x[0] + 1.0) / (x[1] + 1.0) for x in dup_pairs))
    dup_wilcoxon_p = float(stats.wilcoxon([x[0] for x in dup_pairs], [x[1] for x in dup_pairs]).pvalue)

    def _matched_tvn(t_df: pd.DataFrame, n_df: pd.DataFrame, mat: pd.DataFrame) -> tuple[int, dict[str, float]]:
        t_sub = (
            t_df[["case_uuid"]]
            .assign(tid=lambda df_: df_.index)
            .sort_values(["case_uuid", "tid"], kind="mergesort")
            .drop_duplicates("case_uuid")
        )
        n_sub = (
            n_df[["case_uuid"]]
            .assign(nid=lambda df_: df_.index)
            .sort_values(["case_uuid", "nid"], kind="mergesort")
            .drop_duplicates("case_uuid")
        )
        m_df = t_sub.merge(n_sub, on="case_uuid")
        pvals = {
            g: float(stats.wilcoxon(mat.loc[m_df["tid"], gmap[g]].values, mat.loc[m_df["nid"], gmap[g]].values).pvalue)
            for g in GENERA
        }
        return len(m_df), pvals

    n_pair_rna, tvn_rna_voom_p = _matched_tvn(prim.loc[rna_idx], norm_rna_df, vfull_h)
    _, tvn_rna_tss_p = _matched_tvn(prim.loc[rna_idx], norm_rna_df, tss_h)
    n_pair_wgs, tvn_wgs_voom_p = _matched_tvn(prim.loc[dna_idx], norm_dna_df, vfull_h)
    _, tvn_wgs_tss_p = _matched_tvn(prim.loc[dna_idx], norm_dna_df, tss_h)

    tier_files = {
        "likely_contam_rem": "Kraken-TCGA-Voom-SNM-Likely-Contaminants-Removed-Data.csv",
        "all_putative_rem": "Kraken-TCGA-Voom-SNM-All-Putative-Contaminants-Removed-Data.csv",
        "most_stringent": "Kraken-TCGA-Voom-SNM-Most-Stringent-Filtering-Data.csv",
    }
    tier_counts: dict[str, int] = {}
    for slug, fn in tier_files.items():
        with open(d / fn, encoding="utf-8") as f:
            th = [x.strip('"') for x in f.readline().strip().split(",")]
        tier_counts[slug] = int(sum(any(c.endswith(f"g__{g}") for c in th[1:]) for g in GENERA))

    return {
        "clostridium_vs_hpv_hnsc_wgs_spearman_r": _r6(r_cl_hpv_wgs),
        "clostridium_vs_hpv_hnsc_wgs_p": float(f"{p_cl_hpv_wgs:.6g}"),
        "clostridium_vs_hpv_hnsc_rna_spearman_r": _r6(r_cl_hpv_rna),
        "clostridium_vs_hpv_hnsc_rna_p": float(f"{p_cl_hpv_rna:.6g}"),
        "pan_tcga_wgs_hpv_ge100_n": int(len(wgs_hi)),
        "pan_tcga_wgs_clostridium_hpv_r2": _r6(ol_pan.rvalue**2),
        "pan_tcga_wgs_clostridium_hpv_p": float(f"{float(ol_pan.pvalue):.6g}"),
        "wgs_pseudoalteromonas_center_r2": _r6(m_ps_ctr.rsquared),
        "wgs_pseudoalteromonas_center_p": float(f"{float(m_ps_ctr.f_pvalue):.6g}"),
        "wgs_pseudoalteromonas_dup_cross_center_pairs": int(dup_n_pairs),
        "wgs_pseudoalteromonas_dup_median_baylor_broad_cpm": _r6(dup_med_bb_cpm),
        "wgs_pseudoalteromonas_dup_median_harvard_mda_cpm": _r6(dup_med_oth_cpm),
        "wgs_pseudoalteromonas_dup_median_fold_cpm": _r6(dup_med_fold_cpm),
        "wgs_pseudoalteromonas_dup_max_fold_cpm": _r6(dup_max_fold_cpm),
        "wgs_pseudoalteromonas_dup_wilcoxon_p": float(f"{dup_wilcoxon_p:.6g}"),
        "tvn_rna_pairs": int(n_pair_rna),
        "tvn_rna_voom_min_p": _r6(min(tvn_rna_voom_p.values())),
        "tvn_rna_tss_min_p": _r6(min(tvn_rna_tss_p.values())),
        "tvn_wgs_pairs": int(n_pair_wgs),
        "tvn_wgs_clostridium_tss_p": _r6(tvn_wgs_tss_p["Clostridium"]),
        "tvn_wgs_pseudoalteromonas_tss_p": _r6(tvn_wgs_tss_p["Pseudoalteromonas"]),
        "tvn_wgs_treponema_tss_p": _r6(tvn_wgs_tss_p["Treponema"]),
        "tvn_wgs_voom_min_p": float(f"{min(tvn_wgs_voom_p.values()):.6g}"),
        "voom_tier_likely_contam_rem_retained": tier_counts["likely_contam_rem"],
        "voom_tier_all_putative_rem_retained": tier_counts["all_putative_rem"],
        "voom_tier_most_stringent_retained": tier_counts["most_stringent"],
    }


def audit_host_pathway_correlations(
    data_dir: Path | None = None,
    _tables: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Audit Table 3 oral (12) and non-oral (56 pos, 97 neg) host mRNA-microbe correlations raw vs adjusted."""
    warnings.filterwarnings("ignore")
    t = _tables if _tables is not None else _load_core_tables(data_dir)
    d = t["data_dir"]
    prim, rna_idx, gmap = t["prim"], t["rna_idx"], t["gmap"]
    raw_p, clr_p, vfull_p = t["raw_p"], t["clr_p"], t["vfull_p"]

    expr = pd.read_csv(d / "xena" / "HNSC_HiSeqV2.gz", sep="\t", index_col=0)
    expr_01_cols = sorted([c for c in expr.columns if c.endswith("-01")])
    expr_01 = expr[expr_01_cols].copy()
    expr_01.columns = [c[:12] for c in expr_01.columns]
    expr_01 = expr_01.loc[:, ~expr_01.columns.duplicated()]
    rna_a = (
        prim.loc[rna_idx][prim.loc[rna_idx, "patient_barcode"].isin(expr_01.columns)]
        .assign(_sid=lambda df_: df_.index)
        .sort_values(["patient_barcode", "_sid"], kind="mergesort")
        .drop_duplicates("patient_barcode", keep="first")
    )
    E = expr_01[rna_a["patient_barcode"]].T
    E.index = rna_a.index

    alias = {
        "CXCL8": "IL8",
        "TUBB4B": "TUBB2C",
        "SRSF2": "SFRS2",
        "SRSF3": "SFRS3",
        "SRSF5": "SFRS5",
        "SRSF6": "SFRS6",
        "SRSF7": "SFRS7",
        "SRSF10": "SFRS13A",
        "ZNF112": "ZFP112",
    }

    def _map_genes(raw_list: list[str]) -> list[str]:
        return sorted(
            {
                (g if g in E.columns else alias.get(g, g))
                for g in raw_list
                if (g if g in E.columns else alias.get(g, g)) in E.columns
            }
        )

    t3_op = _map_genes(
        ["STIP1", "PSMA6", "TUBA1C", "PSMD12", "TUBB6", "TUBB2A", "IL1B", "PPIF", "TUBB4B", "TUBA4A", "CXCL8", "DYNLL1"]
    )
    t3_np = _map_genes(
        [
            "ZNF155", "ZNF132", "ZNF550", "ZNF195", "ZNF606", "ZNF84", "ZNF823", "ZNF547", "ZNF205", "ZNF766",
            "ZNF600", "ZNF226", "ZNF302", "EIF2B1", "ZNF566", "ZNF620", "ZNF224", "ZNF564", "ZNF443", "ZNF584",
            "ZNF441", "ZNF141", "ZNF140", "ZNF283", "BST2", "IRF3", "ZNF519", "IRF7", "SRSF2", "SRSF3", "ZNF337",
            "ZNF557", "SRSF5", "ZNF780A", "SRSF6", "SRSF7", "ZNF112", "ZNF530", "ZNF354B", "PRPF38B", "HSPA1L",
            "RBM8A", "CCDC12", "THOC1", "MAGOHB", "LSM5", "LSM4", "LSM2", "XAB2", "HNRNPM", "PHF5A", "PRPF18",
            "TRA2B", "MAGOH", "PRPF31", "SRSF10",
        ]
    )
    t3_nn = _map_genes(
        [
            "ITGB1", "ATF2", "FLT1", "ITGB5", "IRS1", "ITGB4", "FLT4", "ITGB3", "TNC", "LAMC2", "LAMC1", "IGF1R",
            "RPTOR", "GYS1", "PPP2R5E", "CREB3L2", "KDR", "ITGAV", "ITGB6", "IL6R", "YWHAG", "PDGFRB", "MAP2K1",
            "ITGA3", "ITGA1", "F2R", "PRKCA", "OSMR", "COL4A2", "PIK3CA", "COL4A1", "COL6A1", "COL6A3", "ITGA7",
            "ITGA6", "ITGA5", "ITGA9", "CREB5", "LAMA2", "LAMA4", "LAMA3", "PDGFB", "LPAR3", "LPAR4", "THBS2",
            "THBS1", "EGFR", "RELA", "RXRA", "PDGFC", "MAPK1", "ANGPT2", "LAMB3", "FN1", "PPP2R3A", "COL1A1",
            "COL1A2", "ITGA11", "TEK", "ACTB", "MYLK", "ACTN1", "ACTN4", "RAPGEF1", "TLN1", "CRK", "VCL", "ROCK2",
            "PXN", "FLNA", "FLNB", "FLNC", "PAK2", "CAV1", "PARVA", "ZYX", "CYFIP1", "ARPC1B", "WASL", "IQGAP1",
            "SLC9A1", "GNA12", "LIMK1", "MSN", "ENAH", "MYH9", "HSPG2", "ATP2A2", "ADCY1", "ADCY7", "SGCD", "SGCA",
            "TPM4", "TPM1", "ACTC1", "DES", "MYL3",
        ]
    )

    def _vec_spear(E_df: pd.DataFrame, x: np.ndarray, Z: np.ndarray | None = None) -> tuple[pd.Series, pd.Series]:
        R = E_df.rank(axis=0).values
        rx = stats.rankdata(x)
        if Z is None:
            R, rx, df_r = R - R.mean(axis=0, keepdims=True), rx - rx.mean(), len(x) - 2
        else:
            U, sv, _ = np.linalg.svd(np.column_stack([np.ones(len(x)), Z]), full_matrices=False)
            U = U[:, sv > 1e-10]
            R, rx, df_r = R - U @ (U.T @ R), rx - U @ (U.T @ rx), len(x) - U.shape[1] - 1
        den = np.sqrt((R**2).sum(axis=0) * (rx**2).sum())
        r = np.divide((R * rx[:, None]).sum(axis=0), den, out=np.zeros_like(den), where=den > 0)
        p = 2.0 * stats.t.sf(np.abs(r * np.sqrt(df_r / np.maximum(1.0 - r**2, 1e-15))), df=df_r)
        return pd.Series(r, index=E_df.columns), pd.Series(p, index=E_df.columns)

    def _eval_gs(E_df: pd.DataFrame, x: np.ndarray, gset: list[str], sign: int, Z: np.ndarray | None = None) -> tuple[float, int, float, float]:
        r, p = _vec_spear(E_df, x, Z)
        q = pd.Series(multipletests(p.fillna(1.0), method="fdr_bh")[1], index=E_df.columns)
        hit_all = (r > 0.15) & (q < 0.05) if sign > 0 else (r < -0.15) & (q < 0.05)
        h, tot = int(hit_all[gset].sum()), int(hit_all.sum())
        enr_p = float(stats.hypergeom.sf(h - 1, len(E_df.columns), len(gset), tot)) if h > 0 else 1.0
        return float(_r6(r[gset].median())), h, float(_r6(h / len(gset))), float(f"{enr_p:.6g}")

    oral_m, non_m = (rna_a["is_oral"] == 1).values, (rna_a["is_oral"] == 0).values
    tss_dum = pd.get_dummies(rna_a["tissue_source_site_label"], drop_first=True, dtype=float).values
    Z_all = np.column_stack(
        [stats.rankdata(rna_a["alpha_hpv"]), rna_a["mol_hpv"].values, stats.rankdata(rna_a["tot_bact"]), tss_dum]
    )

    oral_raw = raw_p.loc[E.index, [gmap[g] for g in ORAL_G]].sum(axis=1)
    oral_clr = clr_p.loc[E.index, [gmap[g] for g in ORAL_G]].mean(axis=1)
    oral_voom = vfull_p.loc[E.index, [gmap[g] for g in ORAL_G]].mean(axis=1)
    non_raw = raw_p.loc[E.index, [gmap[g] for g in NON_G]].sum(axis=1)
    non_clr = clr_p.loc[E.index, [gmap[g] for g in NON_G]].mean(axis=1)
    non_voom = vfull_p.loc[E.index, [gmap[g] for g in NON_G]].mean(axis=1)

    out: dict[str, Any] = {
        "n_matched_rna_oral": int(oral_m.sum()),
        "n_matched_rna_non_oral": int(non_m.sum()),
    }
    specs = [
        ("oral_pos_12_raw", E.iloc[oral_m], oral_raw.iloc[oral_m].values, t3_op, +1, None),
        ("oral_pos_12_clr_adj", E.iloc[oral_m], oral_clr.iloc[oral_m].values, t3_op, +1, Z_all[oral_m]),
        ("oral_pos_12_voom_adj", E.iloc[oral_m], oral_voom.iloc[oral_m].values, t3_op, +1, Z_all[oral_m]),
        ("non_oral_pos_56_raw", E.iloc[non_m], non_raw.iloc[non_m].values, t3_np, +1, None),
        ("non_oral_pos_56_clr_adj", E.iloc[non_m], non_clr.iloc[non_m].values, t3_np, +1, Z_all[non_m]),
        ("non_oral_pos_56_voom_adj", E.iloc[non_m], non_voom.iloc[non_m].values, t3_np, +1, Z_all[non_m]),
        ("non_oral_neg_97_raw", E.iloc[non_m], non_raw.iloc[non_m].values, t3_nn, -1, None),
        ("non_oral_neg_97_clr_adj", E.iloc[non_m], non_clr.iloc[non_m].values, t3_nn, -1, Z_all[non_m]),
        ("non_oral_neg_97_voom_adj", E.iloc[non_m], non_voom.iloc[non_m].values, t3_nn, -1, Z_all[non_m]),
    ]
    for prefix, E_sub, x_vec, gset, sgn, z_mat in specs:
        med_r, hits, frac, enr_p = _eval_gs(E_sub, x_vec, gset, sgn, z_mat)
        out[f"{prefix}_med_r"] = med_r
        out[f"{prefix}_fdr_hits"] = hits
        out[f"{prefix}_fdr_frac"] = frac
        out[f"{prefix}_enr_p"] = enr_p
    return out


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all modular audit functions and return (flat_audit_metrics, intermediate_results)."""
    tables = _load_core_tables(data_dir)
    c_coh = audit_cohort_and_table1(_tables=tables)
    c_mod = audit_microbial_models_adjusted(_tables=tables)
    c_art = audit_artifact_diagnostics(_tables=tables)
    c_hp = audit_host_pathway_correlations(_tables=tables)

    metrics: dict[str, Any] = {}
    for block in (c_coh, c_mod, c_art, c_hp):
        metrics.update(block)

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": CASE_ID,
        "regeneration_command": f"uv run --frozen python {CASE_ID}/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "hnsc_primary_rnaseq": {
                "eligible_n": c_coh["n_rna"],
                "evaluated_n": c_coh["n_rna"],
                "events": c_coh["n_rna_oral"],
                "non_events": c_coh["n_rna_non_oral"],
                "note": "Primary TCGA-HNSC RNA-Seq samples (314 Oral, 205 Non-oral).",
            },
            "hnsc_primary_wgs": {
                "eligible_n": c_coh["n_wgs"],
                "evaluated_n": c_coh["n_wgs"],
                "events": c_coh["n_wgs_oral"],
                "non_events": c_coh["n_wgs_non_oral"],
                "note": "Primary TCGA-HNSC WGS samples (115 Oral, 57 Non-oral; 157 unique patients + 15 duplicate aliquots; 157/157 overlap RNA-Seq).",
            },
            "hnsc_wgs_unique_patients": {
                "eligible_n": c_coh["wgs_unique_patients"],
                "evaluated_n": c_coh["wgs_unique_patients"],
                "events": c_coh["wgs_in_rnaseq_overlap_patients"],
                "non_events": c_coh["wgs_unique_patients"] - c_coh["wgs_in_rnaseq_overlap_patients"],
                "note": "Unique TCGA-HNSC WGS patients; 157/157 (100%) are also present in the RNA-Seq cohort.",
            },
            "hnsc_host_pathway_oral": {
                "eligible_n": c_hp["n_matched_rna_oral"],
                "evaluated_n": c_hp["n_matched_rna_oral"],
                "note": "Matched oral TCGA-HNSC RNA-Seq tumors evaluated against 12 Table 3 oral-positive host genes.",
            },
            "hnsc_host_pathway_non_oral": {
                "eligible_n": c_hp["n_matched_rna_non_oral"],
                "evaluated_n": c_hp["n_matched_rna_non_oral"],
                "note": "Matched non-oral TCGA-HNSC RNA-Seq tumors evaluated against 56 positive and 97 negative Table 3 host genes.",
            },
        },
        "model_settings_and_seeds": {
            "alpha": 0.05,
            "estimator": "Microbial regressions: patient-clustered OLS (CLR, log1p-TSS, Voom-SNM) adjusted for log1p(HPV), sequencing center, and tissue source site (TSS); Host-gene partial Spearman (oral N=314, non-oral N=205): adjusted for ranked HPV load, molecular HPV status, ranked total bacterial reads, and tissue-source indicators (no explicit sequencing-center term) with BH q < 0.05 and expected-direction |r| > 0.15",
            "notes": "Deterministic analytical models with mergesort tie-breaking; WGS deduplication keeps first aliquot per case_uuid (N=157).",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_NONORAL_POS_HOST_PATHWAY_ADJ",
                "label": "Non-oral positive host genes (56): Raw vs CLR adjusted for HPV load, molecular HPV, bacterial reads, and TSS (no explicit center)",
                "assumption_changed": "Replace unadjusted raw-count Spearman with CLR partial Spearman in non-oral RNA-Seq (N=205; BH q < 0.05 and expected-direction |r| > 0.15) adjusted for 4 host terms: ranked HPV load, molecular HPV status, ranked total bacterial reads, and tissue-source indicators (no explicit sequencing-center term; sequencing center is included separately in microbial regressions)",
                "baseline_value": float(c_hp["non_oral_pos_56_raw_fdr_frac"]),
                "perturbed_value": float(c_hp["non_oral_pos_56_clr_adj_fdr_frac"]),
                "delta": round(float(c_hp["non_oral_pos_56_clr_adj_fdr_frac"]) - float(c_hp["non_oral_pos_56_raw_fdr_frac"]), 6),
                "baseline_metric_key": "non_oral_pos_56_raw_fdr_frac",
                "perturbed_metric_key": "non_oral_pos_56_clr_adj_fdr_frac",
                "p_value": None,
                "n_evaluated": c_hp["n_matched_rna_non_oral"],
                "direction_preserved": False,
                "note": "Non-oral N=205 (BH q < 0.05, r > 0.15): significant host-gene fraction collapses from 55/56 (98.2%) raw to 3/56 (5.4%) after CLR adjustment for ranked HPV load, molecular HPV status, ranked total bacterial reads, and tissue-source indicators (no explicit sequencing-center term).",
            },
            {
                "check_id": "S2_NONORAL_NEG_HOST_PATHWAY_ADJ",
                "label": "Non-oral negative host genes (97): Raw vs CLR adjusted for HPV load, molecular HPV, bacterial reads, and TSS (no explicit center)",
                "assumption_changed": "Replace unadjusted raw-count Spearman with CLR partial Spearman in non-oral RNA-Seq (N=205; BH q < 0.05 and expected-direction |r| > 0.15) adjusted for 4 host terms: ranked HPV load, molecular HPV status, ranked total bacterial reads, and tissue-source indicators (no explicit sequencing-center term; sequencing center is included separately in microbial regressions)",
                "baseline_value": float(c_hp["non_oral_neg_97_raw_fdr_frac"]),
                "perturbed_value": float(c_hp["non_oral_neg_97_clr_adj_fdr_frac"]),
                "delta": round(float(c_hp["non_oral_neg_97_clr_adj_fdr_frac"]) - float(c_hp["non_oral_neg_97_raw_fdr_frac"]), 6),
                "baseline_metric_key": "non_oral_neg_97_raw_fdr_frac",
                "perturbed_metric_key": "non_oral_neg_97_clr_adj_fdr_frac",
                "p_value": None,
                "n_evaluated": c_hp["n_matched_rna_non_oral"],
                "direction_preserved": False,
                "note": "Non-oral N=205 (BH q < 0.05, r < -0.15): significant host-gene fraction collapses from 95/97 (97.9%) raw to 3/97 (3.1%) under CLR (10/97 under Voom) after adjustment for ranked HPV load, molecular HPV status, ranked total bacterial reads, and tissue-source indicators (no explicit sequencing-center term).",
            },
            {
                "check_id": "S3_ORAL_POS_HOST_PATHWAY_ADJ",
                "label": "Oral positive host genes (12): Raw vs CLR adjusted for HPV load, molecular HPV, bacterial reads, and TSS (no explicit center)",
                "assumption_changed": "Replace unadjusted raw-count Spearman with CLR partial Spearman in oral RNA-Seq (N=314; BH q < 0.05 and expected-direction |r| > 0.15) adjusted for 4 host terms: ranked HPV load, molecular HPV status, ranked total bacterial reads, and tissue-source indicators (no explicit sequencing-center term; sequencing center is included separately in microbial regressions)",
                "baseline_value": float(c_hp["oral_pos_12_raw_fdr_frac"]),
                "perturbed_value": float(c_hp["oral_pos_12_clr_adj_fdr_frac"]),
                "delta": round(float(c_hp["oral_pos_12_clr_adj_fdr_frac"]) - float(c_hp["oral_pos_12_raw_fdr_frac"]), 6),
                "baseline_metric_key": "oral_pos_12_raw_fdr_frac",
                "perturbed_metric_key": "oral_pos_12_clr_adj_fdr_frac",
                "p_value": None,
                "n_evaluated": c_hp["n_matched_rna_oral"],
                "direction_preserved": True,
                "note": "Oral N=314 (BH q < 0.05, r > 0.15): all 12/12 (100%) oral-positive host genes survive CLR adjustment for ranked HPV load, molecular HPV status, ranked total bacterial reads, and tissue-source indicators (no explicit sequencing-center term).",
            },
            {
                "check_id": "S4_WGS_PSEUDOALTEROMONAS_CLR_VS_TSS",
                "label": "WGS Pseudoalteromonas oral vs non-oral beta: CLR+HCT vs log1p(TSS)+HCT (transform/scale sensitivity)",
                "assumption_changed": "Compare CLR against log1p(TSS) relative-abundance scaling in full WGS (N=172) microbial regressions adjusted for HPV, sequencing center, and TSS to test transform/scale sensitivity",
                "baseline_value": float(c_mod["wgs_pseudoalteromonas_clr_hct_beta"]),
                "perturbed_value": float(c_mod["wgs_pseudoalteromonas_log1p_tss_hct_beta"]),
                "delta": round(float(c_mod["wgs_pseudoalteromonas_log1p_tss_hct_beta"]) - float(c_mod["wgs_pseudoalteromonas_clr_hct_beta"]), 6),
                "baseline_metric_key": "wgs_pseudoalteromonas_clr_hct_beta",
                "perturbed_metric_key": "wgs_pseudoalteromonas_log1p_tss_hct_beta",
                "p_value": c_mod["wgs_pseudoalteromonas_log1p_tss_hct_p"],
                "p_value_metric_key": "wgs_pseudoalteromonas_log1p_tss_hct_p",
                "n_evaluated": c_coh["n_wgs"],
                "direction_preserved": False,
                "note": "Transform/scale sensitivity in full WGS (N=172): CLR beta = -0.107352 (p = 0.0115541) flips sign under log-relative abundance (beta = +0.017257, p = 0.837952) and is null under Voom (p = 0.23401); transform comparison alone indicates scale sensitivity rather than identifying compositional closure.",
            },
            {
                "check_id": "S5_WGS_FUSOBACTERIUM_DEDUP",
                "label": "WGS Fusobacterium CLR+HCT beta: Full N=172 (clustered) vs deduplicated N=157",
                "assumption_changed": "Drop 15 duplicate WGS aliquots so each patient contributes exactly 1 sample",
                "baseline_value": float(c_mod["wgs_fusobacterium_clr_hct_beta"]),
                "perturbed_value": float(c_mod["wgs_fusobacterium_dedup_n157_clr_hct_beta"]),
                "delta": round(float(c_mod["wgs_fusobacterium_dedup_n157_clr_hct_beta"]) - float(c_mod["wgs_fusobacterium_clr_hct_beta"]), 6),
                "baseline_metric_key": "wgs_fusobacterium_clr_hct_beta",
                "perturbed_metric_key": "wgs_fusobacterium_dedup_n157_clr_hct_beta",
                "p_value": c_mod["wgs_fusobacterium_dedup_n157_clr_hct_p"],
                "p_value_metric_key": "wgs_fusobacterium_dedup_n157_clr_hct_p",
                "n_evaluated": c_coh["wgs_unique_patients"],
                "direction_preserved": True,
                "note": "Oral Fusobacterium enrichment remains strongly positive and significant after deduplication (p=0.00858).",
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
    print(f"[{CASE_ID}] Wrote audit_metrics.json ({len(metrics)} flat keys) and intermediate_results.json", flush=True)
    return metrics


if __name__ == "__main__":
    run_audit()
