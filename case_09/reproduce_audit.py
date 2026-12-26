#!/usr/bin/env python3
"""Standalone deterministic reproduction script for Case 09 (PMC8962034, Cancer Cell Int 2022):
Microbial and molecular differences according to the location of head and neck cancers.

Outputs deterministic JSON to ./audit_metrics.json.
"""
from __future__ import annotations

import json
import os
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_09"),
    )
)
OUT_JSON = Path(__file__).resolve().parent / "audit_metrics.json"
GENERA = ["Fusobacterium", "Leptotrichia", "Selenomonas", "Treponema", "Clostridium", "Pseudoalteromonas"]
ORAL_G, NON_G = GENERA[:4], GENERA[4:]


def r6(x: float | int | None) -> float | int | None:
    if x is None:
        return None
    if isinstance(x, (np.integer, int)):
        return int(x)
    f = float(x)
    return None if (np.isnan(f) or np.isinf(f)) else round(f, 6)


def full_rank_X(df_in: pd.DataFrame) -> pd.DataFrame:
    M = sm.add_constant(df_in.astype(float)).values
    cols = ["const"] + list(df_in.columns)
    keep = [0]
    for j in range(1, M.shape[1]):
        if np.linalg.matrix_rank(M[:, keep + [j]]) > len(keep):
            keep.append(j)
    return pd.DataFrame(M[:, keep], index=df_in.index, columns=[cols[j] for j in keep])


def main() -> None:
    meta = pd.read_csv(DATA_DIR / "Metadata-TCGA-Kraken-17625-Samples.csv", index_col=0)
    meta["kraken_id"] = meta.index.astype(str)
    uuid_map = (
        pd.read_csv(DATA_DIR / "xena" / "gdc_case_uuid_to_barcode.tsv", sep="\t")
        .sort_values(["case_id", "submitter_id"], kind="mergesort")
        .drop_duplicates("case_id")
    )
    clin = pd.read_csv(DATA_DIR / "xena" / "HNSC_clinicalMatrix.tsv", sep="\t")

    hnsc = meta[meta["investigation"] == "TCGA-HNSC"].copy()
    prim = hnsc[hnsc["sample_type"] == "Primary Tumor"].merge(
        uuid_map[["case_id", "submitter_id"]], left_on="case_uuid", right_on="case_id", how="left"
    ).rename(columns={"submitter_id": "patient_barcode"})
    cp = clin.copy()
    cp["patient_barcode"] = cp["_PATIENT"] if "_PATIENT" in cp.columns else cp["sampleID"].str[:12]
    cp = (
        cp.assign(is_01=cp["sampleID"].str.endswith("-01").astype(int))
        .sort_values(["is_01", "sampleID"], ascending=[False, True], kind="mergesort")
        .drop_duplicates("patient_barcode", keep="first")
    )
    prim = prim.merge(cp, on="patient_barcode", how="left", suffixes=("", "_clin")).set_index("kraken_id").sort_index(kind="mergesort")

    oral_sites = {"alveolar ridge", "buccal mucosa", "floor of mouth", "hard palate", "lip", "oral cavity", "oral tongue"}
    prim["subtype"] = prim["anatomic_neoplasm_subdivision"].str.strip().str.lower().map(lambda s: "Oral" if s in oral_sites else "Non-oral")
    prim["is_oral"] = (prim["subtype"] == "Oral").astype(int)
    rna_idx = prim[prim["experimental_strategy"] == "RNA-Seq"].index
    dna_idx = prim[prim["experimental_strategy"] == "WGS"].index
    norm_rna_df = hnsc[(hnsc["sample_type"] == "Solid Tissue Normal") & (hnsc["experimental_strategy"] == "RNA-Seq")].sort_index(kind="mergesort")
    norm_dna_df = hnsc[(hnsc["sample_type"] == "Solid Tissue Normal") & (hnsc["experimental_strategy"] == "WGS")].sort_index(kind="mergesort")

    # 1. Overlap & Table 1 audit (clean "[Discrepancy]" -> NaN before stage tests)
    rna_pats, dna_pats = set(prim.loc[rna_idx, "case_uuid"]), set(prim.loc[dna_idx, "case_uuid"])
    overlap_n = len(rna_pats & dna_pats)
    wgs_dup_aliquots = len(dna_idx) - len(dna_pats)
    ct_wgs_g = pd.crosstab(prim.loc[dna_idx, "gender"], prim.loc[dna_idx, "subtype"])
    p_wgs_g = float(stats.chi2_contingency(ct_wgs_g)[1])
    wgs_nonoral_female = int(ct_wgs_g.loc["FEMALE", "Non-oral"])
    # Paper misprinted 6 Non-oral WGS Females as "-" (0): [[41, 0], [74, 51]] gives p = 2.37e-6
    p_wgs_g_zero_female = float(stats.chi2_contingency([[41, 0], [74, 51]])[1])
    prim["path_stage_clean"] = prim["pathologic_stage"].replace("[Discrepancy]", np.nan)
    p_rna_ps_ex = float(
        stats.chi2_contingency(
            pd.crosstab(
                prim.loc[rna_idx, "path_stage_clean"].dropna(),
                prim.loc[rna_idx].loc[prim.loc[rna_idx, "path_stage_clean"].notna(), "subtype"],
            )
        )[1]
    )
    p_rna_ps_in = float(stats.chi2_contingency(pd.crosstab(prim.loc[rna_idx, "path_stage_clean"].fillna("NA"), prim.loc[rna_idx, "subtype"]))[1])
    p_wgs_ps_ex = float(
        stats.chi2_contingency(
            pd.crosstab(
                prim.loc[dna_idx, "path_stage_clean"].dropna(),
                prim.loc[dna_idx].loc[prim.loc[dna_idx, "path_stage_clean"].notna(), "subtype"],
            )
        )[1]
    )
    p_wgs_ps_in = float(stats.chi2_contingency(pd.crosstab(prim.loc[dna_idx, "path_stage_clean"].fillna("NA"), prim.loc[dna_idx, "subtype"]))[1])

    # 2. Load Raw Kraken & Voom-SNM-Full
    raw_path = DATA_DIR / "Kraken-TCGA-Raw-Data-17625-Samples.csv"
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
    prim["mol_hpv"] = np.where(prim["experimental_strategy"] == "RNA-Seq", (prim["alpha_hpv"] >= 100).astype(int), (prim["alpha_hpv"] >= 10).astype(int))
    log_bh = np.log(raw_h[bact_cols] + 1.0)
    clr_h = log_bh.sub(log_bh.mean(axis=1), axis=0)
    clr_p = clr_h.reindex(prim.index)
    tss_h = raw_h[bact_cols].div(raw_h[bact_cols].sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0) * 1e6
    tss_p = tss_h.reindex(prim.index)

    voom_tiers = [
        ("Voom-Full", "Kraken-TCGA-Voom-SNM-Full-Data.csv"),
        ("Likely-Contam-Rem", "Kraken-TCGA-Voom-SNM-Likely-Contaminants-Removed-Data.csv"),
        ("Plate-Ctr-Filt", "Kraken-TCGA-Voom-SNM-Plate-Center-Filtering-Data.csv"),
        ("All-Putative-Rem", "Kraken-TCGA-Voom-SNM-All-Putative-Contaminants-Removed-Data.csv"),
        ("Most-Stringent", "Kraken-TCGA-Voom-SNM-Most-Stringent-Filtering-Data.csv"),
    ]
    tier_ret = {}
    vfull_h = None
    for tname, tf in voom_tiers:
        p_tf = DATA_DIR / tf
        with open(p_tf, encoding="utf-8") as f:
            th = [x.strip('"') for x in f.readline().strip().split(",")]
        kept = [g for g in GENERA if any(c.endswith(f"g__{g}") for c in th[1:])]
        tier_ret[tname] = {"retained": len(kept), "total_taxa": len(th) - 1, "base_rate": r6((len(th) - 1) / (len(hdr) - 1)), "genera": kept}
        if tname == "Voom-Full":
            vci = [0] + [i for i, c in enumerate(th) if i > 0 and any(c.endswith(f"g__{g}") for g in GENERA)]
            vfull_h = pd.concat(
                [ch.loc[ch.index.intersection(hnsc_ids)] for ch in pd.read_csv(p_tf, index_col=0, usecols=vci, chunksize=3000) if len(ch.index.intersection(hnsc_ids)) > 0]
            )
    vfull_p = vfull_h.reindex(prim.index)

    # 3. Full-rank patient-clustered adjusted models (C1 oral & C2 non-oral) + N=157 deduplicated WGS sensitivity
    mod_res: dict[str, dict[str, dict]] = {"RNA-Seq": {}, "WGS": {}}
    wgs_dedup_idx = (
        prim.loc[dna_idx]
        .assign(_sid=lambda d: d.index)
        .sort_values(["case_uuid", "_sid"], kind="mergesort")
        .drop_duplicates("case_uuid", keep="first")
        .index
    )
    s_wd = prim.loc[wgs_dedup_idx]
    X_wd_hct = full_rank_X(
        pd.concat(
            [
                s_wd[["is_oral", "log_hpv"]],
                pd.get_dummies(s_wd["data_submitting_center_label"], prefix="c", drop_first=True, dtype=float),
                pd.get_dummies(s_wd["tissue_source_site_label"], prefix="t", drop_first=True, dtype=float),
            ],
            axis=1,
        )
    )

    for st, idx in [("RNA-Seq", rna_idx), ("WGS", dna_idx)]:
        s = prim.loc[idx]
        grps = s["case_uuid"].values
        ctr_d = pd.get_dummies(s["data_submitting_center_label"], prefix="c", drop_first=True, dtype=float)
        tss_d = pd.get_dummies(s["tissue_source_site_label"], prefix="t", drop_first=True, dtype=float)
        X_hc = full_rank_X(pd.concat([s[["is_oral", "log_hpv"]], ctr_d], axis=1))
        X_hct = full_rank_X(pd.concat([s[["is_oral", "log_hpv"]], ctr_d, tss_d], axis=1))
        hpv_lo = idx[s["alpha_hpv"] <= 5]
        for g in GENERA:
            c = gmap[g]
            p_tss = float(stats.mannwhitneyu(tss_p.loc[idx[s["is_oral"] == 1], c], tss_p.loc[idx[s["is_oral"] == 0], c]).pvalue)
            m_hc = sm.OLS(clr_p.loc[idx, c].values, X_hc).fit(cov_type="cluster", cov_kwds={"groups": grps})
            m_hct = sm.OLS(clr_p.loc[idx, c].values, X_hct).fit(cov_type="cluster", cov_kwds={"groups": grps})
            m_tss_hct = sm.OLS(np.log1p(tss_p.loc[idx, c].values), X_hct).fit(cov_type="cluster", cov_kwds={"groups": grps})
            mv_hct = sm.OLS(vfull_p.loc[idx, c].values, X_hct).fit(cov_type="cluster", cov_kwds={"groups": grps})
            co = clr_p.loc[hpv_lo[prim.loc[hpv_lo, "is_oral"] == 1], c]
            cn = clr_p.loc[hpv_lo[prim.loc[hpv_lo, "is_oral"] == 0], c]
            p_lo = float(stats.mannwhitneyu(co, cn).pvalue)
            entry = {
                "raw_tss_mwu_p": p_tss,
                "clr_hc_beta": r6(m_hc.params["is_oral"]),
                "clr_hc_p": float(m_hc.pvalues["is_oral"]),
                "clr_hct_beta": r6(m_hct.params["is_oral"]),
                "clr_hct_p": float(m_hct.pvalues["is_oral"]),
                "log1p_tss_hct_beta": r6(m_tss_hct.params["is_oral"]),
                "log1p_tss_hct_p": float(m_tss_hct.pvalues["is_oral"]),
                "voom_hct_beta": r6(mv_hct.params["is_oral"]),
                "voom_hct_p": float(mv_hct.pvalues["is_oral"]),
                "hpv_le5_diff": r6(co.mean() - cn.mean()),
                "hpv_le5_p": p_lo,
                "hpv_le5_n": int(len(hpv_lo)),
            }
            if st == "WGS":
                m_wd = sm.OLS(clr_p.loc[wgs_dedup_idx, c].values, X_wd_hct).fit()
                entry["wgs_dedup_n157_clr_hct_beta"] = r6(m_wd.params["is_oral"])
                entry["wgs_dedup_n157_clr_hct_p"] = float(m_wd.pvalues["is_oral"])
            mod_res[st][g] = entry

    # 4. Artifact diagnostics (including within-patient cross-center duplicate WGS aliquot jump for Pseudoalteromonas)
    r_cl_hpv_wgs, p_cl_hpv_wgs = [float(x) for x in stats.spearmanr(raw_p.loc[dna_idx, gmap["Clostridium"]], prim.loc[dna_idx, "alpha_hpv"])]
    r_cl_hpv_rna, p_cl_hpv_rna = [float(x) for x in stats.spearmanr(raw_p.loc[rna_idx, gmap["Clostridium"]], prim.loc[rna_idx, "alpha_hpv"])]
    wgs_all_idx = meta[meta["experimental_strategy"] == "WGS"].index
    wgs_hi = raw_all_k.loc[wgs_all_idx][raw_all_k.loc[wgs_all_idx, alpha_col] >= 100]
    ol_pan = stats.linregress(wgs_hi[alpha_col], wgs_hi[gmap["Clostridium"]])

    X_wgs_ctr = full_rank_X(pd.get_dummies(prim.loc[dna_idx, "data_submitting_center_label"], drop_first=True, dtype=float))
    m_ps_ctr = sm.OLS(np.log1p(tss_p.loc[dna_idx, gmap["Pseudoalteromonas"]].values), X_wgs_ctr).fit()

    wgs_df = prim.loc[dna_idx, ["case_uuid", "data_submitting_center_label"]].copy()
    wgs_df["ps_cpm"] = tss_p.loc[dna_idx, gmap["Pseudoalteromonas"]].values
    wgs_df["ps_raw"] = raw_p.loc[dna_idx, gmap["Pseudoalteromonas"]].values
    dup_pairs = []
    for _, grp in wgs_df.groupby("case_uuid"):
        if grp["data_submitting_center_label"].nunique() >= 2:
            bb = grp[grp["data_submitting_center_label"].isin(["Baylor College of Medicine", "Broad Institute of MIT and Harvard"])]
            oth = grp[~grp["data_submitting_center_label"].isin(["Baylor College of Medicine", "Broad Institute of MIT and Harvard"])]
            if len(bb) > 0 and len(oth) > 0:
                dup_pairs.append((float(bb["ps_cpm"].mean()), float(oth["ps_cpm"].mean()), float(bb["ps_raw"].mean()), float(oth["ps_raw"].mean())))
    dup_n_pairs = len(dup_pairs)
    dup_med_bb_cpm = float(np.median([x[0] for x in dup_pairs])) if dup_pairs else None
    dup_med_oth_cpm = float(np.median([x[1] for x in dup_pairs])) if dup_pairs else None
    dup_med_fold_cpm = float(np.median([(x[0] + 1.0) / (x[1] + 1.0) for x in dup_pairs])) if dup_pairs else None
    dup_max_fold_cpm = float(max((x[0] + 1.0) / (x[1] + 1.0) for x in dup_pairs)) if dup_pairs else None
    dup_wilcoxon_p = float(stats.wilcoxon([x[0] for x in dup_pairs], [x[1] for x in dup_pairs]).pvalue) if dup_pairs else None

    def matched_tvn(t_df: pd.DataFrame, n_df: pd.DataFrame, mat: pd.DataFrame):
        t_sub = t_df[["case_uuid"]].assign(tid=lambda d: d.index).sort_values(["case_uuid", "tid"], kind="mergesort").drop_duplicates("case_uuid")
        n_sub = n_df[["case_uuid"]].assign(nid=lambda d: d.index).sort_values(["case_uuid", "nid"], kind="mergesort").drop_duplicates("case_uuid")
        m_df = t_sub.merge(n_sub, on="case_uuid")
        pvals = {g: float(stats.wilcoxon(mat.loc[m_df["tid"], gmap[g]].values, mat.loc[m_df["nid"], gmap[g]].values).pvalue) for g in GENERA}
        return len(m_df), pvals

    n_pair_rna, tvn_rna_voom_p = matched_tvn(prim.loc[rna_idx], norm_rna_df, vfull_h)
    _, tvn_rna_tss_p = matched_tvn(prim.loc[rna_idx], norm_rna_df, tss_h)
    n_pair_wgs, tvn_wgs_voom_p = matched_tvn(prim.loc[dna_idx], norm_dna_df, vfull_h)
    _, tvn_wgs_tss_p = matched_tvn(prim.loc[dna_idx], norm_dna_df, tss_h)

    # 5. Table 3 DAVID % pasted as P-value & Complete symmetric Host mRNA-microbe correlations
    david_chk = [
        (39, 618, 6.31067961), (22, 618, 3.55987055), (59, 898, 6.5701559),
        (58, 898, 6.45879733), (42, 898, 4.67706013), (30, 898, 3.34075724), (25, 898, 2.78396437),
    ]
    t3_pval_max_err = float(max(abs(cnt / den * 100.0 - rep) for cnt, den, rep in david_chk))

    expr = pd.read_csv(DATA_DIR / "xena" / "HNSC_HiSeqV2.gz", sep="\t", index_col=0)
    expr_01_cols = sorted([c for c in expr.columns if c.endswith("-01")])
    expr_01 = expr[expr_01_cols].copy()
    expr_01.columns = [c[:12] for c in expr_01.columns]
    expr_01 = expr_01.loc[:, ~expr_01.columns.duplicated()]
    rna_a = (
        prim.loc[rna_idx][prim.loc[rna_idx, "patient_barcode"].isin(expr_01.columns)]
        .assign(_sid=lambda d: d.index)
        .sort_values(["patient_barcode", "_sid"], kind="mergesort")
        .drop_duplicates("patient_barcode", keep="first")
    )
    E = expr_01[rna_a["patient_barcode"]].T
    E.index = rna_a.index

    alias = {
        "CXCL8": "IL8", "TUBB4B": "TUBB2C",
        "SRSF2": "SFRS2", "SRSF3": "SFRS3", "SRSF5": "SFRS5",
        "SRSF6": "SFRS6", "SRSF7": "SFRS7", "SRSF10": "SFRS13A", "ZNF112": "ZFP112",
    }
    def map_genes(raw_list: list[str]) -> list[str]:
        return sorted(set((g if g in E.columns else alias.get(g, g)) for g in raw_list if (g if g in E.columns else alias.get(g, g)) in E.columns))

    t3_op = map_genes(["STIP1", "PSMA6", "TUBA1C", "PSMD12", "TUBB6", "TUBB2A", "IL1B", "PPIF", "TUBB4B", "TUBA4A", "CXCL8", "DYNLL1"])
    t3_np = map_genes([
        "ZNF155","ZNF132","ZNF550","ZNF195","ZNF606","ZNF84","ZNF823","ZNF547","ZNF205","ZNF766","ZNF600","ZNF226","ZNF302","EIF2B1",
        "ZNF566","ZNF620","ZNF224","ZNF564","ZNF443","ZNF584","ZNF441","ZNF141","ZNF140","ZNF283","BST2","IRF3","ZNF519","IRF7",
        "SRSF2","SRSF3","ZNF337","ZNF557","SRSF5","ZNF780A","SRSF6","SRSF7","ZNF112","ZNF530","ZNF354B","PRPF38B","HSPA1L","RBM8A",
        "CCDC12","THOC1","MAGOHB","LSM5","LSM4","LSM2","XAB2","HNRNPM","PHF5A","PRPF18","TRA2B","MAGOH","PRPF31","SRSF10",
    ])
    t3_nn = map_genes([
        "ITGB1","ATF2","FLT1","ITGB5","IRS1","ITGB4","FLT4","ITGB3","TNC","LAMC2","LAMC1","IGF1R","RPTOR","GYS1","PPP2R5E","CREB3L2",
        "KDR","ITGAV","ITGB6","IL6R","YWHAG","PDGFRB","MAP2K1","ITGA3","ITGA1","F2R","PRKCA","OSMR","COL4A2","PIK3CA","COL4A1","COL6A1",
        "COL6A3","ITGA7","ITGA6","ITGA5","ITGA9","CREB5","LAMA2","LAMA4","LAMA3","PDGFB","LPAR3","LPAR4","THBS2","THBS1","EGFR","RELA",
        "RXRA","PDGFC","MAPK1","ANGPT2","LAMB3","FN1","PPP2R3A","COL1A1","COL1A2","ITGA11","TEK","ACTB","MYLK","ACTN1","ACTN4","RAPGEF1",
        "TLN1","CRK","VCL","ROCK2","PXN","FLNA","FLNB","FLNC","PAK2","CAV1","PARVA","ZYX",
        "CYFIP1","ARPC1B","WASL","IQGAP1","SLC9A1","GNA12","LIMK1","MSN","ENAH","MYH9","HSPG2","ATP2A2","ADCY1","ADCY7","SGCD","SGCA",
        "TPM4","TPM1","ACTC1","DES","MYL3",
    ])

    def vec_spear(E_df: pd.DataFrame, x: np.ndarray, Z: np.ndarray | None = None):
        R = E_df.rank(axis=0).values
        rx = stats.rankdata(x)
        if Z is None:
            R, rx, df = R - R.mean(axis=0, keepdims=True), rx - rx.mean(), len(x) - 2
        else:
            U, sv, _ = np.linalg.svd(np.column_stack([np.ones(len(x)), Z]), full_matrices=False)
            U = U[:, sv > 1e-10]
            R, rx, df = R - U @ (U.T @ R), rx - U @ (U.T @ rx), len(x) - U.shape[1] - 1
        den = np.sqrt((R**2).sum(axis=0) * (rx**2).sum())
        r = np.divide((R * rx[:, None]).sum(axis=0), den, out=np.zeros_like(den), where=den > 0)
        p = 2 * stats.t.sf(np.abs(r * np.sqrt(df / np.maximum(1 - r**2, 1e-15))), df=df)
        return pd.Series(r, index=E_df.columns), pd.Series(p, index=E_df.columns)

    def eval_geneset(E_df: pd.DataFrame, x: np.ndarray, gset: list[str], sign: int, Z: np.ndarray | None = None) -> dict:
        r, p = vec_spear(E_df, x, Z)
        q = pd.Series(multipletests(p.fillna(1.0), method="fdr_bh")[1], index=E_df.columns)
        hit_all = (r > 0.15) & (q < 0.05) if sign > 0 else (r < -0.15) & (q < 0.05)
        h, tot = int(hit_all[gset].sum()), int(hit_all.sum())
        enr_p = float(stats.hypergeom.sf(h - 1, len(E_df.columns), len(gset), tot)) if h > 0 else 1.0
        return {"med_r": r6(r[gset].median()), "fdr_hits": h, "n_set": len(gset), "fdr_frac": r6(h / len(gset)), "tot_fdr": tot, "enr_p": enr_p}

    oral_m, non_m = (rna_a["is_oral"] == 1).values, (rna_a["is_oral"] == 0).values
    tss_dum = pd.get_dummies(rna_a["tissue_source_site_label"], drop_first=True, dtype=float).values
    Z_all = np.column_stack([stats.rankdata(rna_a["alpha_hpv"]), rna_a["mol_hpv"].values, stats.rankdata(rna_a["tot_bact"]), tss_dum])

    oral_raw = raw_p.loc[E.index, [gmap[g] for g in ORAL_G]].sum(axis=1)
    oral_clr = clr_p.loc[E.index, [gmap[g] for g in ORAL_G]].mean(axis=1)
    oral_voom = vfull_p.loc[E.index, [gmap[g] for g in ORAL_G]].mean(axis=1)
    non_raw = raw_p.loc[E.index, [gmap[g] for g in NON_G]].sum(axis=1)
    non_clr = clr_p.loc[E.index, [gmap[g] for g in NON_G]].mean(axis=1)
    non_voom = vfull_p.loc[E.index, [gmap[g] for g in NON_G]].mean(axis=1)

    metrics = {
        "case_id": "case_09",
        "pmcid": "PMC8962034",
        "doi": "10.1186/s12935-022-02554-6",
        "cohort_and_table1": {
            "n_total_primary": int(len(prim)),
            "n_rna": int(len(rna_idx)),
            "n_rna_oral": int((prim.loc[rna_idx, "is_oral"] == 1).sum()),
            "n_rna_non_oral": int((prim.loc[rna_idx, "is_oral"] == 0).sum()),
            "n_wgs": int(len(dna_idx)),
            "n_wgs_oral": int((prim.loc[dna_idx, "is_oral"] == 1).sum()),
            "n_wgs_non_oral": int((prim.loc[dna_idx, "is_oral"] == 0).sum()),
            "wgs_unique_patients": int(len(dna_pats)),
            "wgs_in_rnaseq_overlap_patients": int(overlap_n),
            "wgs_in_rnaseq_overlap_frac": r6(overlap_n / len(dna_pats)),
            "wgs_duplicate_aliquots": int(wgs_dup_aliquots),
            "wgs_non_oral_female_count": wgs_nonoral_female,
            "wgs_gender_chi2_p": p_wgs_g,
            "wgs_gender_zero_female_misprint_chi2_p": p_wgs_g_zero_female,
            "rna_path_stage_p_excl_na": r6(p_rna_ps_ex),
            "rna_path_stage_p_incl_na": p_rna_ps_in,
            "wgs_path_stage_p_excl_na": r6(p_wgs_ps_ex),
            "wgs_path_stage_p_incl_na": p_wgs_ps_in,
            "table3_david_pct_as_pvalue_max_abs_err": t3_pval_max_err,
        },
        "microbial_models_adjusted": mod_res,
        "artifact_diagnostics": {
            "clostridium_vs_hpv_hnsc_wgs_spearman_r": r6(r_cl_hpv_wgs),
            "clostridium_vs_hpv_hnsc_wgs_p": p_cl_hpv_wgs,
            "clostridium_vs_hpv_hnsc_rna_spearman_r": r6(r_cl_hpv_rna),
            "clostridium_vs_hpv_hnsc_rna_p": p_cl_hpv_rna,
            "pan_tcga_wgs_hpv_ge100_n": int(len(wgs_hi)),
            "pan_tcga_wgs_clostridium_hpv_r2": r6(ol_pan.rvalue**2),
            "pan_tcga_wgs_clostridium_hpv_p": float(ol_pan.pvalue),
            "wgs_pseudoalteromonas_center_r2": r6(m_ps_ctr.rsquared),
            "wgs_pseudoalteromonas_center_p": float(m_ps_ctr.f_pvalue),
            "wgs_pseudoalteromonas_dup_cross_center_pairs": dup_n_pairs,
            "wgs_pseudoalteromonas_dup_median_baylor_broad_cpm": r6(dup_med_bb_cpm),
            "wgs_pseudoalteromonas_dup_median_harvard_mda_cpm": r6(dup_med_oth_cpm),
            "wgs_pseudoalteromonas_dup_median_fold_cpm": r6(dup_med_fold_cpm),
            "wgs_pseudoalteromonas_dup_max_fold_cpm": r6(dup_max_fold_cpm),
            "wgs_pseudoalteromonas_dup_wilcoxon_p": dup_wilcoxon_p,
            "matched_tumor_vs_normal_external_check": {
                "rna_pairs": int(n_pair_rna),
                "rna_voom_p": {g: r6(v) for g, v in tvn_rna_voom_p.items()},
                "rna_tss_p": {g: r6(v) for g, v in tvn_rna_tss_p.items()},
                "wgs_pairs": int(n_pair_wgs),
                "wgs_voom_p": {g: float(v) for g, v in tvn_wgs_voom_p.items()},
                "wgs_tss_p": {g: float(v) for g, v in tvn_wgs_tss_p.items()},
            },
            "poore_voom_tier_retention": tier_ret,
        },
        "host_pathway_correlations": {
            "n_matched_rna_oral": int(oral_m.sum()),
            "n_matched_rna_non_oral": int(non_m.sum()),
            "oral_pos_12_raw": eval_geneset(E.iloc[oral_m], oral_raw.iloc[oral_m].values, t3_op, +1),
            "oral_pos_12_clr_adj": eval_geneset(E.iloc[oral_m], oral_clr.iloc[oral_m].values, t3_op, +1, Z_all[oral_m]),
            "oral_pos_12_voom_adj": eval_geneset(E.iloc[oral_m], oral_voom.iloc[oral_m].values, t3_op, +1, Z_all[oral_m]),
            "non_oral_pos_56_raw": eval_geneset(E.iloc[non_m], non_raw.iloc[non_m].values, t3_np, +1),
            "non_oral_pos_56_clr_adj": eval_geneset(E.iloc[non_m], non_clr.iloc[non_m].values, t3_np, +1, Z_all[non_m]),
            "non_oral_pos_56_voom_adj": eval_geneset(E.iloc[non_m], non_voom.iloc[non_m].values, t3_np, +1, Z_all[non_m]),
            "non_oral_neg_97_raw": eval_geneset(E.iloc[non_m], non_raw.iloc[non_m].values, t3_nn, -1),
            "non_oral_neg_97_clr_adj": eval_geneset(E.iloc[non_m], non_clr.iloc[non_m].values, t3_nn, -1, Z_all[non_m]),
            "non_oral_neg_97_voom_adj": eval_geneset(E.iloc[non_m], non_voom.iloc[non_m].values, t3_nn, -1, Z_all[non_m]),
        },
    }

    OUT_JSON.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"[case_09] Wrote {OUT_JSON}")
    print(
        f"  Cohort N={len(prim)} (RNA={len(rna_idx)}, WGS={len(dna_idx)}, overlap={overlap_n}/{len(dna_pats)}) | "
        f"Clostr~HPV WGS r={r_cl_hpv_wgs:+.3f}, Pan-TCGA R2={ol_pan.rvalue**2:.3f} | Pseudo~Center R2={m_ps_ctr.rsquared:.3f} | "
        f"Table 3 DAVID % err={t3_pval_max_err:.2e}"
    )


if __name__ == "__main__":
    main()
