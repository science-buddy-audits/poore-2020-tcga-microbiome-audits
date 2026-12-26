# Intratumoral Microbiota Is Associated with Prognosis in Patients with Adrenocortical Carcinoma

**Independent Audit Brief · `CASE_05`** — **Recommendation: Retraction / Major Correction**

- **Paper:** Li et al., iMeta (2023) · Unretracted
- **Published:** iMeta (2023)
- **DOI:** [10.1002/imt2.102](https://doi.org/10.1002/imt2.102)
- **Full Text:** [PMC10989844](https://pmc.ncbi.nlm.nih.gov/articles/PMC10989844/)
- **Audit Date:** 2026-12-26
- **PDF Brief:** [case_05_audit_brief.pdf](./case_05_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **105 Absent Genera Alone (zb_PR)** | `AUC = 1.000 vs. MS1` | 105/1,406 microbial genera (7.47%) have 0 raw reads in all 77 tumors; OS HR = 0.062 (p = 1.4×10⁻⁴) |
| **PAM on 105 Absent Genera Only** | `94.8% Agreement` | Matches author MS1_Putative (94.8%) & MS1_PC (92.2%); OS log-rank p = 0.0005 |
| **Raw PAM & 15-Genus AFT CV** | `14 / 15 Null · AUC 0.529` | 0/15 raw presence & median-split log-rank sig.; 10×5-CV AFT on raw log1pCPM = 0.529 (C = 0.538) |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Li et al.* (*iMeta*, 2023, `PMC10989844`), which uses Poore et al. (2020) TCGA-ACC Voom-SNM microbiome matrices (`N = 77`, `27` OS events in `ACC_clinic.tsv` / Xena vs. `24` in `metadata_77_ACC.csv`; author repo `ZhangDengwei/ACC_Project`) to report two prognostic microbiome clusters (`MS1` vs. `MS2`) and a 15-genus survival signature (`AUC = 0.83`).
>
> - **Layer 1 (Plain English):** Proves that **`105 / 1,406` (`7.47%`) microbial genera** (`105 / 1,411 = 7.44%` total columns including `5` synthetic Poore spike-ins) in the authors' Putative-tier Voom-SNM matrix have **zero raw Kraken reads in all 77 ACC tumors**, yet their mean Voom-SNM value alone (`zb_PR`) separates `MS1_Putative` with **`AUC = 1.000`** (`p = 1.60 × 10⁻¹²`), and PAM clustering on **only those 105 absent genera** reproduces the authors' clusters with `94.8%` agreement (`OS p = 0.0005`). On raw Kraken counts, `14 / 15` author-distance PAM specs are null and the 15-genus AFT signature collapses to `0.529` out-of-sample.
> - **Layer 2 (Methodological Walkthrough):** Side-by-side comparison of author Voom-SNM clusters, the 105-absent-genus baseline (`zb_PR`), raw Kraken PAM specifications, 15-genus log-rank/AFT-CV collapse, and tier-matched multivariate Cox models.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `reproduce_audit.py` (`audit_metrics.json`) directly on `ZhangDengwei/ACC_Project` and UCSC Xena TCGA-ACC.

## Visual Summary (Key Audit Figures)

### 1. 15-Genus Signature Collapse on Raw Counts & MS1 Cox Attenuation

![1. 15-Genus Signature Collapse on Raw Counts & MS1 Cox Attenuation](./figures/fig1_signature_and_cox_attenuation.png)

*105 genera with zero raw reads across all 77 ACC patients reproduce MS1/MS2 at AUC 1.000; raw log-CPM 10×5 CV drops to AUC 0.529, and MS1 survival attenuates to non-significance once adjusted for the zero-read shift.*

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Using the authors' own published TCGA-ACC tables (`ZhangDengwei/ACC_Project/Tables/`, `N = 77` primary ACC tumors, `27` OS events in `ACC_clinic.tsv`/Xena vs. `24` in `metadata_77_ACC.csv`), we reproduced `100%` (`77/77`) of their cluster labels across all 5 Voom-SNM tiers using their exact `04.R` distance (`MS1_PC` HR = `10.40`, log-rank `p = 7.9 × 10⁻⁵`) and their 15-genus in-sample AFT AUC (`0.833` vs. paper `0.83`)—and then ran a decisive negative-control test using genera that have **zero raw bacterial reads in every single ACC patient**.

Four independent tests on the authors' own matrices prove the TCGA-ACC prognostic clusters and 15-genus signature are driven by Poore's Voom-SNM zero-baseline artifact rather than real intratumoral microbes:

1. **105 completely absent genera (`0` raw reads in all `77` tumors) perfectly separate the authors' clusters:** `Voom-SNM-Filter-Putative-ACC.csv` contains `1,406` microbial genera plus `5` synthetic Poore `contaminant*` spike-in columns (`1,411` total). Of those `1,406` microbial genera, **`105` (`7.47%`; `7.44%` of all `1,411` columns) have zero raw Kraken reads in all `77` ACC samples**. Yet the mean Voom-SNM value of those 105 absent genera (`zb_PR`) separates `MS1_Putative` with **`AUC = 1.000`** (Mann-Whitney `p = 1.60 × 10⁻¹²`) and predicts overall survival on its own (`HR = 0.062, p = 0.00014; OS AUC = 0.763`). Exact PAM `k = 2` on **only those 105 absent genera** (negatives clipped before Bray-Curtis) reproduces `MS1_Putative` with **`94.8%`** agreement (`92.2%` vs. `MS1_PC`) and yields `OS log-rank p = 0.0005`. `zb_PR` tracks raw microbial richness (`ρ = -0.749`), host RNA library size (`ρ = -0.620`), and established host `C1A` subtype (`ρ = -0.544`).
2. **Direct clustering on raw Kraken counts fails across `14 / 15` author-distance specifications:** Applying the authors' exact `04.R` quantitative-Jaccard + Bray-Curtis distance directly to `Raw-ACC.csv` across 5 taxon subsets × 3 normalizations (`TSS`, `log1pCPM`, raw counts) produces null survival splits (`p ≥ 0.05`) in **`14 / 15` (`93.3%`)** specifications (`RAW_PR TSS log-rank p = 0.096`; binary-Jaccard CM gives `13 / 15` null, `RAW_PR TSS p = 0.447`).
3. **The 15-genus signature collapses on raw counts, after adjusting for `zb_PR`, and under AFT cross-validation:** All `15 / 15` signature genera are Cox-significant on Voom-PR median splits, but **`0 / 15`** are significant by log-rank on raw presence (`>0` reads, `min p = 0.089`) or raw `log1pCPM` median splits (`min p = 0.070`, avoiding Hauck-Donner complete separation), only **`1 / 15`** on continuous raw `log1pCPM` (median `p = 0.758`), and only **`1 / 15`** on Voom-PR after adjusting for `zb_PR` (median `p = 0.673`). Holding `LogNormalAFTFitter` constant, `10×5`-fold CV drops from in-sample `0.833` to `0.710` (`C = 0.686`) on Voom-PR and **`0.529` (`C = 0.538`)** on raw `log1pCPM` (chance), while 50-permutation random-outcome in-sample AFT nulls reach `AUC = 0.921` (full screen) and `0.804` (35-candidate pool).
4. **No incremental prognostic value over Stage once adjusted for tier-matched zero-baselines or host `C1A`:** While `MS1_PC` stays significant alongside clinical stage (`HR = 6.64, p = 0.011`) and under site stratification (`HR = 9.86, p = 0.0020`), tier-matched adjustment removes incremental significance: `MS1_PC + zb_CR` (`p = 0.060`; `+Stage p = 0.167`), `MS1_Putative + zb_PR` (`p = 0.090`; `+Stage p = 0.261`), and `+Stage + C1A` (`MS1_PC p = 0.101`, `MS1_Putative p = 0.079`, `N = 76`).

> [!WARNING]
> **Scope of Invalidation — TCGA-ACC Computational Claims vs. Unaudited TMA Wet Lab**
>
> The automated pipeline verdict is **Invalidated** because the paper's TCGA-ACC microbiome clusters (`MS1/MS2`) and 15-genus prognostic signature are reproduced with **`AUC = 1.000`** (`94.8%` PAM agreement) using **only `105` microbial genera with zero raw Kraken reads in all `77` ACC samples**, collapse on raw Kraken counts (`14 / 15` author-distance PAM specs null; `0 / 15` raw presence & median-split log-rank sig.; raw `10×5-CV` AFT `AUC = 0.529, C = 0.538`), and lose incremental prognostic value once adjusted for tier-matched zero-baselines or host `C1A`. The paper's separate in-house TMA 16S rRNA FISH and LPS IHC cohort (`n = 37`) is not present in public `DATA_DIR` and was not audited.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are computed directly by `reproduce_audit.py` (`audit_metrics.json`) on `ZhangDengwei/ACC_Project/Tables/` (`N = 77` ACC tumors, `27` OS events).

| Check / Model | Input Matrix / Design | Observed Result | Control / Corrected Result | Status |
| --- | --- | --- | --- | --- |
| **Author Headline Clusters** | Exact `04.R` distance across all 5 Voom tiers | **77 / 77 (100%)** match all 5 tiers; `MS1_PC` **HR=10.40** | Reproduces paper's Voom-SNM clusters | Reproduces |
| **105 Absent Genera Scalar (`zb_PR`)** | Mean of `105 / 1,406` microbial genera (`0` raw reads) | Separates `MS1_Putative` with **AUC = 1.000** (`p=1.6×10⁻¹²`) | Predicts OS alone: **HR=0.062** (`p=1.4×10⁻⁴`, AUC `0.763`) | Pure Voom-SNM artifact |
| **PAM k=2 on 105 Absent Genera Only** | Clipped Bray-Curtis PAM on `105` zero-read cols | **94.8%** agree `MS1_Putative`; **92.2%** agree `MS1_PC` | OS log-rank **`p = 0.000495`** | Clusters driven by zeros |
| **Raw Kraken PAM k=2 (15 Specs)** | `Raw-ACC.csv`, 5 subsets × 3 norms (`04.R` dist) | **14 / 15 (`93.3%`)** null (`p ≥ 0.05`); `RAW_PR TSS` **`p=0.096`** | Binary-Jaccard CM: **13 / 15** null (`p=0.447`) | Fails on raw counts |
| **Exact 15-Genus Survival** | Authors' 15 genera (`Voom-PR` vs. `Raw` & `+zb_PR`) | Voom-PR median-split Cox: **15 / 15** sig. | Raw(`>0`) LR: **0/15** (`min 0.089`); Raw med LR: **0/15** (`min 0.070`); `+zb_PR`: **1/15** | Collapses under correction |
| **15-Genus AFT ROC-AUC & C-Index** | In-sample AFT vs. `10×5-CV` AFT & 50-perm AFT null | In-sample AFT(`PR`) = **0.8326** (paper `0.83`) | CV AFT `PR`: `0.710` (`C=0.686`); **CV AFT Raw: `0.529` (`C=0.538`)**; perm null `0.921`/`0.804` | Overfit + Voom-bound |
| **Tier-Matched Multivariate Cox** | `MS1_PC` (`+zb_CR`) & `MS1_Putative` (`+zb_PR`), Stage, `C1A` | `MS1_PC+Stage` HR `6.64` (`p=0.011`); site-strat `p=0.002` | `MS1_PC+zb_CR` **p=0.060** (`+Stage 0.167`); `MS1_Put+zb_PR` **p=0.090** (`+Stage 0.261`); `+C1A` **0.101/0.079** | No incremental signal |

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline (byte-identical `audit_metrics.json`, zero stderr warnings) by `python3 -B deliverables/m3_poore_case_05_dossier/reproduce_audit.py` on `ZhangDengwei/ACC_Project` and UCSC Xena TCGA-ACC.

### 1. Cohort & Zero-Read Voom-SNM Baseline (`audit_metrics.json`)
- **Cohort:** `N = 77` primary TCGA-ACC tumors (`27` OS events in `ACC_clinic.tsv`/Xena vs. `24` in `metadata_77_ACC.csv`; `TCGA-ACC.htseq_counts.tsv` verified unique columns). `author_cm_dist` reproduces `Unspervised_clustering.csv` `77/77` (`100%`) across all 5 Voom tiers (`NR, LR, PC, Putative, SR`). `MS1_PC` (`48` vs. `29`, `HR = 10.403981`, Cox `p = 0.001462`, log-rank `p = 7.9e-05`); `MS1_Putative` (`52` vs. `25`, `HR = 17.816047`, `p = 0.004787`).
- **Absent-genus scalar (`zb_PR`):** `Voom-SNM-Filter-Putative-ACC.csv` has `1,411` columns = `1,406` microbial genera + `5` synthetic Poore `contaminant*` spike-ins; `105` microbial genera (`7.468%` of `1,406`; `7.442%` of `1,411`) have `0` raw reads in all `77` tumors. `zb_PR` gives `AUC = 1.000000` vs. `MS1_Putative` (`MW p = 1.599e-12`), OS `HR = 0.061917` (`p = 0.000137`, OS `AUC = 0.762963`), and correlates with raw richness (`ρ = -0.749159`), host library size (`ρ = -0.619854`), and `C1A` (`ρ = -0.544035`). Clipped Bray-Curtis PAM `k = 2` on the `105` absent columns alone matches `MS1_Putative` (`94.81%`) and `MS1_PC` (`92.21%`) with `OS log-rank p = 0.000495`.

### 2. Raw Kraken PAM, 15-Genus AFT/Log-Rank & Tier-Matched Cox
- **Raw Kraken PAM `k = 2` (5 subsets × 3 norms):** Exact `04.R` `author_cm_dist`: `14 / 15` (`93.33%`) null (`RAW_PR TSS p = 0.095520`); binary-Jaccard `cm_dist`: `13 / 15` (`86.67%`) null (`RAW_PR TSS p = 0.447317`).
- **Exact 15 genera:** Voom-PR median-split Cox `15 / 15` `p < 0.05`; raw presence (`>0`) log-rank `0 / 15` (`min p = 0.089488`); raw `log1pCPM` median-split log-rank `0 / 15` (`min p = 0.069940`); continuous raw `log1pCPM` Cox `1 / 15` (median `p = 0.758279`); Voom-PR `+ zb_PR` Cox `1 / 15` (median `p = 0.673107`); median Spearman `ρ` with `zb_PR` = `0.731006` vs. raw `log1pCPM` = `0.557230`.
- **15-Genus `LogNormalAFTFitter` & Permutations:** In-sample AFT (`Voom-PR`) `0.832593`; `10×5-CV` AFT (`Voom-PR`) `AUC = 0.709630` (`C = 0.685745`); `10×5-CV` AFT (`Raw log1pCPM`) `AUC = 0.528963` (`C = 0.537941`); `10×5-CV` LogReg `Voom-PR = 0.718741`, `Raw = 0.530074`; 50-perm in-sample AFT nulls: full-matrix top-15 `0.920844`, 35-candidate top-15 `0.803704`.
- **Tier-Matched Multivariate Cox (`penalizer = 0.0`):** `MS1_PC`: `+Stage` `HR = 6.636018` (`p = 0.011262`), site-strat `9.860720` (`p = 0.001980`), `+zb_CR` `5.697746` (`p = 0.059593`), `+zb_CR+Stage` `3.578005` (`p = 0.166901`), `+zb_PR` `4.551224` (`p = 0.091368`), `+zb_PR+Stage` `2.939234` (`p = 0.248304`), `+Stage+C1A` `3.592289` (`p = 0.101305`, `N = 76`). `MS1_Putative`: `+zb_PR` `7.576715` (`p = 0.090173`), `+zb_PR+Stage` `4.007522` (`p = 0.260589`), `+Stage+C1A` `6.341782` (`p = 0.078886`, `N = 76`).
