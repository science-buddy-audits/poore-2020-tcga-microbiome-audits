# Intratumoral Microbiota Is Associated with Prognosis in Patients with Adrenocortical Carcinoma

**Independent Audit Brief · `CASE_05`** — **Recommendation: Retraction / Major Correction**

- **Paper:** Li et al., iMeta (2023) · Expression of Concern (2024, doi:10.1002/imt2.255)
- **Published:** iMeta (2023)
- **DOI:** [10.1002/imt2.102](https://doi.org/10.1002/imt2.102)
- **Full Text:** [PMC10989844](https://pmc.ncbi.nlm.nih.gov/articles/PMC10989844/)
- **Audit Date:** 2026-12-29
- **PDF Brief:** [case_05_audit_brief.pdf](./case_05_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_05
uv run python case_05/reproduce_audit.py
uv run python case_05/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **105 Absent Genera Alone** | `AUC = 1.000` | 105/1,406 genera have 0 raw reads in all 77 tumors; OS HR = 0.062 (p = 1.4×10⁻⁴) |
| **PAM on 105 Absent Genera** | `94.8% Match` | Reproduces MS1_Putative (94.8%) & MS1_PC (92.2%); OS log-rank p = 0.0005 |
| **Raw PAM & 15-Genus CV** | `14/15 Null · 0.529` | 0/15 raw presence & median-split sig.; 10×5-CV AFT on raw log1pCPM = 0.529 |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Li et al.* (*iMeta*, 2023, `PMC10989844`), which uses Poore et al. (2020) TCGA adrenocortical carcinoma (ACC) Voom-SNM microbiome matrices (N = 77 tumors, 27 OS events; author repo `ZhangDengwei/ACC_Project`) to report two prognostic microbiome clusters (`MS1` vs. `MS2`) and a 15-genus survival signature (AUC = 0.83).
>
> - **Layer 1 (Plain English):** Proves that **105 genera with zero raw bacterial reads in every single ACC tumor** reproduce the authors' clusters with **AUC = 1.000** (94.8% PAM match), while raw Kraken counts fail across 14 of 15 clustering specs and drop the 15-genus signature to random chance (0.529).
> - **Layer 2 (Methodological Walkthrough):** Side-by-side comparison of author Voom-SNM clusters, the 105-absent-genus baseline (`zb_PR`), raw Kraken PAM specifications, 15-genus log-rank/AFT-CV collapse, and tier-matched multivariate Cox models.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_05/reproduce_audit.py` (`audit_metrics.json`) directly on `ZhangDengwei/ACC_Project` and UCSC Xena TCGA-ACC.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Using the authors' own published TCGA adrenocortical carcinoma (ACC) tables (77 primary tumors, 27 deaths), we reproduced 100% (77/77) of their cluster labels across all 5 normalized tiers and their 15-genus in-sample AUC (0.833 vs. paper 0.83)—and then ran a decisive negative-control test using bacterial genera that have **zero raw reads in every single patient** (see Figure 1).

Four independent tests on the authors' own matrices prove the prognostic clusters and 15-genus signature are driven by Poore's Voom-SNM normalization artifact rather than real tumor microbes:

1. **105 completely absent genera (0 reads in all 77 tumors) perfectly separate the authors' clusters:** Of 1,406 microbial genera in the authors' normalized matrix, **105 (7.5%) have zero raw reads in all 77 tumors**. Yet averaging only those 105 absent genera separates the authors' `MS1` vs. `MS2` clusters with **perfect AUC = 1.000** and predicts overall survival on its own (AUC = 0.763). Running the authors' clustering algorithm on **only those 105 absent genera** reproduces 94.8% of their cluster assignments (survival p = 0.0005). Because Voom-SNM assigns sample-specific baseline offsets to empty cells, this absent-genus score simply tracks total RNA library size and the established host `C1A` tumor subtype.
2. **Direct clustering on raw bacterial counts fails across 14 of 15 specifications:** Applying the authors' exact clustering distance directly to raw Kraken counts across 5 taxon subsets and 3 normalizations yields non-significant survival splits in **14 of 15 (93.3%)** specifications.
3. **The 15-genus signature collapses on raw counts and under cross-validation:** While all 15 genera look significant on Voom-SNM median splits, **0 of 15** are significant on raw presence/absence or raw median splits, and only 1 of 15 survives adjusting for the absent-genus baseline. Under 10×5-fold cross-validation, the 15-genus survival model drops from 0.833 to **0.529** on raw counts (random chance)—while random-outcome permutations reach 0.804–0.921 in-sample.
4. **No added prognostic value over clinical stage once adjusted for the zero-baseline or host subtype:** Adjusting for the tier-matched absent-genus baseline or the established host `C1A` subtype removes incremental survival significance for both `MS1_PC` and `MS1_Putative`.

### Figure 1 · Plain-English Summary: Absent Microbes Drive Clusters; Raw Counts Fail

![Figure 1 · Plain-English Summary: Absent Microbes Drive Clusters; Raw Counts Fail](./figures/fig1_layer1_plain_english.png)

*105 genera with zero raw reads across all 77 TCGA-ACC patients reproduce MS1/MS2 at AUC 1.000, while leak-free cross-validation on raw counts collapses to AUC 0.529–0.530 (near a coin flip).*

> [!WARNING]
> **Scope of Invalidation — TCGA-ACC Computational Claims vs. Unaudited TMA Wet Lab**
>
> The automated pipeline verdict is **Invalidated** because the paper's TCGA-ACC microbiome clusters (`MS1`/`MS2`) and 15-genus prognostic signature are reproduced with **AUC = 1.000** (94.8% PAM agreement) using **only 105 microbial genera with zero raw Kraken reads in all 77 ACC samples**, collapse on raw Kraken counts (14/15 author-distance PAM specs null; 0/15 raw presence & median-split log-rank sig.; raw 10×5-CV AFT AUC = 0.529), and lose incremental prognostic value once adjusted for tier-matched zero-baselines or host `C1A`. The paper's separate in-house TMA 16S rRNA FISH and LPS IHC cohort (n = 37) is not public and was not audited.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are computed directly by `case_05/reproduce_audit.py` (`audit_metrics.json`) on `ZhangDengwei/ACC_Project/Tables/` across N = 77 ACC tumors and 27 OS events (see Figure 2).

| Check / Model | Input Matrix / Design | Observed Result | Control / Corrected Result | Status |
| --- | --- | --- | --- | --- |
| **Author Headline Clusters** | Exact `04.R` distance across all 5 Voom tiers | **77 / 77 (100%)** match all 5 tiers; `MS1_PC` **HR=10.40** | Reproduces paper's Voom-SNM clusters | Reproduces |
| **105 Absent Genera Scalar (`zb_PR`)** | Mean of 105 / 1,406 microbial genera (0 raw reads) | Separates `MS1_Putative` with **AUC = 1.000** (p=1.6×10⁻¹²) | Predicts OS alone: **HR=0.062** (p=1.4×10⁻⁴, AUC 0.763) | Pure Voom-SNM artifact |
| **PAM k=2 on 105 Absent Genera Only** | Clipped Bray-Curtis PAM on 105 zero-read cols | **94.8%** agree `MS1_Putative`; **92.2%** agree `MS1_PC` | OS log-rank **p = 0.000495** | Clusters driven by zeros |
| **Raw Kraken PAM k=2 (15 Specs)** | `Raw-ACC.csv`, 5 subsets × 3 norms (`04.R` dist) | **14 / 15 (93.3%)** null (p ≥ 0.05); `RAW_PR TSS` **p=0.096** | Binary-Jaccard CM: **13 / 15** null (p=0.447) | Fails on raw counts |
| **Exact 15-Genus Survival** | Authors' 15 genera (`Voom-PR` vs. `Raw` & `+zb_PR`) | Voom-PR median-split Cox: **15 / 15** sig. | Raw(>0) LR: **0/15** (min 0.089); Raw med LR: **0/15** (min 0.070); `+zb_PR`: **1/15** | Collapses under correction |
| **15-Genus AFT ROC-AUC & C-Index** | In-sample AFT vs. 10×5-CV AFT & 50-perm AFT null | In-sample AFT(`PR`) = **0.8326** (paper 0.83) | CV AFT `PR`: 0.710 (C=0.686); **CV AFT Raw: 0.529 (C=0.538)**; perm null 0.921/0.804 | Overfit + Voom-bound |
| **Tier-Matched Multivariate Cox** | `MS1_PC` (`+zb_CR`) & `MS1_Putative` (`+zb_PR`), Stage, `C1A` | `MS1_PC+Stage` HR 6.64 (p=0.011); site-strat p=0.002 | `MS1_PC+zb_CR` **p=0.060** (+Stage 0.167); `MS1_Put+zb_PR` **p=0.090** (+Stage 0.261); `+C1A` **0.101/0.079** | No incremental signal |

### Figure 2 · 15-Genus Signature Collapse & Multivariate Cox Attenuation

![Figure 2 · 15-Genus Signature Collapse & Multivariate Cox Attenuation](./figures/fig2_layer2_signature_and_cox.png)

*Left: 50 random permutations hit in-sample AUC 0.921 vs. leak-free raw CV 0.529. Right: MS1 survival attenuates to non-significance (p=0.09–0.25) once adjusted for the zero-read shift (zb_pr) or Stage + C1A.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline (byte-identical `audit_metrics.json`, zero stderr warnings) by `uv run python case_05/reproduce_audit.py` on `ZhangDengwei/ACC_Project` and UCSC Xena TCGA-ACC in `data/case_05/` (SHA-256 checksums in `data_manifest.json`).

### 1. Cohort & Zero-Read Voom-SNM Baseline (`audit_metrics.json`)
- **Cohort:** N = 77 primary TCGA-ACC tumors (27 OS events in `ACC_clinic.tsv`/Xena vs. 24 in `metadata_77_ACC.csv`; `TCGA-ACC.htseq_counts.tsv` verified unique columns). `author_cm_dist` reproduces `Unspervised_clustering.csv` 77/77 (100%) across all 5 Voom tiers (`NR`, `LR`, `PC`, `Putative`, `SR`). `MS1_PC` (48 vs. 29, HR = 10.403981, Cox p = 0.001462, log-rank p = 7.9e-05); `MS1_Putative` (52 vs. 25, HR = 17.816047, p = 0.004787).
- **Absent-genus scalar (`zb_PR`):** `Voom-SNM-Filter-Putative-ACC.csv` has 1,411 columns = 1,406 microbial genera + 5 synthetic Poore `contaminant*` spike-ins; 105 microbial genera (7.468% of 1,406; 7.442% of 1,411) have 0 raw reads in all 77 tumors. `zb_PR` gives AUC = 1.000000 vs. `MS1_Putative` (MW p = 1.599e-12), OS HR = 0.061917 (p = 0.000137, OS AUC = 0.762963), and correlates with raw richness (ρ = −0.749159), host library size (ρ = −0.619854), and `C1A` (ρ = −0.544035). Clipped Bray-Curtis PAM k = 2 on the 105 absent columns alone matches `MS1_Putative` (94.81%) and `MS1_PC` (92.21%) with OS log-rank p = 0.000495.

### 2. Raw Kraken PAM, 15-Genus AFT/Log-Rank & Tier-Matched Cox
- **Raw Kraken PAM k = 2 (5 subsets × 3 norms):** Exact `04.R` `author_cm_dist`: 14 / 15 (93.33%) null (`RAW_PR TSS` p = 0.095520); binary-Jaccard `cm_dist`: 13 / 15 (86.67%) null (`RAW_PR TSS` p = 0.447317).
- **Exact 15 genera:** Voom-PR median-split Cox 15 / 15 p < 0.05; raw presence (>0) log-rank 0 / 15 (min p = 0.089488); raw `log1pCPM` median-split log-rank 0 / 15 (min p = 0.069940); continuous raw `log1pCPM` Cox 1 / 15 (median p = 0.758279); Voom-PR `+ zb_PR` Cox 1 / 15 (median p = 0.673107); median Spearman ρ with `zb_PR` = 0.731006 vs. raw `log1pCPM` = 0.557230.
- **15-Genus `LogNormalAFTFitter` & Permutations:** In-sample AFT (`Voom-PR`) 0.832593; 10×5-CV AFT (`Voom-PR`) AUC = 0.709630 (C = 0.685745); 10×5-CV AFT (`Raw log1pCPM`) AUC = 0.528963 (C = 0.537941); 10×5-CV LogReg `Voom-PR` = 0.718741, `Raw` = 0.530074; 50-perm in-sample AFT nulls: full-matrix top-15 0.920844, 35-candidate top-15 0.803704.
- **Tier-Matched Multivariate Cox (`penalizer = 0.0`):** `MS1_PC`: `+Stage` HR = 6.636018 (p = 0.011262), site-strat 9.860720 (p = 0.001980), `+zb_CR` 5.697746 (p = 0.059593), `+zb_CR+Stage` 3.578005 (p = 0.166901), `+zb_PR` 4.551224 (p = 0.091368), `+zb_PR+Stage` 2.939234 (p = 0.248304), `+Stage+C1A` 3.592289 (p = 0.101305, N = 76). `MS1_Putative`: `+zb_PR` 7.576715 (p = 0.090173), `+zb_PR+Stage` 4.007522 (p = 0.260589), `+Stage+C1A` 6.341782 (p = 0.078886, N = 76).
