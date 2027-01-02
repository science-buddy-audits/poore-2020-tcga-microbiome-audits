# Intratumoral Microbiota Is Associated with Prognosis in Patients with Adrenocortical Carcinoma

**Independent Audit Brief · `CASE_05`** — **Recommendation: Retraction / Major Correction**

*Genera with zero raw detections in all 77 tumors separate the study's clusters, and raw microbial counts show no significant survival separation in 14 of 15 specs.*

- **Paper:** Li et al., iMeta (2023) · Expression of Concern (2024, doi:10.1002/imt2.255)
- **DOI:** [10.1002/imt2.102](https://doi.org/10.1002/imt2.102)
- **Full Text:** [PMC10989844](https://pmc.ncbi.nlm.nih.gov/articles/PMC10989844/)
- **Audit Date:** 2027-01-01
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
| **105 zero-read columns** | `1.000 (73/77)` | Zero-read genera rank Putative labels at 1.000 and match 73/77 labels. |
| **Raw bacterial counts** | `14 of 15 non-sig.` | Clustering on raw counts did not yield significant survival separation in 14 of 15 specs. |
| **15-genus raw check** | `0.529 (near chance)` | 0–1 ranking (0.50 = chance) drops from 0.833 in-sample to 0.529 raw. |

> [!CAUTION]
> **What did we find?**
>
> This adrenal-cancer study (Expression of Concern, 2024) uses adjusted tables from the retracted 2020 microbiome paper to define two survival groups and a 15-genus score (77 patients, 27 deaths). On a **0 to 1 ranking scale** (**0.50 = chance**, **<0.50** possible, **1.00 = perfect**), **105 genera absent from raw read counts** rank Putative labels at **1.000** (73/77 agreement), raw counts did not yield significant survival separation in 14 of 15 clustering specs, and the fixed 15-genus score drops to **0.529** (near chance).
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Adrenocortical carcinoma is a rare, aggressive adrenal-gland cancer. Researchers asked whether bacteria detected in tumor sequencing data could sort patients into two survival groups and power a **15-bacterium survival score**. The 2023 paper received an Expression of Concern in 2024. Because the authors shared their tables and code, we rebuilt their distance and clustering logic in Python across all **77 patients** to test whether raw microbial counts or a mathematical adjustment shift drove the signal.

### What was measured and how

The computational study analyzed **77 primary adrenal tumors** with **27 recorded deaths** and **50 censored patients** in the primary clinical table (24 deaths in alternate metadata), covering **1,406 microbial genera** plus 5 synthetic controls. Notably, **105 of the 1,406 genera had zero raw detections in all 77 tumors**. Zero raw reads do not prove physical absence, but every patient starts at 0 before adjustment.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Ranking score / ROC AUC (0–1)** | How often a score ranks a death higher than a censored patient (**0.50** = chance, **<0.50** possible, **1.00** = perfect). Scores binary death status, not percent correct or time-specific survival. |
| **Follow-up, deaths & censoring** | **27 deaths** occurred; **50 patients** are *censored* (alive at last follow-up). **Concordance (C-index)** accounts for timing and censoring on the 0–1 scale. |
| **Zero raw detections** | Columns with zero raw reads in all 77 tumors. Zero reads do not prove physical absence, but any post-adjustment variation across patients is purely mathematical. |
| **Clustering & agreement** | Splits patients into two groups by profile similarity. Agreement counts how many of the 77 patients land in the same group (e.g., 73 of 77). |
| **In-sample vs. CV (fixed 15)** | Scoring on the same 77 patients inflates results. Cross-validation tests held-out folds, though the 15 genera were already fixed beforehand. |
| **Host subtype & stage** | Established clinical and human-gene features (stage and aggressive C1A subtype) that strongly predict survival without microbial data. |

### What our audit found

Our Python reconstruction matched **77 of 77** published cluster labels across all five tiers and reproduced the in-sample 15-genus death-status ranking (**0.833** vs. paper 0.83). Four direct tests exposed the root cause:

1. **105 zero-read columns rank Putative labels perfectly.** Averaging the **105 columns absent from raw read counts** ranked Putative clusters at **1.000** and tracked death status alone (**0.763**). Clipped Bray–Curtis clustering on only those 105 columns agreed with **73/77 (94.8%)** Putative and **71/77 (92.2%)** Plate-Center labels, tracking host sequencing depth and the aggressive C1A subtype.
2. **Raw bacterial counts did not yield significant separation in almost every clustering test.** Applying the reconstructed distance directly to raw counts did not yield significant survival separation in **14 of 15 (93.3%)** specifications (non-significance does not prove zero effect, but the headline split does not replicate on raw counts).
3. **The fixed 15-genus score drops to 0.529 on raw-derived cross-validation.** On raw counts, **0/15** genera were significant on presence or median-split survival tests (**1/15** on continuous raw survival). Death-status ranking dropped from **0.833** (adjusted in-sample) to **0.710** (adjusted CV; concordance **0.686**) and **0.529** on raw-derived CV (concordance **0.538**), whereas 50 shuffled-outcome stress tests reselecting top-15 features per shuffle averaged **0.921** (full matrix) and **0.804** (top-35 pool).
4. **Adjusted cluster associations weaken with wide uncertainty.** Adjusting for the zero-read baseline or Stage + C1A weakened both cluster definitions to non-significance, with wide uncertainty from 27 deaths.

> [!NOTE]
> **What should I take away?**
>
> The computational adrenal-cancer clusters and 15-genus score are heavily confounded by a mathematical baseline shift inside zero-read cells of the retracted 2020 dataset. Columns with zero raw detections in all 77 tumors rank the Putative cluster labels at 1.000 (73/77 clustering agreement), raw-count clustering did not yield significant survival separation in 14 of 15 specs, and raw-derived cross-validation of the fixed 15-genus score falls to 0.529 (near chance).
>
> Our verdict is **Invalidated** for all public TCGA-ACC computational microbiome claims. Note that a separate, non-public hospital tissue-staining cohort (37 patients) in the paper was not audited.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Li et al.* (*iMeta*, 2023; PMC10989844; Expression of Concern 2024, doi:10.1002/imt2.255), which applies unsupervised clustering and survival modeling to Poore et al. (2020) TCGA adrenocortical carcinoma (ACC) Voom-SNM matrices (N = 77 primary tumors; 27 recorded deaths and 50 censored patients in the primary clinical table, versus 24 in alternate metadata) to report two prognostic microbiome subtypes (MS1/MS2) and a 15-genus survival signature (reported AUC = 0.83). *Scope disclosure:* the separate non-public in-house tissue cohort (n = 37) was not audited.

### 1. Clinical and scientific question
Do intratumoral microbial read counts define an independent prognostic subtype (MS1 vs. MS2) and a portable 15-genus survival signature in adrenocortical carcinoma, or do these findings depend on Poore et al.'s Voom-SNM zero-count baseline shift?

### 2. What held up
- **Full Python reconstruction of the published Voom-SNM outputs:** Re-implementing the authors' distance and PAM k = 2 clustering logic in Python (without executing their original R script) reproduces **77/77 (100%)** of published cluster assignments across all 5 decontamination tiers and reproduces the reported in-sample 15-genus AFT death-status ROC AUC (**0.833** vs. paper 0.83).

### 3. What invalidates the headline claim
- **105 zero-raw-read columns rank MS1_Putative at AUC = 1.000 and match 73/77 labels:** Out of 1,406 microbial genera in the Putative Voom-SNM matrix, **105 (7.5%)** have zero raw Kraken detections across all 77 tumors (zero detections do not establish physical absence, but all 77 raw entries are identically zero). The row mean of those 105 zero-read columns ranks MS1 Putative labels perfectly (**AUC = 1.000**, p = 1.6×10⁻¹²) and ranks death status alone (**AUC = 0.763**, Cox HR = 0.062, p = 1.4×10⁻⁴). Clipped Bray–Curtis PAM strictly on those 105 zero-read columns agrees with **73/77 (94.8%)** Putative labels and **71/77 (92.2%)** Plate-Center labels (OS log-rank p = 0.0005), correlating with host library size (ρ = −0.620) and host C1A subtype (ρ = −0.544) (see Figure 1A).
- **Direct raw-count clustering is non-significant across 14 of 15 specifications:** Applying the reconstructed clustering distance directly to raw Kraken counts across 5 taxon subsets × 3 normalizations did not yield significant OS separation (p ≥ 0.05) in **14 of 15 (93.3%)** specifications (non-significance does not prove zero effect, but shows the survival split does not replicate on raw counts).
- **15-genus signature attenuates sharply under CV and falls near chance on raw counts:** While 15/15 genera are significant on Voom-PR median splits, **0 of 15** are significant on raw presence (>0) or raw median-split log-rank tests (**1 of 15** on continuous raw Cox), and only 1/15 remains significant after adjusting Voom-PR Cox models for the 105-column zero-read baseline. Because the 15 genera were fixed before splitting, 10×5-fold CV is not independent validation; even so, death-status ROC AUC drops from **0.833** (adjusted in-sample) to **0.710** (adjusted CV; concordance **0.686**) and **0.529** (near chance) on raw-derived CV (concordance **0.538**), whereas 50 shuffled-outcome in-sample stress tests (reselecting top-15 features per shuffle) average **0.921** (full matrix) and **0.804** (top-35-variance pool) (see Figure 1B and Figure 2A).
- **Adjusted cluster associations weaken with wide uncertainty:** Adjusting MS1 Plate-Center or MS1 Putative for the tier-matched zero-read baseline or for Stage + host C1A attenuates hazard ratios to statistical non-significance (p = 0.060 to 0.261), with wide uncertainty given only 27 deaths across 77 patients (see Figure 2B).

### 4. Clinical and editorial implications
For clinicians, the public TCGA-ACC computational analyses do not provide reliable evidence supporting MS1/MS2 clusters or the 15-genus score for prognostic stratification beyond clinical stage and host C1A subtype. For editors at *iMeta* (which issued an Expression of Concern in 2024), the AUC = 1.000 zero-read ranking and raw-count collapse provide compelling grounds for editorial resolution of the TCGA-ACC computational claims.

### 5. What evidence would resolve uncertainty
Any future prognostic claim for intratumoral microbiota in ACC would need to be established on raw, host-depleted, contamination-controlled counts (never Voom-SNM tables), evaluated under fully nested feature selection and cross-validation, and tested in larger cohorts with sufficient events to estimate incremental value beyond stage and host C1A subtype.

### Figure 1 · Cluster-Label Artifact vs. Prognostic Ranking & Shuffled-Outcome Stress Tests

![Figure 1 · Cluster-Label Artifact vs. Prognostic Ranking & Shuffled-Outcome Stress Tests](./figures/fig1_layer1_plain_english.png)

*Left: 105 genera with zero raw detections in all 77 tumors rank MS1_Putative perfectly (AUC 1.000) and agree on 73/77 Putative (0.948) and 71/77 Plate-Center (0.922) labels under clipped Bray-Curtis PAM. Right: Binary death-status ROC AUC (27 deaths, 50 censored) for the fixed 15-genus signature drops from 0.833 (adjusted in-sample) to 0.710 (adjusted 10×5 CV) and 0.529 (raw-derived 10×5 CV), while hatched 50-permutation shuffled-outcome in-sample stress tests (reselecting top-15 features per draw) average 0.921 (full matrix) and 0.804 (top-35-variance pool).*

> [!NOTE]
> **Why the Verdict Is 'Invalidated'**
>
> Across the 77 TCGA-ACC tumors, **105 genera absent from raw read counts** rank MS1_Putative at **AUC = 1.000** (73/77 PAM agreement; 71/77 Plate-Center), raw-count PAM did not yield significant separation in 14/15 specs, the fixed 15-genus signature drops from 0.833 in-sample to 0.710 adjusted CV and **0.529** (near chance) raw-derived CV (0/15 raw split log-rank significant; 1/15 continuous raw Cox), and adjusted Cox associations attenuate to non-significance with wide uncertainty. The separate non-public tissue cohort (n = 37) was not audited.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All checks below are computed in Python directly on the deposited tables (`ZhangDengwei/ACC_Project/Tables/`) and UCSC Xena TCGA-ACC clinical/RNA data across N = 77 ACC tumors (27 recorded deaths, 50 censored; alternate metadata records 24 deaths; see Figure 2).

### Table 2.1 · Zero-Read Artifact Check, Raw PAM Grid & 15-Genus Survival Collapse

| Check / Model | Input Matrix / Design | Observed Result | Control / Corrected Result | Status |
| --- | --- | --- | --- | --- |
| **Python Cluster Reconstruction** | Re-implemented `04.R` distance across 5 Voom tiers | **77 / 77 (100%)** match all 5 tiers; `MS1_PC` **HR = 10.40** | Python reconstruction (original R script not executed) | Reproduces |
| **105 Zero-Read Mean (`zb_PR`)** | Mean of 105 / 1,406 genera (0 raw reads in all 77) | Ranks `MS1_Putative` at **AUC = 1.000** (p = 1.6×10⁻¹²) | Ranks death status alone: **HR = 0.062** (p = 1.4×10⁻⁴, AUC 0.763) | Zero-read shift |
| **PAM k = 2 on 105 Zero-Read Cols** | Clipped Bray-Curtis PAM on 105 zero-read cols | **73/77 (94.8%)** `MS1_Putative`; **71/77 (92.2%)** `MS1_PC` | OS log-rank **p = 0.000495** | Zero-read artifact |
| **Raw Kraken PAM k = 2 (15 Specs)** | `Raw-ACC.csv`, 5 subsets × 3 norms (`author_cm_dist`) | **14 / 15 (93.3%)** non-sig. (p ≥ 0.05); `RAW_PR TSS` p = 0.096 | Binary-Jaccard CM: **13 / 15** non-sig. (p = 0.447) | Non-sig. on raw counts |
| **Fixed 15-Genus Univariate Tests** | 15 genera (`Voom-PR` vs. `Raw` & `+zb_PR`) | Voom-PR median-split Cox: **15 / 15** sig. | Raw split LR: **0/15** (>0 & med); cont. raw Cox: **1/15**; `+zb_PR`: **1/15** | Collapses on raw |
| **15-Genus AFT AUC & Concordance** | Fixed 15 features (in-sample vs. 10×5 CV) & 50 shuffles | Adjusted in-sample **0.8326** → Adjusted CV **0.7096** (C = 0.6857) | Raw CV **0.5290** (C = **0.5379**); 50-perm reselect: **0.9208** / **0.8037** | Overfit + Voom-bound |
| **Explicit-Tier Multivariate Cox** | `MS1_PC` (`+zb_CR`, `+zb_PR`) & `MS1_Putative` (`+zb_PR`), Stage, `C1A` | `MS1_PC+Stage` HR 6.64 (p = 0.011); site-strat p = 0.002 | `+zb_CR` p = 0.060 (`+Stage` 0.167); `+zb_PR` p = 0.091 (`+Stage` 0.248); `+Stage+C1A` p = 0.101 / 0.079 | Attenuates (uncertain) |

### 1. Why 105 Zero-Read Columns Reproduce the Clustering Signal
- **Mechanism:** In `Voom-SNM-Filter-Putative-ACC.csv` (1,411 columns = 1,406 microbial genera + 5 synthetic Poore `contaminant*` spike-ins), **105 microbial genera (7.47%)** have zero raw detections across all 77 ACC tumors. While zero raw reads do not establish physical absence in tissue, every sample begins at an identical raw count of 0 in these columns. Because `voom` transforms zero counts as `log2(0.5 / library_size)` before SNM adjustment, each zero-read column inherits a sample-level offset tied to sequencing depth and host transcriptomic composition. Averaging those 105 zero-read columns (`zb_PR`) yields a scalar that correlates with raw microbial richness (ρ = −0.749), host RNA library size (ρ = −0.620), and the aggressive host `C1A` subtype (ρ = −0.544), ranking `MS1_Putative` labels perfectly (**AUC = 1.000**, p = 1.60×10⁻¹²). Clipped Bray–Curtis PAM (k = 2) strictly on those 105 zero-read columns agrees with **73/77 (94.81%)** `MS1_Putative` labels and **71/77 (92.21%)** `MS1_PC` labels (OS log-rank p = 0.000495). *(On the `Most-Stringent` tier, `zb_SR` drops to AUC 0.513, consistent with the artifact scaling with Voom-SNM zero-cell dominance.)*

### 2. Raw Kraken PAM Grid, Fixed 15-Genus Signature & 50-Permutation Stress Tests
- **Raw PAM grid:** Applying the Python-reconstructed `author_cm_dist` directly to `Raw-ACC.csv` across 5 taxon subsets × 3 normalizations produces non-significant OS log-rank splits (p ≥ 0.05) in **14 of 15 (93.33%)** specifications (`RAW_PR TSS` p = 0.0955); binary-Jaccard distance produces **13 of 15 (86.67%)** null splits (`RAW_PR TSS` p = 0.4473).
- **15-genus univariate checks:** Among the 15 headline genera, **12 of 15** correlate more strongly in magnitude with the zero-read baseline `zb_PR` (median ρ = **0.731**) than with their own raw `log1pCPM` abundance (median ρ = **0.557**). On raw counts, **0 of 15** genera are significant on raw presence (>0) log-rank (min p = 0.0895) or raw median-split log-rank (min p = 0.0699), whereas **1 of 15** is significant on continuous raw `log1pCPM` Cox (median p = 0.758); only **1 of 15** remains significant after adding `zb_PR` to Voom-PR Cox models (median p = 0.673).
- **Fixed-feature CV vs. 50-permutation reselection stress tests:** Because the 15 published genera were selected on the full N = 77 dataset and held fixed before cross-validation splits, 10×5-fold CV is not independent or fully leakage-free validation. Even with fixed features, binary death-status ROC AUC (27 deaths, 50 censored; not time-specific survival) drops from **0.8326** (adjusted Voom-PR in-sample AFT) to **0.7096** (adjusted Voom-PR 10×5 CV AFT; concordance **0.6857**) and **0.5290** on raw `log1pCPM` 10×5 CV AFT (concordance **0.5379**; Logistic Regression: **0.7186** Voom-PR vs. **0.5301** raw). Separately, in **50 shuffled-outcome in-sample stress tests** that **reselect top-15 features per permutation** using shuffled death status, in-sample AFT AUC averages **0.9208** when screening all 1,411 columns and **0.8037** when screening only the 35 highest-variance columns (see Figure 2A).

### 3. Explicit-Tier Multivariate Cox Attenuation & Scope Boundaries
- **Multivariate Cox:** Although `MS1_PC` remains significant when adjusted only for clinical stage (HR = 6.64, p = 0.011) or stratified by site (p = 0.002), adding the tier-matched zero-read baseline attenuates `MS1_PC` (`+zb_CR`: HR = 5.70, p = 0.060; `+zb_CR+Stage`: HR = 3.58, p = 0.167; cross-tier `+zb_PR`: HR = 4.55, p = 0.091; `+zb_PR+Stage`: HR = 2.94, p = 0.248) and `MS1_Putative` (`+zb_PR`: HR = 7.58, p = 0.090; `+zb_PR+Stage`: HR = 4.01, p = 0.261), as does adjusting for `Stage + C1A` (N = 76: `MS1_PC` HR = 3.59, p = 0.101; `MS1_Putative` HR = 6.34, p = 0.079; see Figure 2B). Because only 27 deaths occurred, these adjusted hazard ratios carry wide uncertainty—demonstrating substantial attenuation rather than proving zero incremental effect.
- **Scope boundary:** The paper's separate in-house tissue-microarray (TMA) 16S FISH and LPS IHC cohort (n = 37) is not publicly deposited and was not audited.

### Figure 2 · 15-Genus Death-Status Ranking & Explicit-Tier MS1_PC Cox Attenuation

![Figure 2 · 15-Genus Death-Status Ranking & Explicit-Tier MS1_PC Cox Attenuation](./figures/fig2_layer2_signature_and_cox.png)

*Left: Hatched 50-permutation shuffled-outcome in-sample stress tests (reselecting top-15 features per draw) average 0.921 (full matrix) and 0.804 (35-candidate pool), compared against fixed-15-feature AFT in-sample (0.833), Voom-PR 10×5 CV (0.710, C=0.686), and raw log-CPM 10×5 CV (0.529, C=0.538; LogReg 0.530). Right: MS1_PC Cox hazard ratios attenuate with wide uncertainty across explicit adjustment tiers (tier-matched zb_CR, zb_PR, Stage, and host C1A).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All 92 computed metrics below are deterministically reproduced offline by `uv run --frozen python case_05/reproduce_audit.py` (`audit_metrics.json`) using `ZhangDengwei/ACC_Project` tables and UCSC Xena TCGA-ACC files in `data/case_05/` (SHA-256 checksums pinned in `data_manifest.json`).

### 1. Input Artifacts & Cohort Accounting
- **Manuscript:** Li et al., *iMeta* 2(3):e102 (2023), DOI `10.1002/imt2.102`, PMCID `PMC10989844`; Expression of Concern (2024), DOI `10.1002/imt2.255`.
- **Deposited repository:** `ZhangDengwei/ACC_Project` (`Tables/` and `00.Data/ACC_clinic.tsv`) plus UCSC Xena `ACC_survival.txt`.
- **Cohort:** N = 77 primary TCGA-ACC tumors with 27 OS death events and 50 censored patients in `ACC_clinic.tsv` / UCSC Xena (24 deaths in alternate `metadata_77_ACC.csv`; N = 76 with `C1A` subtype annotation). `Voom-SNM-Filter-Putative-ACC.csv` contains 1,411 columns (1,406 microbial genera + 5 Poore synthetic `contaminant*` spike-ins), of which 105 microbial genera have exact 0 raw reads in all 77 tumors. The separate 37-patient tissue-staining cohort (TMA 16S FISH / LPS IHC) is not publicly deposited and is outside audit scope.

### 2. Model Specifications & Solver Reconciliation
- **Python clustering reconstruction:** Exact PAM k = 2 (`_exact_pam_k2`) using Python-implemented `author_cm_dist` (matching `Unspervised_clustering.csv` 77/77 across all 5 tiers: `NR`, `LR`, `PC`, `Putative`, `SR`, without executing the authors' R script `04.R`) and binary-Jaccard `cm_dist` across 15 raw-count specs (5 subsets × 3 normalizations).
- **Survival, CV & permutation stress tests:** `lifelines.CoxPHFitter(penalizer=0.0)` with fallback `0.01/0.1`; `LogNormalAFTFitter` (in-sample `penalizer=0.0`, 10×5 `StratifiedKFold` CV seeds 0..9 `penalizer=0.1` on the fixed 15 genera; binary death-status ROC AUC and Harrell's C-index); `LogisticRegression(C=1.0, max_iter=500)`; 50-permutation in-sample AFT stress test (`np.random.default_rng(123)`) reselecting top-15 features per draw from all 1,411 columns or from the 35 highest-variance columns.
- **Environment reconciliation (`cv_10x5_logreg_voom_pr_auc`):** Here `cv_10x5_logreg_voom_pr_auc` is the mean binary death-status **ROC AUROC** across 10 repeats of 5-fold CV, where `pr` refers to **Putative** processing (not precision-recall). Under the locked publication environment (`scikit-learn==1.7.0`, `scipy==1.16.0`, `numpy==2.4.6`, single-threaded BLAS), `LogisticRegression(C=1.0, max_iter=500)` deterministically yields **0.718593** (differing from the earlier Dec 28 archive value 0.718741 by −0.000148). Note that SciPy 1.16.0's L-BFGS-B still calls compiled `_lbfgsb.setulb`, and while a −0.000148 net delta is numerically consistent with 2 of 13,500 pair credits across 10 repeats × 27 deaths × 50 censored patients, neither exact changed pairs nor a specific solver-version cause has been isolated. All other 91 metrics match identically.

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_05
uv run --frozen python case_05/reproduce_audit.py
uv run --frozen python case_05/make_figures.py
```

### Table 3.1 · Zero-Read Artifact & Raw PAM Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification / Notes |
| --- | --- | --- | --- |
| Python `author_cm_dist` reconstruction (5 tiers) | `author_cm_agree_putative` / `author_cm_agree_pc` | 1.0000 / 1.0000 | 77/77 match across `NR`, `LR`, `PC`, `Putative`, `SR` (Python) |
| 105 zero-read mean (`zb_PR`) vs. `MS1_Putative` | `zb_pr_auc_vs_ms1_putative` / `zb_pr_mw_p_vs_ms1_putative` | 1.000000 / 1.60 × 10⁻¹² | 105/1,406 genera (7.468%) have 0 raw reads in all 77 tumors |
| `zb_PR` univariate OS ranking & Cox | `zb_pr_os_hr` / `zb_pr_os_cox_p` / `zb_pr_os_auc` | 0.061917 / 0.000137 / 0.762963 | Correlates with richness (−0.749), host lib (−0.620), `C1A` (−0.544) |
| Clipped Bray-Curtis PAM on 105 zero-read cols | `pam_105_absent_genera_agree_ms1_putative` / `pam_105_absent_genera_agree_ms1_pc` | 0.948052 / 0.922078 | 73/77 Putative, 71/77 Plate-Center; OS log-rank `p` = 0.000495 |
| Raw Kraken PAM k = 2 null specs (of 15) | `raw_pam_n_null_author_cm_p_ge_005` / `raw_pam_n_null_binary_jaccard_cm_p_ge_005` | 14 / 13 | 93.33% / 86.67% null (`raw_pr_tss_author_cm_logrank_p` = 0.095520) |

### Table 3.2 · 15-Genus Signature & Explicit-Tier Multivariate Cox Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification / Notes |
| --- | --- | --- | --- |
| 15-genus univariate (Voom vs. Raw split vs. Raw Cox) | `voom_pr_median_split_cox_sig_count` / `raw_median_split_logrank_sig_count` / `raw_log1pcpm_cox_sig_count` | 15 / 0 / 1 | Raw presence (>0) = 0/15 (min p = 0.0895); Voom+`zb_PR` = 1/15 |
| Fixed 15-genus AFT AUC (in-sample → CV Voom → CV Raw) | `insample_aft_voom_pr_auc` → `cv_10x5_aft_voom_pr_auc` → `cv_10x5_aft_raw_lcpm_auc` | 0.832593 → 0.709630 → 0.528963 | C-index: `cv_10x5_aft_voom_pr_c_index` = 0.685745, `raw` = 0.537941 |
| LogReg 10×5 CV death-status ROC AUC (`pr` = Putative) & 50-perm reselection | `cv_10x5_logreg_voom_pr_auc` / `cv_10x5_logreg_raw_lcpm_auc` | 0.718593 / 0.530074 | 50-perm reselect: full = 0.920844, 35-cand = 0.803704 |
| `MS1_PC` univariate → `+Stage` → `+zb_CR` → `+zb_CR+Stage` | `ms1_pc_univariate_hr` → `ms1_pc_plus_zb_cr_hr` → `ms1_pc_plus_zb_cr_stage_hr` | 10.403981 → 5.697746 → 3.578005 | p = 0.001462 → 0.059593 → 0.166901 (`+zb_PR+Stage` HR 2.939, p = 0.248) |
| `MS1_PC` + Stage + `C1A` (N = 76) | `ms1_pc_plus_stage_c1a_hr` / `ms1_pc_plus_stage_c1a_p` | 3.592289 / 0.101305 | `MS1_Putative` + Stage + `C1A`: HR 6.341782, p = 0.078886 |
