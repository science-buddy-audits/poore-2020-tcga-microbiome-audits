# Leveraging Circulating Microbiome Signatures to Predict Tumor Immune Microenvironment and Prognosis of Patients with Non-Small Cell Lung Cancer

**Independent Audit Brief · `CASE_06`** — **Recommendation: Retraction / Major Correction**

*Shuffled survival stress runs match or beat the published blood score on the training data; out-of-sample patient testing falls below 0.50 (random chance).*

- **Paper:** Zhou et al., Journal of Translational Medicine (2023) · Unretracted
- **DOI:** [10.1186/s12967-023-04582-w](https://doi.org/10.1186/s12967-023-04582-w)
- **Full Text:** [PMC10636862](https://pmc.ncbi.nlm.nih.gov/articles/PMC10636862/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_06_audit_brief.pdf](./case_06_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_06
uv run python case_06/reproduce_audit.py
uv run python case_06/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Shuffled stress test** | `60 of 100 runs` | On a 0–1 ranking scale (0.50 = chance), shuffled survival stress runs reached a median training score of 0.886 vs. published 0.878. |
| **Unseen patients** | `0.41–0.47` | Testing on unseen patients (keeping duplicate blood tubes together) dropped survival ranking from 0.878 to below 0.50 (chance). |
| **1,553 microbial groups** | `0 of 1,553 pass` | No circulating microbial group survived multiple-testing false-discovery correction (lowest adjusted score 0.669) across 109 blood rows. |

> [!CAUTION]
> **What did we find?**
>
> This unretracted lung-cancer study builds a 14-group circulating microbial blood score from the retracted 2020 cancer-microbiome dataset to predict survival on a 0-to-1 ranking scale (where 0.50 is random chance and 1.00 is perfect). Recovering the 14 published weights on the 109 blood aliquots (98 unique patients; 28 unique patient deaths counted across 32 event rows) shows severe training-set optimism: zero of 1,553 microbial groups survive multiple-testing false-discovery correction, 60 of 100 modified shuffled-outcome stress runs match or exceed the published training score (0.878), and testing on unseen patients (keeping duplicate blood tubes from the same person together) drops to below-0.50 point estimates (0.41–0.47).
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Non-small cell lung cancer is a leading cause of cancer death. Researchers asked whether traces of **microbial groups** (including bacterial, viral, and archaeal labels) circulating in blood samples could predict how long lung-cancer patients survive and reflect immune activity inside their tumors.

Using blood-sample tables from the retracted 2020 cancer-microbiome dataset, the authors built a **14-group blood risk score** (`MAPS`) and reported strong survival ranking on a 0-to-1 scale where **0.50 is random chance** and **1.00 is perfect** (0.88 to 0.92 at 1, 3, and 5 years).

### What was measured and how

The blood table contains **109 blood aliquots** collected from **98 unique lung-cancer patients** (80 adenocarcinoma and 18 squamous cell carcinoma), because **11 patients appeared twice** with two blood tubes each. During follow-up, **28 unique patients died** and **70 unique patients were censored** (still alive or last known alive at the end of follow-up). Because 4 of the duplicated patients died, the 109-row table counts **32 event rows** and **77 censored rows**—counting 4 deaths twice.

The authors screened **1,553 microbial groups** across those 109 blood rows, picked 36 that looked nominally linked to survival, fit a 36-variable survival equation on **32 event rows (28 unique deaths)**, kept 14 of those variables for their risk score, and graded the score on the **same 109 rows**.

### Key concepts and numbers, explained

Five everyday ideas explain why this design inflates apparent survival prediction:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Survival ranking score (0 to 1 scale)** | Compares every **comparable pair** of patients where one died earlier than the other's known follow-up time (excluding pairs whose order cannot be told because of **censoring**—when follow-up ends while a patient is still alive). A score of **1.00** means perfect ranking, **0.50** means random chance, and values **below 0.50** mean the ranking points in the opposite direction on that sample (which can happen by noise in small cohorts). |
| **Unique patients vs. blood rows** | The 109 rows come from 98 unique people. Four patients who died appear twice, creating **32 event rows** from **28 unique deaths**. Fitting 36 variables to 32 event rows (0.89 event rows per variable; 0.78 unique deaths per variable) gives the model far too many knobs for the available deaths. |
| **False-discovery (multiple-testing) correction** | When you test 1,553 microbial groups one by one, about 78 will cross the standard 5% statistical bar purely by chance. False-discovery correction adjusts for running 1,553 tests so random flukes are not mistaken for real signals. |
| **Shuffled-outcome stress test** | Randomly scrambling which patients lived or died and running a similar two-step screening and refitting procedure. If scrambled outcomes still produce high in-sample scores, the modeling setup can manufacture strong apparent accuracy out of noise. |
| **Duplicate blood tubes** | Eleven patients had two blood aliquots in the 109-row table. A reliable blood test should place both tubes from the same person in the same risk group rather than calling the same patient both 'high risk' and 'low risk.' |

### What our audit found

We mapped all 109 blood aliquots to survival records and recovered the 14 published weights and scores to machine precision. Five checks then showed why the prognostic claim does not hold up:

1. **Zero of 1,553 microbial groups survived false-discovery correction.** Only 36 of 1,553 microbial groups cleared the uncorrected 5% bar—*fewer* than the 78 expected by chance—and **zero** passed Benjamini–Hochberg false-discovery correction (minimum adjusted false-discovery rate = **0.669**).
2. **Shuffled survival stress runs matched or beat the real score in-sample.** When we scrambled patient survival outcomes 100 times and ran a modified two-step screening and penalized refit stress test, **60 of 100** scrambled runs reached or exceeded the published in-sample ranking score (**0.878**), with a scrambled median of **0.886**, and **100 of 100** produced extreme-looking group splits (below the 0.1% bar) when the cutoff was searched to maximize separation.
3. **Testing on held-out patients fell below 0.50.** When we kept screening, model fitting, and cutoffs strictly inside training folds—and kept both tubes of each duplicated patient in the same fold—survival ranking dropped from 0.878 to **0.41–0.47** (below-0.50 point estimates, consistent with no out-of-sample skill rather than proving systematic reversal). Adding the held-out blood score to age, sex, and cancer stage showed no statistically significant incremental improvement.
4. **Duplicate patients contradicted themselves, and raw read counts were highly sparse.** Among the 11 patients with two blood tubes, **5 of 11** were placed in **opposite** high-risk and low-risk groups at the optimized cutoff (4 of 11 at the median). In raw sequencing counts, **6 of 14** signature microbial groups had zero reads in at least half of all samples (two were over 90% zero), and only **5 of 14** survived the dataset's Plate-Center filter (**1 of 14** survived the Most-Stringent filter).
5. **Matched tumor proxy checks found no statistically significant gene or immune differences.** Across 97 matched lung tumors, proxy gene-expression and immune-cell comparisons between high- and low-score groups yielded **zero** false-discovery-adjusted genes and no statistically significant checkpoint or plasma-cell differences (though proxy methods alone cannot prove the absence of any immune effect).

> [!NOTE]
> **What should I take away?**
>
> The 14-group blood risk score for lung cancer reflects severe in-sample overfitting: fitting 36 variables on 32 event rows (28 unique patient deaths) allows a modified shuffled-outcome stress test to match or beat the published score in 60 of 100 runs. When evaluated on held-out patients, out-of-sample ranking drops below 0.50.
>
> Our verdict is **Invalidated**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Zhou et al.* (*Journal of Translational Medicine*, 2023; PMC10636862; unretracted), which uses Poore et al. (2020) TCGA blood microbiome data (1,553 microbial groups across 109 NSCLC blood aliquots from 98 unique patients: 80 LUAD and 18 LUSC; **28 unique patient deaths** and 70 unique censored patients, represented as **32 event rows** and 77 censored rows because 4 deaths are duplicated) to build a 14-group circulating survival score (`MAPS`) reporting 1-, 3-, and 5-year AUROCs of 0.890, 0.920, and 0.878.

### 1. Clinical and scientific question
Does the 14-group circulating microbial score (`MAPS`) genuinely predict overall survival and tumor immune states in non-small cell lung cancer, or does its apparent in-sample accuracy arise from high-dimensional feature selection and fitting on 32 event rows (28 unique deaths)?

### 2. What held up
- **Forensic recovery of the published 14-variable score:** Linking all 109 blood aliquots to UCSC Xena survival and running individual Cox screens plus an unpenalized 36-variable joint Cox fit recovers all 14 published Table S4 coefficients (max coefficient difference 0.0), the published `MAPS` scores (max absolute difference 1.42 × 10⁻¹⁴), and the reported 1-/3-/5-year IPCW AUROCs (0.890 / 0.920 / 0.878; in-sample C = **0.8776**; first-aliquot deduplicated descriptive C = **0.8968**). Basic clinical variables (age, sex, stage) fitted on pooled aliquot rows achieve C = **0.754**.

### 3. What invalidates the headline claim
- **Zero of 1,553 microbial groups pass BH-FDR correction:** Univariate Cox screening across all 1,553 microbial groups yields 36 nominal p < 0.05 hits (fewer than the 77.7 expected under the null) and **0 of 1,553** at BH-FDR < 0.05 (minimum q = **0.6689**).
- **Modified shuffled-outcome stress test matches or exceeds the published in-sample C:** Fitting an unpenalized 36-variable Cox model on 32 event rows (row EPV = **0.889**; unique-event ratio **28/36 = 0.778**) invites extreme optimism. In a 100-run modified stress test—shuffling survival records at the patient level, screening by score tests (capped at ≤36 candidates; 20/100 runs have <36 eligible, min 18), and refitting with penalties 0.1/0.05 to top-14—median in-sample C is **0.8864**, with **60 of 100** runs reaching or exceeding the published **0.8776** (plus-one tail fraction 61/101 = **0.604**, a stress-test comparison rather than a calibrated permutation p-value for the exact published procedure). Separately, searching for an optimal risk-group cutpoint produces exploratory log-rank p < 0.001 in **100 of 100** shuffled runs (see Figure 1; cutpoint details in Layers 2–3).
- **Patient-grouped 5×5 nested CV refits drop to below-0.50 point estimates:** Keeping screening, fitting, and cutpoint selection inside patient-grouped training folds (preventing cross-fold patient duplication while repeated aliquots still affect within-fold fitting and pooled evaluation) drops out-of-fold C to **0.4616** (p < 0.05 refit starting at penalty 0.0001 with fallbacks), **0.4728** (audit ≤36→14 refit), and **0.4094** (Ridge top-50; see Figure 1). These below-0.50 point estimates reflect lack of out-of-sample discrimination rather than established systematic reversal, and auxiliary median log-rank p-values (0.456–0.487) do not test C against 0.50. Adding out-of-fold `MAPS` to the pooled-row clinical model yields C = **0.763** vs. **0.754** clinical-only (median p = **0.439**), showing no statistically significant incremental improvement without proving zero true gain. By contrast, fixing the pre-selected 14 variables inside CV retains C = **0.863**, implicating full-cohort selection leakage.
- **Intra-patient discordance, raw sparsity, and proxy tumor checks:** Among the 11 duplicated patients, **5 of 11** receive opposite risk assignments across their two blood tubes at the optimized cutpoint (4/11 at median). Six of 14 signature microbial groups are ≥50% exact zeros in raw Kraken counts (two >90% zero), and only **5 / 14** survive Poore's Plate-Center filter (vs. **82.61%** background, p = 1.25 × 10⁻⁴; **1/14** Most-Stringent)—observations that highlight sparsity and filter attrition without directly establishing laboratory contamination. In 97 matched unique NSCLC tumors, proxy tumor RNA-expression and immune-deconvolution checks yield **0** BH-FDR genes (min q = **0.2414**) and non-significant *CD274* (p = **0.222**), *CTLA4* (p = 0.274), and plasma-cell (p = **0.566**) tests (datasets and methods detailed in Layers 2–3).

### 4. Clinical and editorial implications
For clinicians, `MAPS` lacks out-of-sample prognostic validity and should not be used for NSCLC risk stratification. For editors at *Journal of Translational Medicine*, the combination of 0/1,553 BH-FDR discoveries, severe in-sample optimism under shuffled outcomes, and below-0.50 patient-grouped nested CV invalidates the primary prognostic claim.

### 5. What evidence would resolve uncertainty
Credible circulating microbial biomarkers in NSCLC require host-depleted plasma metagenomics with matched extraction blanks, substantially larger unique-patient event counts, regularized modeling inside strict patient-grouped nested CV, and validation in an independent external cohort.

### Figure 1 · Plain-English Summary: Shuffled Stress Test vs. In-Sample MAPS & Grouped CV

![Figure 1 · Plain-English Summary: Shuffled Stress Test vs. In-Sample MAPS & Grouped CV](./figures/fig1_layer1_plain_english.png)

*In a 100-run modified shuffled-outcome stress test (hatched bar), median in-sample C is 0.886 (60/100 ≥ published 0.878 across 109 aliquots / 32 event rows / 28 unique deaths), while 5×5 patient-grouped nested CV refits fall below 0.50 (C = 0.41–0.47).*

> [!NOTE]
> **Why the Verdict Is 'Invalidated'**
>
> Across the 109 NSCLC blood aliquots (98 unique patients; 28 unique deaths / 32 event rows), the 14 Table S4 coefficients are recovered from an unpenalized 36-variable Cox fit (row EPV = 0.889; unique-event ratio = 0.778) where 0/1,553 microbial groups pass BH-FDR (min q = 0.6689), 60/100 modified shuffled-outcome stress runs match or exceed the published in-sample C (0.8864 vs. 0.8776), and 5×5 patient-grouped nested CV refits drop to below-0.50 point estimates (C = 0.409–0.473).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All checks below are computed offline on the 109 Table S4 NSCLC blood aliquots (98 unique patients: 80 LUAD + 18 LUSC; **28 unique patient deaths**, 70 unique censored patients; **32 OS event rows**, 77 censored rows, with 4 deaths duplicated) using unmodified Poore matrices, UCSC Xena survival/`HiSeqV2`, and Thorsson et al. (2018) CIBERSORT (see Figure 2).

### Table 2.1 · Forensic Recovery, Shuffled Stress Test, Grouped Nested CV & Sparsity Checks

| Check / Model | Design & Denominator | Observed Metric | Stress / Grouped CV Benchmark | Result |
| --- | --- | --- | --- | --- |
| **36-Variable Joint Fit & MAPS** | Unpenalized 36-var Cox (row EPV 0.889; unique 0.778), 109 rows / 98 pts | **14 / 14** Table S4 coefs (diff 0.0); 1y/3y/5y **0.890 / 0.920 / 0.878** | In-sample C = **0.8776** (first-aliquot C = **0.8968**); max diff 1.42 × 10⁻¹⁴ | Forensic recovery |
| **1,553-Group Univariate Cox** | BH-FDR across all Likely-tier microbial groups (109 rows) | **0 / 1,553** pass BH-FDR < 0.05 (min q = **0.6689**) | 36 nominal p < 0.05 vs. 77.65 null expected | No BH discoveries |
| **100-Run Shuffled Stress Test** | Patient-shuffled OS, score screen ≤36, pen 0.1/0.05 → top-14 | Published in-sample **C = 0.8776** (3y AUC **0.9204**) | Shuffled median **C = 0.8864** (60/100 ≥ obs.; 61/101 = **0.604**); 100/100 maxstat p < 0.001 | Severe in-sample optimism |
| **5×5 Grouped Nested CV Refits** | Patient-grouped folds; in-fold screen, fit & cutpoint | p < 0.05 refit **0.4616** (SD 0.030); audit ≤36→14 **0.4728** (SD 0.051) | Ridge top-50 **0.4094**; pre-selected fixed-14 CV **0.8626** | Below-0.50 OOF estimates |
| **Pooled-Row Clinical + MAPS** | Age + sex + stage + OOF `MAPS` (109 pooled rows) | Clinical-only **C = 0.7542** | +In-sample 0.8876 (p = 1.85 × 10⁻⁹); +OOF **0.7628** (median p = **0.4389**) | No significant OOF gain |
| **Duplicate Pairs & Sparsity** | 11 dup patients; Poore Raw & Plate-Center filters | **5 / 11** dup pts discordant (4/11 median); **6 / 14** ≥50% raw zeros | Plate-Center **5 / 14** vs. **82.61%** base (p = 1.25 × 10⁻⁴); Most-Stringent 1/14 | High sparsity & attrition |
| **Tumor RNA & CIBERSORT (Proxy)** | 97 unique NSCLC tumors (`HiSeqV2` Welch / CIBERSORT) | **0** BH-FDR genes (min q = **0.2414**) | `CD274` p = **0.222**, `CTLA4` p = 0.274, Plasma p = **0.566** | Null proxy check |

### 1. Forensic Reconstruction & Patient-vs.-Aliquot Accounting
- **Question answered:** How were the 14 `MAPS` weights in Table S4 produced, and how do duplicated patients affect event denominators?
- **Cohort structure:** Grouping the 109 survival-mapped aliquots (`coh_m`) by `case_uuid` confirms consistent overall survival within each patient: **98 unique patients** (80 LUAD, 18 LUSC) with **28 unique deaths** and **70 unique censored patients**. Because 11 LUAD patients appear twice (4 of whom died), summing rows yields **32 OS event rows** and **77 censored rows**. Row-level events-per-variable ratios are **32/36 = 0.8889** (stage-2 fit) and **32/14 = 2.2857** (final 14-variable panel), whereas unique-patient event ratios are **28/36 = 0.7778** and **28/14 = 2.0000**.
- **Forensic recovery (lines 241–269):** Individual Cox regressions across all 1,553 microbial groups in `Likely-Contaminants-Removed` yield **36** nominal p < 0.05 hits (vs. 77.65 expected under the null; **0** pass BH-FDR < 0.05, min q = **0.668901**). Fitting an unpenalized (`penalizer = 0.0`) joint 36-variable Cox model on those 109 rows and retaining the 14 variables with multivariate p < 0.05 (without refitting a 14-variable model) recovers all **14/14** Table S4 coefficients (`max_coef_diff = 0.0`, max `MAPS` difference 1.42 × 10⁻¹⁴, in-sample C = **0.877622**; first-aliquot deduplicated descriptive C = **0.896835**).

### 2. Modified Shuffled-Outcome Stress Test vs. Published Procedure
- **Distinguishing the stress test (lines 333–358):** To probe in-sample optimism under random labels, we shuffled paired `(OS.time, OS)` records across the 98 unique patients 100 times (`np.random.seed(42)`). Unlike the unpenalized published fit, the stress test screens with fast Cox score tests, caps candidates at ≤36 (with seed 42, **20 of 100** shuffles have <36 eligible variables, minimum 18), fits a penalized stage-1 Cox model (starting penalty 0.1), and refits the top 14 variables (starting penalty 0.05). Because the procedure differs from the published unpenalized fit, it is a **modified stress comparison** rather than a calibrated permutation p-value for the exact published pipeline.
- **Distinguishing C-index from optimized cutpoints:** Across 100 shuffled runs, median in-sample C is **0.886354** (95th percentile 0.937187), with **60 of 100** runs reaching or exceeding the published **0.877622** (plus-one tail fraction 61/101 = **0.603960**; median 1y/3y/5y AUCs 0.913 / 0.933 / 0.930). Separately, optimizing a `maxstat` split on the same data yields exploratory log-rank p < 0.001 in **100 of 100** shuffled runs—illustrating why threshold-searched log-rank tests cannot be treated as confirmatory evidence (see Figure 2).

### 3. Patient-Grouped 5×5 Nested CV & Clinical Incremental Value
- **Grouped CV refits (lines 363–427):** Confining screening, fitting, and `maxstat` cutpoint selection inside 5 repeats of 5-fold `StratifiedGroupKFold` grouped by `case_uuid` prevents cross-fold patient duplication (while repeated aliquots within a fold still affect model fitting and pooled out-of-fold scoring). Across all three leak-free refits, out-of-fold C drops to below-0.50 point estimates: **0.461638** (`cv_exact_p05`: score screen p < 0.05, starting penalty 0.0001 with fallbacks; SD 0.030087), **0.472827** (`cv_author`: audit ≤36→14 refit with penalties 0.1/0.05; SD 0.050515), and **0.409391** (`cv_ridge_top50`: L2 Ridge top-50, `penalizer = 5.0`; SD 0.064938). These below-0.50 estimates show no evidence of out-of-sample discrimination without establishing systematic reversal; the auxiliary median OOF log-rank p-values (0.487, 0.456, 0.487) test binary group splits rather than C vs. 0.50. By contrast, fixing the pre-selected 14 variables inside CV (`cv_leaked_fixed14`) retains C = **0.862637**.
- **Pooled-row clinical model:** Fitting clinical covariates (age, sex, stage) on the 109 pooled aliquot rows gives C = **0.754246**; adding out-of-fold `MAPS` yields C = **0.762837** (median p = **0.438906**), indicating no statistically significant incremental improvement without proving zero true gain.

### 4. Duplicate Aliquots, Raw Sparsity & Matched Tumor Proxy Checks
- **Duplicate discordance & sparsity:** Among the 11 duplicated LUAD patients, **5/11** receive discordant high- vs. low-risk calls at the optimized `maxstat` cutpoint (4/11 at the median). In raw Kraken counts, **6/14** signature microbial groups are ≥50% exact zeros (`g__Andromedalikevirus` **93.58%**, `g__Kozakia` 90.83%), 3/14 reach nominal p < 0.05 in raw `log1p` univariate Cox, and Poore's filtering tiers retain **5 / 14** in Plate-Center (vs. **82.61%** background, binomial p = 1.25 × 10⁻⁴) and **1/14** in Most-Stringent (see Figure 3). These counts quantify sparsity and filter attrition rather than directly establishing laboratory contamination.
- **Proxy tumor checks:** Across **97** matched unique NSCLC primary tumors, proxy UCSC Xena `HiSeqV2` Welch t-tests yield **0** BH-FDR discoveries (min q = **0.241435**) and Thorsson CIBERSORT/checkpoint Mann–Whitney tests are non-significant (`CD274` p = **0.222204**, `CTLA4` p = 0.274463, `Plasma.cells` p = **0.566466**). Because these are proxy checks for the paper's un-deposited `DESeq2`/raw-count and `xCell` runs, they provide no corroboration without establishing the absence of immune effects.

### Figure 2 · Modified Shuffled Stress Test vs. 5×5 Patient-Grouped Nested CV Refits

![Figure 2 · Modified Shuffled Stress Test vs. 5×5 Patient-Grouped Nested CV Refits](./figures/fig2_layer2_noise_vs_nested_cv.png)

*Across overall C-index (left; shuffled bar hatched) and 1-, 3-, and 5-year survival AUCs (right), the modified shuffled-outcome stress test matches or exceeds in-sample MAPS while leak-free patient-grouped CV refits drop below 0.50.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All 99 computed metrics (94 original forensic metrics plus 5 additive unique-patient event/EPV keys) are deterministically reproduced offline by `uv run --frozen python case_06/reproduce_audit.py` (`audit_metrics.json`) using unmodified Poore matrices, Table S4 BioC supplement (`2_12967_2023_4582_MOESM2_ESM.xlsx.bioc.json`), UCSC Xena TCGA-LUAD/LUSC survival & `HiSeqV2.gz`, GDC UUID mapping, and Thorsson 2018 CIBERSORT in `data/case_06/` (SHA-256 checksums pinned in `data_manifest.json`; see Figure 3).

### 1. Input Artifacts, Cohort Accounting & Historical Provenance
- **Manuscript:** Zhou et al., *Journal of Translational Medicine* 21:702 (2023), DOI `10.1186/s12967-023-04582-w`, PMCID `PMC10636862` (unretracted).
- **Current public cohort (109 rows):** 109 TCGA NSCLC blood aliquots (32 OS event rows, 77 censored rows) from 98 unique patients (80 LUAD + 18 LUSC; 11 duplicated LUAD patients; 28 unique patient deaths, 70 unique censored patients, 4 deaths counted twice), mapped 100% to UCSC Xena OS via GDC UUID + Poore `filename` TCGA barcode fallback; 97 unique patients matched to TCGA primary tumor `HiSeqV2` and CIBERSORT.
- **Historical benchmark adjudication provenance:** The earlier LUAD-only benchmark adjudication (`verdict.json`, preserved unmodified) linked only the 91 TCGA-LUAD rows via GDC UUIDs (80 unique LUAD patients, 26 OS event rows, 18 LUSC rows unmapped at that time; in-sample C = 0.8865, 5×5 grouped nested CV C = 0.5615, verdict `invalidated`). Adding the Poore `filename` barcode fallback in the current public `reproduce_audit.py` recovers all 109 NSCLC rows (80 LUAD + 18 LUSC) without changing the study verdict.

### 2. Model Specifications
- **Forensic recovery (lines 241–269):** Individual `CoxPHFitter` screens across 1,553 `Likely-Contaminants-Removed` microbial groups (p < 0.05 → 36 candidates), followed by an unpenalized (`penalizer=0.0`) 36-variable joint `CoxPHFitter` (row EPV = 0.888889; unique-event ratio = 0.777778) recovering all 14 Table S4 coefficients, plus IPCW time-dependent ROC AUC at 1y/3y/5y and `maxstat` optimal cutpoint (`minprop=0.1`).
- **Modified permutation stress test (lines 333–358):** 100 patient-level paired `(OS.time, OS)` shuffles (`np.random.seed(42)`), Cox score-test screening capped at ≤36 candidates (20/100 shuffles have <36 eligible, min 18), penalized stage-1 Cox (`start_pen=0.1`), and penalized top-14 refit (`start_pen=0.05`).
- **5×5 Patient-Grouped Nested CV (lines 363–427):** `StratifiedGroupKFold` grouped by `case_uuid` (seeds 100–104; prevents cross-fold patient duplication while repeated aliquots remain in within-fold fitting and pooled scoring), comparing `cv_exact_p05` (`start_pen=1e-4` with fallbacks), `cv_author` (audit ≤36→14 refit with penalties 0.1 and 0.05), `cv_ridge_top50` (`penalizer=5.0, l1_ratio=0.0`), and `cv_leaked_fixed14` (pre-selected 14 variables). Clinical Cox models (`clin_only_c_index`, `cv_author_clin_plus_oof_c`) are fitted on the 109 pooled aliquot rows.

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_06
uv run --frozen python case_06/reproduce_audit.py
uv run --frozen python case_06/make_figures.py
```

### Table 3.1 · Cohort Accounting, Unique-Patient vs. Row Denominators & Provenance

| Cohort / Model Component | Unit & Denominator | Metric Key(s) | Analytical Role |
| --- | --- | --- | --- |
| NSCLC blood aliquot rows | 109 blood aliquots (32 OS event rows, 77 censored rows) | `n_total_blood_aliquots`, `n_mapped_xena_os`, `n_os_events` | Forensic Table S4 recovery, 1,553-group screen, & pooled evaluation |
| Unique patients & duplicated deaths | 98 unique patients (80 LUAD + 18 LUSC; 11 dup); 28 unique deaths, 70 unique censored, 4 deaths duplicated | `n_unique_patients`, `n_duplicated_patients`, `cohort_unique_deaths`, `cohort_unique_censored`, `cohort_duplicated_deaths` | Patient-grouped fold unit & distinct unique-patient death denominator |
| Row-level vs. unique-event EPV | Row EPV: 32/36 = 0.888889, 32/14 = 2.285714; Unique ratios: 28/36 = 0.777778, 28/14 = 2.000000 | `epv_36_genera_stage2_fit`, `epv_14_genera`, `epv_unique_36`, `epv_unique_14` | Quantifies events-per-variable under both row and unique-patient units |
| Duplicate discordance & first-aliquot C | 5/11 dup pairs discordant at maxstat (4/11 median); first-aliquot descriptive C = 0.896835 | `dup_discordant_opt_cutpoint`, `dup_discordant_median_cutpoint`, `insample_unique_patient_c_index` | Intra-patient aliquot consistency & deduplicated in-sample C |
| Matched tumors & raw sparsity | 97 matched unique NSCLC tumors; 6/14 ≥50% raw zeros; 5/14 Plate-Center (1/14 Most-Stringent) | `rna_n_matched_unique_nsclc`, `raw_n_genera_ge_50pct_zero`, `plate_center_retained` | Proxy tumor RNA/CIBERSORT checks & raw Kraken sparsity/filter attrition |

### Table 3.2 · Forensic Recovery, Shuffled Stress Test & Grouped Nested CV Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification / Notes |
| --- | --- | --- | --- |
| 36-variable unpenalized fit & Table S4 match | `exact_36_genus_fit_matched_14_count` / `exact_36_genus_fit_max_coef_diff` | 14 / 0.0 | `maps_exact_reproduction_max_abs_diff` = 1.42 × 10⁻¹⁴; row EPV = 0.888889, unique = 0.777778 |
| In-sample C-index & 1y/3y/5y IPCW AUC | `insample_c_index` / `insample_auc_3y` / `insample_unique_patient_c_index` | 0.877622 / 0.920384 / 0.896835 | 1y = 0.890286, 5y = 0.878221; exploratory `maxstat` log-rank p = 1.94 × 10⁻¹⁶ |
| 1,553-group univariate BH-FDR screen | `univariate_bh_fdr_lt_005` / `univariate_min_bh_fdr` | 0 / 0.668901 | 36 nominal p < 0.05 vs. 77.65 expected under null |
| 100-run modified shuffled stress test | `null_perm_median_c_index` / `null_perm_empirical_p_vs_observed_c` | 0.886354 / 0.603960 | 60/100 ≥ 0.877622 (plus-one 61/101); 95th pct 0.937187; 100/100 `maxstat` p < 0.001 |
| 5×5 Grouped CV (p < 0.05 / ≤36→14 / Ridge) | `cv_exact_p05_c_mean` / `cv_author_c_mean` / `cv_ridge_top50_c_mean` | 0.461638 / 0.472827 / 0.409391 | Aux median log-rank p = 0.487 / 0.456 / 0.487 (not C vs 0.50); fixed-14 = 0.862637 |
| Pooled-row Clinical-only vs. Clinical + OOF MAPS | `clin_only_c_index` / `cv_author_clin_plus_oof_c` | 0.754246 / 0.762837 | OOF median p = 0.438906 (vs. in-sample 0.887612, p = 1.85 × 10⁻⁹) |
| Duplicate discordance, sparsity & filter attrition | `dup_discordant_opt_cutpoint` / `raw_n_genera_ge_50pct_zero` / `plate_center_retained` | 5 (of 11) / 6 (of 14) / 5 (of 14) | Plate-Center binomial p = 1.25 × 10⁻⁴ (82.61% base); Most-Stringent 1/14 |
| Matched NSCLC tumor RNA & CIBERSORT proxy (N = 97) | `rna_degs_fdr_lt_005` / `rna_min_deg_fdr` | 0 / 0.241435 | `CD274` p = 0.222, `CTLA4` p = 0.274, Plasma cells p = 0.566 |

### Figure 3 · Raw-Read Zero Sparsity Across All 14 MAPS Blood Microbial Groups

![Figure 3 · Raw-Read Zero Sparsity Across All 14 MAPS Blood Microbial Groups](./figures/fig3_layer3_raw_sparsity.png)

*Six of 14 MAPS microbial groups (including viral and archaeal labels) are ≥50% exact zeros in raw Kraken counts (Andromedalikevirus 93.6%, Kozakia 90.8%); 5/14 survive Plate-Center filtering and 1/14 survives Most-Stringent.*
