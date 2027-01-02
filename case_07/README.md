# Intratumoral Microbiota-Host Interactions Shape the Variability of Lung Adenocarcinoma and Lung Squamous Cell Carcinoma in Recurrence and Metastasis

**Independent Audit Brief · `CASE_07`** — **Recommendation: Retraction / Major Correction**

*Picking features before splitting lets shuffled labels score 0.86, 34 random numbers mimic 4-year survival scores on fitted patients, and held-out checks fall near chance.*

- **Paper:** Zhou et al., Microbiology Spectrum (2023) · Unretracted
- **DOI:** [10.1128/spectrum.03738-22](https://doi.org/10.1128/spectrum.03738-22)
- **Full Text:** [PMC10269859](https://pmc.ncbi.nlm.nih.gov/articles/PMC10269859/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_07_audit_brief.pdf](./case_07_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_07
uv run python case_07/reproduce_audit.py
uv run python case_07/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Shuffled-label check** | `0.86 on shuffled` | Choosing features before splitting let shuffled labels score 0.86; training-only selection fell to 0.59. |
| **34 random numbers** | `0.82–0.97 → chance` | 34 random numbers scored 0.82–0.97 on fitted patients across 3 outcomes, then 0.44–0.52 held out. |
| **Recurrence microbes** | `0 after correction` | No microbes passed multiple-testing adjustment, and no richness or gene-microbe link was detected. |

> [!CAUTION]
> **What did we find?**
>
> This unretracted lung-cancer study combines tumor genes and microbes from the 2020 dataset into a 34-feature (34 measured input variables) recurrence classifier (a prediction model separating recurring from non-recurring patients) and 4-year survival models. On a **0 to 1 pairwise ranking scale** (**0.50 = chance**, **<0.50** possible reversed ordering, **1.00 = perfect**), code review and Python reconstructions show picking features before splitting lets shuffled labels score **0.86** (vs. **0.59** when selected inside training folds), 34 random numbers score **0.82–0.97** on fitted survival data before falling to **0.44–0.52** held out, and no recurrence microbial difference was detected.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Lung squamous cell carcinoma often returns after surgery. Researchers combined tumor genes with bacterial counts from the retracted 2020 cancer-microbiome dataset to test whether tumor microbes differ when cancer returns, align with human genes, and power a **34-feature signature** (34 measured input variables: 27 genes + 7 microbes) inside a recurrence **classifier** (a prediction model separating patients whose cancer returns from those who stay recurrence-free) and 4-year survival models.

### What was measured and how

We linked **429 of 488** public lung squamous cell tumors to follow-up and gene records (distinct from a **421/422** adenocarcinoma validation check). Using a **1,095-day (3-year) rule**—event by day 1,095 vs. event-free with ≥1,095 days of follow-up (excluding later events and shorter follow-up)—we built two overlapping cohorts: **disease-free (105 unique people: 36 events, 69 non-events)** and **progression-free (182 unique people: 92 events, 90 non-events)**, all eligible for 5,000-read subsampling, and inspected the authors' scripts.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Pairwise ranking (0–1)** | How often a score ranks an event higher than a non-event (**0.50** = chance, **<0.50** = reversed order possible, **1.00** = perfect). Below 0.50 on small data does not prove systematic reversal. |
| **Follow-up & censoring** | Patients are tracked over time. Someone event-free at last checkup is *censored*—known event-free up to that day, not after. |
| **Pre-split selection** | Picking the 'best' 34 variables across all patients *before* holding out test patients, which can make even shuffled labels score high. |
| **34 variables, few events** | Fitting 34 survival variables on only 14–36 events lets even 34 random numbers fit the same patients tightly while failing held out. |
| **Richness & depth** | Number of bacterial groups detected. More total reads turn up more rare taxa, so we also equalized to 5,000 reads per tumor. |

### What our audit found

Code review and Python reconstruction stress tests exposed three weaknesses alongside one baseline pattern that held up:

1. **Pre-split selection lets shuffled labels score 0.86.** The authors' classification script merges pre-existing tables *before* 5-fold CV (without showing a selector). In our Python reconstruction, global selection scored **0.84** on real labels and **0.86** across 20 **shuffled-label** runs in the 105-person cohort (**0.72** / **0.79** in the 182-person cohort). Confining selection to training folds dropped the score to **0.59** (**0.57**), and the **19 available features** scored **0.38** (**0.54**).
2. **34 random numbers mimic 4-year survival on fitted patients.** The authors' survival script fits and scores 34 variables on the same patients. In our Python penalized-Cox reconstruction on the 105-person cohort (25 deaths, 14 cancer-specific deaths, 36 recurrences), **34 random numbers** scored **0.82–0.97** fitted (comparable to 0.89–0.94), then **0.44–0.52** held out; the 19 available features scored **0.38–0.53** held out.
3. **No recurrence microbial difference or gene-microbe link was detected.** Richness did not differ significantly before or after 5,000-read sampling (raw richness tracked depth), no gene-microbe link was detected, and **0 microbes** passed multiple-testing adjustment (none detected, not proof of absence).
4. **One baseline tumor-type difference held up.** Across 985 lung tumors, raw bacterial richness was higher in squamous cell than adenocarcinoma (median 650 vs. 615 genera).

> [!NOTE]
> **What should I take away?**
>
> Our Python reconstruction and stress tests show that pre-split feature selection and 34-variable survival overfitting can generate scores near the paper's headline numbers from shuffled labels and random noise, whereas training-fold selection and held-out survival tests fall near chance. No significant recurrence microbial difference or gene-microbe link was detected.
>
> Our verdict is **Invalidated**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Zhou et al.* (*Microbiology Spectrum*, 2023; PMC10269859; unretracted), which combines TCGA lung squamous cell carcinoma (LUSC) RNA-Seq with Poore et al. (2020) Kraken tumor microbiome tables (N = 110 reported: 41 recurrence/metastasis [RM], 69 non-RM) to report lower RM bacterial richness, significant host–microbe coupling, a 34-feature classifier (34RMSig, 5-fold CV AUROC = 0.81), and 4-year survival AUROCs of 0.89–0.94.

### 1. Clinical and scientific question
Do intratumoral microbes and the proposed 34-feature gene-microbe signature (34RMSig) generalize to predict 3-year recurrence and 4-year survival in LUSC, or do held-out performance and ecological checks fail to support those claims while reconstruction stress tests show how leakage and overparameterization inflate scores?

### 2. What held up
- **Baseline LUSC vs. LUAD richness difference:** Across all 985 TCGA lung primary tumors, raw genus richness is genuinely higher in LUSC than LUAD (median 649.5 vs. 615.0, p = 1.64×10⁻¹⁵).

### 3. What invalidates the headline claim
- **Global pre-selection stress tests score 0.856 on shuffled labels while training-fold selection drops to 0.587:** The authors' deposited classification script merges pre-existing gene and microbe tables prior to 5-fold stratified CV and does not show how those tables were screened. In our Python reconstruction across two overlapping 3-year cohorts—`DFI` (105 unique people: 36 events, 69 non-events) and `PFI` (182 unique people: 92 events, 90 non-events), each defined by event ≤ 1,095 days vs. event-free follow-up ≥ 1,095 days (later events excluded)—global pre-CV selection scores **0.835** (DFI) and **0.716** (PFI) on real labels and **0.856** / **0.786** across **20 shuffled-label permutations** (see Figure 1). Moving selection inside each training fold drops AUROC to **0.587** (DFI) and **0.566** (PFI), while the 19 available 34RMSig features (12 genes + 7 taxa) score **0.375** (DFI; a below-chance point estimate, not proof of systematic reversal) and **0.536** (PFI).
- **34 Gaussian noise variables reach 0.819–0.973 fitted 4-year survival AUROCs before falling to 0.445–0.518 held-out:** The authors' deposited survival script fits a 34-variable Cox model and scores its 4-year survival discrimination in-sample on the same patients (see Layers 2–3 for exact R package calls). In our Python penalized-Cox reconstruction (10 Gaussian matrices per endpoint, custom 4-year KM calculation) on the DFI-defined cohort—OS 104/25 events (EPV 0.74), DSS 98/14 (EPV 0.41), DFI 105/36 (EPV 1.06)—**34 Gaussian noise variables** average fitted 4-year AUROCs of **0.857 (OS)**, **0.973 (DSS)**, and **0.819 (DFI)** (exploratory optimized log-rank p < 10⁻¹⁰) before falling to **0.445 / 0.518 / 0.464** held-out (see Figure 2). Separately, the 19 available 34RMSig features score **0.528 (OS, log-rank p = 0.639)**, **0.406 (DSS)**, and **0.381 (DFI)** held-out.
- **No recurrence richness difference, host–microbe coupling, or FDR-adjusted taxa were detected:** Unrarefied and 5,000-read multinomial-sampled richness showed no significant RM difference across either cohort (p = 0.383–0.831; raw richness tracked sequencing depth, r = 0.375). Mantel coupling (999 permutations) was non-significant across Raw, Voom-SNM, and Clean matrices (p = 0.164–0.587), and **0 discoveries** passed BH-FDR < 0.05 (and 0 in LUAD DFI-3yr, N = 140)—none detected, without proving physical absence.

### 4. Clinical and editorial implications
For clinicians, 34RMSig does not show held-out predictive or prognostic validity in linked TCGA-LUSC data. For editors at *Microbiology Spectrum*, the absence of pre-CV screening code, the stress-test inflation under pre-split selection and 34-variable Cox fitting, and the failure of training-fold, held-out, and ecological checks invalidate the paper's central recurrence and survival claims.

### 5. What evidence would resolve uncertainty
Credible LUSC recurrence signatures require archiving complete raw-to-model code with all feature screening confined inside training folds, regularized low-dimensional survival models evaluated strictly on held-out and external cohorts, and host-depleted microbial quantification.

### Figure 1 · Plain-English Summary: Shuffled Labels Score 0.856 Under Global Pre-Selection

![Figure 1 · Plain-English Summary: Shuffled Labels Score 0.856 Under Global Pre-Selection](./figures/fig1_layer1_plain_english.png)

*In our Python reconstruction on the 105-patient DFI-3yr cohort, picking features across all patients before splitting lets 20 shuffled-label stress runs (hatched) average AUROC 0.856 (vs. real-label global selection 0.835). Restricting selection to training folds drops AUROC to 0.587, and the 19 available published features score 0.375.*

> [!NOTE]
> **Why the Verdict Is 'Invalidated' (With Data-Availability Disclosure)**
>
> In our Python reconstructions, pre-split selection inflates shuffled labels to 0.856 while training-fold selection drops to 0.587 and available 19 features score 0.375; 34 noise variables reach 0.819–0.973 fitted 4-year KM AUROCs before falling to 0.445–0.518 held-out (available 19 features held-out: 0.381–0.528); and no RM richness difference, Mantel coupling, or BH-FDR < 0.05 taxa were detected. *Availability note:* 15 of the 27 published 34RMSig genes (1 miRNA + 14 GENCODE lncRNAs/pseudogenes) are absent from legacy UCSC Xena LUSC HiSeqV2, so our subset check evaluates the 12 available genes plus all 7 taxa.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All checks below are computed offline on linked TCGA-LUSC primary tumors across two alternative, overlapping 3-year endpoint cohorts—`DFI3y` (105 unique people: 36 events, 69 non-events) and `PFI3y` (182 unique people: 92 events, 90 non-events), all eligible for 5,000-read subsampling—defined by event ≤ 1,095 days vs. event-free follow-up ≥ 1,095 days (later events excluded), alongside inspection of `xfchow/gene_microbiota_interaction` (see Figure 2).

### Table 2.1 · Reconstruction Stress Tests, Held-Out Survival & Ecological Checks

| Check | Paper Claim | LUSC DFI3y (N = 105) | LUSC PFI3y (N = 182) | Assessment |
| --- | --- | --- | --- | --- |
| **RF Reconstruction (Global vs. Train-Fold)** | 5-fold CV AUC = 0.81 (`34RMSig`) | Global **0.835**; Train-fold **0.587**; Pub19 **0.375** | Global **0.716**; Train-fold **0.566**; Pub19 **0.536** | Drops sharply inside training folds |
| **Shuffled-Label Global Stress (20x)** | Signal above chance | 20-perm shuffled: **AUROC = 0.856** | 20-perm shuffled: **AUROC = 0.786** | Global pre-selection inflates noise |
| **34-Noise Penalized Cox OS (4y KM)** | OS 4y AUC = 0.913, P < 0.001 | Fitted **0.857** (expl. p = 6.8×10⁻¹³); Held-out **0.445** | Fitted **0.713** (expl. p = 3.7×10⁻⁸); Held-out **0.445** | EPV 0.74 (DFI3y) / 2.41 (PFI3y) |
| **34-Noise Cox DSS / DFI (4y KM)** | DSS 0.944, DFI 0.894 | DSS **0.973 → 0.518**; DFI **0.819 → 0.464** | DSS **0.778 → 0.504**; DFI **0.822 → 0.470** | Noise fits high, held-out near 0.50 |
| **Pub19 Penalized Cox Held-Out (4y KM)** | Strong survival stratification | OS **0.528** (p = 0.639); DSS **0.406**; DFI **0.381** | OS **0.519** (p = 0.821); DSS **0.537**; DFI **0.366** | No held-out survival signal detected |
| **RM vs. non-RM Richness & Taxa** | Lower RM richness; diff. taxa | Unrare 0.504; 5k-draw **0.826**; **0 FDR** | Unrare 0.831; 5k-draw **0.383**; **0 FDR** | None detected; tracks depth (r = 0.375) |
| **Host–Microbe Mantel (999 perms)** | Procrustes P = 0.004 | Raw 0.046 (0.231); Voom **0.015** (0.413); Clean **−0.012** (0.587) | Raw 0.046 (0.164); Voom **0.011** (0.392); Clean **−0.010** (0.563) | None detected across 3 matrices |
| **Overall LUAD vs. LUSC Richness** | LUSC richness > LUAD | All N = 985 PT: LUSC 649.5 vs. LUAD 615.0 | **p = 1.64 × 10⁻¹⁵** (reproduces) | Baseline subtype difference holds |

### 1. Cohort Linkage & Author Code vs. Audit Reconstruction
- **Linkage & 1,095-day selection:** Combining Poore `filename` TCGA barcodes with a clinical-signature TSS matcher links **429 of 488** LUSC primary tumors to UCSC Xena `LUSC_HiSeqV2` and survival (distinct from the separate **421/422 = 99.76%** LUAD validation check against GDC UUIDs). Applying the 1,095-day rule (event ≤ 1,095d vs. event-free ≥ 1,095d; excluding later events and shorter-follow-up censored cases) produces two overlapping endpoint cohorts: `DFI3y` (105 unique people: 36 RM, 69 non-RM) and `PFI3y` (182 unique people: 92 RM, 90 non-RM), all eligible for 5,000-read subsampling.
- **Deposited scripts vs. reconstruction:** Static inspection of `xfchow/gene_microbiota_interaction` shows `RM_classification.py` merges pre-existing `LUSC_fpkm.csv` and `LUSC_microbe.csv` before 5-fold `StratifiedKFold`, without demonstrating execution of any feature selector. `Survival_analysis.R` runs R `coxph` → `cox.zph` → `survivalROC(method='KM')` in-sample with an in-sample Youden cutpoint. Separately, *Shewanella* and *Shewanellaceae* are perfectly collinear (Spearman r = 1.000). Because the authors' full upstream preprocessing is unarchived, our Python classifiers and survival models are reconstructions and stress tests rather than definitive proof of a single causal mechanism behind the paper's numbers.

### 2. Classification Reconstruction & Penalized Cox Survival Stress Tests
- **Classification:** Our Python reconstruction applies a global variance filter (`var > 1e-6` genes, `var > 0` microbes), then compares global vs. training-fold top-27 gene + top-7 microbe Welch-t ranking before 5-fold Random Forest CV. Global selection yields **0.835** (`DFI3y`) and **0.716** (`PFI3y`) on real labels, while **20 shuffled-label permutations** average **0.856** and **0.786**. Restricting ranking to each training fold drops AUROC to **0.587** (`DFI3y`) and **0.566** (`PFI3y`), and the 19 available `34RMSig` features (12 genes + 7 taxa) score **0.375** (below-chance point estimate, not proof of systematic reversal) and **0.536** (see Figure 2A).
- **Survival:** Unlike R `Survival_analysis.R`, our audit uses a Python penalized Cox reconstruction (`CoxPHFitter(penalizer=1e-3)`), 10 Gaussian noise matrices per endpoint, and a custom 4-year KM calculation (`predict_time = 1460` days). On `DFI3y` (OS 104/25 events, DSS 98/14, DFI 105/36), 34 Gaussian noise variables average **0.857 (OS)**, **0.973 (DSS)**, and **0.819 (DFI)** fitted (exploratory optimized log-rank p < 10⁻¹⁰) before falling to **0.445 / 0.518 / 0.464** held-out. Separately, `pub19` held-out scores are **0.528 (OS, p = 0.639)**, **0.406 (DSS)**, and **0.381 (DFI)** (see Figure 2B). On the full `PFI3y` set (different event counts: OS 181/82, DSS 157/51, DFI 105/36), noise fitted scores are 0.713 / 0.778 / 0.822 vs. held-out 0.445 / 0.504 / 0.470, and `pub19` held-out OS is **0.519** (p = 0.821).

### 3. Ecological Comparisons & Scope Boundaries
- **No significant RM microbial signal detected:** Neither unrarefied richness nor 5,000-read multinomial sampling with replacement differed significantly between RM and non-RM (p = 0.383–0.831; raw richness tracked sequencing depth, r = 0.375, p = 9.54×10⁻¹⁸). Across 999-permutation Mantel tests on Raw, Voom-SNM, and Clean matrices (p = 0.164–0.587) and BH-FDR multiple-testing adjustment across 1,411–1,795 taxa (0 discoveries), no significant associations were detected (none detected does not prove physical absence).
- **Scope boundary:** Legacy UCSC Xena `LUSC_HiSeqV2` omits 15 non-coding/miRNA entries from the paper's 27-gene list (12 available genes + 7 taxa form `pub19`), so `pub19` tests that available 19-feature subset whereas the 34-noise Cox model tests 34-variable dimensionality.

### Figure 2 · Feature-Selection Audit (DFI/PFI) & Penalized Cox 4-Year Survival (DFI-3yr)

![Figure 2 · Feature-Selection Audit (DFI/PFI) & Penalized Cox 4-Year Survival (DFI-3yr)](./figures/fig2_layer2_preselection_and_cox_overfit.png)

*Left: Global pre-selection inflates 20 shuffled-label runs (hatched) to 0.856 (DFI-3yr) and 0.786 (PFI-3yr), whereas training-fold selection drops to 0.587 / 0.566 and available Pub-19 scores 0.375 / 0.536. Right: On DFI-3yr (OS 104/25, DSS 98/14, DFI 105/36), 34 Gaussian noise variables average 0.86 / 0.97 / 0.82 fitted but 0.44 / 0.52 / 0.46 held-out; separately, available Pub-19 held-out scores are 0.53 / 0.41 / 0.38.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All 124 computed metrics below are deterministically reproduced offline by `uv run --frozen python case_07/reproduce_audit.py` (`audit_metrics.json`) using unmodified Poore Kraken matrices, UCSC Xena `LUSC_HiSeqV2` / `LUSC_survival.txt`, and `xfchow/gene_microbiota_interaction` in `data/case_07/` (SHA-256 checksums pinned in `data_manifest.json`).

### 1. Input Artifacts & Cohort Accounting
- **Manuscript:** Zhou et al., *Microbiology Spectrum* 11(3):e03738-22 (2023), DOI `10.1128/spectrum.03738-22`, PMCID `PMC10269859` (unretracted).
- **Cohort linkage & selection rule:** 429/488 TCGA-LUSC primary tumors linked via filename barcodes + clinical-signature TSS map (distinct from the 421/422 = 99.76% LUAD validation against GDC UUIDs). Endpoint selection requires event ≤ 1,095 days or event-free follow-up ≥ 1,095 days (later events and shorter-follow-up censored cases excluded), yielding the current overlapping cohorts `DFI3y` (N = 105: 36 RM, 69 non-RM) and `PFI3y` (N = 182: 92 RM, 90 non-RM), all eligible for 5,000-read subsampling (distinct from historical benchmark cohorts of N = 82 and N = 154; all metrics here use the current 105 / 182 cohorts); N = 985 total LUAD+LUSC primary tumors; LUAD `DFI3y` N = 140.
- **`pub19` vs. `noise34` models:** `pub19` uses the 12 available `34RMSig` genes (10 HGNC + hg19 aliases `TMEM146`=`CATSPERD`, `C17orf108`=`LINC00675`) plus all 7/7 published microbial taxa (19 features total). Separately, `noise34` draws 10 independent 34-column N(0,1) matrices (`seed=2024`) per endpoint to stress-test 34-variable dimensionality.

### 2. Model Specifications
- **RF classification reconstruction:** Global variance filter (`var > 1e-6` genes, `var > 0` microbes), followed by `RandomForestClassifier(n_estimators=100, random_state=18)` (80 trees for 20-perm shuffled-label stress, `seed=123`) under 5-fold `StratifiedKFold(shuffle=True, random_state=44)`, comparing global vs. training-fold top-27 gene + top-7 microbe selection and fixed `pub19` (distinct from deposited `RM_classification.py`, which merges pre-existing CSVs without showing a selector).
- **Penalized Cox survival reconstruction:** Python `CoxPHFitter(penalizer=1e-3)` with in-fold standardization (distinct from R `Survival_analysis.R`'s `coxph` + `cox.zph` + `survivalROC`), evaluated via custom 4-year KM ROC (`_survival_roc_km`, `predict_time=1460.0`) both fitted and 5-fold held-out (OOF) for `pub19` and 10× `noise34` across OS, DSS, and DFI. Optimized Youden-cutpoint log-rank p-values are exploratory.
- **Ecological checks:** Unrarefied & 5,000-read multinomial sampling with replacement (`seed=42`) Mann-Whitney U richness, 999-permutation Spearman Mantel tests (`seed=42`) on Raw/Voom/Clean matrices, and BH-FDR across 1,411–1,795 taxa.

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_07
uv run --frozen python case_07/reproduce_audit.py
uv run --frozen python case_07/make_figures.py
```

### Table 3.1 · Cohort Linkage, Endpoint Denominators & Model Provenance

| Cohort / Model Component | Unit & Denominator | Metric Key(s) | Analytical Role |
| --- | --- | --- | --- |
| LUSC 3-year disease-free (`DFI3y`) | 105 unique people (36 events ≤1,095d, 69 event-free ≥1,095d; all ≥5k reads) | `dfi3y_n`, `dfi3y_n_rm`, `dfi3y_n_non_rm` | Primary recurrence reconstruction, richness, & Mantel checks |
| LUSC 3-year progression-free (`PFI3y`) | 182 unique people (92 events ≤1,095d, 90 event-free ≥1,095d; all ≥5k reads) | `pfi3y_n`, `pfi3y_n_rm`, `pfi3y_n_non_rm` | Alternative overlapping progression-endpoint cohort |
| Penalized Cox survival (`DFI3y` vs. `PFI3y`) | DFI3y: OS 104/25, DSS 98/14, DFI 105/36; PFI3y: OS 181/82, DSS 157/51, DFI 105/36 | `dfi3y_cox_os_n`, `dfi3y_cox_os_events`, `pfi3y_cox_os_events`, `pfi3y_cox_dss_events` | Separate scoring denominators for `pub19` (19 feats) vs. `noise34` (34 feats) |
| Available `34RMSig` subset (`pub19`) | 12 available genes (10 HGNC + 2 hg19 aliases) + 7/7 published microbial taxa | `available_published_34rmsig_genes`, `available_published_34rmsig_taxa` | Fixed-19 5-fold CV & held-out Cox benchmark on Xena `LUSC_HiSeqV2` |
| Author GitHub static code audit | `RM_classification.py` (pre-merged CSVs) + `Survival_analysis.R` (R `coxph`+`survivalROC`) | `code_rm_clf_loads_prefiltered_before_cv`, `code_survival_r_uses_insample_coxph_survivalroc` | Distinguishes deposited scripts from Python audit reconstructions |

### Table 3.2 · LUSC DFI3y (N = 105) & PFI3y (N = 182) Exact Metrics (`audit_metrics.json`)

| Analysis | Metric Key (DFI3y / PFI3y) | DFI3y Value | PFI3y Value |
| --- | --- | --- | --- |
| RF global pre-selection AUC | `dfi3y_ml_leaky_global_preselect_auc` / `pfi3y_ml_leaky_global_preselect_auc` | 0.835263 | 0.716455 |
| RF 20-perm shuffled-label stress AUC | `dfi3y_ml_random_label_20perm_leaky_auc` / `pfi3y_ml_random_label_20perm_leaky_auc` | 0.855888 | 0.785629 |
| RF training-fold selection 5-fold AUC | `dfi3y_ml_strict_nested_5fold_auc` / `pfi3y_ml_strict_nested_5fold_auc` | 0.586970 | 0.566049 |
| RF available `pub19` 5-fold CV AUC | `dfi3y_ml_available_pub19_5fold_auc` / `pfi3y_ml_available_pub19_5fold_auc` | 0.375491 | 0.536062 |
| 34-noise OS 4y KM AUC (fitted → held-out) | `dfi3y_cox_os_noise34_insample_4yr_km_auc` → `dfi3y_cox_os_noise34_oof_4yr_km_auc` / `pfi3y_cox_os_noise34_insample_4yr_km_auc` → `pfi3y_cox_os_noise34_oof_4yr_km_auc` | 0.857492 → 0.444934 | 0.713036 → 0.445331 |
| 34-noise DSS / DFI 4y KM (fitted → held-out) | `dfi3y_cox_dss_noise34_insample_4yr_km_auc` → `dfi3y_cox_dss_noise34_oof_4yr_km_auc`; `dfi3y_cox_dfi_noise34_insample_4yr_km_auc` → `dfi3y_cox_dfi_noise34_oof_4yr_km_auc` | DSS 0.972670 → 0.517935; DFI 0.819143 → 0.464452 | DSS 0.778196 → 0.504252; DFI 0.821899 → 0.470273 |
| `pub19` OS / DSS / DFI 4y KM (held-out) | `dfi3y_cox_os_pub19_oof_4yr_km_auc` / `dfi3y_cox_dss_pub19_oof_4yr_km_auc` / `dfi3y_cox_dfi_pub19_oof_4yr_km_auc` | 0.527758 / 0.406031 / 0.380837 | 0.519155 / 0.537025 / 0.366064 |
| Host–microbe Mantel r (Raw / Voom / Clean) | `dfi3y_mantel_raw_r` / `dfi3y_mantel_voom_r` / `dfi3y_mantel_clean_r` (PFI3y: `pfi3y_mantel_raw_r` / `pfi3y_mantel_voom_r` / `pfi3y_mantel_clean_r`) | 0.046 / 0.015 / −0.012 | 0.046 / 0.011 / −0.010 |
| BH-FDR < 0.05 discoveries (Raw / Voom / Clean) | `dfi3y_taxa_bh_fdr_lt_005_raw` / `dfi3y_taxa_bh_fdr_lt_005_voom` / `dfi3y_taxa_bh_fdr_lt_005_clean` (PFI3y: `pfi3y_taxa_bh_fdr_lt_005_raw` / `pfi3y_taxa_bh_fdr_lt_005_voom` / `pfi3y_taxa_bh_fdr_lt_005_clean`) | 0 / 0 / 0 | 0 / 0 / 0 |
