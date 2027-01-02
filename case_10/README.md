# A Faecal Microbiota Signature with High Specificity for Pancreatic Cancer

**Independent Audit Brief · `CASE_10`** — **Verdict: Fragile / Substantially Overstated**

*Two stool models trade off ranking strength against false alarms, and both drop sharply when patients with jaundice are excluded.*

- **Paper:** Kartal et al., Gut (2022)
- **DOI:** [10.1136/gutjnl-2021-324755](https://doi.org/10.1136/gutjnl-2021-324755)
- **Full Text:** [PMC9185815](https://pmc.ncbi.nlm.nih.gov/articles/PMC9185815/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_10_audit_brief.pdf](./case_10_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_10
uv run python case_10/reproduce_audit.py
uv run python case_10/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Model 1 vs. Model 2** | `Better ranking (M1)` | Model 1 ranked higher (0.836 Spain; 0.784 Germany) but flagged 497 of 3,703 external non-cancer controls (13.42%). |
| **Model 2 external flags** | `25 of 3,703` | Model 2 cut external flags to 0.68% (deposited summary), with lower ranking (0.711 Spain; 0.708 Germany). |
| **Early non-jaundiced** | `7 early cases` | Without jaundice, saved scores fell to 0.711/0.566; early-stage estimates (0.637/0.446) rest on 7 cases and 48 controls. |

> [!WARNING]
> **What did we find?**
>
> This pancreatic-cancer stool study built two models with a sharp trade-off: Model 1 ranked higher (0.836 Spain, 0.784 Germany) but flagged 13.42% of 3,703 external controls, whereas Model 2 flagged only 0.68% but ranked lower (0.711/0.708). Neither model delivers both headline numbers, both drop sharply without jaundice, and neither adds clear benefit over the continuous standard blood test under the tested rule.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the subgroup checks, cross-validation rebuild, and blood-marker tests.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine cohort provenance, exact metrics, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Pancreatic cancer is often caught late. These researchers collected **stool samples** from patients in Spain and Germany to test whether gut bacteria could help detect pancreatic cancer—and whether adding a stool score improves on the standard pancreatic-cancer blood test (called **CA19-9**, a protein measured in blood).

### What was measured and how

The authors shared their bacterial tables, saved computer models, and analysis scripts covering:

- A **Spanish discovery group of 107 people** (57 with pancreatic cancer, 50 controls without cancer).
- A **German validation group of 76 people** (44 with pancreatic cancer, 32 controls).
- **25 external studies** (summarized in the authors' deposited table covering **3,703 controls** and **382 type-2 diabetes patients**) to check how often each stool model wrongly flags people without pancreatic cancer.

Crucially, the authors built **two distinct models** with opposite strengths: **Model 1** (unconstrained, using all informative gut bacteria) and **Model 2** (restricted to bacteria enriched in pancreatic cancer to reduce false alarms).

### Key concepts and numbers, explained

Four everyday concepts explain both what held up and what remains clinically limited:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Ranking score (0 to 1)** | How reliably a test scores cancer cases higher than non-cancer controls in pairwise comparisons. **0.50** is chance, **1.00** is perfect, and values **below 0.50** can occur—especially in tiny subgroups—without proving reversed performance. |
| **Model 1 vs. Model 2 trade-off** | Model 1 ranks cases and controls better but flags many external controls (13.42%). Model 2 flags far fewer external controls (0.68%) but ranks considerably lower. No single model achieves both. |
| **Obstructive jaundice** | Yellowing of the skin caused by a tumor blocking the bile duct. Blocked bile strongly alters gut bacteria, so scores are much higher in jaundiced patients than in non-jaundiced patients. |
| **Cutoff vs. continuous blood test** | Turning the standard CA19-9 blood test into a simple yes/no cutoff discards information. Comparing against the full continuous blood level is a fairer check of whether the stool test adds value. |

### What our audit found

Auditing the saved models and an independent fold-local Python rebuild showed a **reproducible gut-microbiome signal** with four clinical limits:

1. **Model 1 and Model 2 trade off ranking against false alarms.** Saved **Model 1** scored **0.836** in Spain (**0.784** German fresh-fit) but flagged **497 of 3,703 external controls (13.42%)**. **Model 2** flagged **25 of 3,703 controls (0.68%**, deposited summary) but scored **0.711** in Spain and **0.708** in Germany. Fold-local repeated 10-fold CV matched Spain closely (**0.820–0.839** Model 1; **0.738** Model 2), though matching a rebuild does not prove the original pipeline was free of leakage.
2. **Discrimination dropped sharply without jaundice.** Scores were much higher in jaundiced cancer patients. **Saved Spanish models** fell from **0.836 / 0.711** overall to **0.711 / 0.566** in **73 non-jaundiced people** (25 cancer, 48 controls), and to **0.637 / 0.446** in **7 early non-jaundiced cases vs. 48 controls** (too few cases to infer reversed performance). **Reconstructed models** scored **0.906 / 0.831** (jaundiced vs. non-jaundiced controls), **0.696 / 0.598** (non-jaundiced), and **0.664 / 0.476** (early non-jaundiced).
3. **No clear gain over continuous CA19-9 under the tested rule.** Among **77 Spanish complete cases** (44 cancer, 33 controls), adding raw stool scores to a binary cutoff helped (0.883 to 0.967), but summing standardized scores with continuous CA19-9 (**0.908** alone) showed no clear gain. Separately, German CA19-9 was missing in **24/32 controls (75.0%)** vs. **1/44 cancer cases (2.3%)**.
4. **Moderate cross-hospital sensitivity.** Testing on one held-out Spanish hospital lowered one variant to **0.611**, though a smoother penalty stabilized it at **0.770**.

> [!NOTE]
> **What should I take away?**
>
> This pancreatic-cancer stool study shows a reproducible gut-microbiome signal across Spain and Germany, with a sharp trade-off between Model 1 (higher ranking, 13.42% external flags) and Model 2 (0.68% external flags, lower ranking).
>
> Our verdict is **Fragile**—not Invalidated—because neither model delivers both headline numbers, both drop substantially when jaundiced patients are excluded, early-stage estimates rest on just 7 cases, and no clear incremental gain over continuous CA19-9 was seen under the tested combination rule.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Kartal et al.* (*Gut*, 2022; PMC9185815), which prospectively evaluates faecal shotgun metagenomic classifiers for pancreatic ductal adenocarcinoma (PDAC) in Spanish (N = 107) and German (N = 76) cohorts plus a deposited 25-study external specificity summary (3,703 controls; 382 type-2 diabetes patients).

### 1. Clinical and scientific question
Can a faecal metagenomic classifier reliably detect pancreatic cancer—particularly early-stage, non-jaundiced disease—without high false-positive rates, and does it provide incremental diagnostic value over continuous serum CA19-9?

### 2. What held up (keeping Model 1 and Model 2 distinct)
- **Reproducible Spanish discovery and external specificity trade-off:** Extracting the authors' saved ensembles reproduces the Spanish discovery AUROCs for **Model 1 (0.836)** and **Model 2 (0.711)**. Independent Python reconstruction using repeated stratified 10-fold cross-validation (10 repeats, fixed settings, fold-local preprocessing) produces comparable scores (**0.820–0.839** Model 1; **0.738** Model 2)—noting that agreement with a fold-local rebuild does not certify the original pipeline free of leakage. In the deposited 25-study external summary (3,703 controls), **Model 1** flags **497/3,703 (13.42%)** controls (27.49% in T2D), whereas **Model 2** flags **25/3,703 (0.68%)** controls (0.79% in T2D). Neither model achieves both 0.836 ranking and 0.68% external flagging.
- **Independent German transfer and adjusted association:** Fresh-fit Python transfer to the German cohort (N = 76: 44 cancer, 32 controls) reaches AUROC **0.784** (Model 1) and **0.708** (Model 2; see Figure 1). In multivariable logistic regression adjusting for jaundice, diabetes, age, sex, and hospital (N = 106), Model 1 remains independently associated with PDAC (OR = **3.43**, p = 6.6 × 10⁻⁴; Model 2 OR = 1.76, p = 0.048).

### 3. What weakens the headline clinical claim
- **Sharp performance drop without jaundice (saved vs. reconstructed kept separate):** Within PDAC cases, scores are markedly higher in jaundiced than non-jaundiced patients (Mann–Whitney p = 7.5 × 10⁻⁶ M1; 1.7 × 10⁻⁴ M2; jaundice OR = 19.3–22.5 in adjusted models). In the **saved Spanish ensembles**, AUROC drops from **0.836 / 0.711** overall to **0.711 / 0.566** in non-jaundiced subjects (N = 73: 25 cases, 48 controls), and to **0.637 / 0.446** in early-stage (T1–T2) non-jaundiced disease (**7 cases, 48 controls**). With only 7 cases, the 0.446 estimate has wide uncertainty and does not establish reversed performance. In the **reconstructed models**, jaundiced cases vs. non-jaundiced controls score **0.906 / 0.831**, dropping to **0.696 / 0.598** in non-jaundiced subjects and **0.664 / 0.476** in early non-jaundiced subjects.
- **No clear incremental gain over continuous CA19-9 under tested combination rule:** Among the **77 Spanish complete cases** (44 cancer, 33 controls), adding raw stool scores to a binary CA19-9 indicator (>37 U/mL; alone 0.883) improves AUROC (0.967, DeLong p = 0.0014). By contrast, summing standardized stool scores with continuous log-transformed CA19-9 (alone **0.908**) yields no statistically clear gain for saved Model 1 (0.957, DeLong p = **0.170**) or Model 2 (0.895, p = **0.760**). Separately, in the German cohort, CA19-9 is missing in **24/32 controls (75.0%)** versus **1/44 cancer cases (2.3%)** (Fisher p = 5.95 × 10⁻¹²).
- **Cross-hospital sensitivity:** Leave-one-hospital-out transfer to Spanish Center 8 (N = 64) lowers LASSO to **0.611**, whereas Ridge regression stabilizes at **0.770**.

### 4. Clinical and editorial implications
For clinicians, this study demonstrates a reproducible faecal microbiome signal in PDAC, but **not yet an established asymptomatic early-stage screening test** because of the Model 1 vs. Model 2 trade-off, lower non-jaundiced performance, very small early-stage counts (n = 7), and lack of clear incremental benefit over continuous CA19-9 under the tested combination rule. For editors, claims should separate Model 1 and Model 2 metrics cleanly and report non-jaundiced and continuous-CA19-9 benchmarks.

### 5. What evidence would resolve uncertainty
A prospective screening cohort powered specifically for **non-jaundiced early-stage (T1–T2) PDAC** with complete continuous CA19-9 measurements in both cases and controls—and prespecified combination rules—would clarify incremental clinical utility.

### Figure 1 · Reconstructed Stool-Model Ranking Across Jaundice Subgroups

![Figure 1 · Reconstructed Stool-Model Ranking Across Jaundice Subgroups](./figures/fig1_layer1_plain_english.png)

*Bars show the fold-local Python repeated 10×10 CV reconstruction (Model 1 solid teal, Model 2 hatched red; fixed settings) and fresh-fit German transfer (n=76). Jaundiced PDAC vs. non-jaundiced controls scores 0.906/0.831 vs. 0.696/0.598 in non-jaundiced subjects (n=73) and 0.664/0.476 in early non-jaundiced subjects (7 cases, 48 controls). Separately, saved Spanish SIAMCAT ensembles score 0.836/0.711 overall, 0.711/0.566 non-jaundiced, and 0.637/0.446 early non-jaundiced.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> We assign **Fragile** (not Invalidated). The faecal microbiome signal replicates across Spain and Germany (Model 1: 0.836 Spain, 0.784 Germany, 13.42% external flags; Model 2: 0.711 Spain, 0.708 Germany, 0.68% external flags). Fragility reflects the clinical limits: neither model achieves both headline metrics, discrimination drops sharply without jaundice (saved 0.711/0.566; early non-jaundiced 0.637/0.446 on 7 cases), and adding either model to continuous CA19-9 showed no clear incremental gain under the tested combination rule.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All checks below are computed offline from `psecekartal/PDAC`—extracting the authors' saved S4 SIAMCAT `@pred_matrix` ensembles alongside an independent fold-local Python repeated stratified 10-fold CV reconstruction (10 repeats, fixed hyperparameters, no inner tuning loop), jaundice stratification, binary vs. continuous CA19-9 DeLong tests, German transfer, and external 25-study specificity (see Figure 2).

### Table 2.1 · Saved SIAMCAT Ensembles, Reconstructed 10×10 CV, Subgroups & CA19-9 Checks

| Check / Subgroup | Cohort (N) | Model 1 (Unconstrained) | Model 2 (Enrichment-Constrained) | Assessment |
| --- | --- | --- | --- | --- |
| **Saved SIAMCAT Ensembles** | Spanish ES (N = 107) | **0.8361** (sens@≥90% spec 61.4%) | **0.7105** (sens@≥90% spec 22.8%) | Matches paper (0.84 / 0.71) |
| **Fold-Local Repeated 10×10 CV** | Spanish ES (N = 107; fixed settings) | **0.8200** (C = 0.1) / **0.8393** (C = 0.25) | **0.7379** (top-50: **0.7425**) | Matches global preproc (0.8200) |
| **Deposited External 25-Study FPR** | Controls 3,703 / T2D 382 | CTR 497/3,703 (**13.42%**) · T2D 27.49% | CTR 25/3,703 (**0.68%**) · T2D **0.79%** | Sharp M1 vs. M2 trade-off |
| **Saved vs. Reconstructed Non-Jaundiced** | ES non-jaundiced (N = 73: 25 PC, 48 CTR) | Saved **0.7108** · Reconst. **0.6958** | Saved **0.5658** · Reconst. **0.5975** | Substantial drop without jaundice |
| **Early T1–T2 Non-Jaundiced** | ES early non-jaundiced (7 PC, 48 CTR) | Saved **0.6369** · Reconst. **0.6637** | Saved **0.4464** · Reconst. **0.4762** | Very small n = 7; high uncertainty |
| **Adjusted Multivariable Logit** | ES (N = 106, +jaundice/diab/age/sex/hosp) | Score **OR = 3.43** (p = 6.6 × 10⁻⁴) | Score **OR = 1.76** (p = 0.0482) | Jaundice OR = 19.3–22.5 |
| **Continuous log1p(CA19-9) Rule** | ES complete cases (N = 77: 44 PC, 33 CTR; alone 0.9081) | SIAMCAT 0.9573 (**p = 0.170**); L1 0.9545 (p = 0.169) | SIAMCAT 0.8953 (**p = 0.760**); L1 0.9050 (p = 0.938) | No clear gain under tested rule |
| **DE Transfer, Missingness & LOHO** | DE (44 PC, 32 CTR); ES Center 8 (N = 64) | Fresh-fit DE **0.7841**; LOHO C8 **0.6111** | Fresh-fit DE **0.7081**; DE CA19 miss **24/32 CTR vs. 1/44 PC** | Fisher p = 5.95 × 10⁻¹² |

### 1. Saved Ensembles, Fold-Local Repeated 10×10 CV & External Specificity
- **Question answered:** Do the saved Spanish discovery AUROCs match a clean fold-local reconstruction, and how do Model 1 and Model 2 trade off ranking against external false alarms?
- **What we found:** Loading the saved S4 SIAMCAT `@pred_matrix` ensembles (`pc.st.naive.Rdata` and `pc.st.constrain.enricht.Rdata`) gives AUROC **0.8361** (Model 1) and **0.7105** (Model 2). Rebuilding from scratch with fold-local abundance filtering (`max > 0.001`), `log10(x + 1e-5)` row-centering, and **repeated stratified 10-fold CV (10 repeats, fixed settings, no inner tuning loop)** gives **0.8200** (L1, C = 0.1), **0.8393** (L1, C = 0.25), **0.8140** (Ridge, C = 0.05), and **0.7379** (Model 2)—matching global preprocessing (**0.8200**). *(Qualification: agreement with a fold-local rebuild shows preprocessing leakage is not required to match the score, but does not certify the original pipeline free of leakage.)* From the deposited external summary (`2021-10-29.ext.val.0.90.spec.tsv`), Model 1 flags **497/3,703 controls (13.42%)** and 27.49% of 382 T2D patients, whereas Model 2 flags **25/3,703 controls (0.68%)** and 0.79% of T2D patients.

### 2. Jaundice Stratification (Saved vs. Reconstructed Kept Separate) & Multivariable Adjustment
- **Subgroup comparison:** Within PDAC cases, jaundiced patients have significantly higher microbiome scores (Mann–Whitney p = 7.51 × 10⁻⁶ M1; 1.73 × 10⁻⁴ M2). Keeping saved and reconstructed evaluations strictly separate:

- **Saved Spanish SIAMCAT ensembles:** Full cohort (N = 107) **0.8361 / 0.7105** → non-jaundiced (N = 73: 25 PDAC, 48 controls) **0.7108 / 0.5658** → early-stage T1–T2 non-jaundiced (7 PDAC, 48 controls) **0.6369 / 0.4464**.

- **Reconstructed Python repeated 10×10 CV:** Jaundiced PDAC vs. non-jaundiced controls **0.9056 / 0.8314** → non-jaundiced (N = 73) **0.6958 / 0.5975** → early T1–T2 non-jaundiced (7 PDAC, 48 controls) **0.6637 / 0.4762**.
- **Qualification:** Because early non-jaundiced estimates rest on only **7 cases**, values below 0.50 (0.4464 / 0.4762) carry wide uncertainty and do not demonstrate reversed performance; likewise, stratified drops do not quantify a causal share attributable to jaundice. Adjusting for `jaundice_imp`, `diabetes`, `age`, `gender`, and `center == 8` (N = 106) shows jaundice has the largest odds ratio (OR = 19.32–22.53), while Model 1 retains independent association (OR = 3.43, p = 6.6 × 10⁻⁴; Model 2 OR = 1.76, p = 0.048).

### 3. Binary vs. Continuous CA19-9 Combination Rules & German Validation
- **DeLong comparison (N = 77 complete Spanish cases: 44 PDAC, 33 controls):** Adding raw stool scores to a binary CA19-9 indicator (>37 U/mL, AUROC **0.8826**) significantly raises AUROC for M1 (0.9669, p = 0.0014) and M2 (0.9394, p = 0.0364). Summing standardized stool scores with continuous `log1p(CA19-9)` (alone **0.9081**) shows no statistically clear incremental gain under this combination rule for saved SIAMCAT M1 (0.9573, DeLong p = **0.1702**) or M2 (0.8953, p = **0.7603**), or for reconstructed L1 M1 (0.9545, p = 0.1691) and M2 (0.9050, p = 0.9378; see Figure 2).
- **German transfer, separate missingness & LOHO:** Fresh-fit Python L1 transfer to Germany (N = 76: 44 PDAC, 32 controls) achieves **0.7841** (M1) and **0.7081** (M2). Separately from the Spanish CA19-9 analysis, German CA19-9 is missing in **24/32 controls (75.0%)** vs. **1/44 PDAC cases (2.3%)** (Fisher p = 5.95 × 10⁻¹²). Leave-one-hospital-out in Spain yields Center 2 LASSO 0.766 / Ridge 0.812 and Center 8 LASSO 0.611 / Ridge 0.770.

### Figure 2 · Reconstructed Subgroup Stratification and CA19-9 Combination Rules

![Figure 2 · Reconstructed Subgroup Stratification and CA19-9 Combination Rules](./figures/fig2_layer2_jaundice_and_ca19.png)

*Left (0–1 scale): Reconstructed Model 1 (solid) and Model 2 (hatched) AUROCs across subgroups. Right (restricted y-axis 0.72–1.00; full scale 0–1; 77 complete Spanish cases: 44 cancer, 33 controls): Adding raw scores to a binary CA19-9 indicator is significant (p=0.0014), whereas summing standardized scores with continuous log1p(CA19-9) shows no clear incremental gain (p=0.169 M1, p=0.938 M2).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All 81 computed metrics below are deterministically reproduced offline by `uv run --frozen python case_10/reproduce_audit.py` (`audit_metrics.json`) using pure-Python `rdata` directly on `psecekartal/PDAC` in `data/case_10/` (SHA-256 checksums pinned in `data_manifest.json`).

### 1. Input Artifacts & Provenance
- **Manuscript:** Kartal et al., *Gut* 71, 1359–1372 (2022), DOI `10.1136/gutjnl-2021-324755`, PMCID `PMC9185815`.
- **Deposited repository:** `psecekartal/PDAC` (saved S4 SIAMCAT objects `pc.st.naive.Rdata`, `pc.st.constrain.enricht.Rdata`, metadata tables, and external specificity summary `2021-10-29.ext.val.0.90.spec.tsv`).

### 2. Model Specifications
- **Saved SIAMCAT ensembles:** Direct pure-Python extraction of `@pred_matrix` from `pc.st.naive.Rdata` (Model 1) and `pc.st.constrain.enricht.Rdata` (Model 2).
- **Fold-local repeated stratified 10-fold CV (`_cv_es`):** `RepeatedStratifiedKFold(n_splits=10, n_repeats=10, random_state=42)` with fixed hyperparameters (no inner tuning loop), fold-local abundance filter (`max > 0.001`), `log10(x + 1e-5)` row-centering, and `LogisticRegression(penalty='l1', solver='liblinear', C=0.1 or 0.25)` or L2 Ridge (`C=0.05`); paired DeLong AUROC test (`_delong_test`).
- **CA19-9 combination rules:** Binary rule adds raw stool score to binary indicator `CA19-9 > 37 U/mL`; continuous rule sums z-standardized stool score with z-standardized `log1p(CA19-9)` across the 77 complete Spanish cases.

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_10
uv run --frozen python case_10/reproduce_audit.py
uv run --frozen python case_10/make_figures.py
```

### Table 3.1 · Cohort and Model Provenance

| Cohort / Artifact | Source File / Method | Unit & Denominator | Role in Audit |
| --- | --- | --- | --- |
| Spanish ES discovery (saved) | `pc.st.naive.Rdata` / `pc.st.constrain.enricht.Rdata` | 107 people (57 PDAC, 50 controls) | Saved SIAMCAT Model 1 & Model 2 discovery and subgroup AUROCs |
| Spanish ES discovery (reconstructed) | Fold-local `RepeatedStratifiedKFold(10, 10)` (fixed C) | 107 people (73 non-jaundiced; 7 early T1–T2 vs. 48 controls) | Fold-local Python reconstruction, jaundice strata, and LOHO (C2 n=43, C8 n=64) |
| Spanish ES multivariable & CA19-9 | Deposited ES metadata + complete CA19-9 | 106 adjusted logit; 77 complete CA19-9 (44 PDAC, 33 controls) | Adjusted odds ratios and binary vs. continuous `log1p(CA19-9)` DeLong tests |
| German DE external cohort | Fresh-fit Python L1 transfer + DE metadata | 76 people (44 PDAC, 32 controls) | External country transfer (M1/M2) and separate CA19-9 missingness check (24/32 vs. 1/44) |
| External 25-study specificity | Deposited `2021-10-29.ext.val.0.90.spec.tsv` | 3,703 controls; 382 T2D patients | External control/T2D false-alarm counts (M1: 497/3,703; M2: 25/3,703) |

### Table 3.2 · Exact Computed Metrics (`audit_metrics.json`)

| Analysis | Exact Metric Key | Computed Value | Specification / Notes |
| --- | --- | --- | --- |
| Saved SIAMCAT ES discovery (M1 / M2) | `siamcat_es_m1_auc` / `siamcat_es_m2_auc` | 0.836140 / 0.710526 | Sens@≥90% spec: 61.40% (M1) / 22.81% (M2) |
| Fold-local repeated 10×10 CV (M1 C=0.1 / C=0.25 / M2) | `es_m1_strict_10x10_c01_auc` / `es_m1_strict_10x10_c025_auc` / `es_m2_strict_10x10_auc` | 0.820000 / 0.839298 / 0.737895 | Global pre-proc `es_m1_global_pre_c01_auc` = 0.820000; Ridge = 0.814035 |
| Saved SIAMCAT non-jaundiced & early T1–T2 | `siamcat_m1_non_jaundiced_auc` / `siamcat_m2_non_jaundiced_auc` / `siamcat_m1_early_non_jaundiced_auc` / `siamcat_m2_early_non_jaundiced_auc` | 0.710833 / 0.565833 / 0.636905 / 0.446429 | Non-jaundiced N = 73 (25 PC, 48 CTR); early T1–T2 N = 55 (7 PC, 48 CTR) |
| Reconstructed jaundiced vs. non-jaundiced | `m1_jaundiced_pdac_vs_ctr_auc` / `m2_jaundiced_pdac_vs_ctr_auc` / `m1_non_jaundiced_auc` / `m2_non_jaundiced_auc` | 0.905599 / 0.831380 / 0.695833 / 0.597500 | Reconstructed early non-jaundiced: `m1_early_non_jaundiced_auc` = 0.663690, `m2_early_non_jaundiced_auc` = 0.476190 |
| Multivariable logit OR (N = 106, M1 / M2) | `logit_m1_score_z_or` / `logit_m1_score_z_p` / `logit_m2_score_z_or` / `logit_m2_score_z_p` | 3.4326 / 0.000659 / 1.7591 / 0.048236 | Jaundice OR = 19.32 (M1) / 22.53 (M2) |
| Continuous `log1p(CA19-9)` alone vs. +M1 (N = 77) | `continuous_log1p_ca19_alone_auc` / `siamcat_continuous_ca19_plus_m1_auc` / `siamcat_continuous_ca19_plus_m1_delong_p` | 0.908058 → 0.957300 (p = 0.1702) | No clear incremental gain over continuous CA19-9 alone |
| Continuous `log1p(CA19-9)` +M2 (N = 77) | `siamcat_continuous_ca19_plus_m2_auc` / `siamcat_continuous_ca19_plus_m2_delong_p` | 0.895317 (p = 0.7603) | Reconstructed L1 +M1 p = 0.1691; +M2 p = 0.9378 |
| German transfer, missingness & external FPR | `de_m1_transfer_auc` / `de_m2_transfer_auc` / `de_ca19_controls_missing_prop` / `ext_m1_control_fpr` / `ext_m2_control_fpr` | 0.784091 / 0.708097 / 0.7500 / 0.134216 / 0.006751 | DE missingness Fisher p = 5.95 × 10⁻¹²; `loho_center_8_lasso_auc` = 0.611111 |
