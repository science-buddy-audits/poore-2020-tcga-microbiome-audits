# Bidirectional Mediation Effects between Intratumoral Microbiome and Host DNA Methylation Changes Contribute to Stomach Adenocarcinoma

**Independent Audit Brief · `CASE_02`** — **Recommendation: Retraction / Major Correction**

*Published analysis scripts contain severe programming and testing defects, and collection site is far more strongly associated with microbial signals than tumor status.*

- **Paper:** Yue et al., Microbiology Spectrum (2023) · Unretracted
- **DOI:** [10.1128/spectrum.00904-23](https://doi.org/10.1128/spectrum.00904-23)
- **Full Text:** [PMC10434028](https://pmc.ncbi.nlm.nih.gov/articles/PMC10434028/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_02_audit_brief.pdf](./case_02_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_02
uv run python case_02/reproduce_audit.py
uv run python case_02/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Verified code bugs** | `4 major defects` | Direct line-by-line inspection of the authors' public analysis scripts uncovered four pipeline-breaking errors. |
| **Broken survival loop** | `1 pair × 741` | The main survival mediation script hardcoded one single feature pair and repeated it 741 times instead of looping. |
| **Site vs. tumor** | `24.2× ratio` | Across 1,524 bacterial genera, collection site was far more strongly associated with measured microbial signals than tumor status. |

> [!CAUTION]
> **What did we find?**
>
> This unretracted stomach-cancer study claims microbes and DNA changes jointly drive tumor diagnosis and survival. Direct inspection of the authors' 19 public analysis scripts—paired with re-testing on 448 stomach-cancer specimens—reveals four major programming and testing defects, and shows that collection site is far more strongly associated with measured microbial signals than tumor status.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Researchers studied stomach cancer to ask whether bacteria living inside tumors interact with chemical switches on human DNA (called methylation) to help identify tumors and predict patient survival. The paper reported a strong diagnostic test (0.93 on a 0-to-1 ranking scale, where 0.50 is a coin flip) and claimed that specific bacteria act as middlemen linking DNA changes to patient survival.

### What was measured and how

The authors analyzed genetic sequencing and DNA-switch records from a large public stomach-cancer cohort, and they commendably posted **19 computer analysis scripts** publicly online. We inspected those exact scripts line by line and also ran independent stress tests on **448 public stomach-cancer specimens** (411 primary tumors and 37 normal stomach tissue specimens, including **34 matched tumor-and-normal pairs** totaling 68 specimens from the same patients) from the same cancer database, alongside clinical records for **392 tumors** with mortality status and **376 tumors** with cancer stage.

### Key concepts and numbers, explained

Five everyday concepts explain what our code and data checks uncovered:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Ranking score (0 to 1)** | A measure of how often a test scores a tumor higher than normal tissue, ranging from 0.0 to 1.0. A score of 0.50 is no better than flipping a coin; 1.00 is perfect separation; scores below 0.50 are possible when rankings invert. |
| **Mediation analysis** | A statistical check asking whether Factor A affects survival *through* Factor B (a middleman). Testing hundreds of pairs requires a computer loop that steps through every pair one by one. |
| **Hardcoded loop bug** | A programming typo where a loop accidentally points to the same fixed column numbers every time instead of advancing to the next pair—like checking the same pair 741 times instead of 741 different pairs. |
| **Pre-split testing leak & fold selection** | Letting the answer key (tumor vs. normal, or patient survival) shape the data and choose features *before* holding out a test set, and then selecting one single test slice instead of averaging across all slices. |
| **Collection-site association** | When measured microbial signals track which hospital collected the specimen more strongly than whether the specimen is tumor or normal tissue. If hospitals also differ in patient cancer stage or survival, site differences can confound biological comparisons. |

### What our audit found

We kept **code defects** in the authors' scripts strictly separate from **empirical checks** on the 448 specimens:

1. **Answer labels entered pre-split steps, and the script explicitly picked fold 5.** In the diagnostic script, tumor-versus-normal labels entered whole-dataset adjustment and feature selection before splitting; the script evaluated all five folds and then explicitly selected **fold 5** (raising selection concern, without linking which run produced 0.931). The survival script similarly fed survival outcomes into whole-dataset adjustment and screening before splitting.
2. **The first survival middleman loop repeated one pair 741 times.** Loop 1 fixed columns 1 and 65 across all 57 × 13 (741) iterations instead of advancing, so that script cannot generate the paper's Loop-1 table. (The reverse loop varied both indices properly.)
3. **Nine of 70 contaminant names were misspelled.** A stray trailing `'e'` on **9 of 70** names undermines exact-match filtering (without proving residual contamination). The paper also reported a human virus as a top feature despite stating non-bacterial reads were removed.
4. **Collection site was more strongly associated with microbial signals than tumor status.** Across 1,524 genera, the ratio of two separate mean adjusted R² scores was **24.2×** (0.1290 vs. 0.0053 before rounding), and site tracked mortality status (392 tumors; no censoring/follow-up) and Stage IV disease (376 tumors). On genus data, stratified RF scored **0.802** vs. **0.625** site-grouped (6 normal sites; 1 fold had 0 normals), a patient-grouped model on 34 matched pairs scored **0.826**, and a separate 10-permutation shuffled-label simulation averaged **0.608** pre-split vs. **0.504** within-fold.

> [!NOTE]
> **What should I take away?**
>
> The deposited scripts cannot reproduce the headline Loop-1 survival-mediation table, and the diagnostic and survival pipelines suffer from outcome-informed pre-split normalization, explicit fold-5 selection, and misspelled contaminant filters.
>
> Our verdict is **Invalidated** for the computational claims. We did not re-run the wet-lab *ZNF215* experiments, and a clean paired check on 34 matched patients (0.826) suggests genuine paired tumor–normal differences exist outside the flawed pipeline.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Yue et al.* (*Microbiology Spectrum*, 2023; PMC10434028; unretracted), which analyzes stomach-cancer microbiome and DNA methylation data and reports a species-level diagnostic AUROC of 0.931, a survival signature, and bidirectional microbiome–methylation mediation. Our audit keeps direct line-level inspection of all 19 public analysis scripts strictly separate from empirical genus-level stress tests on 448 stomach-cancer specimens (411 primary tumors, 37 normal specimens; 34 matched pairs).

### 1. Clinical and scientific question
Do the published computational pipelines validly establish (a) a high-discrimination microbial diagnostic classifier for stomach adenocarcinoma, (b) a microbial survival signature, and (c) bidirectional survival mediation between intratumoral bacteria and host DNA methylation?

### 2. What held up
- **Matched tumor-vs-normal microbial signal exists in paired patients:** On genus-level stomach-cancer data, a patient-grouped logistic model trained on the **34 matched tumor–normal pairs (68 specimens)** achieves AUROC **0.826**, indicating real microbial differences between matched tumor and adjacent normal tissue (distinct from the paper's species-level classifier).
- **Reverse mediation loop and wet-lab experiments are not refuted here:** The reverse-direction survival mediation loop (microbe→methylation) varies both indices properly, and the authors' *in vitro* *ZNF215* cell experiments lie outside this computational audit.

### 3. What invalidates the headline claim
- **Hardcoded Loop-1 mediation defect (1 pair × 741):** In the deposited survival mediation script, the methylation→microbe loop fixes columns 1 and 65 across all 57 × 13 (741) iterations instead of advancing loop indices. That script therefore **cannot produce** the paper's claim that *K. sedentarius* mediates 9 methylation sites and *A. oris* mediates 4 sites.
- **Outcome-informed pre-split normalization and explicit fold-5 selection:** The diagnostic script supplies tumor-versus-normal labels to whole-dataset supervised normalization and runs global feature selection and tuning before splitting; it evaluates all five folds and then explicitly selects **fold 5** for its best-model block (supporting concern about selection, without asserting which exact run produced the published 0.931 species score). The survival script similarly feeds survival outcomes into whole-dataset normalization and univariate screening before splitting.
- **Contaminant-list misspellings and internal inconsistency:** Nine of 70 contaminant names in the removal list carry a stray trailing 'e', undermining exact-match filtering (without proving residual contamination in the final output). Despite stating that non-bacterial reads were removed, the paper reports human adenovirus C (HAdV-C) as a top diagnostic feature.
- **Stronger collection-site association and cross-site generalization drop (see Figure 1):** Across 1,524 bacterial genera in 448 specimens, collection site was more strongly associated with measured microbial signals than tumor status (mean adjusted R² **0.1290** vs. **0.0053** from separate one-way analyses; unrounded ratio **24.2×**), and site was also strongly associated with mortality status (392 tumors; a contingency test omitting follow-up time and censoring) and Stage IV disease (376 tumors). On genus-level data, pooled out-of-fold random-forest AUROC is **0.802** under stratified splits (which do not keep paired donors together) and **0.625** under site-grouped splits (only 6 sites had normal tissue, and 1 test fold had none). In a separate 10-permutation shuffled-label simulation on real features, pre-split selection averages **0.608** versus **0.504** for within-fold selection.

### 4. Clinical and editorial implications
For clinicians and reviewers, the reported 0.931 diagnostic AUROC, survival signature, and methylation→microbe survival mediation claims are not supported by the deposited code. For editors at *Microbiology Spectrum*, the hardcoded mediation loop, outcome-informed pre-split normalization, and explicit fold-5 selection warrant formal correction or retraction of the computational findings.

### 5. What evidence would resolve uncertainty
Resolving these defects requires fixing the hardcoded mediation loop and 9 contaminant-list misspellings, removing whole-dataset outcome-informed normalization, confining all feature selection and tuning strictly inside site- and patient-grouped cross-validation folds, adjusting survival and mediation models for collection site, stage, censoring, and multiple testing, and releasing the exact species-level count matrix.

### Figure 1 · Plain-English Summary: Observed Cross-Site Drop vs. Separate Label-Shuffle Experiment

![Figure 1 · Plain-English Summary: Observed Cross-Site Drop vs. Separate Label-Shuffle Experiment](./figures/fig1_layer1_plain_english.png)

*Left (observed genus-level random forests on 448 specimens): pooled out-of-fold AUROC is 0.802 with stratified splits vs. 0.625 when holding out collection sites (only 6 sites had normal tissue; 1 fold had 0 normals). Right (separate simulation with 10 shuffled-label permutations on real features): pre-split top-16 selection averages 0.608 vs. 0.504 for within-fold selection.*

> [!NOTE]
> **Why the Verdict Is 'Invalidated'**
>
> Four objective, line-verified defects in the authors' deposited scripts—a hardcoded mediation loop repeating one pair 741 times, outcome-informed pre-split normalization with explicit fold-5 selection, outcome-informed survival normalization, and 9 misspelled contaminant entries—invalidate the computational claims, while empirical genus-level checks show collection site is far more strongly associated with microbial signals than tumor status (24.2× adjusted R² ratio).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

The table and walkthrough below explicitly separate direct line-level code findings in `MicrobiomeXsdu/TCGA_STAD` from empirical stress tests on Poore et al.'s genus-level TCGA-STAD RNA-Seq cohort (N = 448; the authors ran their own species-level Kraken2 pipeline; see Figure 2).

### Table 2.1 · Code Verification, Empirical Stress Tests & Scope Boundaries

| Component | Evidence Type | Paper / Code Behavior | Audit Result | Assessment |
| --- | --- | --- | --- | --- |
| **Diagnostic ML Pipeline** | Direct code | Published species AUC = **0.931** | Full-dataset `snm(~sample_type)` (L34–49) + pre-split Boruta (L117) + tuning (L211); evaluates 5 folds then selects `fold[[5]]` (L309–319) | Supports selection concern (exact 0.931 run unlinked) |
| **Survival Mediation (Loop 1)** | Direct code | *K. sedentarius* (9) & *A. oris* (4) mediate methylation→survival | `13-micro-methy-rna-mediation-os-m.R` L36–39 fixes `data_all[,1]` & `data_all[,65]` over 57×13 (741) iterations; Loop 2 varies both indices | Deposited Loop-1 code cannot produce reported table |
| **Survival LASSO-Cox Pipeline** | Direct code | Single 70:30 split (per Methods) | Full-dataset `snm(~os+ostime)` (L210–231) + full-sample Cox screen (L246–253) before split | Outcome-informed SNM + pre-split leakage |
| **Decontamination & HAdV-C** | Direct code | Salter blank-list + non-bacterial filtering | 9 trailing-`'e'` typos in 70 `blank_list_true` entries (L275–344) undermine `%in%` matching; viral **HAdV-C** reported despite bacterial-only claim | Exact matching undermined (does not prove residual contamination) |
| **Metastasis Mediation (5 .Rmds)** | Direct code | Probit `mediate()` across 5 `.Rmd` scripts | All 5 load full-dataset `logcpm-snm.Rdata`, use `sims = 100`, adjust only for `age + gender` (no FDR, stage, or TSS) | Uncorrected on SNM-leaked inputs |
| **Observed Genus Classifiers** | Empirical genus models (not species) | Distinct from published 0.931 species model | Pooled OOF genus RF: **0.802** stratified (splits paired donors) vs. **0.625** site-grouped (6 normal sites, 1 fold 0 normals); paired logistic (34 pairs/68 specimens) = **0.826** | Cross-site generalization drops; paired signal exists |
| **Shuffled-Label Simulation** | Separate 10-perm experiment | Top-16 RF on real features, permuted labels | Within-fold top-16 RF mean = **0.504** → Pre-split top-16 RF mean = **0.608** (+0.104; distinct forest & split rule) | Demonstrates pre-split selection inflation separately |
| **Site vs. Tumor Association** | Separate one-way ANOVAs (1,524 genera) | Collection site omitted from outcome models | Mean adjusted R²: Site **0.1290** vs. Tumor/Normal **0.0053** (unrounded ratio **24.2×**); Site vs. mortality χ² = 39.35 (392; no censoring), Stage IV χ² = 69.12 (376) | Site more strongly associated than tumor status |

### 1. Direct Line-Level Inspection of the Authors' GitHub Code
- **Question answered:** Does the publicly deposited R code implement an unbiased, correctly indexed analysis capable of producing the paper's published results?
- **Diagnostic and survival leakage:** In `model-impor-tvsn-07-logcpm-voom.R`, the biological variable `~sample_type_samples` is passed to whole-dataset `snm()` (L34–49), followed by global `Boruta` feature selection (L117) and full-dataset `caret::train()` tuning (L211); the script evaluates all five folds and then explicitly selects `fold[[5]]` for its best-model block (L309–319). This supports concern about fold selection, though we avoid asserting which exact run generated the published 0.931 species score without linked output. In `10-model-lasso-cox-micro-os.R`, `~os+ostime` is passed to full-dataset `snm()` (L210–231) followed by full-sample univariate Cox screening (L246–253) before splitting. *(Two minor code quirks—`set.seed(1046)` inside a dead loop at L304 and `cox_result_sig$change<-0.5` at L281—are non-load-bearing and noted solely for completeness.)*
- **Hardcoded Loop-1 mediation & blocklist typos:** In `13-micro-methy-rna-mediation-os-m.R`, Loop 1 (L36–39, methylation→microbe) fixes `x <- data_all[,1]` and `m <- data_all[,65]` across all 57 × 13 (741) iterations, whereas the reverse loop (Loop 2 at L61–84) varies both indices properly. In `decontaminant-stad-01.R`, 9 of 70 entries in `blank_list_true` (L275–344) carry a stray trailing `'e'`, undermining exact `%in%` matching without by itself proving residual contamination in the final output. All 5 `.Rmd` metastasis mediation scripts load full-dataset `logcpm-snm.Rdata`, run `sims = 100` bootstrap draws, and adjust solely for `age + gender` without FDR, stage, or TSS.

### 2. Empirical Stress Tests on TCGA-STAD (N = 448 Specimens) — Six Distinct Models
- **Question answered:** How strongly is collection site (TSS) associated with measured genus-level microbial signals compared with tumor status, and how do distinct observed and simulated classifiers behave?
- **Collection-site association (24.2× ratio of separate mean adjusted R²):** Across 1,524 bacterial genera in deduplicated Poore TCGA-STAD RNA-Seq (**448 specimens**: 411 primary tumors, 37 solid tissue normals across 6 TSS sites; **34 matched pairs / 68 specimens**), two separate one-way ANOVA series yield mean df-adjusted R² of **0.1290** for collection site versus **0.0053** for tumor vs. normal (**24.2×**, computed before rounding; see Figure 2). This descriptive ratio shows collection site is more strongly associated with measured microbial signals than tumor status, without claiming a causal hospital effect or quantifying all tumor biology. Among **392 tumors** from sites with ≥5 samples, collection site is strongly associated with UCSC Xena mortality status (χ² = **39.35**, p = 4.61×10⁻⁵; note this contingency test omits follow-up time and censoring) and among **376 tumors** with Stage IV disease (χ² = **69.12**, p = 1.80×10⁻¹⁰).
- **Six distinct models kept strictly separate:** (1) *Published species classifier* (**0.931**, not directly replicated because raw species counts were not deposited); (2) *Genus stratified 5-fold RF* (pooled OOF AUROC **0.802**; sample stratification does not keep paired donors together); (3) *Genus site-grouped 5-fold RF* (pooled OOF AUROC **0.625**; only 6 sites supplied normal tissue and 1 test fold had 0 normals); (4) *Patient-grouped L2 logistic regression on 34 matched pairs / 68 specimens* (AUROC **0.826**); (5) *Shuffled-label within-fold top-16 RF* (mean AUROC **0.504** across 10 label permutations on real features); and (6) *Shuffled-label pre-split top-16 RF* (mean AUROC **0.608**, +0.104, using a separate forest and splitting rule—visually separated from observed models in Figures 1–2).
- **Alpha diversity & scope boundaries:** On genus-level Poore data, the paper's reported reduction in tumor alpha diversity does not replicate (unpaired Shannon p = 0.4225; unpaired Observed richness is higher in tumors, 1,070 vs. 980, p = 0.0055; paired N = 34 Shannon p = 0.1293, Observed p = 0.8652). The authors' wet-lab *ZNF215* experiments lie outside this audit; the 4 code defects stand objectively on the authors' own repository.

### Figure 2 · Collection-Site Association Ratio (24.2×) & Observed vs. Shuffled-Label CV

![Figure 2 · Collection-Site Association Ratio (24.2×) & Observed vs. Shuffled-Label CV](./figures/fig2_layer2_tss_and_auc.png)

*Left: Across 1,524 TCGA-STAD bacterial genera from separate one-way analyses, mean adjusted R² is 0.1290 for collection site vs. 0.0053 for tumor status (unrounded ratio 24.2×). Right: Solid bars show observed genus-level random forests (stratified 0.802; site-grouped 0.625); hatched bars below the divider show a separate 10-permutation shuffled-label experiment (pre-split 0.608; within-fold 0.504).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All 56 computed code-verification and empirical metrics below are deterministically reproduced offline by `uv run --frozen python case_02/reproduce_audit.py` (`audit_metrics.json`) using local copies of `MicrobiomeXsdu/TCGA_STAD` scripts, Poore TCGA-STAD matrices, and UCSC Xena clinical phenotypes in `data/case_02/` (SHA-256 checksums pinned in `data_manifest.json`).

### 1. Verified Line Citations in `MicrobiomeXsdu/TCGA_STAD`
- **`model-impor-tvsn-07-logcpm-voom.R`:** L34–49 (`bio.var <- model.matrix(~sample_type_samples, ...)` into global `snm()`); L117 (`Boruta(sample_type_samples~., data = data)`); L211 (`caret::train()` on full `data_boruta`); L309–319 (manual selection of `fold[[5]]` at L313).
- **`10-model-lasso-cox-micro-os.R`:** L210–231 (`bio.var <- model.matrix(~os+ostime, ...)` into global `snm()`); L246–253 (full-sample Cox screen); minor non-load-bearing L304 (`set.seed(1046)` in dead loop) and L281 (`cox_result_sig$change<-0.5`).
- **`decontaminant-stad-01.R`:** L275–344 (`blank_list_true`, 70 entries) contains 9 trailing-`'e'` typos: `g__Aquabacteriume`, `g__Hoefleae`, `g__Phyllobacteriume`, `g__Azoarcuse`, `g__Delftiae`, `g__Limnobactere`, `g__Methyloversatilise`, `g__Polaromonase`, `g__Propionibacteriume`. *(Note: `popaco` at L253–264 is the disclosed GMrepo potential-pathogen re-allow list and is not counted as a bug.)*
- **`13-micro-methy-rna-mediation-os-m.R`:** L36–39 hardcodes `x <- data_all[,1]` (L37) and `m <- data_all[,65]` (L39); Loop 2 (L61–84) is indexed properly.
- **5 `.Rmd` mediation files (`micro1_methy1`, `micro2_methy1`, `micro2_methy2`, `micro3_methy1`, `micro3_methy2`):** All 5 load `micro_methy_data_output_adj_logcpm-snm.Rdata` and call `mediate(..., sims = 100, boot=T, boot.ci.type="bca")` adjusted only for `age + gender`.

### 2. Model Specifications
- **CV classifiers:** `RandomForestClassifier(n_estimators=200, random_state=42, n_jobs=-1)` under 5-fold `StratifiedKFold(shuffle=True, random_state=42)` and 5-fold TSS `GroupKFold`; paired patient-grouped `LogisticRegression(C=0.1, max_iter=1000, random_state=42)` with in-fold `StandardScaler` on 34 matched PT–NT pairs.
- **Pre-split leakage simulation:** 10 random label permutations comparing in-fold vs. pre-split top-16 feature selection with `RandomForestClassifier(n_estimators=100, random_state=42)`.

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_02
uv run --frozen python case_02/reproduce_audit.py
uv run --frozen python case_02/make_figures.py
```

### Table 3.1 · Cohort Accounting & Code-Defect Inventory

| Cohort / Artifact | Unit & Count | Metric Key(s) | Role in Audit |
| --- | --- | --- | --- |
| Deduplicated TCGA-STAD RNA-Seq | 448 samples (411 PT, 37 NT; 1,524 bacterial genera) | `n_total`, `n_pt`, `n_nt`, `n_bacteria_genera` | TSS ANOVA, alpha diversity, diagnostic CV |
| Matched PT–NT pairs | 34 pairs (normals span 6 TSS sites) | `n_pairs`, `n_nt_tss_sites` | Paired alpha diversity & paired L2-LR benchmark |
| Clinical outcome subset (TSS ≥ 5) | 392 tumors (OS), 376 tumors (Stage IV) | `n_pt_tss_ge5_os`, `n_pt_tss_ge5_stage` | TSS vs. Xena OS & Stage IV χ² tests |
| GitHub code verification | 4 defect classes across 19 scripts (9 blocklist typos, 5 `.Rmd`s) | `code_mediation_loop1_hardcoded_found`, `code_trailing_e_typo_count`, `code_rmd_mediation_files_count` | Direct static code audit |

### Table 3.2 · Exact Computed Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification / Context |
| --- | --- | --- | --- |
| TSS vs. PT/NT df-adjusted mean R² | `tss_mean_adj_r2` / `ptnt_mean_adj_r2` | 0.1290 / 0.0053 | Ratio `tss_to_ptnt_adj_r2_ratio` = 24.2× (unadjusted 0.1699 vs. 0.0076) |
| TSS vs. Xena OS mortality | `tss_dead_chi2` / `tss_dead_p` | 39.35 / 4.612 × 10⁻⁵ | N = 392 primary tumors (TSS ≥ 5; death-status contingency test omitting follow-up/censoring) |
| TSS vs. Stage IV disease | `tss_stage4_chi2` / `tss_stage4_p` | 69.12 / 1.798 × 10⁻¹⁰ | N = 376 primary tumors (excluding `'Not available'`) |
| Stratified 5-fold vs. TSS-GroupKFold RF AUC | `auc_stratified5f_rf` / `auc_tss_groupkfold_rf` | 0.802 / 0.625 | Pooled OOF genus RF; normals per TSS fold: min 0, max 14 (`tss_groupkfold_zero_nt_folds` = 1; 6 normal sites) |
| Paired patient-grouped L2-LR AUC | `auc_paired_l2_lr` | 0.826 | 34 matched PT–NT pairs (`GroupKFold`) |
| Shuffled-label pre-split selection simulation | `noise_sim_clean_auc` → `noise_sim_presplit_leaked_auc` | 0.504 → 0.608 | Δ = +0.104 across 10 shuffled-label permutations on real features (separate forest & split rule) |
| Unpaired alpha diversity (PT vs. NT) | `unpaired_shannon_p` / `unpaired_obs_p` | 0.4225 / 0.0055 | Shannon 2.551 vs. 2.512; Observed 1,070.0 vs. 980.0 (higher in PT) |
| Paired alpha diversity (N = 34) | `paired_shannon_p` / `paired_obs_p` | 0.1293 / 0.8652 | Shannon 2.811 vs. 2.521; Observed 1,038.5 vs. 996.5 |
