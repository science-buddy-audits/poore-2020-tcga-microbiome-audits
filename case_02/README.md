# Bidirectional Mediation Effects between Intratumoral Microbiome and Host DNA Methylation Changes Contribute to Stomach Adenocarcinoma

**Independent Audit Brief · `CASE_02`** — **Recommendation: Retraction / Major Correction**

- **Paper:** Yue et al., Microbiology Spectrum (2023) · Unretracted
- **Published:** Microbiology Spectrum (2023)
- **DOI:** [10.1128/spectrum.00904-23](https://doi.org/10.1128/spectrum.00904-23)
- **Full Text:** [PMC10434028](https://pmc.ncbi.nlm.nih.gov/articles/PMC10434028/)
- **Audit Date:** 2026-12-29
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
| **Core Code Defects** | `4 Verified` | Direct line-level bugs in MicrobiomeXsdu/TCGA_STAD |
| **Loop-1 Mediation Bug** | `1 Pair × 741` | Hardcoded data_all[,1] & data_all[,65] in methylation→microbe loop |
| **Batch vs. Biology (Adj. R²)** | `24.2× Larger` | Hospital-site adj. R² = 0.129 vs. tumor/normal 0.0053 (N = 448) |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Microbiology Spectrum* (2023, `PMC10434028`), which analyzes TCGA stomach adenocarcinoma (STAD) microbiome and methylation data and reports diagnostic AUC = **0.931**, survival signatures, and bidirectional microbiome–methylation mediation.
>
> - **Layer 1 (Plain English):** Four specific bugs in the authors' public GitHub code and hospital-site confounding in TCGA-STAD that invalidate the reported computational results.
> - **Layer 2 (Methodological Walkthrough):** Findings separated explicitly by evidence type (*Direct code*, *Same-cohort genus stress test*, *Simulation*, *Scope limitation*).
> - **Layer 3 (Technical & Reproducibility Proof):** Exact line citations in `MicrobiomeXsdu/TCGA_STAD` and full output of `case_02/reproduce_audit.py`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

The authors released 19 analysis scripts on GitHub (`MicrobiomeXsdu/TCGA_STAD`). Direct line-by-line inspection of those scripts—combined with empirical checks on the TCGA stomach cancer cohort (448 RNA-Seq samples)—shows that **the published code cannot produce the paper's key mediation findings**, and its diagnostic and survival models rely on leaked outcome labels and a hand-picked test fold (see Figure 1).

Four concrete defects invalidate the reported computational pipeline:

1. **Outcome labels leak into normalization and feature selection before splitting:** In the diagnostic script, tumor-vs-normal labels are fed into whole-dataset normalization and feature selection before cross-validation, and the script then manually picks a single favorable test fold (`fold 5`) instead of reporting all folds. The survival script similarly feeds patient survival outcomes into whole-dataset normalization and gene screening before splitting.
2. **The methylation-to-microbe survival mediation loop repeats one single pair 741 times:** The paper reports that *K. sedentarius* mediates 9 methylation sites and *A. oris* mediates 4 sites. In the published R script, however, the loop hardcodes column 1 and column 65 instead of the loop counters, testing the exact same feature pair 741 times in a row. (The reverse loop is indexed properly.)
3. **Nine lab contaminants are misspelled in the blocklist:** In the decontamination script, 9 of 70 contaminant names carry a stray trailing `'e'` (e.g., `g__Delftiae`, `g__Propionibacteriume`—likely footnote superscripts glued onto names), causing exact-match filtering to miss them silently. Separately, the paper claims non-bacterial reads were removed, yet reports a human virus (HAdV-C) as a top diagnostic feature.
4. **Hospital-site batch effects dwarf tumor biology by 24.2×:** On the TCGA-STAD genus matrix (448 samples: 411 tumors, 37 normals), hospital-site variance is **24.2× larger** than tumor-vs-normal variance (adjusted R² 0.129 vs. 0.0053), and hospital site is strongly linked to both mortality and Stage IV disease. Holding out hospitals drops leak-free diagnostic AUC from 0.802 to 0.625.

### Figure 1 · Plain-English Summary: Hospital Confounding & Leakage Drop

![Figure 1 · Plain-English Summary: Hospital Confounding & Leakage Drop](./figures/fig1_layer1_plain_english.png)

*Tumor-vs-normal accuracy drops from AUC 0.802 when hospitals overlap across splits to 0.625 on held-out hospitals, barely above the 0.608 AUC produced by pre-split leakage on pure random noise.*

> [!NOTE]
> **What This Audit Does — and Does NOT — Establish**
>
> - **Established:** The published GitHub scripts cannot produce the reported methylation→microbe mediation results; the diagnostic AUC (0.931) depends on label-informed normalization, pre-split selection, and a hand-picked fold; and 9 blocklist genera are misspelled.
> - **Not refuted here:** The authors' *in vitro* *ZNF215* cell experiments (GES-1, HGC-27, AGS) and raw Illumina 450k methylation arrays were not re-run. On Poore's genus-level data, leak-free paired L2 logistic regression (34 matched pairs) achieves AUC = 0.826, indicating genuine (non-claimed) tumor-vs-normal microbial differences exist in TCGA-STAD.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

The table below separates direct line-level code findings from empirical stress tests on Poore et al.'s genus-level TCGA-STAD data (the authors ran their own species-level Kraken2 pipeline; see Figure 2).

| Component | Evidence Type | Paper / Code Behavior | Audit Result | Assessment |
| --- | --- | --- | --- | --- |
| **Diagnostic ML Pipeline** | Direct code | AUC = **0.931** (Boruta-RF) | Full-dataset `snm(~sample_type)` (L34–49) + pre-split Boruta (L117) + tuning (L211) + hand-picked `fold[[5]]` (L309–319) | Leaked; depends on label-informed SNM & 1 fold |
| **Survival Mediation (Loop 1)** | Direct code | *K. sedentarius* (9) & *A. oris* (4) mediate methylation→survival | `13-micro-methy-rna-mediation-os-m.R` L36–39 hardcodes `data_all[,1]` & `data_all[,65]` (1 pair ×741); Loop 2 (L61–84) indexed correctly | Published code cannot produce Loop-1 results |
| **Survival LASSO-Cox Pipeline** | Direct code | Single 70:30 split (per Methods) | Full-dataset `snm(~os+ostime)` (L210–231) + full-sample Cox screen (L246–253) before split. *(Minor: `set.seed(1046)` repeats 1 split in dead loop; L281 `change<-0.5` only affects plot colors)* | Outcome-protected SNM + pre-split leakage |
| **Decontamination & HAdV-C** | Direct code | Salter blank-list + non-bacterial filtering | 9 trailing-`'e'` typos in `blank_list_true` (L275–344) fail `%in%` removal unless flagged by `decontam`; viral **HAdV-C** reported despite non-bacterial filter claim | 9 contaminants unremoved by list; internal inconsistency |
| **Metastasis Mediation (5 .Rmds)** | Direct code | Probit `mediate()` across 5 `.Rmd` scripts | All 5 `.Rmd` scripts load full-dataset `logcpm-snm.Rdata`, use `sims = 100`, adjust only for `age + gender` (no FDR, stage, or TSS) | Uncorrected on SNM-leaked inputs |
| **Diagnostic AUC Sensitivity** | Same-cohort genus stress test | Paper 0.931 (species, leaked, 1 fold) | Poore genus RF: **0.802** leak-free stratified 5-fold CV; **0.625** TSS-GroupKFold (2 of 5 folds have 0–1 normals; 37 normals span only 6 sites) | Different matrix; site-held-out drops due to sparse normal sites |
| **Pre-Split Leakage Check** | Simulation (10 perms) | Pre-split screening on random labels | Clean in-fold top-16 RF AUC = **0.504** → Pre-split top-16 RF AUC = **0.608** (+0.104 from pre-split selection alone, before SNM) | Confirms upward bias of pre-split screening |
| **TSS Batch vs. Biology** | Same-cohort genus stress test | TSS omitted from outcome models | Df-adjusted mean R²: TSS 0.129 vs. PT/NT 0.0053 (**24.2×**); TSS vs. Xena OS χ² = 39.35 (p = 4.61 × 10⁻⁵), Stage IV χ² = 69.12 (p = 1.80 × 10⁻¹⁰) | Severe batch structure in TCGA-STAD |
| **Alpha Diversity (PT vs. NT)** | Same-cohort genus stress test | Reduced in tumor (P < 0.05, species) | Unpaired (N=448): Shannon 2.551 vs. 2.512 (p = 0.423), Observed 1,070 vs. 980 (p = 0.0055, higher in PT). Paired (N=34): Shannon p = 0.129, Observed p = 0.865 | Not reproduced on genus-level Poore data |
| **Author Rebuttal / Scope** | Scope limitation | Own Kraken2 species + wet-lab ZNF215 | Authors may note Poore et al. also used `snm` with sample type, GitHub may be example code, and ZNF215 wet-lab stands | Code-reproducibility defects remain objective |

### Figure 2 · Tissue Source Site Variance Dominance (24.2×) & Cross-Hospital AUC

![Figure 2 · Tissue Source Site Variance Dominance (24.2×) & Cross-Hospital AUC](./figures/fig2_layer2_tss_and_auc.png)

*Across 1,524 TCGA-STAD bacterial genera, Tissue Source Site explains 24.2× more adjusted variance (0.1290) than Tumor vs. Normal (0.0053), driving diagnostic collapse across held-out hospitals.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Key line numbers and all empirical metrics in this brief are reproduced by `uv run python case_02/reproduce_audit.py` (`audit_metrics.json`), using local public data in `data/case_02/` (SHA-256 checksums in `data_manifest.json`).

### 1. Verified Lines in `MicrobiomeXsdu/TCGA_STAD`
- **`model-impor-tvsn-07-logcpm-voom.R`:** L34–49 (`bio.var <- model.matrix(~sample_type_samples, ...)` passed to full-dataset `snm()`, letting labels shape normalized features); L4 loads pre-computed LEfSe CSV (inferred full-dataset from paper's all-PT-vs-NT LEfSe); L117 (`Boruta(sample_type_samples~., data = data)`); L211 (`caret::train()` on full `data_boruta`); L309–319 (manual selection of `fold[[5]]` at L313 after noting fold 4 had highest AUC).
- **`10-model-lasso-cox-micro-os.R`:** L210–231 (`bio.var <- model.matrix(~os+ostime, ...)` passed to full-dataset `snm()`); L246–253 (full-sample univariate Cox screening). *Minor/non-load-bearing code defects:* L304 hardcodes `set.seed(1046)` inside `for (i in 1000:1100)` (dead loop—final model uses one split, matching Methods); L281 `cox_result_sig$change<-0.5` is an R assignment typo affecting only volcano-plot color labels.
- **`decontaminant-stad-01.R`:** L275–344 (`blank_list_true`, 70 entries) contains 9 trailing-`'e'` typos (`g__Aquabacteriume`, `g__Hoefleae`, `g__Phyllobacteriume`, `g__Azoarcuse`, `g__Delftiae`, `g__Limnobactere`, `g__Methyloversatilise`, `g__Polaromonase`, `g__Propionibacteriume`), bypassing `%in%` removal unless also flagged by `decontam` (`plateCenterSplitGenera`, L347–349). *(Note: `popaco` at L253–264 is the authors' disclosed GMrepo potential-pathogen re-allow list and is not a bug.)*
- **`13-micro-methy-rna-mediation-os-m.R`:** L36–39 (Loop 1, methylation→microbe) hardcodes `x <- data_all[,1]` and `m <- data_all[,65]`; Loop 2 (L61–84) is indexed correctly.
- **All 5 `.Rmd` mediation files (`micro1_methy1`, `micro2_methy1`, `micro2_methy2`, `micro3_methy1`, `micro3_methy2`):** Each loads `micro_methy_data_output_adj_logcpm-snm.Rdata` (L18) and runs `mediate(..., sims = 100, boot=T, boot.ci.type="bca")` adjusted only for `age + gender`.

### 2. Executed Empirical Metrics (`audit_metrics.json`)
- **Cohort:** Deduplicated Poore TCGA-STAD RNA-Seq N = 448 (411 PT, 37 NT across 6 TSS sites, 34 matched PT–NT pairs, 1,524 bacterial genera).
- **One-Way ANOVA:** Unadjusted mean R² TSS 0.1699 vs. PT/NT 0.0076; df-adjusted mean R² TSS 0.1290 vs. PT/NT 0.0053 (ratio 24.2×).
- **TSS vs. Outcomes (N = 392, TSS ≥ 5):** UCSC Xena OS mortality χ² = 39.35 (p = 4.612 × 10⁻⁵); Stage IV (excluding `'Not available'`) χ² = 69.12 (p = 1.798 × 10⁻¹⁰).
- **Alpha Diversity:** Unpaired (N = 448) Shannon 2.551 vs. 2.512 (p = 0.4225), Observed 1,070.0 vs. 980.0 (p = 0.0055); Paired (N = 34) Shannon 2.811 vs. 2.521 (p = 0.1293), Observed 1,038.5 vs. 996.5 (p = 0.8652).
- **Classification:** Leak-free stratified 5-fold RF AUC = 0.802; TSS-GroupKFold RF AUC = 0.625 (normals per fold: `[14, 0, 9, 13, 1]`); Paired patient-grouped L2-LR (N = 34 pairs) AUC = 0.826; Pure-noise pre-split top-16 RF clean 0.504 vs. leaked 0.608.
