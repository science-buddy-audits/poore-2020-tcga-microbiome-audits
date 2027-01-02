# Compositional and Genetic Alterations in Graves’ Disease Gut Microbiome Reveal Specific Diagnostic Biomarkers

**Independent Audit Brief · `CASE_11`** — **Verdict: Fragile / Substantially Overstated**

*Within-cohort gut shift holds up, but released model artifacts show an unresolved discrepancy and healthy-vs-healthy negative controls undermine cross-disease specificity.*

- **Paper:** Zhu et al., The ISME Journal (2021) · Unretracted Independent Control
- **DOI:** [10.1038/s41396-021-01016-7](https://doi.org/10.1038/s41396-021-01016-7)
- **Full Text:** [PMC8528855](https://pmc.ncbi.nlm.nih.gov/articles/PMC8528855/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_11_audit_brief.pdf](./case_11_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_11
uv run python case_11/reproduce_audit.py
uv run python case_11/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Deposited model gap** | `0.926 vs 0.981` | The uploaded 4-layer file (8,044 features, split into two equal halves) scored 0.926 on severe-vs-healthy pairwise ranking (0.50 = chance) and 70.4% exact 3-group accuracy; the 32-marker file is absent. |
| **Healthy vs. healthy** | `0.999 separation` | The 5-bacterium cross-disease test separated healthy Hainan volunteers from external healthy volunteers at 0.999 pairwise ranking (0.50 = chance), undermining disease specificity. |
| **Within-cohort shift** | `Holds (6.3% var.)` | Across all 162 Hainan participants (healthy, mild, severe), three-group gut-microbiome differences survived age, body-mass, and sex adjustment (6.25% incremental variance). |

> [!WARNING]
> **What did we find?**
>
> Included as an independent unretracted control study, this Graves' disease gut-microbiome paper publicly released its data tables and saved classifier files across 162 participants (62 healthy, 64 mild, 36 severe). Throughout this brief, pairwise ranking scores run from 0.00 to 1.00 (0.50 = random guessing, 1.00 = perfect separation). Direct inspection confirms a genuine three-group gut-microbiome shift within the Hainan cohort after age, body-mass, and sex adjustment, but undermines both headline diagnostic claims: the deposited combined model file uses all 8,044 features tested across two equal halves (scoring 0.9261 on pairwise ranking and 70.4% on exact 3-group accuracy, leaving the claimed 32-biomarker 0.9808 model undeposited and unverified), and the cross-disease 5-bacterium test separates healthy Hainan controls from external healthy controls at 0.9990.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Graves' disease is an autoimmune thyroid disorder. Researchers collected stool samples from patients in Hainan, China to ask whether gut bacteria differ across healthy, mild, and severe Graves' disease, and whether bacterial signatures can diagnose the condition. Diagnostic performance is measured by a **pairwise ranking score** (0.00 to 1.00, where 0.50 is random guessing and 1.00 is perfect separation). The authors reported that combining four layers of gut data reached a ranking score of **0.981** (98.08%) and that a 5-bacterium test distinguished Graves' disease from Parkinson's disease at **0.973**.

We included this paper as an **independent unretracted control** because it did not use the retracted cancer-microbiome database and commendably posted its data tables and saved computer models publicly online.

### What was measured and how

The core Hainan study included **162 people**: **62 healthy volunteers**, **64 people with mild Graves' disease**, and **36 people with severe Graves' disease**. (Notably, the paper's Results prose accidentally swapped 64 and 36 relative to its own Methods and data table.) For cross-disease testing, the authors pooled **370 stool samples** across six different studies.

### Key concepts and numbers, explained

Five everyday concepts explain what held up and where the evidence broke down inside the authors' own released files:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Ranking score (AUROC) vs. ordinary accuracy** | A ranking score ranges from 0.00 to 1.00 (0.50 = random guessing, 1.00 = perfect separation, and values below 0.50 are possible) and measures how well a test ranks sick people above healthy people across all cutoffs. Ordinary accuracy is the percentage of people assigned the exact right label—here, the combined model scored 0.926 on severe-vs-healthy ranking but only 70.4% on ordinary 3-group accuracy. |
| **Unresolved released-artifact discrepancy** | Opening the authors' uploaded combined model file revealed a 2-split model trained on all 8,044 features, whereas the paper's 0.981 headline refers to a selected 32-marker model whose saved file was not uploaded—leaving the published 32-marker claim unverified rather than definitively disproved. |
| **Unequal evaluation designs** | The uploaded combined model was tested on 162 people (98 severe-vs-healthy) with 2 splits and 8,044 features, whereas the uploaded single-layer bacterial-genome model was tested on 140 people (84 severe-vs-healthy) with 5 splits and 181 features—so the two saved files are not directly comparable under identical conditions. |
| **Healthy-vs-healthy negative control** | Asking a cross-disease test to tell healthy volunteers from Study A apart from healthy volunteers from Study B. A disease-specific test should score near 0.50 (random); scoring 0.999 shows strong cross-cohort separation that undermines disease-specific interpretation. |
| **Raw scale mismatch vs. transformed data** | Raw bacterial totals differed by 87,233 times across studies. Even after applying a scale-invariant mathematical transformation (centered log-ratio), healthy controls from different studies still separated at 0.999—showing that cohort differences extend beyond raw total-count scaling alone. |

### What our audit found

Inspecting the authors' own released data and saved model files separated one genuine within-cohort finding from two major diagnostic problems:

1. **What genuinely held up (within-cohort gut shift).** Across all 162 Hainan participants (62 healthy, 64 mild, and 36 severe), gut-microbiome composition differed significantly across the three groups—and that incremental three-group association survived adjustment for age, body-mass index, and sex (**6.25%** incremental variance explained, strongly unlikely by chance across 399 label shuffles). Clean fresh-split testing strictly within the Hainan cohort (98 severe-vs-healthy participants) separated severe Graves' disease from healthy volunteers at a ranking score of **0.950**.
2. **An unresolved discrepancy in the authors' uploaded combined model files.** The paper reported that combining four microbial data layers into a selected 32-biomarker model reached a ranking score of **0.9808**. Direct inspection of the uploaded combined model file showed it actually contains a **2-split model trained on all 8,044 features** (ranking score **0.9261** for severe Graves' disease vs. healthy, ordinary 3-group accuracy **70.37%**), while the saved file for the selected 32-biomarker model is not deposited. Meanwhile, the uploaded single-layer bacterial-genome model scored **0.9474** (ordinary accuracy **73.57%**), but was evaluated under an unequal design (140 participants, 84 severe-vs-healthy, 5 splits, 181 features vs. 162 participants, 98 severe-vs-healthy, 2 splits, 8,044 features), so neither saved file establishes multi-modal superiority under identical conditions.
3. **Healthy-vs-healthy negative controls undermine cross-disease specificity.** Using the authors' exact 5-bacterium meta-analysis table, our reconstructed cross-validated classifier separated Graves' disease from Parkinson's disease at a ranking score of **0.9948** (the published figure reports **0.9731**)—but the exact same classifier separated **healthy Hainan controls from Parkinson's at 0.9992** and **healthy Hainan controls from external healthy controls at 0.9990**. While raw bacterial totals differed by **87,232.6×** across studies, this near-perfect healthy-vs-healthy separation persisted even after scale-invariant log-ratio transformation, demonstrating substantial cross-cohort separation (which could reflect laboratory processing, geography, or other cohort differences) that undermines disease-specific interpretation.
4. **Genetic-mutation claims were heavily zero-inflated.** Nearly three-quarters (**73.4%**) of the 15,275 bacterial mutation table consisted of exact zeros, mixing absent bacteria together with true genetic shifts.

> [!NOTE]
> **What should I take away?**
>
> Within the Hainan study itself, severe Graves' disease is genuinely linked to altered gut bacteria. However, **both headline diagnostic claims remain fragile on the authors' uploaded files**: the deposited combined model file is an 8,044-feature 2-split model scoring 0.9261 (leaving the claimed 32-biomarker 0.9808 model undeposited and evaluated unequally against single-layer files), and the cross-disease 5-bacterium test separates healthy Hainan volunteers from external healthy volunteers at 0.9990.
>
> Our verdict is **Fragile**: within-cohort gut-microbiome differences hold up, but the multi-modal superiority claim is unverified on the deposited files and cross-cohort disease specificity is severely undermined by healthy-vs-healthy separation.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Zhu et al.* (*The ISME Journal*, 2021; unretracted)—included as an **independent control** studying 162 gut metagenomes in Graves' disease (GD: 62 healthy, 64 mild GD I, 36 severe GD II) that publicly released its data tables and saved Random Forest model objects.

### 1. Clinical and scientific question
Do the authors' released multi-modal and 5-MAG gut-microbiome artifacts validly substantiate the claimed 0.9808 multi-modal AUROC and 0.9731 cross-disease specificity AUROC against Parkinson's and other disorders?

### 2. What held up
- **Within-cohort three-group community shift is real:** Beta-diversity alteration across all 162 Hainan participants (62 healthy, 64 mild GD I, 36 severe GD II) reproduces cleanly (marginal three-group Aitchison PERMANOVA R² = **0.0635**, p = 0.0025; incremental three-group association adjusted for age, BMI, and sex R² = **0.062527**, p = 0.0025 across 399 permutations; Bray-Curtis R² = 0.0929). This adjusted PERMANOVA tests the three-group disease status factor rather than a severe-only contrast.
- **Strong within-Hainan discrimination under nested CV with in-fold selection:** Within Hainan alone (N = 98 severe GD vs. healthy), 5×3 nested CV with in-fold top-32 selection achieves AUROC **0.9496** (species top-32) and **0.9493** (MAGs top-32), though this has no batch-free external validation.

### 3. What undermines the headline diagnostic claims
- **Unresolved released-artifact discrepancy and unequal evaluation designs in saved model files:** The paper reports that a selected 32-biomarker 4-modality model reaches AUROC 0.9808 (+4.65 to +9.90 percentage points over single modalities). Direct inspection of the deposited combined model file confirms it contains 2-fold CV random forests trained on all **8,044 features** (N = 162 total, n = 98 Health-vs-GR), yielding Health-vs-GR AUROC **0.926075**, 3-class OVR AUROC **0.8574**, and ordinary 3-class classification accuracy **0.703704**—whereas no saved model file for the claimed 32-biomarker model is deposited. Meanwhile, the single-modality MAG saved model object uses a different evaluation design (N = 140 total, n = 84 Health-vs-GR, **5-fold CV**, 181 features) and scores Health-vs-GR AUROC **0.947385** (3-class OVR AUROC **0.8848**, ordinary accuracy **0.7357**). Because the saved combined and single-modality files differ in sample size, CV folds, and feature selection, this represents an **unresolved released-artifact discrepancy** rather than an apples-to-apples superiority test or definitive disproof of the undeposited 32-biomarker model.
- **Healthy-vs-healthy negative controls undermine cross-disease 5-MAG specificity:** On the authors' exact 5-MAG meta-analysis table (N = 370), 5×5 CV CLR Random Forest reconstructs GD vs. Parkinson's at AUROC **0.9948** (published Fig. S7 reports **0.9731**)—but the exact same reconstructed classifier separates **Hainan Healthy controls vs. Parkinson's at AUROC 0.9992** and **Hainan Healthy controls vs. External Healthy controls (HB) at AUROC 0.998974** (see Figure 1). Separately, raw 19-MAG per-sample totals differ by **87,232.62×** across cohorts; because CLR transformation is scale-invariant per sample, the 0.9990 healthy-vs-healthy separation in CLR space shows substantial cross-cohort separation (which may reflect batch, protocol, or population differences) that undermines disease-specific interpretation rather than being solely a raw-scale artifact.
- **SNP zero-inflation and Results sample-count swap:** **73.39%** (0.733927) of the 15,275-site SNP table consists of exact zeros (conflating bacterial absence with allele-frequency shifts), and the Results prose swaps mild GD I (64) and severe GD II (36) relative to Methods and the released patient metadata table.

### 4. Clinical and editorial implications
For clinicians, neither the 4-modality diagnostic score nor the 5-MAG cross-disease biomarker panel is clinically validated. For editors at *The ISME Journal*, the missing 32-biomarker combined model artifact, unequal evaluation designs across released model files, and 0.9990 healthy-vs-healthy cross-cohort separation warrant formal clarification or correction of the diagnostic biomarker claims.

### 5. What evidence would resolve uncertainty
Validating a GD gut-microbiome diagnostic requires depositing the exact 32-biomarker combined model and evaluating all single- and multi-modal models on identical samples and nested CV folds, alongside harmonized multi-center sequencing cohorts where healthy-vs-healthy negative-control AUROC is verified to remain near 0.50.

### Figure 1 · Cross-Cohort Negative Controls vs. Graves' Disease Discrimination (5-MAG CLR AUROC)

![Figure 1 · Cross-Cohort Negative Controls vs. Graves' Disease Discrimination (5-MAG CLR AUROC)](./figures/fig1_layer1_plain_english.png)

*Dot plot from 0.50 (random chance) to 1.00: using the exact same 5 MAGs in CLR space, healthy Hainan controls separate external Parkinson's (0.9992) and external healthy controls (HB, 0.9990) at AUROCs exceeding both reconstructed GR-vs-PD (0.9948) and published Fig. S7 (0.9731), undermining disease-specific interpretation.*

> [!NOTE]
> **Why the Verdict Is 'Fragile'**
>
> Within-Hainan gut-microbiome alteration reproduces cleanly (adjusted PERMANOVA R² = 0.0625, within-Hainan 5×3 nested CV AUROC 0.949–0.950), but both headline diagnostic biomarker claims are fragile on the released GitHub files: (1) the deposited combined model file is an 8,044-feature 2-fold CV object (N = 162, n = 98 Health-vs-GR) scoring AUROC 0.9261 (ordinary accuracy 70.37%), leaving the claimed 32-biomarker 0.9808 model undeposited and evaluated unequally against the 5-fold MAG file (N = 140, n = 84, AUROC 0.9474); (2) the cross-cohort 5-MAG classifier separates **Hainan Healthy vs. External Healthy controls at AUROC 0.9990**, undermining disease-specific interpretation.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All checks below are computed offline directly from `zhjch321123/Graves_Disease_Microbiome` (`Part_01`–`Part_04`) using pure-Python `rdata` extraction, 399-permutation PERMANOVA, 5×3 nested CV, and 5×5 cross-cohort negative-control CV (see Figure 2).

### Table 2.1 · Saved `.RData` Audit, Cross-Cohort Negative Controls & Within-Cohort Checks

| Artifact / Check | Paper Claim | Executed Audit Result | Key Discrepancy / Control | Status |
| --- | --- | --- | --- | --- |
| **Aitchison PERMANOVA** (N = 162) | R² = 6.08%, p < 0.001 | Marginal **R² = 0.0635** (p = 0.0025); adj. **R² = 0.062527** (p = 0.0025) | Survives Age + BMI + Sex adjustment | Reproduces |
| **Saved Combined `.RData`** | Selected 32-marker AUROC = 0.9808 (0.8821 3-class) | N = 162 (98 H-vs-GR), **2-fold CV**, 8,044 features (`mtry = 89`): **AUROC 0.9261**, OVR **0.8574**, Acc **0.7037** | 32-marker `.RData` not deposited (unresolved artifact discrepancy) | Unresolved discrepancy |
| **Saved Single-Modality MAG `.RData`** | Combined beats single by +4.65–9.90 pts | N = 140 (84 H-vs-GR), **5-fold CV**, 181 features: **AUROC 0.9474**, OVR **0.8848**, Acc **0.7357** | Unequal design vs. combined (N, folds, feature count differ) | Unequal design |
| **5-MAG Cross-Cohort (CLR)** | Published Fig. S7 GD vs. PD AUROC = 0.9731 | Reconstructed GD vs. PD RF AUROC **0.9948** (n = 99) | Neg. ctrl Hainan CO vs. PD **0.9992**; CO vs. Ext HB **0.9990** | Undermines specificity |
| **Cross-Cohort Raw Scale** | Pooled 6-disease meta-analysis (N = 370) | Max-to-min raw 19-MAG sum ratio = **87,232.62×** | Distinct from CLR analysis; GD subset is 36 severe `GR` only | Raw scale mismatch |
| **Within-Hainan Nested CV (5×3)** | Severe GD vs. Healthy discrimination | Species Top-32 AUROC **0.9496** · MAGs Top-32 AUROC **0.9493** (n = 98) | Real within-cohort signal (unvalidated externally) | Within-cohort holds |
| **SNP Matrix & Cohort Swap** | 275 monotonic SNPs; Results GD I = 36, GD II = 64 | SNP matrix **0.733927** (73.39%) exact zeros (15,275 × 162) | Actual `TEST_GROUP`: Ph1 = 64, Ph2 = 36, Health = 62 | Zero-inflation & swap |

### 1. Direct Inspection & Rescoring of All Five Saved `.RData` Models
- **Question answered:** Do the authors' uploaded Random Forest `.RData` files substantiate the published 0.9808 multi-modal AUROC and superiority over single modalities?
- **Unresolved released-artifact discrepancy:** Direct RData inspection of `Part_04/All_all_rf_clf_res.2foldcv.RData` confirms it stores 2-fold CV `ranger` forests trained on all **8,044 features** (`num.independent.variables = 8044`, `mtry = 89`) across N = 162 participants (98 Health-vs-GR), yielding Health-vs-GR AUROC **0.926075**, Health-vs-GS AUROC **0.7448**, 3-class OVR AUROC **0.8574**, and ordinary 3-class accuracy **0.703704**. By contrast, the paper's 0.9808 AUROC refers to a selected 32-biomarker model whose saved `.RData` file is not deposited. Accordingly, this is an **unresolved released-artifact discrepancy** rather than definitive disproof of the undeposited 32-biomarker model.
- **Unequal evaluation designs across saved files:** All four single-modality `.RData` objects (`bins`, `species`, `genes`, `snp`) were evaluated on **N = 140** participants (84 Health-vs-GR) with **5-fold CV**, rather than N = 162 and 2-fold CV. Under its 5-fold design, single-modality MAGs (`bins_rf_clf_res.RData`, 181 features) achieves Health-vs-GR AUROC **0.947385**, Health-vs-GS AUROC **0.8321**, 3-class OVR AUROC **0.8848**, and ordinary accuracy **0.7357** (with `species` AUROC 0.9216, `genes` 0.9324, `snp` 0.9145). Because sample sizes, CV folds, and feature counts differ across the saved files, direct superiority cannot be claimed under identical evaluation conditions.

### 2. Cross-Cohort 5-MAG Negative Controls, Raw Scale vs. CLR, & Within-Hainan Signal
- **Cross-cohort negative controls:** On `Part_04/Disease_meta_analysis.xlsx` (N = 370; 5 MAGs `BIN0001`, `BIN0002`, `BIN0019`, `BIN0049`, `BIN0065`), 5×5 CV reconstructs GD (`GR`, n = 36 severe only, 0 mild `GS`) vs. pooled Parkinson's (n = 63; total n = 99) at RF AUROC **0.9948** in CLR space (**0.9939** raw)—higher than the published Fig. S7 estimate of **0.9731**. Crucially, in CLR space the exact same classifier separates **Hainan Healthy controls from Parkinson's** (n = 125) at RF AUROC **0.9992** and **Hainan Healthy controls from External Healthy controls (HB)** (n = 92) at AUROC **0.998974**—both exceeding CLR GD-vs-PD (**0.9948**). In raw abundance space, Hainan Healthy vs. External Healthy reaches **0.9943** (exceeding raw GD-vs-PD **0.9939**), while Hainan Healthy vs. Parkinson's reaches **0.9899** (0.989872, slightly below raw GD-vs-PD **0.9939**) (see Figure 2). This demonstrates substantial cross-cohort separation that undermines disease-specific interpretation, without excluding non-batch cohort differences (such as geography, diet, or recruitment).
- **Distinguishing raw scale from transformed-feature separation:** Across the 19 raw MAG rows, mean per-sample sums vary by **87,232.62×** between the highest and lowest cohorts. Because centered log-ratio (CLR) transformation removes per-sample multiplicative scaling, the raw cohort-scale discrepancy did **not** cause the 0.9990 CLR negative-control separation; rather, both raw-scale heterogeneity and transformed-feature compositional differences separate cohorts independently of Graves' disease.
- **What genuinely holds:** Within Hainan alone, three-group Aitchison PERMANOVA (62 healthy, 64 mild, 36 severe; N = 162) survives covariate adjustment for Age (KW p = 0.0307), BMI (p = 0.0065), and Sex (p = 0.2551) with incremental three-group partial R² = **0.062527** (p = 0.0025, 399 permutations), and strict 5×3 nested CV (`GR` vs. `CO`, n = 98) achieves AUROC **0.9496** (species top-32) and **0.9493** (MAGs top-32; see Figure 2).
- **SNP zero-inflation:** `Part_03/SNP_profile.xlsx` (15,275 sites × 162 samples) has an exact-zero fraction of **0.733927** (73.39%), conflating species/coverage dropout with allele-frequency shifts across the 3,267 FDR-significant monotonic sites.

### Figure 2 · Cross-Cohort Negative Controls vs. Within-Hainan Nested CV & Saved .RData Models

![Figure 2 · Cross-Cohort Negative Controls vs. Within-Hainan Nested CV & Saved .RData Models](./figures/fig2_layer2_batch_negative_control.png)

*Left (0.50–1.00 AUROC): Cross-cohort negative controls reach AUROC ~0.999 in scale-invariant CLR space, alongside published Fig. S7 (0.9731) and reconstructed GR-vs-PD (0.9948). Right (0.50–1.00): Top 4 rows show binary severe-vs-healthy AUROC (0.50 = chance), where within-Hainan 5×3 nested CV holds (0.949–0.950) and saved .RData files differ in design (MAGs 5-fold n = 84 AUROC 0.947 vs. combined 2-fold n = 98 8,044-feature AUROC 0.926). Separated below the divider is ordinary 3-class accuracy for the saved combined model (0.704; uniform 3-class chance = 0.333, not 0.50).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All 92 computed metrics below are deterministically reproduced offline by `uv run --frozen python case_11/reproduce_audit.py` (`audit_metrics.json`) directly on `zhjch321123/Graves_Disease_Microbiome` in `data/case_11/` (SHA-256 checksums pinned in `data_manifest.json`).

### 1. Input Artifacts, Provenance & Validation-Design Notes
- **Manuscript:** Zhu et al., *The ISME Journal* 15, 3399–3413 (2021), DOI `10.1038/s41396-021-01016-7`, PMCID `PMC8528855` (unretracted independent control).
- **Released `.RData` architecture (`Part_04/*.RData`):** Direct inspection of `All_all_rf_clf_res.2foldcv.RData` verifies 2-fold CV `ranger` models trained on all 8,044 concatenated features (`num.independent.variables = 8044`, `mtry = 89`, N = 162, n = 98 Health-vs-GR). The four single-modality `.RData` objects (`bins`, `species`, `genes`, `snp`) each use 5-fold CV on N = 140 (n = 84 Health-vs-GR). No `.RData` object for the paper's selected 32-biomarker combined model is deposited.
- **Model specifications:** Within-Hainan 5×3 nested `RandomForestClassifier(n_estimators=200, random_state=42)` with strictly in-fold top-32 feature selection (`GR` vs. `CO`, n = 98); cross-cohort 5×5 CV `RandomForestClassifier(200)` and `StandardScaler + LogisticRegression(max_iter=1000)` in CLR and raw space; 399-permutation marginal and partial PERMANOVA (`seed=42`).

### 2. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_11
uv run --frozen python case_11/reproduce_audit.py
uv run --frozen python case_11/make_figures.py
```

### Table 3.1 · Structured Cohort Accounting and Meta-Analysis Subsets

| Cohort / Subset | Source Artifact | Sample Count & Breakdown | Analytical Role & Notes |
| --- | --- | --- | --- |
| Hainan discovery cohort | `Part_01/Grave_patients_Infro.xlsx` | N = 162 (62 Health, 64 Ph1 mild GD I, 36 Ph2 severe GD II) | PERMANOVA, SNP zero-inflation; Results prose swaps 64 and 36 |
| Hainan severe GD vs. Healthy | `Part_02/` species & MAG tables | n = 98 (36 severe `GR`, 62 Healthy `CO`) | 5×3 nested CV (top-32 & full) and within-Hainan 5-MAG baseline |
| Cross-disease meta-analysis | `Part_04/Disease_meta_analysis.xlsx` | N = 370 across 6 cohorts (`GR` = 36 severe only, 0 mild `GS`) | Raw 19-MAG cohort scale ratio = 87,232.62× |
| Cross-cohort GD vs. PD | `Disease_meta_analysis.xlsx` (5 MAGs) | n = 99 (36 severe `GR`, 63 pooled PD) | 5×5 CV CLR RF AUROC = 0.9948 (published Fig. S7 = 0.9731) |
| Negative controls (CO vs. PD / CO vs. Ext HB) | `Disease_meta_analysis.xlsx` (5 MAGs) | n = 125 (62 CO vs. 63 PD); n = 92 (62 CO vs. 30 Ext HB) | CLR RF AUROC = 0.9992 (CO vs. PD) and 0.998974 (CO vs. HB) |

### Table 3.2 · Saved `.RData` Denominators, Validation Designs & Performance Metrics

| Saved `.RData` File | Design (N total / H-vs-GR / Folds / Features) | Health vs. GR AUROC | 3-Class OVR AUROC & Ordinary Accuracy |
| --- | --- | --- | --- |
| Combined (`All_all_rf_clf_res.2foldcv.RData`) | N = 162 / n = 98 / 2-fold / 8,044 (`mtry = 89`) | 0.926075 | OVR AUROC 0.857373 · Accuracy 0.703704 |
| MAGs (`bins_rf_clf_res.RData`) | N = 140 / n = 84 / 5-fold / 181 | 0.947385 | OVR AUROC 0.884779 · Accuracy 0.735714 |
| Species (`species_rf_clf_res.RData`) | N = 140 / n = 84 / 5-fold / 2,831 | 0.921556 | OVR AUROC 0.873565 · Accuracy 0.721429 |
| Genes (`genes_rf_clf_res.RData`) | N = 140 / n = 84 / 5-fold / 1,054 | 0.932398 | OVR AUROC 0.819161 · Accuracy 0.578571 |
| SNPs (`snp_rf_clf_res.RData`) | N = 140 / n = 84 / 5-fold / 3,978 | 0.914541 | OVR AUROC 0.808921 · Accuracy 0.678571 |
| Paper 32-biomarker model (undeposited) | Not deposited in repository | 0.9808 (reported) | Reported 3-class AUROC 0.8821 (unresolved artifact discrepancy) |

### Table 3.3 · Key Computed Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification / Notes |
| --- | --- | --- | --- |
| Aitchison PERMANOVA (marginal → adjusted) | `aitchison_permanova_r2` / `aitchison_permanova_adj_r2` | 0.063474 / 0.062527 | Both p = 0.0025 (399 perms, incremental 3-group N = 162; Bray-Curtis = 0.092851) |
| Cross-cohort 5-MAG CLR RF AUROC | `clr_gd_vs_pd_rf_auc` / `clr_neg_hainan_co_vs_pd_rf_auc` / `clr_neg_hainan_co_vs_ext_hb_rf_auc` | 0.994817 / 0.999231 / 0.998974 | Published Fig. S7 GD vs. PD = 0.9731; raw ratio = 87,232.62× |
| Within-Hainan 5×3 nested CV AUROC (Species / MAGs Top-32) | `nested_species_top32_infold_auc` / `nested_mags_top32_infold_auc` | 0.949645 / 0.949252 | n = 98 (`GR` vs. `CO`); full CLR = 0.956578 / 0.938408 |
| SNP exact-zero fraction & monotonic sites | `snp_exact_zero_fraction` / `snp_fdr_monotonic_sites` | 0.733927 / 3,267 | 15,275 sites × 162 samples (`Part_03/SNP_profile.xlsx`) |
