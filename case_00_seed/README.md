# Microbiome Analyses of Blood and Tissues Suggest Cancer Diagnostic Approach (Retracted Seed Paper)

**Independent Audit Brief · `CASE_00`** — **Retracted Seed Paper · Root-Cause Audit**

*Retracted seed dataset fails across sequencing centers and lab methods. Only a few known tumor pathogens replicate cleanly.*

- **Paper:** Poore et al., Nature (2020) · Retracted June 26, 2024 (doi:10.1038/s41586-024-07656-x)
- **DOI:** [10.1038/s41586-020-2095-1](https://doi.org/10.1038/s41586-020-2095-1)
- **Full Text:** [PMC7500457](https://pmc.ncbi.nlm.nih.gov/articles/PMC7500457/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_00_poore_2020_audit_brief.pdf](./case_00_poore_2020_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_00
uv run python case_00_seed/reproduce_audit.py
uv run python case_00_seed/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Fake controls alone** | `57.4% accurate` | Three adjusted artificial control columns predicted 32 cancers (chance-corrected score 0.55: 0 chance, <0 possible, 1 perfect). |
| **Lab batch vs. cancer** | `79% to 92%` | Share of microbe groups where sequencing center or joint lab batch had higher one-way R² than cancer type. |
| **New centers & DNA** | `Near random` | Independent refit models fell to near-chance on unseen sequencing centers and on DNA from the same tumor specimen. |

> [!CAUTION]
> **What did we find?**
>
> The retracted 2020 Nature study released large public tables of microbe counts from cancer patients that are still reused by follow-up studies. Our audit confirms that its pan-cancer diagnostic signal is heavily shaped by label leakage during data adjustment and differences across sequencing centers (the labs that ran the DNA/RNA machines, distinct from the hospitals where patients received care), while real tumor pathogens replicate cleanly in raw counts.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Every human body hosts trillions of bacteria and viruses. In 2020, researchers asked whether tiny traces of microbial genetic material found inside tumor and blood samples could act as a universal fingerprint to tell **32 different types of cancer** apart.

The original paper reported near-perfect accuracy and released large public tables of microbial counts so other scientists could reuse them. Although *Nature* retracted the paper in June 2024 after outside researchers uncovered major technical errors, those pre-computed tables remain widely reused in unretracted follow-up studies. This root-cause audit directly re-tests the original public tables to see what failed—and what genuine biology actually survived.

### What was measured and how

The study re-analyzed **17,625 tumor and blood genetic sequencing samples** from **10,183 patients** across **32 cancer types** collected by a major US cancer-genomics project. About three-quarters of those samples came from one genetic reading method (measuring active RNA messages, 12,976 samples) and one-quarter came from another method (reading whole DNA genomes, 4,649 samples), processed across **8 different sequencing centers**.

Two different microbial counting pipelines were applied to the leftover non-human genetic fragments:

- A broader counting table covering **17,625 samples** and **1,993 microbial groups** (with 60% of all entries equal to zero).
- A second, stricter counting table covering **13,517 samples** and **1,594 microbial groups** (with 97% of all entries equal to zero).

Because different sequencing centers and lab instruments introduce technical noise, the authors ran a mathematical adjustment step meant to remove lab differences, and then created several filtered versions meant to strip out laboratory contaminants. Note that **sequencing centers** are the specialized genome labs that processed the samples—not the local hospitals or clinics where patients received care.

### Key concepts and numbers, explained

A few everyday ideas make it easy to follow what went wrong:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Sequencing center / lab batch effect** | Systematic technical differences caused by which genome sequencing lab (distinct from the hospital where a patient was treated), machine, or assay processed a sample—not by the patient's cancer. If Lab A mostly sequences brain tumors and Lab B mostly sequences lung tumors, a computer can recognize the lab instead of the cancer. |
| **Data leakage** | When the answer key (the patient's cancer type) accidentally enters the data before the computer is tested. Even blank or fake columns can absorb hidden hints of the answer. |
| **Fake control columns (spike-ins)** | Five artificial placeholder columns added by the original authors to test whether their contaminant filter worked. Because they are synthetic, they contain zero real cancer biology and should never predict cancer type. |
| **Empty (zero-read) cells** | Entries in the table where zero microbial fragments were detected in a patient's sample. Before adjustment, they are all flat zeros; after a supervised adjustment, they carry numeric shifts linked to cancer type. Masking nonzero cells with training medians still preserves *where* detections occurred, so we compare directly against a simple detected/not-detected baseline. |
| **Same-specimen cross-method check** | Testing whether an independent model trained on RNA readings of tumors still works on DNA readings taken from the exact same physical tumor specimen. Real tumor microbes should show up in both. |
| **Chance-corrected classification score (MCC)** | A summary score (Matthews Correlation Coefficient) where **0** means chance-level guessing, **negative values (< 0)** are possible when predictions are worse than chance, and **1** means perfect classification. |

### What our audit found

Re-testing the exact public tables released with the 2020 paper with an independent Random Forest refit (distinct from the paper's originally published models) uncovered four clear failures—alongside one important bright spot:

1. **Fake control columns and adjusted empty cells carried hidden cancer labels.** During the authors' batch-adjustment step, cancer type was fed in as a protected label across the entire dataset. That step stamped cancer-specific shifts onto **three adjusted artificial control columns** and onto cells that originally held **zero detected microbes**. Those three fake columns alone reached **57.44% accuracy (MCC 0.5526)** across 32 cancers (and **50.10%**, MCC **0.4684**, inside a single sequencing center), whereas a total-read-count baseline scored only **6.89%** (MCC **0.0109**). Similarly, when we masked all nonzero cells with training-fold medians—which still preserves where detections occurred—the adjusted zero cells scored substantially higher than a simple detected/not-detected binary comparator (MCC **0.7637 vs. 0.5533** on the stricter table), showing leaked cancer-label signal above and beyond detection patterns alone.
2. **Sequencing-center and lab-batch differences outweighed cancer type.** In the RNA portion of the dataset, **not a single one of the 32 cancer types** was sequenced at more than one center, permanently linking lab identity to cancer type. Even in the DNA portion—where 18 of 24 cancer types were sequenced at multiple centers—sequencing center had higher ordinary one-way variance explained (R²) than cancer type for **78.80%** of active microbial groups (**1,543/1,958**; adjusted R² wins **84.83%**, **1,661/1,958**; median adjusted R² **0.2792 vs. 0.1590**). Across all 17,625 samples, joint lab batch (center, assay, and sequencing platform combined) beat cancer type on ordinary R² for **92.17%** of groups (**1,837/1,993**; adjusted R² wins **94.43%**, **1,882/1,993**; median adjusted R² **0.3512 vs. 0.1008**).
3. **Independent refit predictions collapsed on held-out sequencing centers and on DNA from the same tumor specimen.** Using the authors' cleaned table (`All-Putative`), our independent Random Forest refit scored **68.96% accuracy** (MCC **0.6721**) in grouped DNA testing (**4,649** rows across **24** cancer types), but dropped to **7.82% accuracy** (MCC **0.0231**) on **4,069** eligible held-out sequencing-center rows (**18** multi-center cancer types, trained on other centers after patient exclusion and restricted to labels present in training), and to **6.72% accuracy** (MCC **0.0224**) on **2,382** DNA rows from **2,143** shared specimen IDs when trained on RNA and tested on DNA from the same physical specimen.
4. **Real tumor pathogens did replicate—yet strict filtering deleted them.** In **157 head-and-neck tumors** measured with both RNA and DNA, two well-known tumor-associated microbes—human papillomavirus (HPV) and *Fusobacterium*—agreed strongly between both lab methods in the raw counts. Meanwhile, the typical microbe in the giant table showed virtually zero agreement between RNA and DNA. Worse still, the paper's strictest contaminant filter accidentally deleted **both** genuine pathogens while keeping **three of the five fake control columns**.

> [!NOTE]
> **What should I take away?**
>
> The retracted 2020 dataset does not support a portable 32-cancer microbial diagnostic across sequencing centers or lab assays. In our independent refit, strong within-center scores reflected sequencing-center and assay batch structure plus a supervised adjustment step that leaked cancer labels into adjusted empty cells and artificial control columns.
>
> Genuine tumor pathogens such as HPV and *Fusobacterium* do replicate cleanly in raw counts, showing that real microbial signals can be measured when strict controls are used. Any downstream study that reuses the adjusted tables from this 2020 release inherits its core flaws.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This root-cause audit independently re-evaluates the unmodified TCGA microbial matrices released by *Poore et al.* (*Nature*, 2020; PMC7500457; retracted June 26, 2024 following *Gihawi et al.*, *mBio*, 2023). It establishes the baseline failure mechanisms for the **9 unretracted TCGA-reuse downstream studies (Cases 01–09)** and contrasts them against **2 non-TCGA control studies (Cases 10–11)** in this cluster.

### 1. Clinical and scientific question
Can microbial sequencing reads extracted from TCGA tumor and blood cohorts reliably classify 32 human cancer types across sequencing centers (genomic processing labs, distinct from clinical care hospitals) and sequencing assays—and are the publicly released Voom-SNM adjusted matrices safe for downstream biomarker discovery?

### 2. What held up
- **Known tumor pathogens replicate cleanly across assays in raw counts:** In 157 paired TCGA head-and-neck squamous cell carcinoma (HNSC) primary tumors with both RNA-Seq and whole-genome DNA sequencing (WGS), raw counts of *Alphapapillomavirus* (HPV, Spearman ρ = +0.506) and *Fusobacterium* (ρ = +0.811) show strong cross-assay concordance.
- **In-distribution classification is high within shared sequencing centers:** Within the same TCGA sequencing centers, our independent patient-grouped Random Forest refit (distinct from Poore et al.'s published gradient-boosted models) achieves high in-distribution skill (MCC 0.672–0.764 on WGS; All-Putative 68.96% accuracy on 4,649 rows / 24 cancer types), confirming why internal cross-validation looked compelling.

### 3. What invalidates the headline claim
- **Supervised batch adjustment leaked cancer labels into empty cells and synthetic spike-ins:** Because the authors' Voom-SNM pipeline protected cancer type across the full dataset, **3 of 5 adjusted synthetic pseudo-contaminant columns** alone reach **57.44% accuracy (MCC 0.5526)** across 32 cancers and **50.10% (MCC 0.4684)** within a single center (UNC), compared with a within-UNC library-size baseline of 6.89% (MCC 0.0109; see Figure 1). Masking nonzero raw counts with training-fold Voom medians still preserves where detections occurred (so we compare directly against raw binary presence/absence rather than attributing all predictive signal solely to leaked labels); even so, masked Voom values at raw-zero cells exceed raw binary presence/absence on both SHOGUN (MCC **0.7637 vs. 0.5533**, Δ = +0.2104) and Kraken-Full (MCC **0.5478 vs. 0.4449**, Δ = +0.1029).
- **Technical batch variance dwarfs cancer biology:** In TCGA RNA-Seq (N = 12,976), **0 of 32 cancer types** were sequenced at more than one center, completely confounding center and cancer type. Even in WGS (N = 4,649; 18/24 multi-center cancers), sequencing center (6 levels; 5 between-group df) beats cancer type (24 levels; 23 df) on ordinary one-way R² for **78.80%** of active genera (**1,543/1,958**; adjusted R² wins **84.83%**, **1,661/1,958**; median adjusted R² **0.2792 vs. 0.1590**). Across all 17,625 samples, joint batch combining **center, assay, and platform** (18 levels; 17 df) beats cancer type (32 levels; 31 df) on ordinary R² for **92.17%** of genera (**1,837/1,993**; adjusted R² wins **94.43%**, **1,882/1,993**; median adjusted R² **0.3512 vs. 0.1008**). Separate marginal one-way R² comparisons demonstrate stronger technical association without causally apportioning variance.
- **Total collapse across sequencing centers and across assays on the same specimen:** On All-Putative, our independent Random Forest refit drops from **68.96% accuracy** (MCC **0.6721**) in grouped WGS testing (4,649 rows / 24 types) to **7.82% accuracy** (MCC **0.0231**) on **4,069** eligible held-out sequencing-center rows (**18** multi-center types, trained on other centers after patient exclusion and restricted to training-supported labels; across all three matrices, LOCO MCC is **0.0077–0.0922**). When trained on RNA-Seq and tested on WGS from matched specimens, All-Putative drops to **6.72% accuracy** (MCC **0.0224** on **2,382** WGS rows from **2,143** shared specimen IDs; across all three matrices, MCC **−0.0115 to 0.0760**; see Figure 1).
- **Decontamination tiers delete real pathogens while keeping leaked spike-ins:** Across the 1,406 biological genera in All-Putative, genome-wide paired RNA-vs-WGS median correlation is near zero (raw ρ = +0.0033). Meanwhile, All-Putative drops *Fusobacterium* while retaining all 5 synthetic spike-ins, and Most-Stringent (176 features) deletes **both** HPV and *Fusobacterium* while keeping 3 of 5 synthetic spike-ins.

### 4. Clinical and editorial implications
For clinicians and biotech evaluators, Poore et al.'s pan-cancer microbial diagnostic model has **zero demonstrated portability** across sequencing centers or assays. For journal editors, retraction of the 2020 seed paper did not automatically correct downstream papers that downloaded its pre-computed Voom-SNM or un-decontaminated Kraken/SHOGUN tables; unretracted follow-up studies reusing these matrices (audited in Cases 01–09) require independent scrutiny.

### 5. What evidence would resolve uncertainty
Credible tumor-microbiome diagnostics require raw, human-depleted sequencing reads processed with stringent host-genome filtering, strict batch-and-center-disjoint external validation (never full-dataset supervised batch correction), positive-control pathogen benchmarking, and prospective multi-center sample collection with matched negative extraction blanks.

### Figure 1 · Plain-English Summary: Independent Refit vs. Adjusted Fake Controls

![Figure 1 · Plain-English Summary: Independent Refit vs. Adjusted Fake Controls](./figures/fig1_layer1_plain_english.png)

*Chance-corrected classification scores (MCC: 0 = chance, <0 possible, 1 = perfect) from our independent Random Forest refit on Poore et al.'s Voom-SNM tables. Grouped WGS testing (4,649 rows, 24 cancers) scores 0.67 (68.96% accuracy), yet 3 adjusted fake control columns alone score 0.55 (57.44% accuracy). Held-out sequencing centers (4,069 eligible rows, 18 multi-center cancers: MCC 0.02, 7.82% accuracy) and same-specimen RNA → DNA (2,382 rows from 2,143 shared specimen IDs: MCC 0.02, 6.72% accuracy) fall to the total read-count floor (0.01).*

> [!NOTE]
> **Why This Case Is Marked 'Retracted Seed Paper · Invalidated'**
>
> Poore et al. (2020) was retracted by *Nature* on June 26, 2024. Our independent reanalysis confirms all four root-cause failure modes directly on the unmodified public tables: supervised Voom-SNM target leakage into raw-zero cells and synthetic spike-ins, severe sequencing-center batch dominance, complete collapse under cross-center WGS LOCO and same-specimen RNA→WGS transfer, and paradoxical decontamination filtering that discards validated pathogens while keeping synthetic controls.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All diagnostics below were executed offline on the unmodified Poore et al. (2020) Kraken (17,625 × 1,993) and SHOGUN (13,517 × 1,594) matrices and all five Kraken Voom-SNM decontamination tiers using deterministic 3-fold patient-grouped cross-validation (`GroupKFold` on `case_uuid`, 100-tree Random Forest) with in-fold imputation (see Figures 2 and 3).

### Table 2.1 · Root-Cause Diagnostic Checks on the Unmodified Poore et al. (2020) Matrices

| Diagnostic Test | Matrix / Cohort | Control / In-Distribution | Audit Result | Interpretation |
| --- | --- | --- | --- | --- |
| **3 of 5 Synthetic Spike-Ins Only** | Most-Stringent (N = 17,625 / UNC N = 10,835) | Within-UNC read-count baseline: MCC **0.0109** (6.89% ACC) | All samples: MCC **0.5526** (57.44%); Within UNC: MCC **0.4684** (50.10%) | Supervised Voom-SNM injects cancer labels into synthetic control columns |
| **SHOGUN-Voom Raw-Zeros Masking** | SHOGUN-Voom (13,517 × 1,594; 97.33% raw zeros) | Raw binary presence/absence: MCC **0.5533** (57.94%) | In-fold median-masked Voom: MCC **0.7637** (77.70%, Δ = +0.2104) | Voom zero-cell values add +0.2104 MCC above retained detection mask |
| **Kraken-Voom-Full Raw-Zeros Masking** | Kraken-Voom-Full (17,625 × 1,795; 55.68% raw zeros) | Raw binary presence/absence: MCC **0.4449** (47.33%) | In-fold median-masked Voom: MCC **0.5478** (57.04%, Δ = +0.1029) | Same excess above binary detection mask occurs in Kraken Voom-SNM |
| **Batch vs. Cancer-Type Variance** | Kraken-Raw log1p (WGS N = 4,649; All N = 17,625) | Levels (df): 6 vs. 24 (5 vs. 23); 18 vs. 32 (17 vs. 31) | Ordinary R² wins: WGS **78.80%** (adj. R² wins 84.83%, med. **0.279 vs. 0.159**); All **92.17%** (adj. R² wins 94.43%, med. **0.351 vs. 0.101**) | Marginal batch R² exceeds cancer despite fewer levels/df |
| **Patient-Disjoint WGS-Only LOCO** | 18 multi-center WGS cancers (Kraken N = 4,069; SHOGUN N = 3,078) | Grouped WGS refit (24 types, N = 4,649/3,434): MCC **0.6886** / **0.6721** / **0.7642** | LOCO MCC: Kraken-Raw **0.0077**, All-Putative **0.0231** (7.82% ACC), SHOGUN-Voom **0.0922** | Models fail to transfer across sequencing centers |
| **Same-Specimen Cross-Assay (RNA→WGS)** | Matched `sample_uuid` (Kraken N = 2,382 rows / 2,143 IDs; SHOGUN N = 1,575) | Biological invariance on identical tissue | RNA→WGS MCC: Kraken-Raw **−0.0115**, All-Putative **0.0224** (6.72% ACC), SHOGUN-Voom **0.0760** | Signatures are assay-specific on matched specimens |
| **Paired HNSC Positive Controls** | TCGA-HNSC Primary Tumors (n = 157 RNA + WGS) | Genome-wide median raw ρ = **+0.0033** (5.03% > 0.2) | Raw log-CPM: `Alphapapillomavirus` ρ = **+0.5059**; `Fusobacterium` ρ = **+0.8107** | Real pathogens replicate cleanly; genome-wide matrix does not |
| **Decontamination Tier Audit** | All 5 Kraken Voom-SNM tiers vs. Raw (1,993) | Retain real pathogens, remove 5 spike-ins | `All-Putative` drops `Fusobacterium`; `Most-Stringent` (176) drops **both** while keeping **3/5** spike-ins | Filtering removes validated pathogens while preserving leaked controls |

### 1. Supervised Normalization Target Leakage (Spike-Ins & Raw-Zero Cells)
- **Question answered:** Did Poore et al.'s Voom-SNM normalization inject cancer-type label information into biologically empty features?
- **Functional mechanism before notation:** Supervised Normalization of Microarrays (SNM) fits a linear adjustment model across the entire dataset while explicitly protecting a biological variable (`disease_type`). When a feature has zero reads across nearly all samples—or is a purely synthetic control column—subtracting batch effects while preserving group means assigns distinct non-zero residual values to each cancer type. Any classifier trained on the adjusted matrix can then read back the cancer label directly from cells that originally held zero microbial reads.
- **What we tested and found:** First, we isolated the **3 synthetic spike-in columns** retained inside `Most-Stringent-Filtering` (`contaminant*`) and ran 3-fold patient-grouped CV across all 17,625 samples (MCC **0.5526**, ACC 57.44%) and strictly within a single sequencing center (UNC, N = 10,835, 28 cancers: MCC **0.4684**, ACC 50.10%), compared to a within-UNC total read-count baseline of MCC **0.0109** (ACC 6.89%). Second, we masked every non-zero raw microbial count—replacing non-zero cells with the training-fold Voom column median. Because median masking still preserves information about *where* detections occurred (the binary detection mask), we benchmark it directly against raw binary presence/absence rather than attributing all predictive signal exclusively to leaked labels. On SHOGUN (97.33% raw zeros), median-masked Voom values achieved MCC **0.7637**, exceeding raw binary presence/absence (**0.5533**) by **+0.2104**. On Kraken-Voom-Full (55.68% raw zeros), median-masked Voom achieved MCC **0.5478** vs. **0.4449** for raw binary presence (+0.1029; see Figure 2).

### 2. Structural Cohort Confounding & Variance Decomposition
- **Question answered:** Does microbial variation in TCGA track cancer biology or sequencing-center/assay/platform batch structure?
- **What we found:** In TCGA RNA-Seq (N = 12,976), **0 of 32 cancer types** were sequenced at two or more centers, making center and cancer type mathematically inseparable. Furthermore, **37.87%** of the 10,183 unique patients contribute ≥2 samples across tissue, blood, or assays, so ungrouped random splits leak patient identity across folds. Running vectorized one-way ANOVA on `log1p(Kraken-Raw)` within WGS (N = 4,649; 1,958 active genera) shows that 6 sequencing-center levels (5 between-group df) exceed 24 cancer-type levels (23 df) on **ordinary one-way R²** for **78.80%** of genera (**1,543/1,958**; **adjusted R²** wins **84.83%**, **1,661/1,958**; median adjusted R² **0.2792** vs. **0.1590**). Across all 17,625 samples, 18 joint batch levels combining **center, assay, and platform** (17 df) exceed 32 cancer-type levels (31 df) on **ordinary one-way R²** for **92.17%** of genera (**1,837/1,993**; **adjusted R²** wins **94.43%**, **1,882/1,993**; median adjusted R² **0.3512** vs. **0.1008**; see Figure 2). Because these are separate marginal one-way associations, they show stronger technical association without causally apportioning variance between batch and biology.

### 3. Cross-Center (WGS LOCO) & Same-Specimen Cross-Assay Transfer Collapse
- **Question answered:** Do pan-cancer classifiers trained on Poore et al.'s matrices generalize to unseen sequencing centers or to DNA from the exact same physical tissue specimen?
- **What we changed and why it matters:** To remove assay confounding completely, we restricted leave-one-center-out (LOCO) validation to the **18 multi-center WGS cancer types**, strictly excluded any patient appearing in the held-out center from the training fold, and restricted test evaluation to labels supported in the training fold. Whereas our independent patient-grouped WGS Random Forest refit achieves MCC **0.6886** (Kraken-Raw), **0.6721** (Kraken All-Putative; **68.96%** ACC on **4,649** rows / **24** types), and **0.7642** (SHOGUN-Voom), patient-disjoint WGS LOCO collapses to **0.0077**, **0.0231** (**7.82%** ACC on **4,069** eligible rows / **18** types), and **0.0922**, respectively (see Figure 3). Similarly, training on RNA-Seq and testing on WGS matched by `sample_uuid` collapses to MCC **−0.0115** (Kraken-Raw), **0.0224** (All-Putative; **6.72%** ACC on **2,382** WGS rows from **2,143** shared specimen IDs), and **0.0760** (SHOGUN-Voom), confirming that the learned features are assay- and center-specific artifacts.

### 4. Paired HNSC Positive Controls & Decontamination Paradox
- **Question answered:** Is there any genuine microbial signal in TCGA raw counts, and did Poore et al.'s decontamination tiers preserve it?
- **What we found:** Across 157 TCGA-HNSC primary tumors with paired RNA-Seq and WGS, raw log-CPM counts of `Alphapapillomavirus` (HPV, ρ = **+0.5059**, p = 1.40×10⁻¹¹) and `Fusobacterium` (ρ = **+0.8107**, p = 7.20×10⁻³⁸) replicate strongly across assays, whereas the 1,351 non-zero biological genera in `All-Putative` have a genome-wide median raw correlation of **+0.0033** (only 5.03% exceed ρ = 0.2). Yet `All-Putative` deletes `Fusobacterium` while keeping 5/5 synthetic spike-ins, and `Most-Stringent` deletes **both** HPV and `Fusobacterium` while keeping 3/5 spike-ins (see Figure 4).
- **Scope boundary:** This audit evaluates the published count and Voom-SNM matrices directly; it does not re-align raw TCGA BAM/FASTQ files against updated human reference genomes (such as T2T-CHM13), which *Gihawi et al.* (2023) independently showed further removes human-read misclassification.

### Figure 2 · Supervised Voom-SNM Leakage & Marginal Technical Batch Variance

![Figure 2 · Supervised Voom-SNM Leakage & Marginal Technical Batch Variance](./figures/fig2_layer2_leakage_and_batch.png)

*Left: Median-masked Voom values at raw-zero cells (which still retain where detections occurred) exceed raw binary presence/absence (+0.210 on SHOGUN, +0.103 on Kraken-Full), and 3 synthetic spike-ins score MCC 0.468 even within a single sequencing center (UNC). Right: Median one-way ANOVA adjusted R² for marginal batch vs. cancer type (0.279 vs. 0.159 in WGS across 6 center levels / 5 df vs. 24 cancer levels / 23 df; 0.351 vs. 0.101 overall across 18 center-assay-platform levels / 17 df vs. 32 cancer levels / 31 df). Ordinary one-way R² is higher for batch in 78.8% (1,543/1,958) of WGS genera and 92.2% (1,837/1,993) overall (adjusted R² wins: 84.8% and 94.4%).*

### Figure 3 · Cross-Center (WGS LOCO) & Cross-Assay Collapse Across All 3 Matrices

![Figure 3 · Cross-Center (WGS LOCO) & Cross-Assay Collapse Across All 3 Matrices](./figures/fig3_layer2_transfer_collapse.png)

*In-distribution WGS CV (MCC 0.67–0.76) collapses to near-zero under patient-disjoint WGS LOCO and same-patient/same-specimen RNA → WGS across Kraken-Raw, Kraken-Voom All-Putative, and SHOGUN-Voom.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All 180 computed metrics below are deterministically reproduced offline by `uv run --frozen python case_00_seed/reproduce_audit.py` on unmodified public CSVs in `data/case_00/` (SHA-256 checksums pinned in `data_manifest.json`) and written to `audit_metrics.json` and `intermediate_results.json` (see Figure 4).

### 1. Input Artifacts & Provenance
- **Manuscript:** Poore et al., *Nature* 579, 567–574 (2020), DOI `10.1038/s41586-020-2095-1`, PMCID `PMC7500457`; Retraction Note (June 26, 2024), DOI `10.1038/s41586-024-07656-x`.
- **Unmodified source matrices:** `Metadata-TCGA-Kraken-17625-Samples.csv`, `Kraken-TCGA-Raw-Data-17625-Samples.csv` (17,625 × 1,993), five Kraken Voom-SNM tiers (`Full`, `Likely-Contaminants-Removed`, `All-Putative-Contaminants-Removed`, `Plate-Center-Filtering`, `Most-Stringent-Filtering`), `Metadata-TCGA-All-18116-Samples.csv`, and SHOGUN matrices (`SHOGUN-TCGA-Raw`, `SHOGUN-TCGA-Voom-SNM-Quantile`, 13,517 × 1,594).
- **Synthetic spike-in columns:** `contaminant1Harvard` through `contaminant5RandomSpikes1000` (5 total columns injected by Poore et al.).

### 2. Model Specifications & Audit Design
- **Classifier & cross-validation:** `RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)` evaluated under 3-fold `GroupKFold` grouped on `case_uuid` (patient-disjoint). Primary multiclass metric: Matthews Correlation Coefficient (MCC) alongside accuracy (ACC).
- **Zero-only masking test (`_eval_group_cv_zeros_only`):** Within each training fold, computes column-wise medians of the Voom-SNM matrix on training rows and replaces every cell where `raw_count > 0` (in both train and test) with that training-fold median. Because this preserves where detections occurred (the binary detection mask), performance is compared directly against raw binary presence/absence (`raw_count > 0`).
- **WGS-only LOCO (`_eval_wgs_loco`):** Restricts to WGS samples from the 18 cancer types present at ≥2 sequencing centers; for each held-out `data_submitting_center_label`, excludes all training rows sharing any `case_uuid` with the held-out center. *(Note: MD Anderson RPPA holds only 11 samples across 5 cancers and is flagged separately in Figure 4.)*
- **Same-specimen & same-patient cross-assay transfer (`_eval_cross_assay_same_patient`):** Trains on RNA-Seq and evaluates on WGS matched by `sample_uuid` (same physical specimen) or `case_uuid` (same patient), plus disjoint `WGS → RNA`.

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_00_seed
uv run --frozen python case_00_seed/reproduce_audit.py
uv run --frozen python case_00_seed/make_figures.py
```

### Table 3.1 · Cohort Accounting & Decontamination Tier Inventory

| Decontamination Tier | Total Features | % of Raw | Synthetic Spike-Ins Kept | Retains HPV | Retains Fusobacterium |
| --- | --- | --- | --- | --- | --- |
| `Kraken-Raw` | 1,993 | 100.00% | 0 / 5 | Yes | Yes |
| `Voom-SNM-Full` | 1,795 | 90.07% | 0 / 5 | Yes | Yes |
| `Likely-Contaminants-Removed` | 1,558 | 78.17% | 5 / 5 | Yes | Yes |
| `All-Putative-Contaminants-Removed` | 1,411 | 70.80% | 5 / 5 | Yes | **Dropped** |
| `Plate-Center-Filtering` | 1,287 | 64.58% | 3 / 5 | Yes | Yes |
| `Most-Stringent-Filtering` | 176 | 8.83% | 3 / 5 | **Dropped** | **Dropped** |

### Table 3.2 · Voom-SNM Target Leakage & Batch Variance Metrics

| Analysis | Metric Key | Computed Value | Cohort / Specification |
| --- | --- | --- | --- |
| 3 synthetic spike-ins (all samples) | `leak_spikes_all_mcc` / `leak_spikes_all_acc` | 0.5526 / 0.5744 | N = 17,625, 32 cancers, 3-fold `GroupKFold` |
| 3 synthetic spike-ins (within UNC) | `leak_spikes_unc_mcc` / `leak_spikes_unc_acc` | 0.4684 / 0.5010 | N = 10,835, 28 cancers within single center |
| Within-UNC library-size baseline | `leak_libsize_unc_mcc` / `leak_libsize_unc_acc` | 0.0109 / 0.0689 | N = 10,835, 28 cancers (negative benchmark) |
| SHOGUN-Voom exact raw-zeros vs. binary | `leak_shogun_zeros_mcc` / `leak_shogun_binary_mcc` | 0.7637 / 0.5533 | N = 13,517 × 1,594 (97.33% raw zeros) |
| Kraken-Voom-Full exact raw-zeros vs. binary | `leak_kraken_zeros_mcc` / `leak_kraken_binary_mcc` | 0.5478 / 0.4449 | N = 17,625 × 1,795 (55.68% raw zeros) |
| WGS center vs. cancer variance | `wgs_pct_genera_center_gt_cancer` | 78.80% (ord. R²) | N = 4,649 (1,543/1,958 ord. R²; 1,661/1,958 = 84.83% adj. R²); 6 vs. 24 levels (5 vs. 23 df); med. adj. R² 0.2792 vs. 0.1590 |
| All-samples joint batch vs. cancer variance | `all_samples_pct_genera_batch_gt_cancer` | 92.17% (ord. R²) | N = 17,625 (1,837/1,993 ord. R²; 1,882/1,993 = 94.43% adj. R²); 18 center-assay-platform levels vs. 32 cancer levels (17 vs. 31 df); med. adj. R² 0.3512 vs. 0.1008 |

### Table 3.3 · Cross-Center LOCO, Cross-Assay Transfer & Paired HNSC Metrics

| Analysis | Metric Key | Computed Value | Cohort / Specification |
| --- | --- | --- | --- |
| Kraken-Raw WGS CV → LOCO | `kraken_raw_wgs_indist_mcc` → `kraken_raw_wgs_loco_mcc` | 0.6886 → 0.0077 | WGS N = 4,649 (24 cancers) → LOCO N = 4,069 (18 cancers) |
| Kraken All-Putative WGS CV → LOCO | `kraken_allput_wgs_indist_mcc` → `kraken_allput_wgs_loco_mcc` | 0.6721 → 0.0231 | ACC 0.6896 → 0.0782 across 6 WGS centers |
| SHOGUN-Voom WGS CV → LOCO | `shogun_voom_wgs_indist_mcc` → `shogun_voom_wgs_loco_mcc` | 0.7642 → 0.0922 | WGS N = 3,434 → LOCO N = 3,078 (ACC 0.7784 → 0.1417) |
| Same-specimen RNA→WGS (Kraken-Raw / All-Putative / SHOGUN) | `kraken_raw_r2w_specimen_mcc` / `kraken_allput_r2w_specimen_mcc` / `shogun_voom_r2w_specimen_mcc` | −0.0115 / 0.0224 / 0.0760 | Matched `sample_uuid` (Kraken N = 2,382 rows / 2,143 IDs; SHOGUN N = 1,575; All-Putative ACC 0.0672) |
| Disjoint WGS→RNA (Kraken-Raw / All-Putative / SHOGUN) | `kraken_raw_w2r_disjoint_mcc` / `kraken_allput_w2r_disjoint_mcc` / `shogun_voom_w2r_disjoint_mcc` | 0.0039 / 0.0139 / 0.0236 | Patient-disjoint (Kraken N = 9,256; SHOGUN N = 7,301) |
| HNSC paired genome-wide median ρ | `hnsc_raw_median_rho` / `hnsc_voom_allput_median_rho` | 0.0033 / 0.1141 | n = 157 paired tumors (1,351 finite raw; 1,406 Voom genera) |
| HNSC positive controls (raw log-CPM) | `hnsc_hpv_raw_rho` / `hnsc_fuso_raw_rho` | 0.5059 / 0.8107 | HPV p = 1.40 × 10⁻¹¹; Fusobacterium p = 7.20 × 10⁻³⁸ |

### Figure 4 · Per-Center WGS LOCO & Paired HNSC Positive Controls

![Figure 4 · Per-Center WGS LOCO & Paired HNSC Positive Controls](./figures/fig4_layer3_technical_diagnostics.png)

*Left: Held-out center MCC collapses across every major TCGA WGS center (Harvard, Broad, WashU, MD Anderson IACS, Baylor); note that MD Anderson RPPA (marked \*) is a tiny 11-sample, 5-cancer subset. Right: Known pathogens (Fusobacterium ρ=+0.811, HPV ρ=+0.506) replicate across paired RNA-Seq & WGS while the 1,351 non-zero raw genera have a median of +0.0033 (55 genera are all-zero in HNSC).*
