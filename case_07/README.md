# Intratumoral Microbiota-Host Interactions Shape the Variability of Lung Adenocarcinoma and Lung Squamous Cell Carcinoma in Recurrence and Metastasis

**Independent Audit Brief · `CASE_07`** — **Recommendation: Retraction / Major Correction**

- **Paper:** Zhou et al., Microbiology Spectrum (2023) · Unretracted
- **Published:** Microbiology Spectrum (2023)
- **DOI:** [10.1128/spectrum.03738-22](https://doi.org/10.1128/spectrum.03738-22)
- **Full Text:** [PMC10269859](https://pmc.ncbi.nlm.nih.gov/articles/PMC10269859/)
- **Audit Date:** 2026-12-26
- **PDF Brief:** [case_07_audit_brief.pdf](./case_07_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Leaky vs. Nested 5-Fold RF AUC** | `0.835 → 0.587` | LUSC DFI3y (N=105): random labels get 0.856 leaky; pub19 = 0.375; PFI3y (N=182): 0.716 → 0.566 |
| **34-Noise In-Sample vs. OOF 4y KM** | `0.857 → 0.445 (OS)` | EPV = 0.735 (25 events / 34 vars); DSS noise 0.973 → 0.518; pub19 OOF 0.528 (p = 0.639) |
| **RM Taxa BH-FDR < 0.05 & Mantel** | `0 Taxa · r = 0.015 (Voom)` | 0 sig. across Raw (1,722), Voom (1,795) & Clean (1,411); Mantel p = 0.231–0.587 (999 perms) |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Zhou et al.* (*Microbiology Spectrum*, 2023, `PMC10269859`), which combines TCGA-LUSC RNA-Seq with Poore et al. (2020) Kraken tumor microbiome tables (`N = 110` reported: `41` RM, `69` non-RM) to claim lower bacterial richness in recurrence/metastasis (`RM`), strong host-microbe Procrustes/Mantel coupling (`Procrustes P = 0.004`), a 34-feature host-microbe signature (`34RMSig`) predicting 3-year RM (`5-fold CV AUC = 0.81`), and 4-year survival AUCs of `0.913` (OS), `0.944` (DSS), and `0.894` (DFI) with log-rank `P < 0.001`.
>
> - **Layer 1 (Plain English):** Direct inspection of `xfchow/gene_microbiota_interaction` and linked TCGA-LUSC data (`429 / 488` primary tumors via LUSC-specific TSS linkage; `DFI3y N = 105`: `36` RM, `69` non-RM; `PFI3y N = 182`) shows that (1) the `0.81` ML AUC comes from **loading pre-selected features (`LUSC_fpkm.csv`, `LUSC_microbe.csv`) before 5-fold CV** (shuffling labels to random noise gives `AUC = 0.856` on `DFI3y` and `0.786` on `PFI3y`; nested CV drops to `0.587` / `0.566`; available `pub19` = `0.375` / `0.536`), (2) fitting a 34-variable Cox model on `25` OS events (`EPV = 0.735`) with in-sample `survivalROC(method='KM')` and Youden cutpoint gives **`0.857` OS / `0.973` DSS 4-year KM AUC and `p = 6.8 × 10⁻¹³` from 34 Gaussian noise variables**, and (3) RM richness, Mantel coupling, and FDR-corrected taxa (`0` across Raw/Voom/Clean) are all null.
> - **Layer 2 (Methodological Walkthrough):** Side-by-side table across `DFI3y` (`N = 105`) and `PFI3y` (`N = 182`), author-code inspection, nested CV, equalized-penalizer KM `survivalROC` 34-noise overfitting, Mantel tests (`999` perms), and rarefied richness.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `reproduce_audit.py` (`audit_metrics.json`) on unmodified Poore Kraken matrices, UCSC Xena `LUSC_HiSeqV2` / survival, and `xfchow/gene_microbiota_interaction`.

## Visual Summary (Key Audit Figures)

### 1. Pre-Selection Leakage (Random Labels Hit 0.856) & Overparameterized Cox Collapse

![1. Pre-Selection Leakage (Random Labels Hit 0.856) & Overparameterized Cox Collapse](./figures/fig1_preselection_and_cox_overfit.png)

*Global pre-selection before CV inflates random labels to AUC 0.856 (DFI) and 0.786 (PFI); 34 Gaussian noise features hit in-sample 4-year KM AUCs of 0.82–0.97 while leak-free OOF collapses to 0.38–0.53.*

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

We linked `429 / 488` TCGA-LUSC primary tumors in Poore's Kraken matrix to UCSC Xena survival and RNA-Seq using exact Poore `filename` barcodes plus a LUSC-specific clinical-signature TSS map (`421 / 422 = 99.76%` exact agreement on the LUAD benchmark) and tested both 3-year definitions (`DFI3y N = 105`: `36` RM, `69` non-RM—matching the paper's `69` non-RM; `PFI3y N = 182`: `92` RM, `90` non-RM) alongside direct code inspection of `xfchow/gene_microbiota_interaction`. (*Scope note:* The paper reported null RM diversity and Procrustes `P = 0.09` in LUAD and restricted `34RMSig` ML/survival to LUSC; our 100%-UUID-linked LUAD `DFI3y` check [`N = 140`] likewise finds `0` BH-FDR < 0.05 taxa.)

Four findings invalidate the paper's LUSC predictive, survival, and RM-microbiome claims, while one baseline ecological observation reproduces:

1. **Pre-split feature selection inflates random labels to `AUC = 0.856`, while leak-free nested CV and `pub19` collapse:** The authors' `RM_classification.py` loads pre-filtered `LUSC_fpkm.csv` and `LUSC_microbe.csv` prior to `StratifiedKFold` with no feature selection inside the CV loop. Replicating that leaky pipeline gives `AUC = 0.835` (`DFI3y`) and `0.716` (`PFI3y`)—and **randomly permuting labels 20 times still yields `AUC = 0.856` (`DFI3y`) and `0.786` (`PFI3y`)**. Strictly nested 5-fold CV drops to **`0.587`** (`DFI3y`) and **`0.566`** (`PFI3y`), while the `19` available `34RMSig` features (`12` genes in `LUSC_HiSeqV2`, including hg19 aliases `TMEM146`=`CATSPERD` and `C17orf108`=`LINC00675`, plus all `7` taxa) yield **`0.375`** (`DFI3y`) and **`0.536`** (`PFI3y`).
2. **The `0.89–0.94` 4-year survival AUCs and `P < 0.001` KM splits are an in-sample overfitting artifact (`EPV = 0.735`):** `Survival_analysis.R` fits an unpenalized 34-variable `coxph` model (`25` OS events → `0.735` EPV; `14` DSS events → `0.412` EPV), filters via `cox.zph` in-sample, refits `coxph`, and evaluates `survivalROC(..., method='KM')` with an in-sample Youden cutpoint `Cut_values[which.max(TP - FP)]`. Feeding **34 Gaussian noise variables** into the same KM `survivalROC` workflow (equalized `penalizer = 1e-3` in-sample and OOF) produces in-sample 4-year KM AUCs of **`0.857` (OS)**, **`0.973` (DSS)**, and **`0.819` (DFI)** with optimal-cutpoint log-rank `p = 6.8 × 10⁻¹³` (OS) and `2.2 × 10⁻¹⁹` (DSS), while OOF KM AUCs collapse to **`0.445` / `0.518` / `0.464`**. The `19` available `34RMSig` features also drop to chance OOF (`OS 4y KM AUC = 0.528, C = 0.513, p = 0.639` in `DFI3y`; `0.519, p = 0.821` in `PFI3y`).
3. **RM-vs-non-RM microbial richness, host-microbe Mantel coupling, and differential taxa are null:** Unrarefied richness tracks sequencing depth (`Spearman r = 0.375, p = 9.54 × 10⁻¹⁸` in LUSC), and neither unrarefied (`p = 0.504` `DFI3y`; `p = 0.831` `PFI3y`) nor 5,000-read rarefied richness (`p = 0.826`; `p = 0.383`) differs between RM and non-RM. Host-microbe Mantel coupling (`999` permutations) is null across Raw (`r = 0.046, p = 0.231`), Voom-SNM (`r = 0.015, p = 0.413`), and All-Putative Clean (`r = -0.012, p = 0.587`) in `DFI3y` (and `p = 0.164–0.563` in `PFI3y`). **`0` taxa pass BH-FDR < 0.05** across Raw (`1,722` / `1,745` tested), Voom-Full (`1,795`), or Clean (`1,411`), and *Shewanella* vs. *Shewanellaceae* are `100%` collinear (`r = 1.000`).
4. **What does reproduce:** Across all `985` LUAD + LUSC primary tumors, overall raw genus richness is higher in LUSC than LUAD (`median 649.5 vs. 615.0, p = 1.64 × 10⁻¹⁵`).

> [!WARNING]
> **Why the Verdict Is 'Invalidated' (With Data-Availability Disclosure)**
>
> The automated pipeline verdict is **Invalidated** because both the authors' code (`RM_classification.py`, `Survival_analysis.R`) and direct empirical tests prove that the headline `0.81` RM classifier (`random labels = 0.856`, `nested CV = 0.587`, `pub19 = 0.375`) and `0.89–0.94` survival AUCs (`34-noise in-sample KM = 0.857–0.973`, `OOF = 0.445–0.518`) are severe leakage/overfitting artifacts, and RM richness, Mantel coupling, and FDR-corrected taxa are null. *Availability note:* `15` of the `27` published `34RMSig` genes (`1` miRNA + `14` GENCODE lncRNAs/pseudogenes) are absent from legacy UCSC Xena `LUSC_HiSeqV2`, so `pub19` tests the `12` available genes + all `7` taxa.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All metrics below are computed directly by `reproduce_audit.py` (`audit_metrics.json`) on unmodified Poore Kraken matrices, UCSC Xena `LUSC_HiSeqV2` / `LUSC_survival.txt`, and `xfchow/gene_microbiota_interaction`.

| Check | Paper Claim | LUSC DFI3y (`N=105`) | LUSC PFI3y (`N=182`) | Assessment |
| --- | --- | --- | --- | --- |
| **RF Classifier (Leaky vs. Nested)** | `5-fold CV AUC = 0.81` (`34RMSig`) | Leaky **`0.835`**; Nested **`0.587`**; Pub19 **`0.375`** | Leaky **`0.716`**; Nested **`0.566`**; Pub19 **`0.536`** | Pre-split feature leakage |
| **Random-Label Leaky Control** | Signal above chance | 20-perm random labels: **`AUC = 0.856`** | 20-perm random labels: **`AUC = 0.786`** | Pipeline invents AUC ~0.8 from noise |
| **34-Noise Cox OS (4y KM AUC)** | OS 4y `AUC = 0.913`, `P < 0.001` | In-sample **`0.857`** (`p = 6.8×10⁻¹³`); OOF **`0.445`** | In-sample **`0.713`** (`p = 3.7×10⁻⁸`); OOF **`0.445`** | EPV 0.735 in-sample overfit |
| **34-Noise Cox DSS / DFI (4y KM)** | DSS `0.944`, DFI `0.894` | DSS **`0.973 → 0.518`**; DFI **`0.819 → 0.464`** | DSS **`0.778 → 0.504`**; DFI **`0.822 → 0.470`** | Noise matches published AUCs |
| **Pub19 Cox OS Out-of-Fold** | Strong survival stratification | In-sample `0.762`; **OOF 4y `0.528`** (`p = 0.639`) | In-sample `0.656`; **OOF 4y `0.519`** (`p = 0.821`) | No out-of-sample survival signal |
| **RM vs. non-RM Richness & Taxa** | Lower RM richness; diff. taxa | Unrare `0.504`; Rare5k **`0.826`**; **`0` FDR taxa** | Unrare `0.831`; Rare5k **`0.383`**; **`0` FDR taxa** | Null; richness tracks depth (`r=0.375`) |
| **Host–Microbe Mantel (999 perms)** | Procrustes `P = 0.004` | Raw `0.046` (`0.231`); Voom **`0.015`** (`0.413`); Clean **`-0.012`** (`0.587`) | Raw `0.046` (`0.164`); Voom **`0.011`** (`0.392`); Clean **`-0.010`** (`0.563`) | Null across Raw, Voom & Clean |
| **Overall LUAD vs. LUSC Richness** | LUSC richness > LUAD | All `N = 985` PT: LUSC `649.5` vs. LUAD `615.0` | **`p = 1.64 × 10⁻¹⁵`** (reproduces) | Baseline subtype difference holds |

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline (byte-identical `audit_metrics.json`, zero stderr warnings) by `python3 -B deliverables/m3_poore_case_07_dossier/reproduce_audit.py` on Poore Kraken matrices, UCSC Xena `LUSC_HiSeqV2` / survival, and `xfchow/gene_microbiota_interaction`.

### 1. Cohort Linkage, Collinearity & Author Code Audit (`audit_metrics.json`)
- **Linkage:** Exact Poore `filename` barcodes + LUSC-specific clinical-signature TSS map (`421/422 = 99.76%` LUAD benchmark vs. GDC UUIDs) link `429/488` LUSC primary tumors (`DFI3y N = 105`: `36` RM, `69` non-RM; `PFI3y N = 182`: `92` RM, `90` non-RM). `12/27` `34RMSig` genes (`10` HGNC + hg19 aliases `TMEM146`=`CATSPERD`, `C17orf108`=`LINC00675`; `15` absent: `1` miRNA + `14` lncRNAs/pseudogenes) + all `7/7` taxa form `pub19`.
- **Collinearity, Depth & LUAD:** Across `N = 985` LUAD+LUSC PT, LUSC richness exceeds LUAD (`649.5` vs. `615.0`, `p = 1.640e-15`), tracks depth (`r = 0.375062, p = 9.543e-18`), *Shewanella* vs. *Shewanellaceae* `r = 1.000000`, and UUID-linked LUAD `DFI3y` (`N = 140`) yields `0` BH-FDR < 0.05 taxa. `RM_classification.py` loads pre-filtered `LUSC_fpkm.csv`/`LUSC_microbe.csv` prior to `StratifiedKFold`; `Survival_analysis.R` runs `coxph` → `cox.zph` → `survivalROC(method='KM')` with in-sample Youden cutpoint.

### 2. LUSC `DFI3y` (`N = 105`) & `PFI3y` (`N = 182`) Exact Metrics (In-Fold Standardization & KM `survivalROC`)
- **`DFI3y` (`N = 105`):** Richness `685.5 vs. 651.0` (`p = 0.503904`), rarefied-5000 `p = 0.826302`; Mantel (999 perms) Raw `0.046145` (`0.231`), Voom `0.014738` (`0.413`), Clean `-0.011941` (`0.587`); `0` FDR taxa across Raw (`1,722`), Voom (`1,795`), Clean (`1,411`); RF leaky `0.835263`, random `0.855888`, nested `0.586970`, `pub19` `0.375491`. Cox KM 4y (`pen = 1e-3`): OS (`N = 104, 25` ev, `EPV = 0.735`) `pub19` `0.761778 → 0.527758` (`C = 0.512931, p = 0.639295`), 34-noise `0.857492` (`p = 6.824e-13`) → `0.444934`; DSS (`N = 98, 14` ev, `EPV = 0.412`) `pub19` `0.822710 → 0.406031` (`p = 0.603265`), 34-noise `0.972670` (`p = 2.174e-19`) → `0.517935`; DFI (`N = 105, 36` ev, `EPV = 1.059`) `pub19` `0.705515 → 0.380837` (`p = 0.056077`), 34-noise `0.819143` (`p = 3.432e-11`) → `0.464452`.
- **`PFI3y` (`N = 182`):** Richness `677.5 vs. 654.5` (`p = 0.830641`), rarefied-5000 `p = 0.382932`; Mantel Raw `0.046307` (`0.164`), Voom `0.010989` (`0.392`), Clean `-0.009845` (`0.563`); `0` FDR taxa (`1,745`/`1,795`/`1,411`); RF leaky `0.716455`, random `0.785629`, nested `0.566049`, `pub19` `0.536062`; OS (`N = 181, 82` ev) `pub19` `0.656182 → 0.519155` (`p = 0.821060`), 34-noise `0.713036` (`p = 3.715e-08`) → `0.445331`; DSS (`N = 157, 51` ev) `pub19` `0.692252 → 0.537025`, 34-noise `0.778196` (`p = 3.001e-09`) → `0.504252`; DFI (`N = 105, 36` ev) `pub19` `0.706017 → 0.366064`, 34-noise `0.821899` (`p = 3.954e-11`) → `0.470273`.
