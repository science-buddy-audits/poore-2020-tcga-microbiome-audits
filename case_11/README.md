# Compositional and Genetic Alterations in Graves’ Disease Gut Microbiome Reveal Specific Diagnostic Biomarkers

**Independent Audit Brief · `CASE_11`** — **Recommendation: Retraction / Major Correction**

- **Paper:** The ISME Journal (2021) · Unretracted (Non-TCGA Control)
- **Published:** The ISME Journal (2021)
- **DOI:** [10.1038/s41396-021-01016-7](https://doi.org/10.1038/s41396-021-01016-7)
- **Full Text:** [PMC8528855](https://pmc.ncbi.nlm.nih.gov/articles/PMC8528855/)
- **Audit Date:** 2026-12-26
- **PDF Brief:** [case_11_audit_brief.pdf](./case_11_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Authors' Saved Combined .RData** | `AUC 0.9261 vs. 0.9474 MAGs` | Claimed 0.9808 & +4.65–9.90% gain; combined (2-fold, N=162) loses to MAGs (5-fold, N=140) |
| **Negative Control: Healthy vs. Healthy** | `RF AUC = 0.9990 (CLR)` | Hainan Healthy vs. PD = 0.9992 (beats GD vs. PD 0.9948) — pure cohort/batch effect |
| **Cross-Cohort Raw Scale Ratio** | `87,232.6× Discrepancy` | Max-to-min cohort raw MAG sum across 370 meta-analysis samples (Disease_meta_analysis.xlsx) |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *The ISME Journal* (2021, `PMC8528855`, 55 citations)—an **independent non-TCGA negative control** studying `162` gut metagenomes in Graves' disease (GD) that cites Poore et al. (2020) only as background and publishes its data and saved Random Forest `.RData` objects in `zhjch321123/Graves_Disease_Microbiome`.
>
> - **Layer 1 (Plain English):** Shows that while community-level gut alteration in severe GD reproduces (`PERMANOVA R² = 6.35%, p = 0.0025`), **both headline diagnostic claims fail directly on the authors' own released files**: their saved combined 4-modality `.RData` model loses to single-modality MAGs (and uses mismatched `N` and CV folds), and their cross-cohort `AUC ~ 0.99` GD-vs-Parkinson's specificity is matched or beaten by **Healthy-vs-Healthy** negative controls (`AUC = 0.9990`) amid an **87,232.6×** cohort abundance scale gap.
> - **Layer 2 (Methodological Walkthrough):** Side-by-side audit of all 5 saved `.RData` classifiers, within-Hainan leak-free nested CV, cross-cohort negative controls, and SNP matrix zero-inflation.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `reproduce_audit.py` (`audit_metrics.json`) directly from `zhjch321123/Graves_Disease_Microbiome`.

## Visual Summary (Key Audit Figures)

### 1. Negative-Control Proof of Batch Separation (AUC 0.999) vs. Within-Hainan Signal

![1. Negative-Control Proof of Batch Separation (AUC 0.999) vs. Within-Hainan Signal](./figures/fig1_batch_negative_control.png)

*Healthy Hainan controls separate external PD and HB cohorts at AUC 0.999 using the exact same 5 MAGs (87,233× raw cohort scale ratio), proving cross-disease separation is pure cohort/batch effect despite genuine within-Hainan signal.*

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

We included *The ISME Journal* (2021) as an independent non-TCGA negative control because it collected its own Chinese gut metagenomics cohort (`N = 162`: `62` healthy controls, `64` mild GD I, `36` severe GD II) and released its complete matrices and trained Random Forest `.RData` files on GitHub. Directly inspecting those released artifacts confirmed a real community-level microbiome shift in severe GD—but **invalidated both headline diagnostic biomarker claims**.

Four quantitative checks on the authors' own GitHub files document exactly what holds and what fails:

1. **Authors' own saved `.RData` models contradict the headline multi-modal AUC and superiority claim:** The paper reports that a combined 4-modality RF classifier achieves `AUC = 98.08%` for severe GD vs. healthy (`88.21%` 3-group) and outperforms every single modality by `4.65–9.90%`. Directly loading the five saved `.RData` objects in `Part_04/` reveals that the combined model (`All_all_rf_clf_res.2foldcv.RData`) was trained with **2-fold CV on `N = 162` (`8,044` features)** whereas all four single-modality models (`bins`, `species`, `genes`, `snps`) used **5-fold CV on `N = 140`**. Even on the authors' own saved predictions, the combined model **loses** to single-modality MAGs (`bins_rf_clf_res.RData`) on every metric: Accuracy `0.7037 vs. 0.7357`, Health-vs-severe-GD AUC `0.9261 vs. 0.9474`, and 3-class OVR AUC `0.8574 vs. 0.8848`.
2. **Cross-cohort "disease specificity" (`AUC = 97.31%` GD vs. Parkinson's) is a pure cohort/batch artifact:** Using the authors' exact `Part_04/Disease_meta_analysis.xlsx` 5-MAG panel (`BIN0001`, `BIN0002`, `BIN0019`, `BIN0049`, `BIN0065`), 5×5 CV reproduces high GD-vs-Parkinson's separation (`RF AUC = 0.9948` CLR / `0.9939` raw). **Running the negative control breaks the claim completely:** the exact same 5-MAG classifier separates **Hainan Healthy controls from Parkinson's** with **`RF AUC = 0.9992`** (CLR) / `0.9899` (raw), and separates **Hainan Healthy controls from External Healthy controls (`HB`)** with **`RF AUC = 0.9990`** (CLR) / `0.9943` (raw). Across the `370` meta-analysis samples, mean per-sample raw MAG sums differ by **`87,232.6×`** between cohorts (and the GD group contains exclusively severe `GR` patients, `n = 36`, zero mild `GS`). The classifier is detecting *which cohort/pipeline sequenced the sample*, not Graves' disease.
3. **What genuinely holds (within-Hainan community shift & discrimination):** Beta-diversity alteration reproduces (`Aitchison PERMANOVA R² = 6.35%, p = 0.0025`, matching the paper's `R² = 6.08%`; adjusted for Age + BMI + Sex `R² = 6.25%, p = 0.0025`), and within-Hainan leak-free 5×3 nested CV on severe GD vs. Hainan Healthy achieves strong discrimination (`Species Top-32 AUC = 0.9496`, `MAGs Top-32 = 0.9493`), though without external validation free of cohort batch effects. Note also that Results swaps `GD I (n = 36)` and `GD II (n = 64)` relative to Materials & Methods and `Grave_patients_Infro.xlsx` (`Ph1 = 64, Ph2 = 36`), and Shannon alpha diversity does not differ significantly between Healthy and severe GD (`p = 0.1074`, though `GS vs. GR p = 0.0009`).
4. **SNP-level evolutionary claim is heavily confounded by zero-inflation:** In `Part_03/SNP_profile.xlsx` (`15,275` sites × `162` samples), **`73.39%`** of entries are exact zeros, confounding bacterial abundance dropout across severity groups with allele-frequency shifts (`3,267` sites pass FDR monotonic tests across zero-filled entries).

> [!WARNING]
> **Scope of Invalidation — Released Diagnostic Artifacts vs. Community Shift**
>
> The automated pipeline verdict is **Invalidated** because both headline diagnostic biomarker claims fail directly on the authors' own released GitHub files: (1) the saved combined `.RData` model fails to reproduce `AUC = 98.08%` (`0.9261`) and performs worse than MAGs alone (`0.9474`) under mismatched `N` and CV folds; (2) the cross-cohort 5-MAG classifier achieves **`AUC = 0.9990` separating Healthy controls from External Healthy controls** amid an `87,232.6×` raw abundance scale discrepancy. Within-cohort gut microbiome differences in severe GD (`PERMANOVA R² = 6.25%` adjusted, `p = 0.0025`; within-Hainan nested CV `AUC = 0.949`) are real and preserved.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are computed directly by `reproduce_audit.py` (`audit_metrics.json`) from `zhjch321123/Graves_Disease_Microbiome` (`Part_01`–`Part_04`).

| Artifact / Check | Paper Claim | Executed Audit Result | Key Discrepancy / Control | Status |
| --- | --- | --- | --- | --- |
| **Aitchison PERMANOVA** (`N=162`) | `R² = 6.08%`, `p < 0.001` | **`R² = 6.35%`** (`p = 0.0025`); adj. **`6.25%`** (`p = 0.0025`) | Survives Age + BMI + Sex adjustment | Reproduces |
| **Saved Combined `.RData`** | 4-modality `AUC = 98.08%` (`88.21%` 3-class) | `N=162`, **2-fold CV**, `p=8,044`: **H vs GR `0.9261`**, OVR **`0.8574`** | Acc `0.7037` — **worse than MAGs alone** | Contradicts paper |
| **Saved Single-Modality `.RData`** | Combined beats single by `+4.65–9.90%` | MAGs (`N=140`, **5-fold CV**): **H vs GR `0.9474`**, OVR **`0.8848`** | Mismatched `N` (`162` vs `140`) & folds (`2` vs `5`) | No multi-modal gain |
| **5-MAG Cross-Cohort (CLR)** | GD vs. PD specificity `AUC = 97.31%` | GD vs. PD RF **`0.9948`** (`N=99`) | NEG Hainan CO vs. PD **`0.9992`**; CO vs. Ext HB **`0.9990`** | Pure cohort batch effect |
| **Cross-Cohort Raw Abundance Scale** | Pooled 6-disease meta-analysis (`N=370`) | Max-to-min cohort raw sum ratio = **`87,232.6×`** | GD subset is `36` severe `GR` only (0 mild `GS`) | Severe scale mismatch |
| **Within-Hainan Nested CV (5×3)** | Severe GD vs. Healthy discrimination | Species Top-32 **`0.9496`** · MAGs Top-32 **`0.9493`** (`N=98`) | Real within-cohort signal (unvalidated externally) | Within-cohort holds |
| **SNP Matrix & Cohort Swap** | 275 monotonic SNPs; Results `GD I=36, GD II=64` | SNP matrix **`73.39%`** exact zeros (`15,275 × 162`) | Actual `TEST_GROUP`: `Ph1=64`, `Ph2=36`, `Health=62` | Zero-inflation & label swap |

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

All metrics above are deterministically reproduced offline (byte-identical `audit_metrics.json` across repeated runs) by `python3 -B deliverables/m3_poore_case_11_dossier/reproduce_audit.py` directly on `zhjch321123/Graves_Disease_Microbiome` (staged by `scripts/build_m3_poore_batch2_pack.py`).

### 1. Cohort, Diversity & Saved `.RData` Models (`audit_metrics.json`)
- **Cohort (`Part_01/Grave_patients_Infro.xlsx`, `TEST_GROUP`, `N = 162`):** `Ph1` (mild GD I) = `64`, `Health` = `62`, `Ph2` (severe GD II) = `36` (Results text swaps `36` and `64`). Covariate balance: Age Kruskal-Wallis `p = 0.0307`, BMI `p = 0.0065`, Sex chi² `p = 0.2551`.
- **Diversity (`Part_02/`):** Aitchison PERMANOVA marginal `R² = 0.063474` (`p = 0.0025`), partial PERMANOVA given Age + BMI + Sex `R² = 0.062527` (`p = 0.0025`), Bray-Curtis `R² = 0.092851` (`p = 0.0025`). Shannon Mann-Whitney: `CO vs. GR p = 0.107356`, `GS vs. GR p = 0.000896`.
- **Authors' Saved `.RData` RF Models (`Part_04/`):**
    - `All_all_rf_clf_res.2foldcv.RData`: `N = 162`, `2-fold CV`, `p = 8,044`, `Acc = 0.703704`, `H vs. GR AUC = 0.926075`, `H vs. GS AUC = 0.744834`, `3-class OVR AUC = 0.857373`.
    - `bins_rf_clf_res.RData` (MAGs): `N = 140`, `5-fold CV`, `p = 181`, `Acc = 0.735714`, `H vs. GR AUC = 0.947385`, `H vs. GS AUC = 0.832111`, `3-class OVR AUC = 0.884779`.
    - `species_rf_clf_res.RData`: `N = 140`, `5-fold CV`, `p = 2,831`, `Acc = 0.721429`, `H vs. GR = 0.921556`, `OVR = 0.873565`.
    - `genes_rf_clf_res.RData`: `N = 140`, `5-fold CV`, `p = 1,054`, `Acc = 0.578571`, `H vs. GR = 0.932398`, `OVR = 0.819161`.
    - `snp_rf_clf_res.RData`: `N = 140`, `5-fold CV`, `p = 3,978`, `Acc = 0.678571`, `H vs. GR = 0.914541`, `OVR = 0.808921`.
- **Leak-Free Within-Hainan 5×3 Nested CV (`GR vs. CO, N = 98`):** Species CLR full `0.956578` / in-fold Top-32 `0.949645`; MAGs CLR full `0.938408` / in-fold Top-32 `0.949252`.

### 2. Cross-Cohort 5-MAG Negative Controls & SNP Zero-Inflation
- **`Part_04/Disease_meta_analysis.xlsx` (`N = 370` meta samples; 5 MAGs `BIN0001/0002/0019/0049/0065`):**
    - Raw 19-MAG per-sample sum scale ratio (max cohort mean / min cohort mean) = **`87,232.62×`**; GD group prefixes = `{'GR': 36}`.
    - 5×5 CV CLR space: `GD vs. PD` RF `0.994817` / LR `0.990375` (`N = 99`); **Negative control `Hainan CO vs. PD`** RF **`0.999231`** / LR `0.985641` (`N = 125`); **Negative control `Hainan CO vs. Ext HB`** RF **`0.998974`** / LR `0.996795` (`N = 92`); within-Hainan `GD vs. CO` RF `0.927500` / LR `0.941314` (`N = 98`).
    - 5×5 CV Raw space: `GD vs. PD` RF `0.993864`; **Negative control `Hainan CO vs. PD`** RF **`0.989872`**; **Negative control `Hainan CO vs. Ext HB`** RF **`0.994274`**; within-Hainan `GD vs. CO` RF `0.927113`.
- **`Part_03/SNP_profile.xlsx` (`15,275 × 162`):** `exact_zero_fraction = 0.733927`; `3,267` sites pass BH-FDR < 0.05 monotonic tests across zero-filled rows.
