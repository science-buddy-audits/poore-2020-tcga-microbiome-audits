# Intratumoral Microbiota-Host Interactions Shape the Variability of Lung Adenocarcinoma and Lung Squamous Cell Carcinoma in Recurrence and Metastasis

**Independent Audit Brief · `CASE_07`** — **Recommendation: Retraction / Major Correction**

- **Paper:** Zhou et al., Microbiology Spectrum (2023) · Unretracted
- **Published:** Microbiology Spectrum (2023)
- **DOI:** [10.1128/spectrum.03738-22](https://doi.org/10.1128/spectrum.03738-22)
- **Full Text:** [PMC10269859](https://pmc.ncbi.nlm.nih.gov/articles/PMC10269859/)
- **Audit Date:** 2026-12-29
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
| **Leaky vs. Nested RF AUC** | `0.835 → 0.587` | LUSC DFI3y (N=105): random labels get 0.856 leaky; pub19 = 0.375 |
| **34-Noise 4y KM (In → OOF)** | `0.857 → 0.445` | OS EPV=0.735 (25 events / 34 vars); DSS noise 0.973→0.518; pub19 OOF 0.528 |
| **RM Taxa & Mantel Coupling** | `0 Taxa · r = 0.015` | 0 BH-FDR<0.05 across Raw/Voom/Clean; Mantel p = 0.231–0.587 (999 perms) |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Zhou et al.* (*Microbiology Spectrum*, 2023, `PMC10269859`), which combines TCGA-LUSC RNA-Seq with Poore et al. (2020) Kraken tumor microbiome tables (N = 110 reported: 41 recurrence/metastasis `RM`, 69 non-RM) to claim lower bacterial richness in RM, strong host–microbe coupling, a 34-feature classifier (`34RMSig`, 5-fold CV AUC = 0.81), and 4-year survival AUCs of 0.89–0.94.
>
> - **Layer 1 (Plain English):** Shows via the authors' GitHub code and linked TCGA-LUSC data that pre-split feature selection inflates random noise to AUC = 0.856, 34 pure Gaussian noise variables reproduce the 0.86–0.97 in-sample survival AUCs (collapsing to 0.45–0.52 out-of-fold), and RM richness, Mantel coupling, and FDR-corrected taxa are all null.
> - **Layer 2 (Methodological Walkthrough):** Side-by-side table across `DFI3y` (N = 105) and `PFI3y` (N = 182), author-code inspection, nested CV, equalized-penalizer KM `survivalROC` 34-noise overfitting, Mantel tests (999 perms), and rarefied richness.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_07/reproduce_audit.py` (`audit_metrics.json`) on unmodified Poore Kraken matrices, UCSC Xena `LUSC_HiSeqV2` / survival, and `xfchow/gene_microbiota_interaction`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

We linked 429 of 488 TCGA lung squamous cell carcinoma (LUSC) primary tumors in Poore's Kraken matrix to UCSC Xena survival and RNA-Seq, tested both 3-year recurrence definitions (`DFI3y` N = 105: 36 RM, 69 non-RM—matching the paper's 69 non-RM; `PFI3y` N = 182), and inspected the authors' published GitHub scripts (`xfchow/gene_microbiota_interaction`; see Figure 1).

Four findings invalidate the paper's LUSC predictive, survival, and recurrence-microbiome claims, while one baseline ecological observation holds:

1. **Pre-split feature selection lets random labels score AUC = 0.856, while leak-free CV collapses:** The authors' classification script loads pre-selected gene and microbe tables *before* cross-validation instead of selecting features inside each training fold. Running that leaky workflow on **randomly shuffled labels** scores **AUC = 0.856** on `DFI3y` (0.786 on `PFI3y`). Moving feature selection strictly inside cross-validation drops AUC to **0.587** (0.566 on `PFI3y`), and the 19 available `34RMSig` features score **0.375** (0.536 on `PFI3y`).
2. **34 pure Gaussian noise variables reproduce the 0.89–0.94 survival AUCs in-sample and collapse out-of-fold:** The survival script fits a 34-variable Cox model on only 25 deaths (0.74 events per variable) and evaluates it in-sample with an optimized cutpoint. Feeding **34 random noise columns** through that exact pipeline produces in-sample 4-year AUCs of **0.857 (OS)**, **0.973 (DSS)**, and **0.819 (DFI)** with p < 10⁻¹², which collapse to **0.445 / 0.518 / 0.464** out-of-fold. The 19 available `34RMSig` features also fall to chance out-of-fold (OS AUC = 0.528, p = 0.64).
3. **Recurrence microbial richness, host–microbe coupling, and differential taxa are all null:** Neither unrarefied nor rarefied richness differs between RM and non-RM (p = 0.50–0.83; raw richness tracks sequencing depth, r = 0.375). Host–microbe Mantel coupling is null across Raw, Voom-SNM, and Clean matrices (p = 0.23–0.59), and **zero taxa pass multiple-testing correction** (BH-FDR < 0.05) across all three matrices.
4. **What does reproduce:** Across all 985 LUAD and LUSC primary tumors, raw genus richness is genuinely higher in LUSC than LUAD (median 649.5 vs. 615.0, p = 1.6 × 10⁻¹⁵).

### Figure 1 · Plain-English Summary: Random Labels Beat Leak-Free Models

![Figure 1 · Plain-English Summary: Random Labels Beat Leak-Free Models](./figures/fig1_layer1_plain_english.png)

*Because the authors' ML pipeline selects features before cross-validation, 20 random-label shuffles achieve AUC 0.856—higher than real labels (0.835)—while leak-free nested CV drops to 0.587 (published 19 features: 0.375).*

> [!WARNING]
> **Why the Verdict Is 'Invalidated' (With Data-Availability Disclosure)**
>
> The automated pipeline verdict is **Invalidated** because both the authors' code (`RM_classification.py`, `Survival_analysis.R`) and direct empirical tests prove that the headline 0.81 RM classifier (random labels = 0.856, nested CV = 0.587, `pub19` = 0.375) and 0.89–0.94 survival AUCs (34-noise in-sample KM = 0.857–0.973, OOF = 0.445–0.518) are severe leakage/overfitting artifacts, and RM richness, Mantel coupling, and FDR-corrected taxa are null. *Availability note:* 15 of the 27 published `34RMSig` genes (1 miRNA + 14 GENCODE lncRNAs/pseudogenes) are absent from legacy UCSC Xena `LUSC_HiSeqV2`, so `pub19` tests the 12 available genes + all 7 taxa.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All metrics below are computed directly by `case_07/reproduce_audit.py` (`audit_metrics.json`) on unmodified Poore Kraken matrices, UCSC Xena `LUSC_HiSeqV2` / `LUSC_survival.txt`, and `xfchow/gene_microbiota_interaction` (see Figure 2).

| Check | Paper Claim | LUSC DFI3y (N=105) | LUSC PFI3y (N=182) | Assessment |
| --- | --- | --- | --- | --- |
| **RF Classifier (Leaky vs. Nested)** | 5-fold CV AUC = 0.81 (`34RMSig`) | Leaky **0.835**; Nested **0.587**; Pub19 **0.375** | Leaky **0.716**; Nested **0.566**; Pub19 **0.536** | Pre-split feature leakage |
| **Random-Label Leaky Control** | Signal above chance | 20-perm random labels: **AUC = 0.856** | 20-perm random labels: **AUC = 0.786** | Pipeline invents AUC ~0.8 from noise |
| **34-Noise Cox OS (4y KM AUC)** | OS 4y AUC = 0.913, P < 0.001 | In-sample **0.857** (p = 6.8×10⁻¹³); OOF **0.445** | In-sample **0.713** (p = 3.7×10⁻⁸); OOF **0.445** | EPV 0.735 in-sample overfit |
| **34-Noise Cox DSS / DFI (4y KM)** | DSS 0.944, DFI 0.894 | DSS **0.973 → 0.518**; DFI **0.819 → 0.464** | DSS **0.778 → 0.504**; DFI **0.822 → 0.470** | Noise matches published AUCs |
| **Pub19 Cox OS Out-of-Fold** | Strong survival stratification | In-sample 0.762; **OOF 4y 0.528** (p = 0.639) | In-sample 0.656; **OOF 4y 0.519** (p = 0.821) | No out-of-sample survival signal |
| **RM vs. non-RM Richness & Taxa** | Lower RM richness; diff. taxa | Unrare 0.504; Rare5k **0.826**; **0 FDR taxa** | Unrare 0.831; Rare5k **0.383**; **0 FDR taxa** | Null; richness tracks depth (r=0.375) |
| **Host–Microbe Mantel (999 perms)** | Procrustes P = 0.004 | Raw 0.046 (0.231); Voom **0.015** (0.413); Clean **−0.012** (0.587) | Raw 0.046 (0.164); Voom **0.011** (0.392); Clean **−0.010** (0.563) | Null across Raw, Voom & Clean |
| **Overall LUAD vs. LUSC Richness** | LUSC richness > LUAD | All N = 985 PT: LUSC 649.5 vs. LUAD 615.0 | **p = 1.64 × 10⁻¹⁵** (reproduces) | Baseline subtype difference holds |

### Figure 2 · Pre-Selection Leakage Across DFI/PFI & Overparameterized Cox Survival

![Figure 2 · Pre-Selection Leakage Across DFI/PFI & Overparameterized Cox Survival](./figures/fig2_layer2_preselection_and_cox_overfit.png)

*Left: Leaky pre-selection inflates random labels to 0.856 (DFI) and 0.786 (PFI). Right: 34 Gaussian noise features hit 4-year in-sample KM AUCs of 0.82–0.97 while leak-free OOF collapses to 0.38–0.53.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline (byte-identical `audit_metrics.json`, zero stderr warnings) by `uv run python case_07/reproduce_audit.py` on Poore Kraken matrices, UCSC Xena `LUSC_HiSeqV2` / survival, and `xfchow/gene_microbiota_interaction` in `data/case_07/` (SHA-256 checksums in `data_manifest.json`).

### 1. Cohort Linkage, Collinearity & Author Code Audit (`audit_metrics.json`)
- **Linkage:** Exact Poore `filename` barcodes + LUSC-specific clinical-signature TSS map (421/422 = 99.76% LUAD benchmark vs. GDC UUIDs) link 429/488 LUSC primary tumors (`DFI3y` N = 105: 36 RM, 69 non-RM; `PFI3y` N = 182: 92 RM, 90 non-RM). 12/27 `34RMSig` genes (10 HGNC + hg19 aliases `TMEM146`=`CATSPERD`, `C17orf108`=`LINC00675`; 15 absent: 1 miRNA + 14 lncRNAs/pseudogenes) + all 7/7 taxa form `pub19`.
- **Collinearity, Depth & LUAD:** Across N = 985 LUAD+LUSC PT, LUSC richness exceeds LUAD (649.5 vs. 615.0, p = 1.640e-15), tracks depth (r = 0.375062, p = 9.543e-18), *Shewanella* vs. *Shewanellaceae* r = 1.000000, and UUID-linked LUAD `DFI3y` (N = 140) yields 0 BH-FDR < 0.05 taxa. `RM_classification.py` loads pre-filtered `LUSC_fpkm.csv`/`LUSC_microbe.csv` prior to `StratifiedKFold`; `Survival_analysis.R` runs `coxph` → `cox.zph` → `survivalROC(method='KM')` with in-sample Youden cutpoint.

### 2. LUSC `DFI3y` (N = 105) & `PFI3y` (N = 182) Exact Metrics (In-Fold Standardization & KM `survivalROC`)
- **`DFI3y` (N = 105):** Richness 685.5 vs. 651.0 (p = 0.503904), rarefied-5000 p = 0.826302; Mantel (999 perms) Raw 0.046145 (0.231), Voom 0.014738 (0.413), Clean −0.011941 (0.587); 0 FDR taxa across Raw (1,722), Voom (1,795), Clean (1,411); RF leaky 0.835263, random 0.855888, nested 0.586970, `pub19` 0.375491. Cox KM 4y (`pen = 1e-3`): OS (N = 104, 25 ev, EPV = 0.735) `pub19` 0.761778 → 0.527758 (C = 0.512931, p = 0.639295), 34-noise 0.857492 (p = 6.824e-13) → 0.444934; DSS (N = 98, 14 ev, EPV = 0.412) `pub19` 0.822710 → 0.406031 (p = 0.603265), 34-noise 0.972670 (p = 2.174e-19) → 0.517935; DFI (N = 105, 36 ev, EPV = 1.059) `pub19` 0.705515 → 0.380837 (p = 0.056077), 34-noise 0.819143 (p = 3.432e-11) → 0.464452.
- **`PFI3y` (N = 182):** Richness 677.5 vs. 654.5 (p = 0.830641), rarefied-5000 p = 0.382932; Mantel Raw 0.046307 (0.164), Voom 0.010989 (0.392), Clean −0.009845 (0.563); 0 FDR taxa (1,745/1,795/1,411); RF leaky 0.716455, random 0.785629, nested 0.566049, `pub19` 0.536062; OS (N = 181, 82 ev) `pub19` 0.656182 → 0.519155 (p = 0.821060), 34-noise 0.713036 (p = 3.715e-08) → 0.445331; DSS (N = 157, 51 ev) `pub19` 0.692252 → 0.537025, 34-noise 0.778196 (p = 3.001e-09) → 0.504252; DFI (N = 105, 36 ev) `pub19` 0.706017 → 0.366064, 34-noise 0.821899 (p = 3.954e-11) → 0.470273.
