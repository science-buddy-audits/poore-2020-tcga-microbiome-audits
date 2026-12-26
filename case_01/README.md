# Identifying Robust Microbiota Signatures and Interpretable Rules to Distinguish Cancer Subtypes

**Independent Audit Brief · `CASE_01`** — **Recommendation: Retraction / Major Correction**

- **Paper:** Chen et al., Frontiers in Molecular Biosciences (2020) · Unretracted
- **Published:** Frontiers in Molecular Biosciences (2020)
- **DOI:** [10.3389/fmolb.2020.604794](https://doi.org/10.3389/fmolb.2020.604794)
- **Full Text:** [PMC7672214](https://pmc.ncbi.nlm.nih.gov/articles/PMC7672214/)
- **Audit Date:** 2026-12-26
- **PDF Brief:** [case_01_audit_brief.pdf](./case_01_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Exact Table S1/S2 kNN Drop** | `0.804→0.363 / 0.889→0.562` | Kraken-Raw top-682 & SHOGUN-Voom top-277 in leak-free GroupCase CV |
| **WGS-Only LOCO (Cross-Center)** | `MCC 0.007 / 0.068` | Kraken-Raw (5.95% ACC) & SHOGUN-Voom (12.7% ACC) exact mRMR |
| **SHOGUN Voom Raw-Zeros Only** | `MCC 0.774 (vs 0.558)` | 85.9% exact-zero cells alone beat raw binary presence by +0.215 |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Chen et al.* (2020, *Frontiers in Molecular Biosciences*), which trains classifiers on Poore et al. (2020) TCGA Kraken (`17,625 × 1,993`) and SHOGUN (`13,517 × 1,594`) datasets across 32 cancer types and reports 10-fold CV Kraken RF MCC = **0.918** (kNN **0.804**), SHOGUN kNN MCC = **0.889** (RF **0.878**), and 3,579 decision-tree rules.
>
> - **Layer 1 (Plain English):** Direct tests on **both** Kraken and SHOGUN using the authors' own exact Supplementary Tables S1 & S2 mRMR feature lists.
> - **Layer 2 (Methodological Walkthrough):** Exact-feature replications, cross-center/cross-assay stress tests, and within-center controls separated by evidence type.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `reproduce_audit.py` (`audit_metrics.json`) and `verify_finding.py`.

## Visual Summary (Key Audit Figures)

### 1. Pre-CV SMOTE Inflation & SHOGUN Voom Raw-Zero Leakage

![1. Pre-CV SMOTE Inflation & SHOGUN Voom Raw-Zero Leakage](./figures/fig1_smote_and_zero_leakage.png)

*Removing pre-CV SMOTE collapses Table 2 kNN (0.804→0.363 Kraken-Raw; 0.889→0.562 SHOGUN-Voom), while Voom values at exact raw-zero cells alone achieve MCC 0.774.*

### 2. Cross-Center (WGS LOCO) & Same-Patient Cross-Assay Collapse

![2. Cross-Center (WGS LOCO) & Same-Patient Cross-Assay Collapse](./figures/fig2_transfer_collapse.png)

*Both Kraken-Raw and SHOGUN-Voom collapse to near-chance across held-out sequencing centers and across RNA-Seq vs. WGS DNA of the exact same patients.*

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Chen et al. (2020) trained machine-learning models on microbial reads from both Poore et al. (2020) TCGA pipelines—Kraken (`17,625` samples, `1,993` features) and SHOGUN (`13,517` samples, `1,594` features)—and argued that agreement across Kraken and SHOGUN demonstrated robust cancer-type signatures. Matrix fingerprinting shows the authors used **`Kraken-TCGA-Raw`** (`1,993/1,993` Table S1 match vs. `1,795` in Kraken Voom-SNM-Full) and **`SHOGUN-TCGA-Voom-SNM-Quantile`** (CART leaf count `2,026` vs. `2,748` on SHOGUN-Raw vs. `2,030` in Table 3). Using both exact matrices and Supplementary Tables S1–S2 (via NCBI BioC), we tested every major claim directly.

Re-testing **both** Kraken-Raw and SHOGUN-Voom (with SHOGUN-Raw sensitivity) on the exact published feature sets yields four clear findings:

1. **Table 2 is substantially inflated by pre-CV oversampling on both Kraken and SHOGUN, reversing SHOGUN's winning algorithm:** Under leak-free 3-fold patient-grouped CV (no SMOTE) on the authors' exact Table S1/S2 mRMR subsets, Kraken-Raw kNN (top-682) drops from Table 2's **0.804** to **0.363** (−0.441 MCC) and SHOGUN-Voom kNN (top-277, the paper's #1 SHOGUN model) drops from **0.889** to **0.562** (−0.327 MCC; SHOGUN-Raw sensitivity: **0.395**). Random Forest beats kNN on SHOGUN once leakage is removed (**0.784** vs. **0.562**), though both RF models still drop from Table 2 (**0.918 → 0.823** Kraken-Raw; **0.878 → 0.784** SHOGUN-Voom).
2. **Both Kraken and SHOGUN collapse across sequencing centers (assay-matched WGS-only LOCO):** Holding out sequencing centers within WGS alone, Kraken-Raw (`N = 4,638`) falls to **5.95%** accuracy (**MCC = 0.0065**; kNN **−0.0170**), and SHOGUN-Voom (`N = 3,426`) falls to **12.67%** accuracy (**MCC = 0.0679**; kNN **0.0184**; SHOGUN-Raw RF **0.0705**).
3. **Both Kraken and SHOGUN collapse across assays on the exact same patients:** Training on RNA-Seq and testing on WGS DNA of the **same patients** yields **6.93%** accuracy (**MCC = 0.0160**, `N = 4,473`) on Kraken-Raw and **9.21%** (**MCC = 0.0327**, `N = 2,976`) on SHOGUN-Voom (SHOGUN-Raw: **−0.0124**). Disjoint WGS → RNA-Seq yields **4.59%** (**MCC = 0.0131**) on Kraken-Raw and **5.74%** (**MCC = 0.0030**) on SHOGUN-Voom.
4. **SHOGUN Voom-SNM injects target leakage into exact raw-count zeros:** Replacing all non-zero raw counts with feature medians and keeping `SHOGUN-Voom-SNM-Quantile` values **solely at exact raw zeros (`85.9%` of cells)** still classifies 32 cancer types at **RF MCC = 0.7738** (vs. **0.5584** for raw binary presence/absence). Meanwhile, within a single center (UNC), the CV-matched GroupCase library-size-only baseline is **MCC = 0.0137** (`N = 10,835`).

> [!NOTE]
> **What This Does — and Does NOT — Show**
>
> - **Supported finding:** Comparing Kraken-Raw and SHOGUN-Voom does **not** establish robustness—both pipelines share the exact same TCGA sequencing-center/assay batch structure, both suffer severe Table 2 kNN inflation under pre-CV SMOTE (−0.441 on Kraken-Raw and −0.327 on SHOGUN-Voom, reversing SHOGUN's winning algorithm), SHOGUN-Voom injects target leakage into exact raw-count zeros (MCC `0.7738` vs. raw-binary `0.5584`), and both collapse to near-chance across sequencing centers and across RNA-Seq vs. WGS of the same patients.
> - **Important qualifications:** In-distribution within-center Random Forest retains real predictive signal (Kraken-Raw GroupCase MCC `0.8226`, SHOGUN-Voom `0.7837`); our leak-free CV used 3-fold CV vs. the paper's 10-fold CV; and Supplementary Tables S5–S6 (raw CART rule strings) returned HTTP 500 from NCBI BioC, so CART leaf counts were audited via unpruned `sklearn` CART (`2,026` leaves on SHOGUN-Voom vs. `2,748` on SHOGUN-Raw vs. `2,030` in Table 3).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All Kraken-Raw and SHOGUN-Voom tests below use the authors' exact published mRMR feature rankings (Supplementary Tables S1 and S2) on the exact fingerprinted Poore matrices (with SHOGUN-Raw reported alongside as sensitivity).

| Test / Dimension | Evidence Type | Paper Benchmark (Table 2) | Audit Result (Exact Tables S1/S2) | Interpretation |
| --- | --- | --- | --- | --- |
| **Kraken-Raw Exact Top-682 kNN** | Direct replication | kNN MCC **0.804** (10-fold) | 3-fold GroupCase CV (no SMOTE): **0.3630** (Δ = −0.441) | Table 2 kNN heavily SMOTE-inflated |
| **SHOGUN-Voom Exact Top-277 kNN** | Direct replication | kNN MCC **0.889** (10-fold) | 3-fold GroupCase CV (no SMOTE): **0.5621** (Δ = −0.327; SHOGUN-Raw **0.3950**) | Paper's #1 SHOGUN model drops sharply & loses to RF without pre-CV SMOTE |
| **Kraken-Raw & SHOGUN-Voom RF** | Direct replication | Kraken **0.918** / SHOGUN **0.878** | 3-fold GroupCase CV: Kraken-Raw **0.8226** / SHOGUN-Voom **0.7837** (SHOGUN-Raw **0.7425**) | Substantial in-distribution signal, but inflated in Table 2 |
| **SHOGUN-Voom Raw-Zeros Leakage** | Same-data diagnostic | 85.9% exact raw zeros | Voom values at raw-zero cells only: RF MCC **0.7738** vs. raw-binary **0.5584** (+0.2154) | Supervised Voom-SNM leaks cancer labels into zero-read cells |
| **WGS-Only Leave-One-Center-Out** | Cross-center stress test | Not claimed by paper | Kraken-Raw (`N=4,638`): RF **0.0065**, kNN **−0.0170**; SHOGUN-Voom (`N=3,426`): RF **0.0679**, kNN **0.0184** | Neither Kraken nor SHOGUN transfers across centers |
| **Cross-Assay (RNA ↔ WGS)** | Cross-assay stress test | Not claimed by paper | Same-patient RNA→WGS: Kraken-Raw **0.0160** / SHOGUN-Voom **0.0327**; Disjoint WGS→RNA: **0.0131** / **0.0030** | Both pipelines are strictly assay-specific |
| **Within-UNC Library-Size Baseline** | Same-data control | In-distribution control | Within-UNC GroupCase lib-size baseline (`N=10,835`): RF ACC **0.0714**, MCC **0.0137** | Within-center signal exceeds library size alone |

### Exact Matrix Fingerprinting
- **Kraken (`17,625 × 1,993`):** Supplementary Table S1 (`1,993` features) matches `Kraken-TCGA-Raw-Data-17625-Samples.csv` (`582/582` top-582 matched), whereas `Kraken-TCGA-Voom-SNM-Full-Data.csv` has only `1,795` features.
- **SHOGUN (`13,517 × 1,594`):** Both `SHOGUN-TCGA-Voom-SNM-Quantile` and `SHOGUN-TCGA-Raw` share the exact `1,594` columns (`146/146` and `277/277` matched), and CART leaf fingerprinting on top-1,481 S2 features (`2,026` leaves on SHOGUN-Voom vs. `2,748` on SHOGUN-Raw vs. `2,030` rules in Paper Table 3) identifies `SHOGUN-TCGA-Voom-SNM-Quantile` as the published SHOGUN matrix.

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

All exact-Table-S1/S2 Kraken-Raw and SHOGUN-Voom/Raw metrics below are reproduced offline by `python3 -B deliverables/m3_poore_case_01_dossier/reproduce_audit.py` (`audit_metrics.json`) using unmodified Poore Kraken/SHOGUN files and NCBI BioC Supplementary Tables S1–S2 (populated by `python3 -B scripts/build_m3_poore_pack.py`, SHA-256 checksums in `data/manifest.json`), and independently corroborated by the automated Cloud Run Run 3 verification script (`runs/m3_poore_run_3/case_01/verify_finding.py`, exit code `0`).

### 1. Complete-Data Independent Script (`reproduce_audit.py` → `audit_metrics.json`)
- **Exact Matrices & Fingerprinting:** `Kraken-Raw` `17,625 × 1,993` (`582/582` Table S1 matched); `SHOGUN-Voom-SNM-Quantile` `13,517 × 1,594` (`146/146` RF and `277/277` kNN Table S2 matched; CART leaves `2,026` Voom vs. `2,748` Raw vs. `2,030` in Table 3).
- **Leak-Free 3-Fold GroupCase CV (no SMOTE, 100-tree RF / 5-NN):**
    - Kraken-Raw Table S1: RF top-582 ACC `0.8310` / MCC `0.8226` (paper `0.918`); kNN top-682 ACC `0.3939` / MCC `0.3630` (paper `0.804`).
    - SHOGUN-Voom Table S2 (primary): RF top-146 ACC `0.7958` / MCC `0.7837` (paper `0.878`); kNN top-277 ACC `0.5874` / MCC `0.5621` (paper `0.889`).
    - SHOGUN-Raw Table S2 (sensitivity): RF top-146 ACC `0.7570` / MCC `0.7425`; kNN top-277 ACC `0.4308` / MCC `0.3950`.
- **SHOGUN-Voom Exact-Raw-Zeros Leakage (`85.88%` raw zeros, top-277):** Voom-at-raw-zeros RF ACC `0.7865` / MCC `0.7738` vs. raw binary presence/absence RF MCC `0.5584`.
- **Assay-Matched WGS-Only Leave-One-Center-Out (exact Table S1/S2 features):**
    - Kraken-Raw (`N = 4,638`): RF ACC `0.0595` / MCC `0.0065`; kNN ACC `0.0313` / MCC `-0.0170`.
    - SHOGUN-Voom (`N = 3,426`): RF ACC `0.1267` / MCC `0.0679`; kNN ACC `0.0762` / MCC `0.0184` (SHOGUN-Raw RF `0.0705`, kNN `0.0591`).
- **Cross-Assay Transfer (exact Table S1/S2 RF features):**
    - Same-patient `RNA → WGS`: Kraken-Raw (`N = 4,473`) ACC `0.0693` / MCC `0.0160`; SHOGUN-Voom (`N = 2,976`) ACC `0.0921` / MCC `0.0327` (SHOGUN-Raw `-0.0124`).
    - Disjoint `WGS → RNA`: Kraken-Raw (`N = 10,154`) ACC `0.0459` / MCC `0.0131`; SHOGUN-Voom (`N = 8,199`) ACC `0.0574` / MCC `0.0030` (SHOGUN-Raw `-0.0261`).
- **Within-UNC GroupCase Library-Size Baseline (`N = 10,835`):** RF ACC `0.0714` / MCC `0.0137`.
