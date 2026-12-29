# Identifying Robust Microbiota Signatures and Interpretable Rules to Distinguish Cancer Subtypes

**Independent Audit Brief · `CASE_01`** — **Recommendation: Retraction / Major Correction**

- **Paper:** Chen et al., Frontiers in Molecular Biosciences (2020) · Unretracted
- **Published:** Frontiers in Molecular Biosciences (2020)
- **DOI:** [10.3389/fmolb.2020.604794](https://doi.org/10.3389/fmolb.2020.604794)
- **Full Text:** [PMC7672214](https://pmc.ncbi.nlm.nih.gov/articles/PMC7672214/)
- **Audit Date:** 2026-12-29
- **PDF Brief:** [case_01_audit_brief.pdf](./case_01_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_01
uv run python case_01/reproduce_audit.py
uv run python case_01/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Leak-Free kNN Drop** | `−0.441 / −0.327 MCC` | Kraken-Raw 0.804→0.363 & SHOGUN-Voom 0.889→0.562 (exact Tables S1/S2) |
| **WGS-Only Cross-Center** | `MCC 0.007 / 0.068` | Kraken-Raw (6.0% ACC) & SHOGUN-Voom (12.7% ACC) held-out centers |
| **SHOGUN Raw-Zeros Only** | `MCC 0.774` | 85.9% exact-zero cells alone beat raw binary presence (0.558) by +0.215 |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Chen et al.* (2020, *Frontiers in Molecular Biosciences*), which trains machine-learning classifiers on Poore et al. (2020) TCGA Kraken (17,625 samples, 1,993 features) and SHOGUN (13,517 samples, 1,594 features) tables across 32 cancer types and claims cross-pipeline agreement proves robust cancer-type signatures.
>
> - **Layer 1 (Plain English):** Direct re-tests on **both** Kraken and SHOGUN using the authors' exact published feature lists, showing why pre-split oversampling, zero-cell label leakage, and sequencing-center confounding explain the reported scores.
> - **Layer 2 (Methodological Walkthrough):** Exact-feature replications, raw-zero leakage diagnostics, cross-center/cross-assay stress tests, and within-center controls separated by evidence type.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_01/reproduce_audit.py` (`audit_metrics.json`) and matrix fingerprinting verification.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Chen et al. (2020) trained classifiers on microbial read tables from two Poore et al. (2020) TCGA pipelines—Kraken (17,625 samples) and SHOGUN (13,517 samples)—and argued that agreement across both pipelines proved robust cancer-type microbial signatures. Using the exact data matrices and Supplementary Tables S1–S2 feature lists from the paper, we tested every core claim directly (see Figure 1).

Four straightforward tests across both pipelines show that the reported cancer-type accuracy reflects data leakage and hospital/platform artifacts rather than portable tumor biology:

1. **Oversampling before splitting inflates headline accuracy and reverses the winning model:** The paper balanced rare cancer types before cross-validation, letting near-duplicate copies of the same patient appear in both training and test sets. Removing that leakage on the authors' exact feature lists drops nearest-neighbor (kNN) skill sharply on both Kraken (from 0.804 down to 0.363) and SHOGUN (from 0.889 down to 0.562), reversing the paper's claim that kNN is the best SHOGUN classifier.
2. **Normalized empty cells alone classify 32 cancers on SHOGUN:** In the SHOGUN data, 85.9% of raw microbial counts are exact zeros. Yet keeping only those zero-read cells—after Poore's supervised normalization—still classifies 32 cancer types at 0.774 skill (78.7% accuracy), beating actual presence/absence of detected microbes (0.558). The normalization itself encoded the cancer labels into empty cells.
3. **Both Kraken and SHOGUN collapse on unseen sequencing centers:** When models are trained on one set of DNA sequencing centers and tested on held-out centers (same DNA assay), accuracy collapses to 6.0% on Kraken and 12.7% on SHOGUN (near random guessing).
4. **Both pipelines fail across assays on the exact same patients:** When trained on RNA sequencing and tested on DNA sequencing from the **exact same patients**, accuracy drops to 6.9% on Kraken and 9.2% on SHOGUN. Agreement between Kraken and SHOGUN merely reflects shared TCGA batch structure.

### Figure 1 · Plain-English Summary: Leakage Inflation & Real-World Collapse

![Figure 1 · Plain-English Summary: Leakage Inflation & Real-World Collapse](./figures/fig1_layer1_plain_english.png)

*Chen et al.'s #1 SHOGUN model drops from 0.89 to 0.56 once pre-CV oversampling is removed; empty raw-zero cells alone score 0.77, while held-out hospitals (0.07) and same-patient RNA → DNA (0.03) collapse near the read-count floor (0.01).*

> [!NOTE]
> **What This Does — and Does NOT — Show**
>
> - **Supported finding:** Comparing Kraken-Raw and SHOGUN-Voom does **not** establish biological robustness—both inherit the same TCGA center/assay batch structure, both suffer severe pre-split oversampling inflation, SHOGUN-Voom leaks cancer labels into exact zero-read cells, and both collapse across sequencing centers and across RNA vs. DNA of the same patients.
> - **Important qualifications:** Within a single sequencing center, Random Forest retains predictive signal above total read count alone (Kraken-Raw GroupCase MCC 0.823, SHOGUN-Voom 0.784 vs. UNC read-count baseline 0.014); our leak-free validation used 3-fold patient-grouped CV vs. the paper's 10-fold CV; and Supplementary Tables S5–S6 (raw CART rule strings) returned HTTP 500 from NCBI BioC, so CART leaf counts were audited via unpruned `sklearn` CART (2,026 leaves on SHOGUN-Voom vs. 2,748 on SHOGUN-Raw vs. 2,030 in Table 3).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All Kraken-Raw and SHOGUN-Voom tests below use the authors' exact published mRMR feature rankings (Supplementary Tables S1 and S2) on the exact fingerprinted Poore matrices, with SHOGUN-Raw reported alongside as sensitivity (see Figure 2).

| Test / Dimension | Evidence Type | Paper Benchmark (Table 2) | Audit Result (Exact Tables S1/S2) | Interpretation |
| --- | --- | --- | --- | --- |
| **Kraken-Raw Exact Top-682 kNN** | Direct replication | kNN MCC **0.804** (10-fold) | 3-fold GroupCase CV (no SMOTE): **0.3630** (Δ = −0.441) | Table 2 kNN heavily SMOTE-inflated |
| **SHOGUN-Voom Exact Top-277 kNN** | Direct replication | kNN MCC **0.889** (10-fold) | 3-fold GroupCase CV (no SMOTE): **0.5621** (Δ = −0.327; SHOGUN-Raw **0.3950**) | Paper's #1 SHOGUN model drops sharply & loses to RF without pre-CV SMOTE |
| **Kraken-Raw & SHOGUN-Voom RF** | Direct replication | Kraken **0.918** / SHOGUN **0.878** | 3-fold GroupCase CV: Kraken-Raw **0.8226** / SHOGUN-Voom **0.7837** (SHOGUN-Raw **0.7425**) | Substantial in-distribution signal, but inflated in Table 2 |
| **SHOGUN-Voom Raw-Zeros Leakage** | Same-data diagnostic | 85.9% exact raw zeros | Voom values at raw-zero cells only: RF MCC **0.7738** vs. raw-binary **0.5584** (+0.2154) | Supervised Voom-SNM leaks cancer labels into zero-read cells |
| **WGS-Only Leave-One-Center-Out** | Cross-center stress test | Not claimed by paper | Kraken-Raw (N=4,638): RF **0.0065**, kNN **−0.0170**; SHOGUN-Voom (N=3,426): RF **0.0679**, kNN **0.0184** | Neither Kraken nor SHOGUN transfers across centers |
| **Cross-Assay (RNA ↔ WGS)** | Cross-assay stress test | Not claimed by paper | Same-patient RNA→WGS: Kraken-Raw **0.0160** / SHOGUN-Voom **0.0327**; Disjoint WGS→RNA: **0.0131** / **0.0030** | Both pipelines are strictly assay-specific |
| **Within-UNC Library-Size Baseline** | Same-data control | In-distribution control | Within-UNC GroupCase lib-size baseline (N=10,835): RF ACC **0.0714**, MCC **0.0137** | Within-center signal exceeds library size alone |

### Exact Matrix Fingerprinting
- **Kraken (17,625 × 1,993):** Supplementary Table S1 (1,993 features) matches `Kraken-TCGA-Raw-Data-17625-Samples.csv` (582/582 top-582 matched), whereas `Kraken-TCGA-Voom-SNM-Full-Data.csv` has only 1,795 features.
- **SHOGUN (13,517 × 1,594):** Both `SHOGUN-TCGA-Voom-SNM-Quantile` and `SHOGUN-TCGA-Raw` share the exact 1,594 columns (146/146 and 277/277 matched), and CART leaf fingerprinting on top-1,481 S2 features (2,026 leaves on SHOGUN-Voom vs. 2,748 on SHOGUN-Raw vs. 2,030 rules in Paper Table 3) identifies `SHOGUN-TCGA-Voom-SNM-Quantile` as the published SHOGUN matrix.

### Figure 2 · Pre-CV SMOTE Inflation & SHOGUN-Voom Raw-Zero Leakage

![Figure 2 · Pre-CV SMOTE Inflation & SHOGUN-Voom Raw-Zero Leakage](./figures/fig2_layer2_smote_and_zero_leakage.png)

*Left: Leak-free 3-fold GroupCase CV drops Table 2 kNN by −0.441 (Kraken-Raw) and −0.327 (SHOGUN-Voom), reversing SHOGUN's winning algorithm. Right: Voom values at exact raw-zero cells (85.9% of cells) score MCC 0.774 vs. 0.558 for raw binary presence.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

All exact-Table-S1/S2 Kraken-Raw and SHOGUN-Voom/Raw metrics below are reproduced offline by `uv run python case_01/reproduce_audit.py` (`audit_metrics.json`) using unmodified Poore Kraken/SHOGUN files and NCBI BioC Supplementary Tables S1–S2 in `data/case_01/` (SHA-256 checksums in `data_manifest.json`; see Figure 3).

### 1. Complete-Data Independent Script (`case_01/reproduce_audit.py` → `audit_metrics.json`)
- **Exact Matrices & Fingerprinting:** `Kraken-Raw` 17,625 × 1,993 (582/582 Table S1 matched); `SHOGUN-Voom-SNM-Quantile` 13,517 × 1,594 (146/146 RF and 277/277 kNN Table S2 matched; CART leaves 2,026 Voom vs. 2,748 Raw vs. 2,030 in Table 3).
- **Leak-Free 3-Fold GroupCase CV (no SMOTE, 100-tree RF / 5-NN):**
    - Kraken-Raw Table S1: RF top-582 ACC 0.8310 / MCC 0.8226 (paper 0.918); kNN top-682 ACC 0.3939 / MCC 0.3630 (paper 0.804).
    - SHOGUN-Voom Table S2 (primary): RF top-146 ACC 0.7958 / MCC 0.7837 (paper 0.878); kNN top-277 ACC 0.5874 / MCC 0.5621 (paper 0.889).
    - SHOGUN-Raw Table S2 (sensitivity): RF top-146 ACC 0.7570 / MCC 0.7425; kNN top-277 ACC 0.4308 / MCC 0.3950.
- **SHOGUN-Voom Exact-Raw-Zeros Leakage (85.88% raw zeros, top-277):** Voom-at-raw-zeros RF ACC 0.7865 / MCC 0.7738 vs. raw binary presence/absence RF MCC 0.5584.
- **Assay-Matched WGS-Only Leave-One-Center-Out (exact Table S1/S2 features):**
    - Kraken-Raw (N = 4,638): RF ACC 0.0595 / MCC 0.0065; kNN ACC 0.0313 / MCC −0.0170.
    - SHOGUN-Voom (N = 3,426): RF ACC 0.1267 / MCC 0.0679; kNN ACC 0.0762 / MCC 0.0184 (SHOGUN-Raw RF 0.0705, kNN 0.0591).
- **Cross-Assay Transfer (exact Table S1/S2 RF features):**
    - Same-patient `RNA → WGS`: Kraken-Raw (N = 4,473) ACC 0.0693 / MCC 0.0160; SHOGUN-Voom (N = 2,976) ACC 0.0921 / MCC 0.0327 (SHOGUN-Raw −0.0124).
    - Disjoint `WGS → RNA`: Kraken-Raw (N = 10,154) ACC 0.0459 / MCC 0.0131; SHOGUN-Voom (N = 8,199) ACC 0.0574 / MCC 0.0030 (SHOGUN-Raw −0.0261).
- **Within-UNC GroupCase Library-Size Baseline (N = 10,835):** RF ACC 0.0714 / MCC 0.0137.

### Figure 3 · Cross-Center (WGS LOCO) & Cross-Assay Transfer Across All 3 Matrices

![Figure 3 · Cross-Center (WGS LOCO) & Cross-Assay Transfer Across All 3 Matrices](./figures/fig3_layer3_transfer_collapse.png)

*Both Kraken-Raw (Table S1) and SHOGUN-Voom / SHOGUN-Raw (Table S2) collapse from in-distribution MCC 0.74–0.82 to near-chance across held-out WGS centers and across RNA-Seq vs. WGS of the exact same patients.*
