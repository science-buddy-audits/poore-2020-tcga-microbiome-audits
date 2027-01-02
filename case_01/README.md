# Identifying Robust Microbiota Signatures and Interpretable Rules to Distinguish Cancer Subtypes

**Independent Audit Brief · `CASE_01`** — **Recommendation: Retraction / Major Correction**

*Headline scores fall sharply under independent patient-grouped refits, nonzero-masked Voom values at raw zeros beat binary presence, and both pipelines collapse on unseen sequencing centers and assays.*

- **Paper:** Chen et al., Frontiers in Molecular Biosciences (2020) · Unretracted
- **DOI:** [10.3389/fmolb.2020.604794](https://doi.org/10.3389/fmolb.2020.604794)
- **Full Text:** [PMC7672214](https://pmc.ncbi.nlm.nih.gov/articles/PMC7672214/)
- **Audit Date:** 2027-01-01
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
| **Independent refit drop** | `Score −37% to −55%` | Relative drop in chance-corrected classification score (0 chance, <0 possible, 1 perfect; not raw accuracy) without oversampling. |
| **Nonzero-masked Voom** | `0.773 vs. 0.558` | Replacing nonzeros with fold medians while keeping Voom values at raw zeros (85.9%) hit 78.6% right (+0.214 vs. binary). |
| **New centers & DNA** | `6% to 8% right` | Patient-disjoint DNA models fell to near-chance across 24 cancer types at unseen sequencing centers and on same-patient DNA. |

> [!CAUTION]
> **What did we find?**
>
> This unretracted study reuses two microbial tables from the retracted 2020 cancer-microbiome paper and argues their agreement demonstrates robust cancer fingerprints. Re-testing the authors' exact feature lists shows that nearest-neighbor chance-corrected classification scores fall sharply under an independent patient-grouped refit without oversampling, retaining adjusted Voom values at raw-zero positions while replacing nonzero counts with training-fold medians still beats binary detection, and both pipelines collapse across sequencing centers (the labs running the DNA/RNA machines, distinct from care hospitals) and across assays.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Following the 2020 cancer-microbiome study (retracted in 2024), researchers trained computer models to tell **32 cancer types** apart using microbial measurements from tumor and blood samples across two counting tables, arguing that agreement across both tables showed the fingerprints were reliable.

### What was measured and how

The authors downloaded two pre-computed microbial tables from the 2020 study (no new patients or lab samples):

- A raw counting table (**17,625 samples**, **1,993 microbial groups**) and a smaller adjusted table (**13,517 samples**, **1,594 groups**), where **97.33%** of all raw entries (and **85.88%** in the 277 selected features) were exact zeros.

To balance rare cancers, they used synthetic oversampling and 10-fold cross-validation in Weka. Note that TCGA **sequencing centers** are the specialized genome labs that processed the DNA and RNA—not the hospitals or clinics where patients received care.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Chance-corrected score (MCC)** | Matthews Correlation Coefficient: **0** = chance guessing, **< 0** possible (worse than chance), **1** = perfect. The **55%** and **37%** drops below are relative declines in this MCC score, not raw accuracy. |
| **Synthetic oversampling & grouping** | Adding synthetic copies of rare samples. Our independent alternative fit removes oversampling, groups each patient's samples into one fold, uses 3 folds instead of 10, and runs in scikit-learn rather than Weka. |
| **Nearest-neighbor model (kNN)** | Predicts a sample's cancer type from the most similar training samples; sensitive to oversampling, patient grouping, and fold splitting. |
| **Nonzero-masked Voom check** | Supervised batch adjustment assigns cancer-linked values to raw-zero positions. Replacing nonzero positions with training-fold medians retains Voom values at raw-zero positions and preserves *where* detections occurred, so we compare against a binary detected/not-detected baseline. |
| **Unseen-center & same-patient checks** | Testing on unseen genome sequencing labs (excluding those patients from training), or on DNA from the same patients whose RNA trained the model. |

### What our audit found

Using the exact tables and ranked microbe lists from the paper's supplements, we ran four direct checks:

1. **Nearest-neighbor MCC scores fell sharply under an independent patient-grouped refit.** Under a 3-fold patient-grouped scikit-learn 5-neighbor fit without oversampling, MCC dropped **55% relative** on table 1 (**0.804 → 0.363**) and **37% relative** on table 2 (**0.889 → 0.562**)—trailing Random Forest (**0.784**). Because oversampling, grouping, fold count, and software change together, this does not isolate oversampling alone, but refutes the published nearest-neighbor ranking.
2. **Nonzero-masked Voom values beat binary detection patterns.** Across the 277 selected features (**85.88%** raw zeros; **97.33%** full table), replacing nonzero positions with training-fold medians inside each split while retaining Voom values at raw-zero positions still achieved **78.6% accuracy (MCC 0.773)** across 32 cancers—beating a raw binary detected/not-detected comparator (**MCC 0.558**) by **+0.214**, without attributing all predictive signal solely to leakage.
3. **Both tables collapsed on unseen sequencing centers.** Training DNA models on some sequencing labs and testing on held-out labs (strictly excluding held-out patients) dropped accuracy to **6.2%** (MCC **0.010**) on table 1 and **7.7%** (MCC **0.016**) on table 2 across the **24 cancer types** in WGS (479 Kraken / 255 SHOGUN test rows had labels absent from their training fold).
4. **Both tables failed across lab methods on the same patients.** Training on RNA and testing on DNA from the **same patients** (**4,473** DNA samples from **1,979** people on table 1; **2,976** samples from **1,381** people on table 2) dropped accuracy to **6.9%** (MCC **0.016**) and **9.2%** (MCC **0.033**). Agreement across tables reflected shared lab-batch structure, not portable biology.

> [!NOTE]
> **What should I take away?**
>
> Agreement between two tables from the retracted 2020 dataset did not establish portable cancer signatures. Nearest-neighbor MCC scores fell 37%–55% relative under an independent patient-grouped refit, nonzero-masked Voom (nonzeros replaced by fold medians; Voom values kept at raw zeros) beat binary detection patterns, and both pipelines collapsed across unseen sequencing centers and RNA-to-DNA testing.
>
> Our verdict is **Invalidated**. Neither pipeline transfers across sequencing centers or sequencing methods.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Chen et al.* (*Frontiers in Molecular Biosciences*, 2020; PMC7672214; unretracted), which applies machine-learning classifiers and decision rules to two Poore et al. (2020) TCGA microbial tables—Kraken (17,625 samples, 1,993 features) and SHOGUN (13,517 samples, 1,594 features)—and argues that concordant performance across pipelines demonstrates robust 32-cancer microbial signatures.

### 1. Clinical and scientific question
Do the published microbial feature lists and machine-learning classifiers from *Chen et al.* (2020) identify genuine, reproducible cancer-type microbiota signatures that hold up under independent patient-grouped validation and generalize across sequencing centers (genomic processing labs, distinct from clinical care sites) and sequencing assays?

### 2. What held up
- **Pooled patient-grouped Random Forest retains high within-dataset MCC:** In our independent 3-fold patient-grouped CV without oversampling, pooled Random Forest achieves MCC **0.823** on Kraken-Raw (17,625 rows) and **0.784** on SHOGUN-Voom (13,517 rows). Separately, a within-UNC single-center total read-count baseline (10,835 rows) scores MCC **0.014**; because these evaluate different cohorts (pooled multi-center vs. UNC-only), they are not a matched within-center comparison, and pooled performance remains heavily confounded by sequencing center and assay.

### 3. What invalidates the headline claim
- **Independent patient-grouped 5-NN drops sharply and reverses SHOGUN's winning model:** Whereas the paper reports Weka 10-fold CV with SMOTE, our independent alternative fit (fixed published feature rankings, scikit-learn 5-NN, 3 patient-grouped folds, no oversampling) drops kNN MCC from **0.804 to 0.363** (−0.441, −55% relative) on Kraken-Raw and from **0.889 to 0.562** (−0.327, −37% relative) on SHOGUN-Voom (see Figure 1), trailing Random Forest (**0.784**). Because oversampling, patient grouping, fold count, and implementation change simultaneously, this comparison does not isolate SMOTE alone or establish the exact split order, but it refutes the stability of the published kNN ranking.
- **Nonzero-masked SHOGUN-Voom (retaining raw-zero values) exceeds raw binary presence:** Unpruned CART leaf counts on the top-1,481 features (**2,026** on SHOGUN-Voom vs. **2,748** on SHOGUN-Raw, compared with **2,030** published rules) support matrix identification of `SHOGUN-Voom-SNM-Quantile` with uncertainty. Exact raw zeros comprise **97.33%** of the full 1,594-feature SHOGUN table and **85.88%** of the 277 selected features. Replacing **nonzero** positions with **training-fold** Voom column medians in both training and test partitions while retaining Voom values at raw-zero positions (which preserves the binary detection pattern) yields RF MCC **0.773** (78.6% accuracy)—exceeding raw binary presence/absence (MCC **0.558**) by **+0.214** (see Figure 1), without attributing all predictive performance solely to leaked labels.
- **Complete collapse on unseen WGS sequencing centers (patient-disjoint):** Under assay-matched, patient-disjoint WGS leave-one-center-out (LOCO) testing across the **24 WGS cancer types** (excluding all held-out `case_uuid`s from training), Random Forest collapses to MCC **0.010** (6.2% accuracy) on Kraken-Raw (N = 4,638; 479 test rows with labels absent from their training fold) and **0.016** (7.7% accuracy) on SHOGUN-Voom (N = 3,426; 255 unsupported-label rows; kNN: −0.018 and −0.001).
- **Complete collapse across RNA vs. DNA of the same patients:** Training on RNA-Seq and testing on WGS from the same patients (**4,473** WGS samples from **1,979** people on Kraken; **2,976** WGS samples from **1,381** people on SHOGUN) collapses Random Forest to MCC **0.016** (6.9% accuracy) on Kraken-Raw and **0.033** (9.2% accuracy) on SHOGUN-Voom (see Figure 1).

### 4. Clinical and editorial implications
For clinicians and researchers, the published microbial rules and classifiers cannot be used for cancer-type identification. For journal editors, this unretracted paper directly inherits the retracted Poore et al. (2020) Voom-SNM zero-cell shifts and TCGA batch confounding, while its Table 2 kNN scores fail to hold under independent patient-grouped validation.

### 5. What evidence would resolve uncertainty
Establishing robust pan-cancer microbial signatures would require raw host-depleted sequencing data (never pre-normalized Voom-SNM tables), strict patient- and center-disjoint cross-validation with any class balancing confined strictly inside training folds, and demonstrated cross-center and cross-assay portability.

### Figure 1 · Plain-English Summary: Independent Refit, Nonzero-Masked Voom & Collapse

![Figure 1 · Plain-English Summary: Independent Refit, Nonzero-Masked Voom & Collapse](./figures/fig1_layer1_plain_english.png)

*Chance-corrected classification scores (MCC: 0 = chance, <0 possible, 1 = perfect). Chen et al.'s #1 SHOGUN model drops from 0.89 to 0.56 (−37% relative MCC) under our independent patient-grouped 5-NN fit without oversampling; replacing nonzero positions with training-fold medians while retaining SHOGUN-Voom values at the 85.9% raw-zero positions in top-277 scores 0.77 (vs. 0.56 raw binary presence, which preserves the detection pattern), while patient-disjoint held-out WGS centers (0.02) and same-patient RNA → DNA (0.03) fall near the UNC read-count floor (0.01).*

> [!NOTE]
> **Why the Verdict Is 'Invalidated'**
>
> Every pillar of *Chen et al.*'s robustness claim fails direct empirical testing on the paper's exact feature lists: independent patient-grouped 5-NN without oversampling drops kNN MCC by 0.33–0.44 and reverses the winning SHOGUN model; nonzero-masked SHOGUN-Voom (nonzeros replaced by fold medians; Voom values retained at the 85.88% raw-zero positions in top-277) scores MCC 0.773 vs. 0.558 binary presence; and both Kraken and SHOGUN collapse to near-chance across patient-disjoint held-out WGS centers (MCC ≤ 0.016) and across same-patient RNA→WGS (MCC ≤ 0.033).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All Kraken-Raw and SHOGUN-Voom evaluations below use the authors' exact published mRMR feature rankings (Supplementary Tables S1 and S2) on the Poore et al. (2020) matrices as an independent alternative fit, with SHOGUN-Raw reported alongside as a sensitivity control (see Figure 2).

### Table 2.1 · Independent Alternative Fits, Nonzero-Masked Voom & Portability Stress Tests

| Test / Dimension | Evidence Type | Paper Benchmark (Table 2) | Audit Result (Exact Tables S1/S2) | Interpretation |
| --- | --- | --- | --- | --- |
| **Kraken-Raw Exact Top-682 kNN** | Independent alternative fit | kNN MCC **0.804** (Weka 10-fold + SMOTE) | 3-fold GroupCase 5-NN (no oversampling): **0.3630** (Δ = −0.441) | Drops −55% relative under combined protocol changes |
| **SHOGUN-Voom Exact Top-277 kNN** | Independent alternative fit | kNN MCC **0.889** (Weka 10-fold + SMOTE) | 3-fold GroupCase 5-NN (no oversampling): **0.5621** (Δ = −0.327; Raw **0.3950**) | Drops −37% relative & trails RF (0.7837) |
| **Kraken-Raw & SHOGUN-Voom RF** | Independent alternative fit | Kraken **0.918** / SHOGUN **0.878** | 3-fold GroupCase CV: Kraken-Raw **0.8226** / SHOGUN-Voom **0.7837** (Raw **0.7425**) | High pooled within-dataset MCC, confounded by batch |
| **SHOGUN-Voom Nonzero-Masked Check** | Same-data diagnostic | 85.88% raw zeros in top-277 (97.33% full) | Nonzeros → fold medians (Voom kept at raw zeros) RF: **0.7727** (78.55% ACC) vs. raw binary **0.5584** (+0.2143) | Voom values at raw-zero positions add +0.2143 MCC above retained detection pattern |
| **Patient-Disjoint WGS-Only LOCO** | Cross-center stress test | Not claimed by paper (24 WGS types) | Kraken-Raw (N = 4,638): RF **0.0095**, kNN **−0.0182**; SHOGUN-Voom (N = 3,426): RF **0.0155**, kNN **−0.0011** | Neither Kraken nor SHOGUN transfers across sequencing centers |
| **Cross-Assay (RNA ↔ WGS)** | Cross-assay stress test | Not claimed by paper | Same-patient RNA→WGS: Kraken-Raw **0.0160** (4,473 rows / 1,979 people) / SHOGUN-Voom **0.0327** (2,976 / 1,381); Disjoint WGS→RNA: **0.0131** / **0.0030** | Both pipelines are assay-specific |
| **Within-UNC Library-Size Baseline** | Separate-cohort control | UNC-only baseline (N = 10,835) | Within-UNC GroupCase lib-size RF: ACC **0.0714**, MCC **0.0137** | Read depth alone is near chance inside UNC (distinct cohort from pooled RF) |

### 1. Matrix Identification Evidence
- **Question answered:** Which Poore et al. (2020) Kraken and SHOGUN files match *Chen et al.*'s supplementary tables?
- **Verification:** Supplementary Table S1 lists **1,993** mRMR-ranked Kraken features, matching `Kraken-TCGA-Raw-Data-17625-Samples.csv` (582/582 top-582 features matched), whereas `Kraken-TCGA-Voom-SNM-Full-Data.csv` contains only 1,795 features. For SHOGUN (13,517 × 1,594), both `SHOGUN-TCGA-Voom-SNM-Quantile` and `SHOGUN-TCGA-Raw` share the 1,594 columns (146/146 RF and 277/277 kNN features matched). Fitting an unpruned `sklearn` CART decision tree on the top 1,481 Table S2 features yields **2,026 leaves** on `SHOGUN-Voom` vs. **2,748 leaves** on `SHOGUN-Raw`, compared with **2,030 rules** reported in Paper Table 3. While this provides matrix-identification evidence pointing to `SHOGUN-Voom-SNM-Quantile`, it does not prove identity with Weka's CART implementation, so we also report `SHOGUN-Raw` across every stress test.

### 2. Independent Alternative Fit vs. Published Table 2 Protocol
- **Methodological contrast:** The published study used Weka, SMOTE oversampling, and 10-fold cross-validation. Our independent alternative fit uses the fixed published Table S1/S2 feature rankings, scikit-learn 5-nearest-neighbor (`KNeighborsClassifier`) and Random Forest models, 3 patient-grouped folds (`StratifiedGroupKFold` on `case_uuid`), and no oversampling.
- **What happened and scope of attribution:** Under this independent alternative fit, Kraken-Raw kNN (top-682) falls from **0.804 to 0.3630** (−0.441, −55% relative) and SHOGUN-Voom kNN (top-277) falls from **0.889 to 0.5621** (−0.327, −37% relative; SHOGUN-Raw 0.3950), while Random Forest scores **0.8226** (Kraken-Raw) and **0.7837** (SHOGUN-Voom; see Figure 2). Because oversampling, patient grouping, fold count, and software implementation change simultaneously, this comparison cannot isolate SMOTE alone, establish the authors' exact split order, or prove which synthetic neighbors crossed folds; it establishes that the published kNN dominance does not survive patient-grouped evaluation without oversampling.

### 3. Nonzero-Masked Voom Diagnostic & Patient-Disjoint Cross-Center / Cross-Assay Collapse
- **Nonzero-masked Voom diagnostic:** Exact raw zeros comprise **97.33%** of the full 1,594-feature SHOGUN matrix and **85.88%** of the 277 selected features. Replacing every **nonzero** raw-count position with the **training-fold** Voom column median in both training and test partitions inside each split retains Voom values at raw-zero positions while still preserving *where* detections occurred (the retained detection pattern), so we benchmark directly against raw binary presence/absence (`raw > 0`, MCC **0.5584**). Nonzero-masked Voom achieves RF MCC **0.7727** (78.55% ACC)—exceeding raw binary presence by **+0.2143** without attributing all predictive performance solely to leaked labels.
- **Portability stress tests:** Under patient-disjoint WGS-only leave-one-center-out validation across centers with ≥50 WGS samples (**24 WGS cancer types**, strictly excluding all held-out `case_uuid`s from training and asserting zero patient overlap in every fold), Random Forest collapses to MCC **0.0095** (6.17% ACC; kNN **−0.0182**, 3.02% ACC) on Kraken-Raw (N = 4,638) and **0.0155** (7.71% ACC; kNN **−0.0011**, 5.72% ACC) on SHOGUN-Voom (N = 3,426; SHOGUN-Raw RF **0.0554** / 10.30% ACC, kNN **0.0573** / 11.21% ACC). Notably, **479** Kraken and **255** SHOGUN test rows belong to cancer types absent from their training fold, which is a structural limitation of TCGA's center-confounded design. Training on RNA-Seq and testing on WGS from the same patients (**4,473** test samples from **1,979** unique people on Kraken; **2,976** test samples from **1,381** unique people on SHOGUN) collapses to MCC **0.0160** and **0.0327**, with disjoint `WGS → RNA` similarly near zero (0.0131 and 0.0030; see Figure 3).
- **Scope qualifications:** Pooled RF MCC (0.8226 / 0.7837) and the UNC-only library-size control (MCC 0.0137 on 10,835 rows) evaluate different cohorts and are not a matched within-center experiment; Supplementary Tables S5–S6 (raw CART rule text) returned HTTP 500 from NCBI BioC, so CART complexity was assessed via unpruned `sklearn` decision-tree leaf counts.

### Figure 2 · Independent Alternative Fit & Nonzero-Masked Voom vs. Binary Presence

![Figure 2 · Independent Alternative Fit & Nonzero-Masked Voom vs. Binary Presence](./figures/fig2_layer2_smote_and_zero_leakage.png)

*Left: Independent unshuffled 3-fold patient-grouped CV without oversampling lowers Table 2 kNN MCC by −0.441 (Kraken-Raw) and −0.327 (SHOGUN-Voom, trailing RF). Right: Replacing nonzero positions with training-fold medians in both partitions while retaining SHOGUN-Voom values at raw-zero positions (85.9% of top-277; 97.3% full table; detection pattern preserved) scores MCC 0.773 (78.6% ACC) vs. 0.558 for raw binary presence (+0.214).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All 70 computed metrics below are deterministically reproduced offline by `uv run --frozen python case_01/reproduce_audit.py` (`audit_metrics.json`) using unmodified Poore et al. (2020) Kraken/SHOGUN matrices and NCBI BioC Supplementary Tables S1–S2 in `data/case_01/` (SHA-256 checksums pinned in `data_manifest.json`; see Figure 3).

### 1. Input Artifacts & Provenance
- **Manuscript:** Chen et al., *Frontiers in Molecular Biosciences* 7:604794 (2020), DOI `10.3389/fmolb.2020.604794`, PMCID `PMC7672214` (unretracted).
- **Source data:** `Kraken-TCGA-Raw-Data-17625-Samples.csv` (17,625 × 1,993), `SHOGUN-TCGA-Voom-SNM-Quantile` & `SHOGUN-TCGA-Raw` (13,517 × 1,594), `Metadata-TCGA-Kraken-17625-Samples.csv`, and Supplementary Tables S1 (1,993 Kraken mRMR features) and S2 (1,594 SHOGUN mRMR features).

### 2. Model Specifications & Departures from Published Protocol
- **Estimators:** `RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)`, `KNeighborsClassifier(n_neighbors=5, n_jobs=-1)`, and `DecisionTreeClassifier(random_state=42)`.
- **Patient-grouped CV without oversampling (`_eval_groupcase_cv`):** Independent unshuffled 3-fold `StratifiedGroupKFold(n_splits=3)` grouped by `case_uuid`, without oversampling, using exact Table S1 (top-582 RF, top-682 kNN) and Table S2 (top-146 RF, top-277 kNN) feature subsets (`random_state=42` applies to the random forest and decision tree, not the unshuffled splitter or deterministic 5-NN).
- **Nonzero-masked Voom diagnostic (`audit_groupcase_cv_and_leakage`):** On SHOGUN top-277 features (85.88% raw zeros vs. 97.33% in the full 1,594-feature matrix), computes column-wise Voom medians strictly on training rows inside each split, replaces all **nonzero** positions (`raw_count > 0`) in both training and test partitions with those training-fold medians while retaining Voom values at raw-zero positions (preserving the binary detection pattern), and compares against raw binary presence/absence (`raw > 0`).
- **Patient-disjoint transfer stress tests (`_run_wgs_loco_and_cross_assay`):** WGS-only leave-one-center-out across centers with ≥50 WGS samples (24 WGS cancer types), excluding all held-out `case_uuid`s from training and asserting `len(train_uuids & test_uuids) == 0` in every fold (479 Kraken / 255 SHOGUN test rows have labels absent from the training fold), plus same-patient `RNA → WGS` (4,473 rows / 1,979 people on Kraken; 2,976 rows / 1,381 people on SHOGUN) and patient-disjoint `WGS → RNA`.

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_01
uv run --frozen python case_01/reproduce_audit.py
uv run --frozen python case_01/make_figures.py
```

### Table 3.1 · Cohort & Matrix Fingerprinting Accounting

| Matrix / Subset | Dimensions / N | Matched Features | Role in Audit |
| --- | --- | --- | --- |
| `Kraken-Raw` (Table S1) | 17,625 × 1,993 | 582 / 582 (RF), 682 / 682 (kNN) | Primary Kraken replication & transfer tests |
| `SHOGUN-Voom-SNM-Quantile` (Table S2) | 13,517 × 1,594 | 146 / 146 (RF), 277 / 277 (kNN) | Primary SHOGUN replication (2,026 CART leaves vs. 2,030 Table 3) |
| `SHOGUN-Raw` (Table S2) | 13,517 × 1,594 | 146 / 146 (RF), 277 / 277 (kNN) | Sensitivity control (2,748 CART leaves; 85.88% raw zeros in top-277, 97.33% full) |
| Patient-disjoint WGS LOCO cohorts | Kraken N = 4,638; SHOGUN N = 3,426 (24 WGS types) | Exact Table S1 / S2 subsets | Assay-matched cross-center generalization (479 / 255 unsupported-label test rows) |
| Cross-assay cohorts (RNA→WGS / WGS→RNA) | Kraken 4,473 (1,979 people) / 10,154; SHOGUN 2,976 (1,381 people) / 8,199 | Exact Table S1 / S2 RF subsets | Same-patient & patient-disjoint cross-assay checks |
| Within-UNC library-size baseline | N = 10,835 | Total read count only | Separate-cohort within-center read-depth control |

### Table 3.2 · Exact Computed Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Paper Benchmark / Notes |
| --- | --- | --- | --- |
| Kraken-Raw kNN (top-682, no SMOTE) | `kraken_raw_knn_mcc` / `kraken_raw_knn_acc` | 0.3630 / 0.3939 | Paper `paper_kraken_knn_top682_mcc` = 0.804 (Δ = −0.441) |
| SHOGUN-Voom kNN (top-277, no SMOTE) | `shogun_voom_knn_mcc` / `shogun_voom_knn_acc` | 0.5621 / 0.5874 | Paper `paper_shogun_knn_top277_mcc` = 0.889 (Δ = −0.327); Raw = 0.3950 |
| Kraken-Raw & SHOGUN-Voom RF (no SMOTE) | `kraken_raw_rf_mcc` / `shogun_voom_rf_mcc` | 0.8226 / 0.7837 | Paper 0.918 / 0.878; SHOGUN-Raw RF = 0.7425 |
| SHOGUN-Voom nonzero-masked (Voom kept at raw zeros) vs. binary | `shogun_voom_raw_zeros_rf_mcc` / `shogun_raw_binary_presence_rf_mcc` | 0.7727 / 0.5584 | ACC 0.7855; nonzeros → fold medians, Voom kept at 85.88% raw zeros (Δ = +0.2143) |
| Patient-disjoint WGS LOCO RF (Kraken / SHOGUN) | `kraken_raw_wgs_loco_rf_mcc` / `shogun_voom_wgs_loco_rf_mcc` | 0.0095 / 0.0155 | ACC 0.0617 / 0.0771; kNN −0.0182 / −0.0011; SHOGUN-Raw RF 0.0554 / kNN 0.0573 |
| Same-patient RNA→WGS RF (Kraken / SHOGUN) | `kraken_raw_r2w_rf_mcc` / `shogun_voom_r2w_rf_mcc` | 0.0160 / 0.0327 | ACC 0.0693 (1,979 people) / 0.0921 (1,381 people); SHOGUN-Raw −0.0124 |
| Disjoint WGS→RNA RF (Kraken / SHOGUN) | `kraken_raw_w2r_rf_mcc` / `shogun_voom_w2r_rf_mcc` | 0.0131 / 0.0030 | ACC 0.0459 / 0.0574; SHOGUN-Raw −0.0261 |
| Within-UNC library-size baseline | `unc_libsize_rf_mcc` / `unc_libsize_rf_acc` | 0.0137 / 0.0714 | N = 10,835 within-center negative control |

### Figure 3 · Patient-Disjoint Cross-Center (WGS LOCO) & Cross-Assay Transfer

![Figure 3 · Patient-Disjoint Cross-Center (WGS LOCO) & Cross-Assay Transfer](./figures/fig3_layer3_transfer_collapse.png)

*Both Kraken-Raw (Table S1) and SHOGUN-Voom / SHOGUN-Raw (Table S2) collapse from pooled GroupCase CV (MCC 0.74–0.82) to near-chance across patient-disjoint held-out WGS centers (24 WGS cancer types; RF MCC 0.010, 0.016, 0.055) and across RNA-Seq vs. WGS of the same patients (4,473 rows / 1,979 people Kraken; 2,976 rows / 1,381 people SHOGUN).*
