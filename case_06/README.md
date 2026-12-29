# Leveraging Circulating Microbiome Signatures to Predict Tumor Immune Microenvironment and Prognosis of Patients with Non-Small Cell Lung Cancer

**Independent Audit Brief · `CASE_06`** — **Recommendation: Retraction / Major Correction**

- **Paper:** Zhou et al., Journal of Translational Medicine (2023) · Unretracted
- **Published:** Journal of Translational Medicine (2023)
- **DOI:** [10.1186/s12967-023-04582-w](https://doi.org/10.1186/s12967-023-04582-w)
- **Full Text:** [PMC10636862](https://pmc.ncbi.nlm.nih.gov/articles/PMC10636862/)
- **Audit Date:** 2026-12-29
- **PDF Brief:** [case_06_audit_brief.pdf](./case_06_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_06
uv run python case_06/reproduce_audit.py
uv run python case_06/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **100-Perm Random Null** | `Median C = 0.886` | Beats real data (0.878, emp. p = 0.604); 100% hit log-rank p < 0.001 |
| **Leak-Free 5×5 Nested CV** | `OOF C = 0.462–0.473` | Below chance on N=109 (p = 0.456–0.487); leaked 14-genus CV = 0.863 |
| **1,553-Genus Screen (FDR)** | `0 / 1,553 Pass` | Min BH-FDR = 0.669; 36 nominal hits vs. 77.7 expected by chance |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Journal of Translational Medicine* (2023, `PMC10636862`), which uses Poore et al. (2020) TCGA blood microbiome data (1,553 genera, 109 NSCLC blood aliquots across 98 unique patients, 32 deaths) to build a 14-genus circulating prognostic signature (`MAPS`).
>
> - **Layer 1 (Plain English):** Reproduces all 14 published coefficients exactly, then shows that zero genera pass multiple-testing correction, random survival shuffles beat the real data, and leak-free nested cross-validation collapses below chance.
> - **Layer 2 (Methodological Walkthrough):** Side-by-side comparison of exact 109/109 reproduction, 1,553-genus FDR screening, 100-permutation null, three leak-free nested-CV protocols vs. leaked 14-genus CV, duplicate-patient discordance, and raw Kraken sparsity/decontamination.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_06/reproduce_audit.py` (`audit_metrics.json`) against unmodified Poore matrices, Table S4 BioC supplement, UCSC Xena TCGA-LUAD/LUSC survival + `HiSeqV2`, and Thorsson 2018 CIBERSORT.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

The authors took blood microbiome profiles from 109 TCGA lung cancer samples (98 unique patients, 32 deaths), screened 1,553 bacterial genera, fit an unpenalized 36-variable survival model on just 32 deaths, extracted 14 genera into a risk score (`MAPS`), and evaluated that score on the **same 109 samples**. Mapping all 109 samples reproduces every published Table S4 coefficient and 1-/3-/5-year AUC (0.890 / 0.920 / 0.878) to machine precision (see Figure 1).

Five direct checks on the exact 109-sample cohort prove the signature is an artifact of extreme in-sample overfitting:

1. **Zero of 1,553 genera pass multiple-testing correction:** Not a single genus survives false-discovery correction (minimum adjusted p = 0.669). Only 36 genera even reach nominal p < 0.05—less than half the 78 expected by pure luck.
2. **Randomly shuffled survival times beat the real data:** Passing 100 random patient-level survival shuffles through the same two-stage screening pipeline produces a **median in-sample concordance of 0.886**—higher than the real data's 0.878—and yields survival p < 0.001 in **100% of random runs**.
3. **Out-of-sample accuracy collapses below random guessing:** Under strict 5×5 patient-grouped nested cross-validation (screening and cutpoints confined to training folds), concordance drops to **0.462–0.473** (worse than a coin flip, p = 0.46–0.49), and adding out-of-fold `MAPS` to age, sex, and stage adds zero prognostic gain (0.763 vs. 0.754 clinical-only). Leaking the pre-selected 14 genera into CV reproduces 0.863, isolating feature-selection leakage as the sole driver.
4. **Duplicate patients contradict themselves, and signature genera are mostly empty or contaminants:** Eleven patients appear twice in the 109 aliquots, and 5 of those 11 receive **opposite** high- vs. low-risk calls across their two blood tubes. In raw Kraken counts, 6 of 14 signature genera are zero in ≥50% of samples (two are >90% zero), and only 5 of 14 survive Poore's Plate-Center decontamination filter (vs. 82.6% background).
5. **Matched tumor RNA-Seq and immune checks are null:** Across 97 matched unique lung tumors, comparing high- vs. low-`MAPS` patients yields zero differentially expressed genes (min FDR = 0.241) and no significant checkpoint or immune differences.

### Figure 1 · Plain-English Summary: Pure Random Noise Beats the Blood Signature

![Figure 1 · Plain-English Summary: Pure Random Noise Beats the Blood Signature](./figures/fig1_layer1_plain_english.png)

*Running 100 random survival shuffles through the exact same screening pipeline yields median C=0.886 (higher than the published 0.878, p=0.604), while leak-free cross-validation on held-out patients falls below a coin flip (C=0.41–0.47).*

> [!WARNING]
> **Why the Verdict Is 'Invalidated'**
>
> The automated pipeline verdict is **Invalidated** because on the exact 109/109 NSCLC cohort (98 unique patients, 32 deaths), the paper's Table S4 coefficients come from an unpenalized 36-genus Cox fit (0.89 events per variable) with 0/1,553 genera passing BH-FDR < 0.05 (min FDR = 0.669), are outperformed by a 100-permutation random-label null (median C = 0.886 vs. observed 0.878, p = 0.604), and collapse below chance under leak-free patient-grouped nested CV (OOF C = 0.462–0.473).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are computed directly by `case_06/reproduce_audit.py` (`audit_metrics.json`) on the complete 109/109 Table S4 NSCLC blood cohort across 98 unique patients (80 LUAD + 18 LUSC, 32 OS events; see Figure 2).

| Check / Model | Design | Observed Metric | Null / Leak-Free Benchmark | Result |
| --- | --- | --- | --- | --- |
| **Exact 36-Genus Fit & MAPS** | Unpenalized 36-var Cox (EPV=0.89), N=109 | **14 / 14** Table S4 coefs (diff = 0.0); 1y/3y/5y **0.890 / 0.920 / 0.878** | Matches paper 0.890 / 0.920 / 0.878 & `MAPS` to 1.42×10⁻¹⁴ | Exact reproduction |
| **1,553-Genus Univariate Cox** | BH-FDR across all Likely-tier genera (N=109) | **0 / 1,553** pass FDR < 0.05 (min **0.6689**) | Exact 36 nominal p < 0.05 vs. 77.65 null expected | No signal above chance |
| **100-Perm Cardinality-Matched Null** | Patient-shuffled OS, ≤36 → top-14 2-stage null | Observed in-sample **C = 0.8776** (3y AUC **0.9204**) | Null median **C = 0.8864** (3y **0.9332**), emp p = 0.604 | Noise beats real data |
| **Leak-Free 5×5 Nested CV** | Patient-grouped, in-fold screen + cutpoint | Exact P<0.05 **OOF C = 0.4616** (p=0.487); top-14 **0.4728** (p=0.456) | Ridge top-50 **C = 0.4094**; leaked 14-genus **0.8626** | Collapses below chance |
| **Clinical + MAPS Cox Model** | Age + sex + stage + OOF `MAPS` (N=109) | Clinical-only **C = 0.7542** | +In-sample 0.8876 (p=1.9×10⁻⁹); +OOF **0.7628** (p=0.439) | No OOF clinical gain |
| **Duplicate Aliquots & Sparsity** | 11 dup patients; Poore Raw & Plate-Center | **5 / 11** dup pts discordant; **6 / 14** ≥50% raw zeros | Plate-Center **5 / 14** vs. 82.6% base (p = 1.25×10⁻⁴) | Artifact & contaminant enriched |
| **Tumor RNA-Seq & CIBERSORT (Proxy)** | 97 unique NSCLC tumors (`HiSeqV2` Welch / CIBERSORT) | **0** DEGs at FDR < 0.05 (min **0.2414**) | `CD274` p = 0.222, `CTLA4` p = 0.274, Plasma p = 0.566 | Null proxy check (vs. DESeq2/xCell) |

### Figure 2 · Permutation Null Ceiling vs. 5×5 Patient-Grouped Nested CV

![Figure 2 · Permutation Null Ceiling vs. 5×5 Patient-Grouped Nested CV](./figures/fig2_layer2_noise_vs_nested_cv.png)

*Across both overall C-index (left) and 1-, 3-, and 5-year survival AUCs (right), pure random noise matches or exceeds in-sample MAPS while leak-free nested CV collapses to chance.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline (byte-identical `audit_metrics.json` across repeated runs) by `uv run python case_06/reproduce_audit.py` using unmodified Poore matrices, Table S4 BioC supplement (`2_12967_2023_4582_MOESM2_ESM.xlsx.bioc.json`), UCSC Xena TCGA-LUAD/LUSC survival & `HiSeqV2.gz`, GDC UUID mapping + Poore `filename` TCGA barcode fallback, and Thorsson 2018 CIBERSORT in `data/case_06/` (SHA-256 checksums in `data_manifest.json`; see Figure 3).

### 1. Complete 109 / 109 Cohort Linkage & Exact Reproduction (`audit_metrics.json`)
- **Cohort:** 109 TCGA NSCLC blood aliquots (98 unique patients: 80 LUAD + 18 LUSC; 11 duplicated LUAD patients; 32 OS events) mapped 100% to UCSC Xena `LUAD_survival.txt` + `LUSC_survival.txt` via GDC UUID + Poore `filename` TCGA barcode (100% agreement on all 91 LUAD rows).
- **Exact 36-Genus Multivariate Cox Fit & In-Sample Reproduction (N = 109):** 36 univariate Cox hits at p < 0.05 (0 / 1,553 BH-FDR < 0.05, `min_bh_fdr` = 0.668901); single unpenalized (`penalizer = 0.0`) 36-genus Cox fit (EPV = 32 / 36 = 0.888889, no 14-variable refit) reproduces all 14 / 14 Table S4 genera and coefficients (`max_coef_diff = 0.0`; `MAPS` `max_abs_diff = 1.42e-14`), C-index = 0.877622 (unique patients 0.896835), IPCW 1y/3y/5y AUC = 0.890286 / 0.920384 / 0.878221, `maxstat` cutpoint −76.932856 (log-rank p = 1.937e-16; 5 / 11 duplicated patients discordant at optimal cutpoint, 4 / 11 at median). Clinical-only Cox C = 0.754246; Clinical + in-sample `MAPS_low` C = 0.887612 (HR = 0.037757, p = 1.852e-09).

### 2. Cardinality-Matched Permutation Null & Strict Patient-Grouped Nested CV
- **100-Permutation Cardinality-Matched Null (`np.random.seed(42)`, patient-level OS shuffle, ≤36 → top-14):** 100 / 100 completed; median C = 0.886354 (95th pct 0.937187, empirical p = 0.603960 vs. 0.877622), median 1y/3y/5y AUC = 0.913268 / 0.933246 / 0.930004, 100.0% reach `maxstat` log-rank p < 0.001.
- **5×5 Patient-Grouped Nested CV (`StratifiedGroupKFold`, seeds 100–104):**
    - Exact unpenalized P < 0.05 → multivariate P < 0.05 (no 14-var refit): OOF C = 0.461638 (SD = 0.030087), 1y/3y/5y AUC = 0.459010 / 0.459622 / 0.431914, median log-rank p = 0.487299.
    - Cardinality-matched ≤36 → top-14 pipeline: OOF C = 0.472827 (SD = 0.050515), 1y/3y/5y AUC = 0.461947 / 0.475331 / 0.488622, median log-rank p = 0.455781; Clinical + OOF `MAPS` C = 0.762837 (median p = 0.438906).
    - Leak-free Ridge top-50: OOF C = 0.409391 (SD = 0.064938), median log-rank p = 0.487330.
    - Leaked pre-selected 14-genus CV: OOF C = 0.862637 (SD = 0.008011, median log-rank p = 0.0).

### 3. Raw Sparsity, Decontamination & Matched Tumor Proxy Checks
- **Raw Kraken zero-read rates (N = 109):** 6 / 14 genera ≥50% zero; 2 / 14 ≥90% zero (`g__Andromedalikevirus` 93.58%, `g__Kozakia` 90.83%); only 3 / 14 reach p < 0.05 in raw `log1p` univariate Cox.
- **Poore decontamination retention:** Plate-Center 5 / 14 (35.7%) vs. 82.61% base rate (one-sided binomial p = 1.25e-04); Most-Stringent 1 / 14 (7.1%) vs. 11.30% base rate (p = 0.5196).
- **Matched unique TCGA-NSCLC primary tumors (N = 97, proxy checks — `HiSeqV2` Welch t-test & Thorsson 2018 `CIBERSORT` vs. paper's `DESeq2` on raw counts & `xCell`):** 0 DEGs at BH-FDR < 0.05 (`min_deg_fdr` = 0.241435); Mann-Whitney `CD274` p = 0.222204, `CTLA4` p = 0.274463, `Plasma.cells` p = 0.566466.

### Figure 3 · Raw-Read Zero Sparsity Across All 14 MAPS Blood Genera

![Figure 3 · Raw-Read Zero Sparsity Across All 14 MAPS Blood Genera](./figures/fig3_layer3_raw_sparsity.png)

*Six of 14 MAPS blood genera are ≥50% exact zeros in raw Kraken counts (Andromedalikevirus 93.6%, Kozakia 90.8%); only 5/14 survive Plate-Center filtering and 1/14 survives Most-Stringent.*
