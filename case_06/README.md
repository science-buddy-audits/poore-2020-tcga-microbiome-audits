# Leveraging Circulating Microbiome Signatures to Predict Tumor Immune Microenvironment and Prognosis of Patients with Non-Small Cell Lung Cancer

**Independent Audit Brief · `CASE_06`** — **Recommendation: Retraction / Major Correction**

- **Paper:** Journal of Translational Medicine (2023) · Unretracted
- **Published:** Journal of Translational Medicine (2023)
- **DOI:** [10.1186/s12967-023-04582-w](https://doi.org/10.1186/s12967-023-04582-w)
- **Full Text:** [PMC10636862](https://pmc.ncbi.nlm.nih.gov/articles/PMC10636862/)
- **Audit Date:** 2026-12-26
- **PDF Brief:** [case_06_audit_brief.pdf](./case_06_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **100-Perm Cardinality-Matched Null** | `Median C = 0.8864` | Exceeds real data (0.8776); emp. p = 0.604; 100% hit log-rank p < 0.001 |
| **Leak-Free 5×5 Nested CV (N=109)** | `OOF C = 0.4616–0.4728` | Exact P<0.05 (0.4616) & top-14 (0.4728, p=0.456); leaked 14-genus CV = 0.8626 |
| **1,553-Genus Screen (BH-FDR)** | `0 / 1,553 Pass` | Min BH-FDR = 0.6689; exact 36 nominal p < 0.05 vs. 77.65 expected under null |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Journal of Translational Medicine* (2023, `PMC10636862`), which uses Poore et al. (2020) TCGA blood microbiome data (`Kraken-TCGA-Voom-SNM-Likely-Contaminants-Removed-Data.csv`, `1,553` genera, `109` NSCLC blood aliquots across `98` unique patients: `80` LUAD + `18` LUSC, `32` OS events) to build a 14-genus circulating prognostic signature (`MAPS`).
>
> - **Layer 1 (Plain English):** Maps all `109 / 109` NSCLC blood aliquots, reproduces the paper's exact `36` univariate hits, all `14 / 14` Table S4 coefficients (`max diff = 0.0`) from a single unpenalized 36-genus Cox fit (`EPV = 0.89`), and exact 1y/3y/5y AUCs (`0.8903 / 0.9204 / 0.8782`), then proves that leak-free nested CV collapses to **`0.4616–0.4728`** (below chance) while a 100-permutation cardinality-matched null beats the real data (`0.8864` vs. `0.8776`).
> - **Layer 2 (Methodological Walkthrough):** Side-by-side comparison of exact `109 / 109` reproduction, 1,553-genus FDR screening, 100-permutation null, three leak-free nested-CV protocols vs. leaked 14-genus CV, duplicate-patient discordance, and raw Kraken sparsity/decontamination.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `reproduce_audit.py` (`audit_metrics.json`) against unmodified Poore matrices, Table S4 BioC supplement, UCSC Xena TCGA-LUAD/LUSC survival + `HiSeqV2`, and Thorsson 2018 CIBERSORT.

## Visual Summary (Key Audit Figures)

### 1. Pure-Noise Permutation Ceiling vs. Leak-Free Nested CV Collapse

![1. Pure-Noise Permutation Ceiling vs. Leak-Free Nested CV Collapse](./figures/fig1_noise_vs_nested_cv.png)

*100 random survival permutations through the exact same pipeline achieve median C=0.886 (empirical p=0.604 vs published 0.878), while leak-free 5×5 patient-grouped nested CV collapses to C=0.462–0.473.*

### 2. Raw-Read Sparsity of the 14 MAPS Blood Genera

![2. Raw-Read Sparsity of the 14 MAPS Blood Genera](./figures/fig2_raw_sparsity.png)

*6 of 14 MAPS signature genera are ≥50% exact zeros in raw Kraken counts (Andromedalikevirus 93.6%, Kozakia 90.8%); only 1/14 survives Most-Stringent filtering.*

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

The authors took blood microbiome profiles of `109` TCGA non-small cell lung cancer (NSCLC) samples from Poore et al. (2020) (`98` unique patients: `80` LUAD + `18` LUSC; `32` OS events; `1,553` genera), screened all `1,553` genera univariately (`36` hits at `p < 0.05`), fit a single **unpenalized 36-variable multivariate Cox model** (`EPV = 32 / 36 = 0.89`) without refitting, extracted the `14` coefficients with `p < 0.05` into a linear risk score (`MAPS`), and evaluated that score on the **same `109` aliquots**. Mapping all `109 / 109` aliquots reproduces every Table S4 coefficient to `0.0`, every `MAPS` score to `1.42 × 10⁻¹⁴`, and the published 1y/3y/5y AUCs (`0.8903 / 0.9204 / 0.8782` vs. paper `0.890 / 0.920 / 0.878`).

Five independent checks on the exact `N = 109` cohort show the prognostic signature is an artifact of extreme in-sample overfitting:

1. **Zero of 1,553 genera pass multiple-testing correction:** Across all `109` NSCLC blood aliquots (`32` OS events), `0 / 1,553` genera pass BH-FDR < 0.05 (minimum BH-FDR = `0.6689`). The exact `36` genera reaching nominal `p < 0.05` are *less than half* the `77.65` expected by pure chance.
2. **A 100-permutation cardinality-matched null beats the real data:** Passing **100 patient-level random survival shuffles** through a cardinality-matched (`≤36 → top-14`) two-stage Cox selection null yields a **median in-sample C-index of `0.8864`** (95th percentile `0.9372`, empirical `p = 0.604` vs. observed `0.8776`), median 3-year AUC `0.9332` (vs. observed `0.9204`), and `maxstat` log-rank `p < 0.001` in **100.0% of random permutations**.
3. **Out-of-sample discrimination collapses below chance under leak-free nested CV:** Under strict 5×5 patient-grouped nested cross-validation (all screening and cutpoints inside training folds), the exact unpenalized `P < 0.05 → multivariate P < 0.05` protocol drops to **`OOF C = 0.4616`** (`SD = 0.0301`, median log-rank `p = 0.487`), the cardinality-matched `≤36 → top-14` pipeline drops to **`OOF C = 0.4728`** (`SD = 0.0505`, `p = 0.456`), and Ridge top-50 drops to **`OOF C = 0.4094`** (`p = 0.487`). Adding out-of-fold `MAPS` to clinical covariates (age, sex, stage) adds nothing (`C = 0.7628` vs. `0.7542` clinical-only, median `p = 0.439`). By contrast, leaking the pre-selected 14 genera into CV retains `C = 0.8626` (`p = 0.0000`), isolating feature-selection leakage as the sole driver.
4. **Pseudoreplication, extreme raw sparsity, and contamination depletion:** The `109` aliquots represent only `98` unique patients (`11` duplicated LUAD patients across `22` aliquots); `5 / 11` duplicated patients receive **opposite** high- vs. low-risk classifications across their two blood aliquots at the optimal cutpoint (`4 / 11` at median). In Poore's raw Kraken counts, `6 / 14` signature genera are zero in ≥50% of samples and `2 / 14` are zero in >90% (*Kozakia* `90.83%`, *Andromedalikevirus* `93.58%`). Only `5 / 14` survive Poore's Plate-Center decontamination filter versus an `82.6%` genus base rate (binomial `p = 1.25 × 10⁻⁴`).
5. **Matched tumor RNA-Seq and CIBERSORT proxy checks are null:** Across all `97` matched unique TCGA-NSCLC primary tumors (`LUAD_HiSeqV2.gz` + `LUSC_HiSeqV2.gz` Welch t-test and Thorsson 2018 `CIBERSORT` — proxy checks for the paper's `DESeq2` on raw counts and `xCell`), comparing high- vs. low-`MAPS` groups yields `0` differentially expressed genes at BH-FDR < 0.05 (min FDR = `0.2414`) and null checkpoint/immune differences (`CD274`/PD-L1 `p = 0.222`, `CTLA4` `p = 0.274`, Plasma cells `p = 0.566`).

> [!WARNING]
> **Why the Verdict Is 'Invalidated'**
>
> The automated pipeline verdict is **Invalidated** because on the exact `109 / 109` NSCLC cohort (`98` unique patients, `32` OS events), the paper's Table S4 coefficients come from an unpenalized 36-genus Cox fit (`EPV = 0.89`) with `0 / 1,553` genera passing BH-FDR < 0.05 (`min FDR = 0.6689`), are outperformed by a 100-permutation cardinality-matched random-label null (`median C = 0.8864` vs. `observed 0.8776`, `p = 0.604`), and collapse below chance under leak-free patient-grouped nested CV (`OOF C = 0.4616` exact `P < 0.05`; `0.4728` top-14).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are computed directly by `reproduce_audit.py` (`audit_metrics.json`) on the complete `109 / 109` Table S4 NSCLC blood cohort (`98` unique patients: `80` LUAD + `18` LUSC, `32` OS events).

| Check / Model | Design | Observed Metric | Null / Leak-Free Benchmark | Result |
| --- | --- | --- | --- | --- |
| **Exact 36-Genus Fit & MAPS** | Unpenalized 36-var Cox (`EPV=0.89`), `N=109` | **14 / 14** Table S4 coefs (`diff = 0.0`); 1y/3y/5y **`0.890 / 0.920 / 0.878`** | Matches paper `0.890 / 0.920 / 0.878` & `MAPS` to `1.42×10⁻¹⁴` | Exact reproduction |
| **1,553-Genus Univariate Cox** | BH-FDR across all Likely-tier genera (`N=109`) | **0 / 1,553** pass FDR < 0.05 (min **0.6689**) | Exact `36` nominal `p < 0.05` vs. `77.65` null expected | No signal above chance |
| **100-Perm Cardinality-Matched Null** | Patient-shuffled OS, `≤36 → top-14` 2-stage null | Observed in-sample **C = 0.8776** (3y AUC **0.9204**) | Null median **C = 0.8864** (3y **0.9332**), emp `p = 0.604` | Noise beats real data |
| **Leak-Free 5×5 Nested CV** | Patient-grouped, in-fold screen + cutpoint | Exact `P<0.05` **OOF C = 0.4616** (`p=0.487`); top-14 **0.4728** (`p=0.456`) | Ridge top-50 **C = 0.4094**; leaked 14-genus **0.8626** | Collapses below chance |
| **Clinical + MAPS Cox Model** | Age + sex + stage + OOF `MAPS` (`N=109`) | Clinical-only **C = 0.7542** | +In-sample `0.8876` (`p=1.9×10⁻⁹`); +OOF **0.7628** (`p=0.439`) | No OOF clinical gain |
| **Duplicate Aliquots & Sparsity** | `11` dup patients; Poore Raw & Plate-Center | **5 / 11** dup pts discordant; **6 / 14** ≥50% raw zeros | Plate-Center **5 / 14** vs. `82.6%` base (`p = 1.25×10⁻⁴`) | Artifact & contaminant enriched |
| **Tumor RNA-Seq & CIBERSORT (Proxy)** | `97` unique NSCLC tumors (`HiSeqV2` Welch / CIBERSORT) | **0** DEGs at FDR < 0.05 (min **0.2414**) | `CD274` `p = 0.222`, `CTLA4` `p = 0.274`, Plasma `p = 0.566` | Null proxy check (vs. DESeq2/xCell) |

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline (byte-identical `audit_metrics.json` across repeated runs) by `python3 -B deliverables/m3_poore_case_06_dossier/reproduce_audit.py` using unmodified Poore matrices, Table S4 BioC supplement (`2_12967_2023_4582_MOESM2_ESM.xlsx.bioc.json`), UCSC Xena TCGA-LUAD/LUSC survival & `HiSeqV2.gz`, GDC UUID mapping + Poore `filename` TCGA barcode fallback, and Thorsson 2018 CIBERSORT (staged by `scripts/build_m3_poore_batch2_pack.py`).

### 1. Complete `109 / 109` Cohort Linkage & Exact Reproduction (`audit_metrics.json`)
- **Cohort:** `109` TCGA NSCLC blood aliquots (`98` unique patients: `80` LUAD + `18` LUSC; `11` duplicated LUAD patients; `32` OS events) mapped 100% to UCSC Xena `LUAD_survival.txt` + `LUSC_survival.txt` via GDC UUID + Poore `filename` TCGA barcode (`100%` agreement on all `91` LUAD rows).
- **Exact 36-Genus Multivariate Cox Fit & In-Sample Reproduction (`N = 109`):** `36` univariate Cox hits at `p < 0.05` (`0 / 1,553` BH-FDR < 0.05, `min_bh_fdr = 0.668901`); single unpenalized (`penalizer = 0.0`) 36-genus Cox fit (`EPV = 32 / 36 = 0.888889`, no 14-variable refit) reproduces all `14 / 14` Table S4 genera and coefficients (`max_coef_diff = 0.0`; `MAPS` `max_abs_diff = 1.42e-14`), `C-index = 0.877622` (unique patients `0.896835`), IPCW 1y/3y/5y AUC = `0.890286 / 0.920384 / 0.878221`, `maxstat` cutpoint `-76.932856` (`log-rank p = 1.937e-16`; `5 / 11` duplicated patients discordant at optimal cutpoint, `4 / 11` at median). Clinical-only Cox `C = 0.754246`; Clinical + in-sample `MAPS_low` `C = 0.887612` (`HR = 0.037757, p = 1.852e-09`).

### 2. Cardinality-Matched Permutation Null & Strict Patient-Grouped Nested CV
- **100-Permutation Cardinality-Matched Null (`np.random.seed(42)`, patient-level OS shuffle, `≤36 → top-14`):** `100 / 100` completed; median `C = 0.886354` (95th pct `0.937187`, `empirical p = 0.603960` vs. `0.877622`), median 1y/3y/5y AUC = `0.913268 / 0.933246 / 0.930004`, `100.0%` reach `maxstat` log-rank `p < 0.001`.
- **5×5 Patient-Grouped Nested CV (`StratifiedGroupKFold`, seeds `100..104`):**
    - Exact unpenalized `P < 0.05 → multivariate P < 0.05` (no 14-var refit): `OOF C = 0.461638` (`SD = 0.030087`), 1y/3y/5y AUC = `0.459010 / 0.459622 / 0.431914`, median log-rank `p = 0.487299`.
    - Cardinality-matched `≤36 → top-14` pipeline: `OOF C = 0.472827` (`SD = 0.050515`), 1y/3y/5y AUC = `0.461947 / 0.475331 / 0.488622`, median log-rank `p = 0.455781`; Clinical + OOF `MAPS` `C = 0.762837` (median `p = 0.438906`).
    - Leak-free Ridge top-50: `OOF C = 0.409391` (`SD = 0.064938`), median log-rank `p = 0.487330`.
    - Leaked pre-selected 14-genus CV: `OOF C = 0.862637` (`SD = 0.008011`, median log-rank `p = 0.0`).

### 3. Raw Sparsity, Decontamination & Matched Tumor Proxy Checks
- **Raw Kraken zero-read rates (`N = 109`):** `6 / 14` genera ≥50% zero; `2 / 14` ≥90% zero (`g__Andromedalikevirus` `93.58%`, `g__Kozakia` `90.83%`); only `3 / 14` reach `p < 0.05` in raw `log1p` univariate Cox.
- **Poore decontamination retention:** Plate-Center `5 / 14` (`35.7%`) vs. `82.61%` base rate (one-sided binomial `p = 1.25e-04`); Most-Stringent `1 / 14` (`7.1%`) vs. `11.30%` base rate (`p = 0.5196`).
- **Matched unique TCGA-NSCLC primary tumors (`N = 97`, proxy checks — `HiSeqV2` Welch t-test & Thorsson 2018 `CIBERSORT` vs. paper's `DESeq2` on raw counts & `xCell`):** `0` DEGs at BH-FDR < 0.05 (`min_deg_fdr = 0.241435`); Mann-Whitney `CD274` `p = 0.222204`, `CTLA4` `p = 0.274463`, `Plasma.cells` `p = 0.566466`.
