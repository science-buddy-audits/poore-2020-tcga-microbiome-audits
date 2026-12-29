# A Faecal Microbiota Signature with High Specificity for Pancreatic Cancer

**Independent Audit Brief · `CASE_10`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Kartal et al., Gut (2022) · Unretracted (Non-TCGA Control)
- **Published:** Gut (2022)
- **DOI:** [10.1136/gutjnl-2021-324755](https://doi.org/10.1136/gutjnl-2021-324755)
- **Full Text:** [PMC9185815](https://pmc.ncbi.nlm.nih.gov/articles/PMC9185815/)
- **Audit Date:** 2026-12-29
- **PDF Brief:** [case_10_audit_brief.pdf](./case_10_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_10
uv run python case_10/reproduce_audit.py
uv run python case_10/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Leak-Free Discovery & FPR** | `AUC 0.836 · 0.68% FPR` | Saved SIAMCAT M1 = 0.836 (nested sklearn 0.820–0.839); M2 ext. FPR (N=3,703) |
| **Non-Jaundiced Subset** | `AUC 0.711 / 0.566` | Saved SIAMCAT M1/M2 (N=73); within-PDAC jaundice shift p = 7.5×10⁻⁶ |
| **Continuous CA19-9 Gain** | `p = 0.170 / 0.760` | DeLong vs. log1p(CA19-9) alone 0.908 (N=77); DE control CA19-9 75% missing |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits Kartal et al. (*Gut* 2022, `PMC9185815`, 259 citations)—an **independent non-TCGA negative control** that cites Poore et al. (2020) only as background and evaluates faecal shotgun metagenomic classifiers for pancreatic ductal adenocarcinoma (PDAC) in Spanish (N = 107) and German (N = 76) cohorts plus 25 external studies.
>
> - **Layer 1 (Plain English):** Separates what **genuinely holds** (leak-free stool signal AUC = 0.836; Model-2's 0.68% external false-positive rate) from what is **clinically fragile** (jaundice confounding, non-significant gain over continuous CA19-9, 75% German control missingness, and cross-hospital drop).
> - **Layer 2 (Methodological Walkthrough):** Side-by-side table of saved SIAMCAT ensembles, leak-free Python CV, jaundice stratification (with exact T1–T2 subgroup counts), binary vs. continuous CA19-9 DeLong tests, German validation, and external specificity.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_10/reproduce_audit.py` (`audit_metrics.json`) directly from `psecekartal/PDAC`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Unlike Poore-dependent TCGA studies, Kartal et al. (2022) prospectively collected their own Spanish (107 subjects) and German (76 subjects) stool metagenomics cohorts and released their matrices, saved SIAMCAT models, and scripts (`psecekartal/PDAC`). Auditing both the authors' **saved models** and a **strictly nested Python replication** confirms a **real, leak-free microbial signal**—but reveals four clinical limitations that make the early-detection and CA19-9 improvement claims **fragile** (see Figure 1).

The audit cleanly separates reproducible signal from fragile clinical claims:

1. **Core microbial discrimination and external specificity genuinely hold:** Extracting the authors' saved SIAMCAT models reproduces their exact headline Spanish discovery AUCs (**0.836** for Model-1; **0.711** for Model-2), and strict 10×10 nested cross-validation confirms zero preprocessing leakage (0.820–0.839). Across 25 external studies (3,703 controls), Model-2 maintains an impressively low **0.68% false-positive rate**.
2. **Substantial confounding by obstructive jaundice:** Within pancreatic cancer patients, microbiome scores are much higher in jaundiced than non-jaundiced patients (p = 7.5 × 10⁻⁶). Restricting to **non-jaundiced subjects** (73 subjects) drops Model-1/Model-2 AUC from 0.906/0.831 down to **0.711 / 0.566** (and to 0.637 / 0.446 in the small early-stage T1–T2 non-jaundiced subgroup of 7 cases vs. 48 controls). In multivariable adjustment, jaundice dominates (OR = 19.3), though Model-1 remains independently associated (OR = 3.43, p = 0.0007).
3. **Added value over CA19-9 disappears when CA19-9 is modeled continuously:** Adding Model-1 to a binary CA19-9 cutoff (>37 U/mL) looks significant (0.883 → 0.967, p = 0.0014), but comparing against **continuous CA19-9** alone (AUC = 0.908) shows **no statistically significant gain** for either Model-1 (p = 0.170) or Model-2 (p = 0.760). In the German validation cohort, CA19-9 is missing in **75.0% of controls** vs. 2.3% of cancer patients.
4. **Cross-hospital sensitivity:** Leaving one Spanish hospital out drops LASSO transfer to **0.611** on Center 8 (though Ridge stabilizes it at 0.770), and fresh-fit German transfer achieves 0.784 (Model-1) / 0.708 (Model-2).

### Figure 1 · Plain-English Summary: Signal Replicates Externally, Drops Without Jaundice

![Figure 1 · Plain-English Summary: Signal Replicates Externally, Drops Without Jaundice](./figures/fig1_layer1_plain_english.png)

*Unlike the Poore TCGA papers, the core fecal signal replicates in an independent German cohort (AUC 0.784), but excluding jaundiced patients drops early-stage performance sharply (Model 2 drops to 0.476, below a coin flip). Plotted bars show the strict Python L1 10×10 nested-CV replication (0.820 ES, 0.696 non-jaundiced, 0.476 early M2) alongside the saved SIAMCAT ensemble values quoted in Layer 1 prose (0.836 ES, 0.711 non-jaundiced, 0.446 early M2).*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> The automated pipeline verdict is **Fragile** (and explicitly **not** Invalidated). Unlike Poore-derived TCGA studies, Kartal et al.'s faecal microbiome signal is genuine and leak-free (saved SIAMCAT M1 = 0.836, strict nested Python CV = 0.820–0.839, Model-2 external control FPR = 0.68%). What is fragile is the **clinical screening interpretation**: discrimination drops substantially in non-jaundiced subjects (0.711 / 0.566; T1–T2 non-jaundiced 7 PDAC vs. 48 controls 0.637 / 0.446), and incremental value over continuous `log1p(CA19-9)` is non-significant (DeLong p = 0.170 / 0.760).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are computed directly by `case_10/reproduce_audit.py` (`audit_metrics.json`) from `psecekartal/PDAC` (saved S4 SIAMCAT `@pred_matrix` ensembles, `metag.pc.Rdata`, `Supplementary Data S2`, `Supplementary Tables GUT_revised.xlsx`, and `2021-10-29.ext.val.0.90.spec.tsv`; see Figure 2).

| Check / Subgroup | Cohort (N) | Model-1 (Unconstrained) | Model-2 (Enrichment-Constrained) | Assessment |
| --- | --- | --- | --- | --- |
| **Saved SIAMCAT Ensembles** | Spanish ES (N=107) | **0.8361** (sens@≥90% spec 61.4%) | **0.7105** (sens@≥90% spec 22.8%) | Matches paper (0.84 / 0.71) |
| **Strict 10×10 Python Nested CV** | Spanish ES (N=107) | **0.8200** (C=0.1) / **0.8393** (C=0.25) | **0.7379** (top-50: **0.7425**) | Zero preprocessing leakage |
| **External 25-Study FPR** | Controls 3,703 / T2D 382 | CTR 13.42% · T2D 27.49% | CTR **0.68%** · T2D **0.79%** | High M2 specificity holds |
| **Non-Jaundiced Subset** | ES non-jaundiced (N=73); T1–T2 (7 PC / 48 CTR) | SIAMCAT **0.7108** (T1–T2 0.6369); L1 0.6958 | SIAMCAT **0.5658** (T1–T2 0.4464); L1 0.5975 | Sharp drop; small T1–T2 n=7 |
| **Adjusted Multivariable Logit** | ES (N=106, +jaundice/diab/age/sex/hosp) | Score **OR=3.43** (p=6.6×10⁻⁴) | Score **OR=1.76** (p=0.0482) | Jaundice OR = 19.3–22.5 |
| **Continuous log1p(CA19-9) Gain** | ES complete cases (N=77, alone 0.9081) | SIAMCAT 0.9573 (**p=0.170**); L1 0.9545 (p=0.169) | SIAMCAT 0.8953 (**p=0.760**); L1 0.9050 (p=0.938) | NS vs. continuous CA19-9 |
| **DE Transfer Proxy, Missingness & LOHO** | DE (44 PC / 32 CTR); ES Center 8 (N=64) | Fresh-fit DE proxy **0.7841**; LOHO C8 **0.6111** | DE proxy **0.7081**; CA19-9 miss **75.0% CTR vs 2.3% PC** | Fisher p = 5.95 × 10⁻¹² |

### Figure 2 · Obstructive Jaundice Confounding & Continuous vs. Binary CA19-9

![Figure 2 · Obstructive Jaundice Confounding & Continuous vs. Binary CA19-9](./figures/fig2_layer2_jaundice_and_ca19.png)

*Left: Model 1 & Model 2 AUCs across jaundice strata. Right: Adding Model 1 to dichotomized CA19-9 is significant (p=0.0014), but against continuous log1p(CA19-9) neither Model 1 (p=0.169) nor Model 2 (p=0.938) reaches significance.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

All metrics above are deterministically reproduced offline (byte-identical `audit_metrics.json` across repeated runs) by `uv run python case_10/reproduce_audit.py` using pure-Python `rdata` on `psecekartal/PDAC` in `data/case_10/` (SHA-256 checksums in `data_manifest.json`).

### 1. Saved SIAMCAT S4 Ensembles vs. Strict Python Nested CV (`audit_metrics.json`)
- **Saved SIAMCAT `@pred_matrix` (`pc.st.naive.Rdata` & `pc.st.constrain.enricht.Rdata`, N = 107):**
    - Model-1: AUROC = 0.836140, sensitivity at ≥90% specificity 0.614035, non-jaundiced (N = 73) 0.710833, early-stage (T1–T2) non-jaundiced (7 PDAC vs. 48 controls) 0.636905, continuous `log1p(CA19-9)` + M1 0.957300 (DeLong p = 0.170183).
    - Model-2: AUROC = 0.710526, sensitivity at ≥90% specificity 0.228070, non-jaundiced 0.565833, early-stage (T1–T2) non-jaundiced (7 PDAC vs. 48 controls) 0.446429, continuous `log1p(CA19-9)` + M2 0.895317 (DeLong p = 0.760317).
- **Strict Python `sklearn` 10×10 Nested CV (`metag.pc.Rdata`, N = 107: 57 PDAC, 50 controls):**
    - Model-1 (in-fold `max > 0.001` + `log10(x + 1e-5)` row-centered): 0.820000 (C = 0.1), 0.839298 (C = 0.25), global preprocessing 0.820000, Ridge (C = 0.05) 0.814035, C = 0.1 proxy sens@≥90% spec 0.456140.
    - Model-2 (in-fold enrichment AUC > 0.5): 0.737895 (top-50: 0.742456), C = 0.1 proxy sens@≥90% spec 0.385965.
    - Leave-One-Hospital-Out: Center 2 (N = 43, 21 PDAC) LASSO 0.766234 / Ridge 0.811688; Center 8 (N = 64, 36 PDAC) LASSO 0.611111 / Ridge 0.769841.

### 2. Jaundice Stratification, Multivariable Logit & CA19-9
- **Within-PDAC score shift (`jaundice_imp`):** Mann-Whitney p = 7.508e-06 (M1), p = 1.733e-04 (M2).
- **Python L1 Stratified AUROCs:** Jaundiced PDAC vs. controls: 0.905599 (M1), 0.831380 (M2). Non-jaundiced (N = 73): 0.695833 (M1), 0.597500 (M2). Early-stage (T1–T2) non-jaundiced (55 total: 7 PDAC vs. 48 controls): 0.663690 (M1), 0.476190 (M2).
- **Multivariable Logit (N = 106, adjusting for `jaundice_imp`, `diabetes`, `age`, `gender`, `center == 8`):** M1 OR = 3.432616 (p = 0.000659, jaundice OR = 19.318084); M2 OR = 1.759115 (p = 0.048236, jaundice OR = 22.533978).
- **ES Complete Cases (N = 77):** Binary CA19-9 alone 0.882576 → +M1 0.966942 (p = 0.001386), +M2 0.939394 (p = 0.036383). Continuous `log1p(CA19-9)` alone 0.908058 → Python L1 +M1 0.954545 (p = 0.169105), +M2 0.904959 (p = 0.937826).

### 3. German Validation Proxy & External 25-Study Specificity
- **German Validation (N = 76: 44 PDAC, 32 controls):** Fresh-fit Python L1 transfer proxy 0.784091 (M1), 0.708097 (M2). CA19-9 missingness: 75.0% in controls (24 / 32) vs. 2.27% in PDAC (1 / 44), Fisher p = 5.949e-12.
- **External 25-Study Specificity (`2021-10-29.ext.val.0.90.spec.tsv`):** Controls (N = 3,703) FPR 13.42% (M1) vs. 0.68% (M2); T2D (N = 382) FPR 27.49% (M1) vs. 0.79% (M2).
