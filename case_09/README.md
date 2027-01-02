# Microbial and Molecular Differences According to the Location of Head and Neck Cancers

**Independent Audit Brief · `CASE_09`** — **Verdict: Fragile / Substantially Overstated**

*Oral-cavity microbes and host genes hold after adjustment; non-oral findings are sensitive to human papillomavirus (HPV), sequencing-lab differences, and transform choice.*

- **Paper:** Kim et al., Cancer Cell International (2022) · Unretracted
- **DOI:** [10.1186/s12935-022-02554-6](https://doi.org/10.1186/s12935-022-02554-6)
- **Full Text:** [PMC8962034](https://pmc.ncbi.nlm.nih.gov/articles/PMC8962034/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_09_audit_brief.pdf](./case_09_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_09
uv run python case_09/reproduce_audit.py
uv run python case_09/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Oral microbes & genes** | `4/4 & 12/12 hold` | All four oral-cavity bacteria and all 12/12 oral host gene hits held after adjustment for human papillomavirus (HPV) and study-site factors. |
| **Non-oral sensitivities** | `66% HPV · 43% lab` | Non-oral Clostridium tracked human papillomavirus (HPV) reads, while marine Pseudoalteromonas varied strongly across sequencing labs. |
| **Independent DNA check** | `100% same patients` | Every unique patient in the DNA cohort (157/157) was already in the RNA cohort, and two published tables had errors. |

> [!WARNING]
> **What did we find?**
>
> This unretracted head-and-neck cancer study compares oral-cavity tumors against non-oral tumors using raw microbial counts from the 2020 dataset. Our audit separates robust oral-cavity signals from sensitive non-oral findings: the four oral-cavity bacteria and 12 oral host gene hits hold up after adjustment, whereas non-oral bacterial and host-gene claims are strongly sensitive to human papillomavirus (HPV), differences between sequencing labs (technical variation introduced when different facilities process samples), and abundance-scaling choices.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Head and neck cancers arise in different sites—inside the mouth (oral cavity) or deeper in the throat and voice box (non-oral). Researchers asked whether oral tumors carry different bacteria and human gene patterns than non-oral tumors, using raw microbial counts from the 2020 cancer-microbiome release.

### What was measured and how

We reconstructed the exact **691 head-and-neck tumor samples** in the paper: **519 RNA-sequenced tumors** (314 oral, 205 non-oral) and **172 whole-DNA-sequenced tumors** (115 oral, 57 non-oral; 157 unique patients).

Because non-oral throat tumors are far more often linked to **human papillomavirus (HPV)** and because **sequencing-lab differences** (technical batch shifts across laboratories, reagents, or machines) can distort microbial counts, we ran two separate adjusted analyses: microbial regressions adjusting for **HPV viral load, sequencing center, and hospital site**, and host-gene analyses across the 314 oral and 205 non-oral RNA tumors adjusting for **HPV viral load, molecular HPV status, total bacterial burden, and hospital site**.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Confounder (HPV & lab differences)** | A hidden factor that mixes up a comparison. If throat tumors carry much more human papillomavirus (HPV)—or are processed at different sequencing labs whose reagents and machines yield different background counts—a microbe tracking HPV or lab batch can look like a throat-tumor microbe. |
| **Independent validation cohort** | A separate group of *different* patients used to double-check a finding. Re-testing the same patients with a second assay checks cross-assay consistency, not independent patient validation. |
| **Cross-center patient comparison** | Comparing DNA readings averaged by sequencing-center group for the *same 14 patients* processed at two different centers. Large shifts across centers signal strong lab-batch sensitivity (even without proving physical sample identity or contamination). |
| **Table transcription error** | A clerical mistake in a published table—such as pasting percentage numbers into a statistical-significance column or accidentally printing 6 patients as 0. |

### What our audit found

1. **Oral-cavity bacteria and host gene hits held up.** All **four oral-enriched bacteria** (*Fusobacterium*, *Leptotrichia*, *Selenomonas*, and *Treponema*) survived full adjustment for HPV, sequencing center, and hospital site in RNA and DNA (including deduplicated DNA on 157 patients), and all **12 of 12** highlighted oral host gene hits held up.
2. **Non-oral *Clostridium* closely tracked HPV.** In DNA, *Clostridium* correlated strongly with HPV reads, and across pan-cancer HPV-positive tumors HPV reads explained **66%** of its variation. After adjusting for HPV, center, and hospital site, *Clostridium* was non-significant in DNA (without establishing causation).
3. **Marine *Pseudoalteromonas* showed strong lab-batch sensitivity and scale dependence.** Sequencing center explained **43%** of its DNA variation, and across **14 patients sequenced in both center groups**, center averages shifted a median **2.2×** (up to **26×**). A modest negative oral-vs-non-oral contrast persisted on log-ratio scales in RNA and DNA, but disappeared on log-relative abundance and Voom scales—while highlighted non-oral host gene hits dropped from **55/56 to 3/56** (positive) and **95/97 to 3/97** under log-ratio scaling (**10/97** under Voom).
4. **100% patient overlap and table errors.** All **157 of 157** unique DNA patients were already in the RNA cohort. Excluding missing values made Table 1 cancer stage non-significant, 6 non-oral female DNA patients were misprinted as 0, and all 7 Table 3 non-oral P-values were percentages pasted into the wrong column.

> [!NOTE]
> **What should I take away?**
>
> The study's core oral-cavity finding is robust: four classic mouth bacteria and 12 of 12 linked human gene hits distinguish oral-cavity tumors from non-oral tumors even after adjustment.
>
> However, the non-oral microbial claims (*Clostridium* tracking HPV and *Pseudoalteromonas* showing strong lab-batch sensitivity and scale-dependent contrasts) and non-oral host gene hits weaken sharply under adjusted models, the DNA cohort overlaps 100% with the RNA cohort, and Tables 1 and 3 contain verified reporting errors. Our verdict is **Fragile**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Kim et al.* (*Cancer Cell International*, 2022; PMC8962034; unretracted), which analyzes Poore et al. (2020) TCGA-HNSC raw Kraken counts (N = 691: 519 RNA-Seq, 172 WGS) and TCGA host RNA-Seq (314 oral, 205 non-oral) to compare oral-cavity vs. non-oral head and neck squamous cell carcinomas.

### 1. Clinical and scientific question
Do the reported oral-enriched and non-oral-enriched microbial genera and host gene correlations represent robust anatomical-site biology in HNSC, or are the non-oral findings sensitive to human papillomavirus (HPV) viral load, sequencing-center batch differences, abundance transforms, and overlapping patient cohorts?

### 2. What held up
- **All 4 oral-enriched genera survive full microbial adjustment across both assays:** Under patient-clustered models adjusting for log-transformed HPV viral load, sequencing center, and Tissue Source Site (CLR + HPV + Center + TSS), *Fusobacterium*, *Leptotrichia*, *Selenomonas*, and *Treponema* all remain enriched in oral tumors across RNA-Seq (N = 519, max p = 8.2×10⁻⁴), full WGS (N = 172, max p = 0.0136), and deduplicated WGS (N = 157, max p = 0.0368).
- **All 12 oral-positive host gene hits hold up cleanly:** Across 314 oral RNA tumors, all **12/12** Table 3 oral-positive host genes pass Benjamini–Hochberg FDR q < 0.05 with expected-direction |r| > 0.15 after adjusting for HPV viral load, molecular HPV status, total bacterial burden, and tissue-source indicators (no explicit sequencing-center term) under both CLR (median r = +0.290, 12/12) and Voom (12/12; see Figure 1).

### 3. What weakens the headline claim
- **Non-oral *Clostridium* closely tracks HPV and attenuates in adjusted WGS:** In HNSC WGS, *Clostridium* correlates strongly with HPV reads (r = +0.775, p = 9.5×10⁻³⁶), and across pan-TCGA HPV-positive WGS tumors (N = 119), HPV reads explain **66.0%** of *Clostridium* variance. Adjusting for HPV + Center + TSS attenuates *Clostridium* below significance in WGS (CLR p = 0.156, deduplicated p = 0.242, log-relative abundance p = 0.725, Voom p = 0.515), although these observational associations do not prove causality.
- **Non-oral marine *Pseudoalteromonas* shows strong batch sensitivity and transform-dependent contrasts:** Sequencing center explains **42.6%** of *Pseudoalteromonas* variance in WGS (p = 2.6×10⁻¹⁹). Across 14 patients with WGS samples in both sequencing-center groups, center-group averages shift by a median **2.18×** (up to 25.7×, Wilcoxon p = 0.0012)—strong batch sensitivity, though patient-level center averages do not prove contamination or physically identical specimens. Crucially, *Pseudoalteromonas* retains a modest negative adjusted CLR contrast in RNA (β = −0.118, p = 0.0063), full WGS (β = −0.107, p = 0.0116), and deduplicated WGS (β = −0.105, p = 0.0220), whereas WGS log-relative abundance flips sign (β = +0.017, p = 0.838) and WGS Voom is non-significant (p = 0.234).
- **Non-oral host gene hits drop sharply after transform and covariate adjustment (see Figure 1):** Across 205 non-oral RNA tumors adjusting for HPV load, molecular HPV status, total bacterial burden, and tissue-source indicators (no explicit sequencing-center term) with BH q < 0.05 and expected-direction |r| > 0.15, highlighted gene hits drop from **55/56 to 3/56** (positive, CLR and Voom) and from **95/97 to 3/97** under CLR (**10/97** under Voom).
- **100% RNA/WGS patient overlap and verified Table 1 / Table 3 errors:** All **157/157 (100%)** unique WGS patients are already present in the RNA-Seq cohort (assay-level overlap rather than independent patient validation). Excluding missing (NA) rows renders Table 1 Pathologic Stage non-significant (RNA p = 0.136, WGS p = 0.306), WGS Gender misprints 6 non-oral females as 0, and all 7 non-oral pathway "P-values" in Table 3 match DAVID percentage values pasted into the wrong column (max absolute error 4.7×10⁻⁹).

### 4. Clinical and editorial implications
For researchers, the oral-cavity anaerobe signature (*Fusobacterium*, *Leptotrichia*, *Selenomonas*, *Treponema*) and its 12 oral host gene hits are reproducible across specifications, whereas *Clostridium* and *Pseudoalteromonas* are too sensitive to HPV, sequencing-center batch, and abundance transform to serve as standalone non-oral tumor biomarkers. For editors at *Cancer Cell International*, Tables 1 and 3 require factual errata and the non-oral and independent-validation claims require qualification.

### 5. What evidence would resolve uncertainty
Confirming any non-oral microbial signature requires an independent non-overlapping HNSC cohort stratified strictly by HPV-negative status with extraction blanks and center-matched sequencing.

### Figure 1 · Plain-English Summary: Oral Host Gene Hits Hold; Non-Oral Hits Drop

![Figure 1 · Plain-English Summary: Oral Host Gene Hits Hold; Non-Oral Hits Drop](./figures/fig1_layer1_plain_english.png)

*Across 314 oral and 205 non-oral RNA-sequenced tumors, all 12/12 oral-tumor host gene hits pass BH q < 0.05 and expected-direction |r| > 0.15 after CLR transformation and adjustment for HPV load, molecular HPV status, total bacterial burden, and hospital site (no explicit sequencing-center term), whereas non-oral gene hits drop from 55/56 to 3/56 (positive) and from 95/97 to 3/97 under CLR (10/97 under Voom).*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> We assign **Fragile** because the study's oral-cavity enrichment (4/4 oral anaerobes and 12/12 oral host gene hits) survives adjustment across RNA-Seq and deduplicated WGS. However, non-oral *Clostridium* attenuates in adjusted WGS (p = 0.156; HPV R² = 66.0%), *Pseudoalteromonas* exhibits strong batch sensitivity (center R² = 42.6%) and transform-dependent contrasts (CLR p = 0.0116 vs. log-relative abundance p = 0.838 and Voom p = 0.234), non-oral host gene hits drop sharply, WGS overlaps 100% with RNA patients, and Tables 1 and 3 contain verified errors.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

This audit uses **two distinct model specifications** computed offline on N = 691 primary TCGA-HNSC samples (519 RNA-Seq: 314 oral, 205 non-oral; 172 WGS: 115 oral, 57 non-oral, 157 unique patients). Microbial regressions use patient-clustered OLS (`cov_type="cluster"`) adjusting for `log1p(HPV)`, sequencing center, and Tissue Source Site (`HCT`) across `CLR+HCT`, `log1p(TSS)+HCT`, and `Voom+HCT` (Figure 2A). Host-gene analyses use rank-based partial Spearman correlations across 314 oral and 205 non-oral RNA cases adjusting for HPV load, molecular HPV status, total bacterial burden, and tissue-source indicators—with **no explicit sequencing-center term** (Figure 2B).

### Table 2.1 · Adjusted Microbial Models (Microbial Spec), Host Gene Hits (Host Spec) & Table Audits

| Genus / Check | Role | RNA-Seq CLR+HCT (N = 519) | WGS CLR+HCT (N = 172; dedup N = 157) | Assessment |
| --- | --- | --- | --- | --- |
| **Fusobacterium** | Oral-enriched | **β = +0.700** (p = 1.2×10⁻⁵) | **β = +1.831** (p = 1.9×10⁻³; dedup 0.0086) | Robust across transforms |
| **Leptotrichia** | Oral-enriched | **β = +0.478** (p = 9.1×10⁻⁶) | **β = +1.072** (p = 3.5×10⁻⁴; dedup 0.0035) | Robust across transforms |
| **Selenomonas / Treponema** | Oral-enriched | **+0.396 / +0.402** (p ≤ 8.2×10⁻⁴) | **+0.829 / +1.110** (p ≤ 0.0136; dedup ≤ 0.0368) | Robust across transforms |
| **Clostridium** | Non-oral-enriched | β = −0.251 (p = 2.1×10⁻⁴; HPV ≤ 5 p = 0.20) | **β = −0.091 (p = 0.156, NS)**; TSS p = 0.725 | Tracks HPV (WGS r = +0.775) |
| **Pseudoalteromonas** | Non-oral-enriched | CLR **−0.118** (p = 0.0063); TSS p = 0.097 | CLR **−0.107** (0.0116; dedup **−0.105**, 0.022); **TSS +0.017 (0.838)**; Voom 0.234 | Center R² = 0.426; transform-sensitive |
| **Table 3 Host Gene Hits** | RNA N = 314 oral / 205 non-oral | OralPos: **12/12** raw → **12/12** (`CLR` & `Voom`) | NonOralPos **55/56 → 3/56**; NonOralNeg **95/97 → 3/97 CLR / 10/97 Voom** | Oral holds; non-oral hits drop |
| **Overlap & Tables 1/3** | Validation & reporting | **157 / 157 (100%)** WGS in RNA-Seq | Stage excl-NA 0.136 / 0.306; DAVID % err 4.7×10⁻⁹ | Non-independent + table errors |

### 1. Adjusted Oral vs. Non-Oral Microbial Models (`CLR+HCT`, `log1p(TSS)+HCT`, `Voom+HCT`)
- **Question answered:** Which anatomical-site microbial differences survive patient-clustered adjustment for `log1p(HPV)`, sequencing center, and Tissue Source Site (`HCT`), and how sensitive are they to abundance transform and WGS deduplication?
- **What held up:** All four oral anaerobes (*Fusobacterium*, *Leptotrichia*, *Selenomonas*, *Treponema*) replicate consistently across RNA-Seq (N = 519), full WGS (N = 172), and deduplicated WGS (N = 157, max p = 0.036838) under `CLR+HCT`, `log1p(TSS)+HCT`, and `Voom+HCT` (Figure 2A plots full WGS N = 172 alongside RNA-Seq N = 519; deduplication was run specifically on `CLR+HCT`, and every WGS patient also appears in RNA-Seq).
- **What attenuated or diverged across transforms:**
  - *Clostridium* correlates strongly with HPV reads in WGS (r = +0.775246) and RNA-Seq (r = +0.463794), with HPV explaining **65.99%** of *Clostridium* variance across pan-TCGA HPV ≥ 100 WGS tumors (N = 119); after `HCT` adjustment it is non-significant in WGS across every transform (CLR p = 0.155506, dedup p = 0.242122, `log1p(TSS)` p = 0.725103, Voom p = 0.515033) and in HPV ≤ 5 RNA-Seq (p = 0.200448). These observational associations indicate strong HPV confounding sensitivity rather than proven causation.
  - Marine *Pseudoalteromonas* shows strong WGS sequencing-center batch sensitivity (R² = **0.42637**, p = 2.57×10⁻¹⁹). Joining by patient ID and averaging CPM within each center group across **14 patients** sequenced in both center groups yields a median **2.178054×** shift (11,873 vs. 21,814 CPM after adding 1 to CPM, max 25.73×, Wilcoxon p = 0.0012207)—evidence of batch sensitivity, without proving physically identical specimens or contamination. Under `CLR+HCT`, *Pseudoalteromonas* retains a modest negative contrast in RNA-Seq (**β = −0.117616, p = 0.0062866**), full WGS (**β = −0.107352, p = 0.0115541**), and deduplicated WGS (**β = −0.104617, p = 0.0219874**), whereas on WGS `log1p(TSS)+HCT` it flips sign and is non-significant (**β = +0.017257, p = 0.837952**) and on WGS `Voom+HCT` it is non-significant (**p = 0.23401**; see Figure 2A).

### 2. Host Gene-Set Correlations (`HNSC_HiSeqV2.gz`) & Table Audits
- **Host gene hits (distinct covariate specification):** Across **314 oral** and **205 non-oral** matched RNA-Seq tumors, we apply Benjamini–Hochberg FDR across all expression columns and count **gene hits** requiring both **q < 0.05** and expected-direction **|r| > 0.15** (not percentages of pathways). Adjusting ranks for **HPV load, molecular HPV status, total bacterial burden, and tissue-source indicators** (with **no explicit sequencing-center term**) while also replacing raw-count sums with `CLR` or `Voom` means preserves **12/12** oral-positive gene hits (`CLR_adj` median r = +0.290, `Voom_adj` median r = +0.283 vs. raw 12/12). In contrast, non-oral positive gene hits drop from **55/56** (raw) to **3/56** (`CLR_adj` and `Voom_adj`), and non-oral negative gene hits drop from **95/97** (raw) to **3/97** (`CLR_adj`) and **10/97** (`Voom_adj`; see Figure 2B). Because both the abundance transform and covariate adjustment change together between raw and adjusted runs, the reduction reflects their combined effect.
- **Overlap & table errors:** All 157 unique WGS patients overlap 100% with RNA-Seq (plus 15 duplicate WGS aliquots). Cleaning `"[Discrepancy]"` → `NaN` renders Table 1 Pathologic Stage χ² non-significant (RNA p = 0.136 vs. 6.17×10⁻⁷ including `NA`; WGS p = 0.306 vs. 2.93×10⁻⁵). Misprinting 6 non-oral WGS females as 0 shifts gender χ² from p = 9.70×10⁻⁴ to 2.37×10⁻⁶, and Table 3's 7 non-oral pathway "P-values" match DAVID `%` values to 4.74×10⁻⁹.
- **External check (not a paper claim):** Matched tumor-vs-normal checks (43 RNA pairs, 24 WGS pairs) are underpowered sensitivity checks showing no statistically significant RNA tumor–normal differences (min p = 0.247) and non-significant WGS `TSS` shifts for *Clostridium* (p = 0.790) and *Pseudoalteromonas* (p = 0.277).

### Figure 2 · Adjusted Microbial CLR Contrasts (N=519 / 172) & Host Gene Hits (N=314 / 205)

![Figure 2 · Adjusted Microbial CLR Contrasts (N=519 / 172) & Host Gene Hits (N=314 / 205)](./figures/fig2_layer2_oral_vs_nonoral_collapse.png)

*Panel A plots patient-clustered CLR+HPV+Center+TSS contrasts for RNA-Seq (N=519) and full WGS (N=172; deduplicated WGS N=157 similarly retains 4/4 oral genera, max p=0.0368, and Pseudoalteromonas β=−0.105, p=0.022). WGS Clostridium attenuates (p=0.156), while Pseudoalteromonas retains a modest negative CLR contrast (RNA p=0.0063, WGS p=0.0116) but disappears on WGS log-relative abundance (p=0.838) and Voom (p=0.234). Panel B shows host gene hits (q < 0.05, |r| > 0.15) adjusted for HPV load, molecular HPV status, bacterial burden, and TSS (no explicit center term).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All 209 computed metrics below are deterministically reproduced offline by `uv run --frozen python case_09/reproduce_audit.py` (`audit_metrics.json`) using unmodified Poore Kraken matrices and UCSC Xena TCGA-HNSC in `data/case_09/` (SHA-256 checksums pinned in `data_manifest.json`).

### 1. Input Artifacts & Cohort Accounting
- **Manuscript:** Kim et al., *Cancer Cell International* 22:133 (2022), DOI `10.1186/s12935-022-02554-6`, PMCID `PMC8962034` (unretracted).
- **Cohort:** N = 691 primary TCGA-HNSC samples: 519 RNA-Seq (314 Oral, 205 Non-oral) and 172 WGS (115 Oral, 57 Non-oral; 157 unique patients, 15 duplicate aliquots; 157/157 = 100.0% overlap with RNA-Seq).

### 2. Model Specifications
- **Adjusted microbial models (`audit_microbial_models_adjusted`):** Patient-clustered `statsmodels.OLS(..., cov_type='cluster')` on `CLR`, `log1p(TSS)`, and `Voom-SNM-Full` adjusting for `log1p(HPV) + Center` (`HC`) and `log1p(HPV) + Center + TSS` (`HCT`), plus deduplicated WGS `CLR+HCT` (N = 157) and HPV ≤ 5 sensitivity subsets.
- **Host gene-set correlations (`audit_host_pathway_correlations`):** Vectorized rank-based partial Spearman on 314 oral and 205 non-oral RNA cases adjusting for `rank(alpha_hpv)`, `mol_hpv`, `rank(tot_bact)`, and `tissue_source_site_label` dummies (no explicit sequencing-center term), applying BH-FDR across all expression columns and requiring q < 0.05 and correctly directed |r| > 0.15 across Table 3 gene sets (`OralPos` 12 genes, `NonOralPos` 56 genes with hg19 aliases, `NonOralNeg` 97 genes).

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_09
uv run --frozen python case_09/reproduce_audit.py
uv run --frozen python case_09/make_figures.py
```

### Table 3.1 · Cohort Accounting, Patient Overlap & Model Provenance

| Cohort / Model Component | Unit & Denominator | Metric Key(s) | Analytical Role |
| --- | --- | --- | --- |
| TCGA-HNSC primary tumor total | N = 691 primary tumor samples (519 RNA-Seq + 172 WGS) | `n_total_primary`, `n_rna`, `n_wgs` | Exact reconstruction of Kim et al. (2022) oral vs. non-oral cohorts |
| RNA-Seq anatomical breakdown | N = 519 primary tumors (314 Oral cavity, 205 Non-oral) | `n_rna_oral`, `n_rna_non_oral`, `n_matched_rna_oral`, `n_matched_rna_non_oral` | Patient-clustered `CLR+HCT` / `log1p(TSS)+HCT` / `Voom+HCT` & host gene-set checks |
| WGS anatomical breakdown & overlap | N = 172 aliquots (115 Oral, 57 Non-oral); 157/157 (100.0%) unique patients in RNA-Seq | `n_wgs_oral`, `n_wgs_non_oral`, `wgs_in_rnaseq_overlap_frac` | Non-independence audit, deduplicated WGS `CLR+HCT` (N = 157), & 14 patient-level cross-center pairs |
| Table 3 host gene sets (RNA N = 314 / 205) | 12 Oral-positive, 56 Non-oral-positive, 97 Non-oral-negative genes (`HNSC_HiSeqV2.gz`) | `oral_pos_12_raw_fdr_hits`, `non_oral_pos_56_raw_fdr_hits`, `non_oral_neg_97_raw_fdr_hits` | Raw vs. HPV load + mol. HPV + bacterial burden + TSS partial Spearman (q < 0.05, \|r\| > 0.15) |
| Confounder & batch sensitivity benchmarks | HNSC WGS HPV correlation (N = 172) & pan-TCGA HPV ≥ 100 WGS (N = 119) | `clostridium_vs_hpv_hnsc_wgs_spearman_r`, `pan_tcga_wgs_clostridium_hpv_r2`, `wgs_pseudoalteromonas_center_r2` | Quantifying HPV tracking in *Clostridium* & center batch sensitivity in *Pseudoalteromonas* |

### Table 3.2 · Adjusted Microbial, Batch-Sensitivity & Host-Gene Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification / Notes |
| --- | --- | --- | --- |
| Oral genera significant after `CLR+HCT` (RNA / WGS / dedup) | `oral_rna_clr_hct_sig_count` / `oral_wgs_clr_hct_sig_count` / `oral_wgs_dedup_clr_hct_sig_count` | 4 / 4 / 4 (of 4) | Max p = 0.000821 (RNA), 0.013610 (WGS N = 172), 0.036838 (dedup N = 157) |
| WGS *Fusobacterium* `CLR+HCT` (full N = 172 → dedup N = 157) | `wgs_fusobacterium_clr_hct_beta` / `wgs_fusobacterium_dedup_n157_clr_hct_beta` | +1.831272 / +1.576968 | p = 0.001888 → 0.008583 |
| WGS *Clostridium* `CLR+HCT` & pan-TCGA HPV R² | `wgs_clostridium_clr_hct_beta` (`wgs_clostridium_clr_hct_p`) / `pan_tcga_wgs_clostridium_hpv_r2` | −0.090639 (0.155506) / 0.659944 | HNSC WGS HPV r = +0.775246; `log1p(TSS)+HCT` p = 0.725103 |
| WGS *Pseudoalteromonas* CLR vs. `log1p(TSS)` & Center R² | `wgs_pseudoalteromonas_clr_hct_beta` / `wgs_pseudoalteromonas_log1p_tss_hct_p` / `wgs_pseudoalteromonas_center_r2` | −0.107352 (p = 0.011554) / p = 0.837952 / R² = 0.426370 | RNA CLR −0.117616 (0.006287); dedup WGS CLR −0.104617 (0.021987); Voom p = 0.23401; 14 cross-center patients 2.18× median (p = 0.001221) |
| Host gene hits (q < 0.05, \|r\| > 0.15; Raw → `CLR_adj`) | `oral_pos_12_clr_adj_fdr_hits` / `non_oral_pos_56_clr_adj_fdr_hits` / `non_oral_neg_97_clr_adj_fdr_hits` | 12/12 · 3/56 · 3/97 | Raw hits: 12/12, 55/56, 95/97 (`Voom_adj`: 12/12, 3/56, 10/97); adj. HPV load + mol. HPV + bact. + TSS |
| Patient overlap & Table 1/3 audits | `wgs_in_rnaseq_overlap_frac` / `rna_path_stage_p_excl_na` / `table3_david_pct_as_pvalue_max_abs_err` | 1.0 (157/157) / 0.135677 / 4.74 × 10⁻⁹ | WGS stage excl-NA p = 0.306374; 6 WGS non-oral females misprinted as 0 |
