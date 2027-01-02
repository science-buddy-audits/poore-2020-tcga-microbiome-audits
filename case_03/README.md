# Predictable Regulation of Survival by Intratumoral Microbe-Immune Crosstalk in Patients with Lung Adenocarcinoma

**Independent Audit Brief · `CASE_03`** — **Verdict: Fragile / Substantially Overstated**

*An independently constructed host immune-gene proxy survival score holds up internally, while headline microbe-immune links attenuate in paired tumor DNA.*

- **Paper:** Shi et al., Microbial Cell (2024) · Unretracted
- **DOI:** [10.15698/mic2024.02.813](https://doi.org/10.15698/mic2024.02.813)
- **Full Text:** [PMC10876218](https://pmc.ncbi.nlm.nih.gov/articles/PMC10876218/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_03_audit_brief.pdf](./case_03_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_03
uv run python case_03/reproduce_audit.py
uv run python case_03/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Proxy immune score** | `Holds on new splits` | Because the paper's gene list was unreleased, we built an independent proxy score across 502 patients; it stayed above chance in fresh-split checks. |
| **Top microbe in DNA** | `Near zero in DNA` | Across 138 matched patients with RNA and DNA aliquots, the flagship bacterium-to-immune link moved from +0.31 in RNA to +0.001 in DNA. |
| **Filter sensitivity** | `5 of 9 flagged` | Candidate-contaminant filters from the 2020 source dataset remove five of the paper's nine headline bacteria (0 of 9 survive strictest filtering). |

> [!WARNING]
> **What did we find?**
>
> This unretracted lung-cancer study builds a human immune-gene survival score (using CellMarker 2.0 on 478 patients) and reports crosstalk between tumor bacteria and immune cells. Because the paper's exact gene list was not released, we evaluated an independently constructed 297-gene proxy survival model (502 patients, 182 deaths), which remained predictive internally, while headline bacterial links attenuated in paired tumor DNA and proved highly sensitive to candidate-contaminant filters.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Lung adenocarcinoma is the most common type of lung cancer. Researchers wanted to know whether bacteria living inside lung tumors interact with the body's immune cells in a way that helps explain why some patients live longer than others.

To test this, the paper did two things: first, it built a survival risk score from **human immune genes**; second, it compared bacterial counts from the 2020 cancer-microbiome database against estimated levels of **22 types of immune cells** inside those same tumors.

### What was measured and how

We re-analyzed the public lung-cancer datasets directly on patient records:

- **502 lung-cancer patients** (with 182 recorded deaths) used to evaluate an **independently constructed proxy** immune-gene survival model (297 genes chosen by immune gene-name prefixes and variance, because the authors did not release their exact CellMarker 2.0 gene list or 478-patient IDs).
- **491 lung-cancer patients** (177 recorded deaths) with matching RNA-based bacterial counts, immune-cell estimates, and survival records—of whom **490** had proxy risk scores for diversity comparisons (1 patient lacked expression-based risk scoring).
- **138 matched lung-cancer patients** with both RNA and whole-DNA sequencing from separate aliquots of their tumor (**136** of whom overlap the 491-patient group)—giving an independent cross-assay comparison.
- **All six contaminant-filtering levels** released by the original 2020 microbiome authors, to see how sensitive the paper's 9 highlighted bacteria are to candidate-contaminant removal.

### Key concepts and numbers, explained

A few everyday ideas help separate the two halves of this study:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Proxy immune-gene survival score** | Because the paper's exact 297 CellMarker 2.0 genes were not released, we built an independent substitute score from 297 human immune-prefix genes. It tests whether human immune genes predict survival, not the exact published formula. |
| **Survival ranking score (C-index)** | Measures how often, among comparable pairs of patients (accounting for patients still alive at last follow-up, called censoring), the person predicted to be higher risk died sooner. It runs from 0 to 1, where 0.50 is chance and scores below 0.50 are worse than chance. |
| **Paired RNA vs. DNA check** | Comparing bacterial measurements from RNA readings against whole-DNA readings from separate aliquots of the same 138 patients. Differences across assays weaken confidence, though they do not by themselves prove bacteria are absent. |
| **Candidate-contaminant filter** | A screening step from the 2020 source dataset that flags bacteria commonly linked to laboratory reagents or batch patterns. Being flagged shows filter sensitivity rather than proving contamination in every tumor. |
| **Hospital-site association** | How much overall microbial composition varies across the 31 hospitals that collected the tumors, compared against simple dead-vs.-alive status (without accounting for how long patients lived). |

### What our audit found

Re-testing the public lung-cancer data cleanly split the paper's findings in two—a predictive human-gene proxy axis, and a fragile microbiome story:

1. **Our proxy human immune-gene survival score held up internally.** On the 502 patients (182 deaths) used to fit our independently constructed 297-gene proxy, the ranking score was 0.79 in-sample (on a 0-to-1 scale where 0.50 is chance and scores can fall below 0.50). When outcome screening and model fitting were done inside 5-fold splits (after initial gene-list selection and scaling), it settled to **0.66**—above chance, with separate risk-group survival curves also differing clearly.
2. **The headline M1-macrophage links attenuated in paired tumor DNA.** In RNA-based counts across 491 patients, we reproduced the numerical links between three headline bacteria (*Lachnoclostridium*, *Acinetobacter*, and *Paenibacillus*) and M1 macrophages. **In paired DNA aliquots from 138 matched patients**, *Lachnoclostridium* moved from **+0.31 in RNA to +0.001 in DNA**, *Acinetobacter* fell from **+0.24 to +0.12** (non-significant), and *Paenibacillus* was non-significant in both paired assays. None of the three correlated with themselves between RNA and DNA (though one Treg bacterium, *Vibrio*, showed a modest nominal link of −0.17 in DNA).
3. **Five of the nine headline bacteria were removed by candidate-contaminant filters.** Across the 2020 source dataset's six filtering tiers, retention dropped from **9/9, 9/9, and 8/9** down to **4/9** under standard candidate-contaminant and plate-center filters, and **0/9** under the strictest filter—demonstrating strong filter sensitivity.
4. **Microbial diversity tracked hospital site far more than binary death status.** Collection hospital accounted for **12.6%** of overall microbial variation, whereas simple alive-vs.-dead status (without follow-up time) accounted for **0.25%** (consistent with chance). Across the **490** patients with proxy risk scores (242 high-risk vs. 248 low-risk; 1 patient unscored), overall bacterial diversity showed no detectable difference (well within chance), and random 245-vs.-245 half-splits easily produced edge-count gaps as large as the paper's 27-edge difference (50.8% of splits).

> [!NOTE]
> **What should I take away?**
>
> An independently constructed human immune-gene proxy survival score holds up above chance internally across 502 lung-cancer patients, supporting the general biological premise that host immune genes track survival.
>
> However, the headline claim that specific tumor bacteria drive immune crosstalk does not hold up cleanly under independent checks: M1-macrophage links attenuate in paired DNA aliquots from 138 matched patients, and five of nine highlighted bacteria are removed by standard candidate-contaminant filters. Our verdict is **Fragile**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Shi et al.* (*Microbial Cell*, 2024; PMC10876218; unretracted), which builds a 297-marker CellMarker 2.0 host immune-gene Cox survival score in TCGA lung adenocarcinoma (LUAD, N = 478 in paper) and reports intratumoral microbe–immune crosstalk across 22 CIBERSORT immune cell types and the top 50 bacterial genera from Poore et al. (2020). Because the authors did not deposit their exact CellMarker 2.0 gene list or 478-patient IDs, the survival check evaluates an independently constructed 297-gene proxy model (N = 502, 182 deaths).

### 1. Clinical and scientific question
Do intratumoral lung adenocarcinoma bacteria genuinely regulate antitumor immunity (specifically M1 macrophages and regulatory T cells) and survival, or do the reported microbiome–immune links reflect RNA-Seq-only and un-decontaminated artifacts riding alongside a host immune-gene prognostic axis?

### 2. What held up
- **Independently constructed host immune-gene proxy model holds internally:** On TCGA-LUAD RNA-Seq (N = 502, 182 deaths), our proxy procedure selects 297 immune-prefix genes (SD > 0.1, top 297 variances) and standardizes them before splitting, then runs univariate screening and penalized Cox fitting inside 5 folds. For this proxy procedure, C-index drops from **0.7853** in-sample to **0.6578** under internal 5-fold OOF CV (0–1 ranking scale over comparable censored pairs; 0.50 = chance, values < 0.50 possible). Median-split OOF risk-group separation yields log-rank p = 1.85×10⁻⁷ (a test of risk-group curves, not of C).
- **Published RNA-Seq correlations are numerically reproducible in raw counts:** Across N = 491 LUAD patients (177 deaths), all five named RNA-Seq microbe–immune correlations reproduce in the reported direction, including *Lachnoclostridium* (ρ = +0.332), *Acinetobacter* (+0.270), and *Paenibacillus* (+0.207) with M1 macrophages.

### 3. What weakens the headline claim
- **M1-macrophage links attenuate in paired WGS DNA (N = 138 matched patients, distinct aliquots; 136 overlap the 491 cohort):** In paired RNA-Seq vs. WGS DNA, *Lachnoclostridium* × M1 shifts from **ρ = +0.3065** (p = 2.56×10⁻⁴) to **ρ = +0.0012** (p = 0.9891; see Figure 1), *Acinetobacter* shifts from **+0.2379** to **+0.1192** (p = 0.1636), and *Paenibacillus* is non-significant in both paired assays (p = 0.1295 / 0.2917). Direct RNA-vs-WGS self-concordance for those three genera is non-significant (ρ = −0.112 to +0.110), while *Vibrio* × Tregs shows a nominal WGS correlation (ρ = −0.1678, p = 0.04922). These paired comparisons involve no direct assay-difference test and do not prove bacterial absence, but they show that the headline M1 links do not replicate in WGS DNA.
- **Strong filter sensitivity across Poore's 6 decontamination tiers:** Retention of the 9 headline genera drops from **9/9** (Raw, Voom-Full) and **8/9** (Likely) to **4/9** under All-Putative and Plate-Center filters (removing *Pseudomonas*, *Acinetobacter*, *Paenibacillus*, *Streptococcus*, *Escherichia* as candidate contaminants), and **0/9** under Most-Stringent. This demonstrates filter sensitivity rather than confirmed contamination.
- **Confounder control, beta diversity, and scored Shannon checks:** Approximate rank-residual partial Spearman adjustment for hospital collection site (31 Tissue Source Sites) and total bacterial sequencing depth reduces BH-FDR < 0.05 discoveries across 1,100 pairs from **57 to 23** and pushes *Aeromonas*/Tregs (FDR 0.165) and *Vibrio*/Tregs (FDR 0.055) above 5% FDR. Bray-Curtis PERMANOVA (499 permutations, N = 491) associates Tissue Source Site (**R² = 0.1259**, p = 0.002) far more strongly than binary death status without follow-up time adjustment (**R² = 0.0025**, p = 0.250), without implying site causation or excluding survival effects. Across **N = 490** scored patients (242 high-risk vs. 248 low-risk; 1 unscored patient excluded), Shannon diversity shows medians **3.5332 vs. 3.5183** (two-sided Mann–Whitney U = 30318, p = **0.843433**), and 1,000 random 245-vs.-245 half-splits yield tail p = **0.508** for |ΔE| ≥ 27.

### 4. Clinical and editorial implications
For clinicians, host immune gene expression remains a credible prognostic axis in LUAD, whereas the proposed bacterial biomarkers (*Lachnoclostridium*, *Acinetobacter*, *Paenibacillus*) lack corroboration in paired WGS DNA and are sensitive to candidate-contaminant filtering. For editors, the paper's microbiome–immune conclusions should be flagged as uncorroborated in tumor DNA and dependent on un-decontaminated Poore counts.

### 5. What evidence would resolve uncertainty
Establishing genuine microbe–immune crosstalk in LUAD requires orthogonal confirmation in host-depleted WGS or contamination-controlled 16S/qPCR/imaging assays on the same tumors, with explicit decontamination and hospital-site adjustment, plus release of the authors' exact 297 CellMarker 2.0 gene list and 478-patient IDs.

### Figure 1 · Plain-English Summary: Paired RNA-Seq vs. DNA Microbe–Immune Links

![Figure 1 · Plain-English Summary: Paired RNA-Seq vs. DNA Microbe–Immune Links](./figures/fig1_layer1_plain_english.png)

*Across 138 matched lung-cancer patients with both RNA and DNA aliquots, the Lachnoclostridium–M1 macrophage correlation (+0.307 in RNA) is +0.001 in paired DNA, and Acinetobacter (+0.238 to +0.119) and Paenibacillus (+0.130 to +0.090) are non-significant in DNA.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> We assign **Fragile** because our independently constructed host immune-gene proxy survival model retains above-chance internal 5-fold CV discrimination (C-index = 0.6578) and the paper's RNA-Seq correlations are numerically reproducible in Poore's raw counts. However, its central biological claim—intratumoral microbe–immune crosstalk—does not replicate in paired WGS DNA (ρ = +0.0012 for *Lachnoclostridium*), shows strong filter sensitivity (4/9 retained in All-Putative; 0/9 in Most-Stringent), and associates far more strongly with collection site than binary death status.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All checks below use public TCGA-LUAD patient data—host RNA-Seq (`HiSeqV2`), overall survival, Thorsson et al. (2018) 22-cell CIBERSORT, all 6 Poore decontamination tiers, and 138 separately joined RNA-Seq + WGS DNA patients (distinct aliquots; 136 overlap the 491-patient cohort)—executed offline by `case_03/reproduce_audit.py` (see Figure 2).

### Table 2.1 · Real-Data Microbe–Immune Replication, Paired WGS & Proxy Survival Checks

| Component / Pair | Evidence Type | Full RNA-Seq (n = 491) | Paired RNA vs. WGS (n = 138) / CV | Assessment |
| --- | --- | --- | --- | --- |
| **Lachnoclostridium × M1** | CIBERSORT + paired WGS | Raw ρ = +0.332 (FDR 5.1×10⁻¹¹); Partial +0.358 | RNA +0.3065 (p = 2.6×10⁻⁴) → **WGS +0.0012 (p = 0.9891)**; RNA-vs-WGS +0.110 (NS) | Uncorroborated in paired WGS DNA |
| **Acinetobacter × M1** | CIBERSORT + paired WGS | Raw ρ = +0.270 (FDR 6.4×10⁻⁷); Partial +0.259 (FDR 3.303×10⁻⁶) | RNA +0.2379 (p = 0.0050) → **WGS +0.1192 (p = 0.1636)**; RNA-vs-WGS +0.031 (NS) | Attenuates to NS in WGS; removed by All-Putative |
| **Paenibacillus × M1** | CIBERSORT + paired WGS | Raw ρ = +0.207 (FDR 0.0013); Partial +0.227 | RNA +0.1297 (p = 0.1295) → **WGS +0.0904 (p = 0.2917)**; RNA-vs-WGS −0.112 (NS) | Non-significant in both paired assays |
| **Aeromonas / Vibrio × Tregs** | CIBERSORT + TSS control | Raw −0.148 / −0.190 (FDR 0.029 / 0.005) → Partial **FDR 0.165 / 0.055** | RNA −0.017 / −0.066 (NS); WGS −0.086 (NS) / **−0.1678 (p = 0.04922)** | Above 5% approx. FDR after TSS+depth; nominal Vibrio WGS |
| **6-Tier Decontamination** | All 6 Poore tiers | Raw 9/9 (1,524); Full 9/9 (1,517); Likely 8/9 (1,296) | **All-Putative 4/9 (1,206)**; **Plate-Center 4/9 (1,093)**; Most-Stringent 0/9 (96) | Strong filter sensitivity (candidate contaminants) |
| **Proxy LUAD Cox Survival** | Proxy model (n = 502, 182 deaths) | In-sample C = **0.7853** (risk-group p = 9.7×10⁻²³, 124 uni-sig) | **Internal 5-fold OOF C = 0.6578** (risk-group p = 1.85×10⁻⁷) | Above-chance proxy signal; inflated in-sample |
| **Beta-Diversity & Scored Shannon** | PERMANOVA n = 491; Shannon n = 490 | PERMANOVA: TSS R² = **0.1259** (p = 0.002) vs. binary OS R² = **0.0025** (p = 0.250) | Scored Shannon (242 vs 248): 3.5332 vs 3.5183 (**p = 0.843433**); 245-vs-245 splits **p = 0.508** | Strong site association; null binary OS & Shannon |

### 1. Paired RNA-Seq + WGS DNA Comparison (n = 138 matched patients; 136 in the 491 cohort)
- **Question answered:** Do RNA-Seq-derived correlations between intratumoral bacteria and CIBERSORT immune fractions also appear when microbial abundance is measured from WGS DNA aliquots of the same patients?
- **Functional rationale:** Because CIBERSORT immune fractions are computed from the same host RNA-Seq library as Poore's RNA-Seq microbial counts, shared library-depth or host-transcript misalignment can correlate with immune-cell estimates. Checking the 138 matched patients' WGS DNA aliquots (matched by sample UUID, distinct aliquots; 136 overlap the 491-patient cohort) tests whether those correlations persist across assays.
- **What happened:** Across n = 138 paired patients, *Lachnoclostridium* × M1 moves from ρ = **+0.3065** (p = 2.56×10⁻⁴) in RNA-Seq to **+0.0012** (p = 0.9891) in WGS DNA; *Acinetobacter* × M1 moves from **+0.2379** (p = 0.0050) to **+0.1192** (p = 0.1636); and *Paenibacillus* × M1 is non-significant in both paired assays (+0.1297, p = 0.1295 vs. +0.0904, p = 0.2917). Direct RNA-vs-WGS self-concordance for those three genera is non-significant (+0.110, +0.031, −0.112), whereas *Vibrio* × Tregs shows a nominal negative WGS correlation (ρ = −0.1678, p = 0.04922; see Figure 2). No formal assay-difference test was performed, and these comparisons do not prove bacterial absence.

### 2. Six-Tier Decontamination Filter Sensitivity & Approximate Partial TSS/Depth Controls
- **Decontamination sensitivity:** Retention of the 9 headline genera across the six Poore tiers is **9/9** (`Raw`, 1,524 genera), **9/9** (`Voom-SNM-Full`, 1,517), **8/9** (`Likely-Contaminants-Removed`, 1,296; drops *Paenibacillus*), **4/9** (`All-Putative-Contaminants-Removed`, 1,206), **4/9** (`Plate-Center-Filtering`, 1,093), and **0/9** (`Most-Stringent-Filtering`, 96; only 7/50 top-50 LUAD genera; see Figure 2). These pan-cancer tiers flag candidate contaminants and establish strong filter sensitivity without confirming contamination in every specimen.
- **Approximate confounder control & half-split sensitivity:** Across 1,100 microbe–immune pairs (top 50 genera × 22 CIBERSORT cells, n = 491), we rank-transform each variable, regress out **31 Tissue Source Sites (30 dummy columns + intercept)** plus `log1p(total_bacterial_reads)` via OLS, apply a second Spearman correlation to the rank residuals using ordinary unadjusted correlation degrees of freedom, and apply BH-FDR across all 1,100 pairs. Under this approximate procedure, BH-FDR < 0.05 discoveries drop from **57 to 23**, and both Treg pairs exceed 5% FDR (*Aeromonas* 0.1646, *Vibrio* 0.0548). Separately, 1,000 random **245-vs.-245** half-splits show an edge-count difference SD of 38.52 with tail proportion P(|ΔE| ≥ 27) = **0.508**—a split-noise sensitivity check rather than an exact test of the paper's fitted risk groups.

### 3. Proxy Host Immune Cox Survival & Beta-Diversity Partitioning
- **Proxy survival check:** Because the published study did not release its exact 297 **CellMarker 2.0** gene symbols or 478-patient IDs, we evaluated an **independently constructed proxy** on 502 TCGA-LUAD patients (182 deaths). Gene-name prefix filtering, SD > 0.1, top-297 variance selection, and standardization are performed before splitting; univariate screening and multivariate Ridge Cox fitting occur inside 5 folds. For this proxy procedure, C-index drops from **0.7853** in-sample to **0.6578** under internal 5-fold OOF CV (0–1 concordance over comparable censored pairs; 0.50 = chance, values < 0.50 possible). Median-split OOF risk-group separation yields log-rank p = 1.85×10⁻⁷ (testing risk-group survival curves, not C; see Figure 3).
- **Beta diversity (N = 491) & scored risk-group Shannon (N = 490):** Bray-Curtis PERMANOVA (499 permutations, n = 491) associates Tissue Source Site (**R² = 0.1259**, p = 0.0020) far more strongly than **binary death status** without follow-up time adjustment (**R² = 0.0025**, p = 0.2500), without inferring site causation or excluding time-to-event survival effects. Explicitly intersecting the 491 diversity records with scored patients from the 502-patient proxy model yields **N = 490** (242 high-risk vs. 248 low-risk; **1** unscored patient excluded), with median Shannon diversity **3.5332 vs. 3.5183** (two-sided Mann–Whitney U = 30318, p = **0.843433**; no detectable difference, not proof of identical distributions; see Figure 3).

### Figure 2 · Decontamination Filter Sensitivity & Paired RNA-vs-WGS Comparisons

![Figure 2 · Decontamination Filter Sensitivity & Paired RNA-vs-WGS Comparisons](./figures/fig2_layer2_tiers_and_paired_wgs.png)

*Retention across Poore decontamination tiers drops from 9/9 (Raw, Voom-Full) and 8/9 (Likely) to 4/9 (All-Putative, Plate-Center) and 0/9 (Most-Stringent). In paired WGS DNA (n=138), M1 correlations attenuate while Vibrio–Tregs shows nominal WGS rho=−0.168 (p=0.049).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All 96 computed metrics below are deterministically reproduced offline by `uv run --frozen python case_03/reproduce_audit.py` (`audit_metrics.json`) using unmodified Poore matrices, UCSC Xena TCGA-LUAD RNA-Seq/survival, GDC UUID mapping, and Thorsson et al. (2018) CIBERSORT in `data/case_03/` (SHA-256 checksums pinned in `data_manifest.json`; see Figure 3).

### 1. Input Artifacts & Cohort Joins
- **Manuscript:** Shi et al., *Microbial Cell* 11, 35–48 (2024), DOI `10.15698/mic2024.02.813`, PMCID `PMC10876218` (unretracted; published survival model used CellMarker 2.0, 297 markers, 478 patients).
- **Patient-level joins (via GDC `case_uuid` → TCGA barcode):** n = 491 unique LUAD Primary Tumor patients (177 deaths) with Poore RNA-Seq + Thorsson CIBERSORT + OS (`OS.time > 0`); n = 138 separately joined RNA-Seq + WGS DNA + CIBERSORT patients (distinct aliquots; 136 overlap the 491 cohort); n = 502 TCGA-LUAD patients (182 OS events) with UCSC Xena `HiSeqV2` + OS; n = 490 scored diversity patients (242 high-risk, 248 low-risk; 1 unscored patient excluded from the 491 diversity records).

### 2. Model Specifications
- **CIBERSORT correlation & approximate partial control:** Spearman rank correlation with BH-FDR across 50 × 22 = 1,100 pairs; OLS rank-residualized partial Spearman regressing out 31 Tissue Source Sites (30 dummy columns + intercept) + `log1p(total_bacterial_reads)`, followed by a second Spearman correlation using approximate unadjusted correlation degrees of freedom before BH-FDR; 1,000 random 245-vs.-245 half-splits for edge-count split-noise sensitivity.
- **Proxy Cox survival (`_compute_cox_survival_internal`):** Independently constructed proxy selecting genes by immune-name prefix, `SD > 0.1`, and top 297 variances with pre-split standardization on N = 502; `lifelines.CoxPHFitter` univariate screen (`penalizer=0.01`, p < 0.05) and multivariate fit (`penalizer=0.1`) evaluated in-sample and inside 5-fold `KFold(random_state=42)`.
- **Beta diversity & scored Shannon:** Bray-Curtis PERMANOVA (499 permutations, N = 491) for Tissue Source Site vs. binary death status (without follow-up time adjustment); two-sided Mann–Whitney U on Shannon diversity across scored proxy OOF median risk groups (N = 490: 242 high, 248 low; 1 unscored excluded).

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_03
uv run --frozen python case_03/reproduce_audit.py
uv run --frozen python case_03/make_figures.py
```

### Table 3.1 · Six-Tier Poore Decontamination Retention of Headline & Top-50 LUAD Genera

| Decontamination Tier | Total Bacterial Genera | Headline Retained (of 9) | Top-50 Retained (of 50) | Metric Keys |
| --- | --- | --- | --- | --- |
| `Raw` | 1,524 | 9 / 9 | 50 / 50 | `tier_raw_headline_retained`, `tier_raw_top50_retained` |
| `Voom-SNM-Full` | 1,517 | 9 / 9 | 50 / 50 | `tier_voom_full_headline_retained`, `tier_voom_full_top50_retained` |
| `Likely-Contaminants-Removed` | 1,296 | 8 / 9 (`Paenibacillus` dropped) | 42 / 50 | `tier_likely_headline_retained`, `tier_likely_top50_retained` |
| `All-Putative-Contaminants-Removed` | 1,206 | 4 / 9 (5 dropped) | 32 / 50 | `tier_all_putative_headline_retained`, `tier_all_putative_top50_retained` |
| `Plate-Center-Filtering` | 1,093 | 4 / 9 (5 dropped) | 35 / 50 | `tier_plate_center_headline_retained`, `tier_plate_center_top50_retained` |
| `Most-Stringent-Filtering` | 96 | 0 / 9 (all dropped) | 7 / 50 | `tier_most_stringent_headline_retained`, `tier_most_stringent_top50_retained` |

### Table 3.2 · Exact Computed Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification / Notes |
| --- | --- | --- | --- |
| Lachnoclostridium × M1 (paired RNA → WGS) | `lachnoclostridium_m1_paired_rna_rho` / `lachnoclostridium_m1_paired_wgs_rho` | +0.3065 / +0.0012 | n = 138; RNA p = 2.56 × 10⁻⁴, WGS p = 0.9891; RNA-vs-WGS +0.1103 |
| Acinetobacter × M1 (paired RNA → WGS) | `acinetobacter_m1_paired_rna_rho` / `acinetobacter_m1_paired_wgs_rho` / `acinetobacter_m1_partial_fdr` | +0.2379 / +0.1192 / 3.303e-06 | n = 138; RNA p = 0.0050, WGS p = 0.1636; RNA-vs-WGS +0.0313 |
| Paenibacillus × M1 (paired RNA → WGS) | `paenibacillus_m1_paired_rna_rho` / `paenibacillus_m1_paired_wgs_rho` | +0.1297 / +0.0904 | n = 138; RNA p = 0.1295, WGS p = 0.2917; RNA-vs-WGS −0.1115 |
| CIBERSORT approx. BH-FDR < 0.05 edges (raw → TSS+reads) | `raw_fdr_lt_005_edges` → `partial_tss_reads_fdr_lt_005_edges` | 57 → 23 | n = 491, 1,100 pairs (31 sites as 30 dummies + intercept + log1p reads) |
| Proxy immune Cox C-index (in-sample → 5-fold OOF) | `in_sample_c_index` → `oof_5fold_cv_c_index` | 0.7853 → 0.6578 | n = 502 (182 OS events); OOF risk-group log-rank p = 1.85 × 10⁻⁷ |
| Bray-Curtis PERMANOVA (TSS vs. binary OS status) | `permanova_tss_r2` / `permanova_os_r2` | 0.1259 / 0.0025 | TSS p = 0.0020; binary OS p = 0.2500 (499 perms, n = 491) |
| Scored OOF Shannon & 245-vs-245 half-split sensitivity | `shannon_mwu_p` / `shannon_mwu_u` / `shannon_scored_n` / `shannon_missing_oof_n` / `shannon_high_n` / `shannon_low_n` / `halfsplit_1000perm_p_abs_ge_27` | 0.843433 / 30318 / 490 / 1 / 242 / 248 / 0.5080 | Medians 3.5332 vs. 3.5183; half-split SD = 38.52 |

### Figure 3 · Site vs. Binary Death-Status Beta Diversity & Proxy Cox Survival

![Figure 3 · Site vs. Binary Death-Status Beta Diversity & Proxy Cox Survival](./figures/fig3_layer3_permanova_and_cox.png)

*Bray-Curtis PERMANOVA (499 perms, n=491) associates Tissue Source Site (R²=0.1259, p=0.002) more strongly than binary death status (R²=0.0025, p=0.250); the independently constructed proxy immune-gene Cox model (n=502) drops from C=0.7853 in-sample to 0.6578 under 5-fold OOF CV.*
