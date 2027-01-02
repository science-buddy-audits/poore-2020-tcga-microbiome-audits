# Multimodal Dimension Reduction and Subtype Classification of Head and Neck Squamous Cell Tumors

**Independent Audit Brief · `CASE_04`** — **Recommendation: Retraction / Major Correction**

*Strong positive RNA basal bacterial gradients fail to reproduce in matched tumor DNA, while HPV replicates in both.*

- **Paper:** Bard et al., Frontiers in Oncology (2022) · Unretracted
- **DOI:** [10.3389/fonc.2022.892207](https://doi.org/10.3389/fonc.2022.892207)
- **Full Text:** [PMC9326399](https://pmc.ncbi.nlm.nih.gov/articles/PMC9326399/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_04_audit_brief.pdf](./case_04_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_04
uv run python case_04/reproduce_audit.py
uv run python case_04/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Basal gradient in DNA** | `0 of 3 reproduce` | All three headline basal bacteria fail to reproduce their positive RNA gradients in matched DNA across 157 paired tumors (minimum p = 0.1159). |
| **Positive control (HPV)** | `Replicates in both` | Known tumor virus HPV tracked the basal score consistently in both RNA and matched DNA across those 157 paired tumors. |
| **Direct RNA vs. DNA** | `Weak (−0.07 median)` | Direct cross-assay concordance across the five highlighted bacteria is weak/negative (median −0.0709), vs. HPV (+0.51) and Fusobacterium (+0.82). |

> [!CAUTION]
> **What did we find?**
>
> This unretracted head-and-neck cancer study blends human genes, DNA switches, and bacterial counts from the retracted 2020 dataset into nine tumor subtypes. Across 157 paired tumors with both RNA and DNA sequencing (157/157 same tumor sample, 0/157 same aliquot or submitting center), the headline positive RNA bacterial gradients fail to reproduce in matched DNA and direct cross-assay concordance is weak, whereas known tumor virus HPV replicates in both assays. Established human-gene and methylation biology stands separately.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Head and neck cancers vary widely in how they behave. Researchers combined human gene activity, chemical switches on human DNA, and bacterial counts from the 2020 cancer-microbiome release to sort tumors into **9 subtypes**, highlighting bacterial gradients (*Lactobacillus*, *Wolbachia*, *Mannheimia*) across four "basal" subtypes.

### What was measured and how

We tested the paper's exact **1,406-microbe table** alongside human gene activity from the same public cancer database across **157 paired head-and-neck tumor samples** measured with both **RNA sequencing** (active genetic messages) and **whole-DNA sequencing** (full tumor DNA). All 157 pairs match the same tumor sample (157/157 matching sample IDs), though each pair used separate lab aliquots at different sequencing centers (0/157 matching aliquot IDs or submitting centers)—leaving assay and center differences unresolved by this check alone.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Basal tumor score** | A human-gene score measuring how strongly a tumor expresses basal skin-lining genes. |
| **Positive control (HPV & Fusobacterium)** | Known tumor microbes. Detecting them in both RNA and DNA shows both assays can detect those taxa, without guaranteeing equal sensitivity for every bacterium. |
| **Cross-method (RNA vs. DNA) check** | Testing whether RNA basal gradients reproduce in matched DNA and whether RNA and DNA counts agree directly across the 157 pairs; proving a specific cause (like mislabeled human reads) requires independent evidence. |
| **Equal-weight data blending** | Giving the bacterial table an equal one-third vote alongside human gene activity and DNA switches when grouping tumors. |

### What our audit found

Testing 157 paired tumor samples revealed weak cross-assay agreement and failure of the headline RNA gradients to reproduce in matched DNA:

1. **All three headline bacterial basal gradients failed to reproduce in matched tumor DNA.** In RNA, *Lactobacillus*, *Wolbachia*, and *Mannheimia* tracked the basal score strongly (+0.51 to +0.57 raw; +0.56 to +0.65 adjusted, on a −1 to +1 scale). **In matched DNA from the 157 paired tumors, none reproduced a positive gradient** (raw DNA −0.13 to −0.09; adjusted DNA +0.02 to +0.12; none statistically significant). Known tumor virus **HPV** tracked the basal score consistently in **both** RNA (−0.43 / −0.40) and matched DNA (−0.35 / −0.35).
2. **Direct RNA-to-DNA concordance was weak or slightly negative across the five highlighted bacteria.** Distinct from the basal-score check, direct same-tumor RNA-vs-DNA agreement was strong for positive controls **HPV** (+0.51) and oral **Fusobacterium** (+0.82), but weak/negative across the five highlighted bacteria (median **−0.07**, including *Wolbachia* at −0.16), despite 100% presence in four of five. Adjusting RNA counts for total microbial reads strengthened the RNA basal gradient; host-read misclassification (human basal transcripts mislabeled as bacteria, including insect symbiont *Wolbachia*) is a plausible hypothesis requiring independent read-level evidence.
3. **Data adjustment shifted bacterial groups.** Across 519 tumors, switching raw counts to the 2020 adjusted matrix scrambled 9-group bacterial clustering (agreement 0.17 of 1.0), despite equal 1/3 weight in the authors' code.
4. **Minor public-file discrepancies.** *TWIST1* (described as rising along the basal trajectory) was absent from the authors' significant-gene table, and their public Figure 7 retained *Lorem ipsum* placeholder text.

> [!NOTE]
> **What should I take away?**
>
> The study's headline claim that specific tumor bacteria define biological gradients across basal head-and-neck cancer subtypes does not reproduce in matched DNA from 157 paired tumor samples, and direct RNA-vs-DNA concordance across the five highlighted bacteria is weak (median −0.07), while positive-control HPV replicates in both assays.
>
> Our verdict is **Invalidated** for the multimodal microbiome-gradient claim. Well-established human RNA and DNA-methylation subtypes in head-and-neck cancer are separate findings and are not refuted by this audit.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Bard et al.* (*Frontiers in Oncology*, 2022; PMC9326399; unretracted), which integrates TCGA head-and-neck squamous cell carcinoma (HNSC) RNA-Seq, DNA methylation, and Poore et al. (2020) All-Putative-Contaminants-Removed microbiome counts (1,406 genera) into 9 subtypes and highlights bacterial gradients (*Lactobacillus*, *Wolbachia*, *Mannheimia*, *Prosthecomicrobium*, *Microvirga*) across four basal clusters.

### 1. Clinical and scientific question
Do the highlighted bacterial genera (*Lactobacillus*, *Wolbachia*, *Mannheimia*) reproduce their strong positive RNA-Seq basal gradients in matched TCGA-HNSC WGS DNA, and how concordant are RNA-Seq and WGS microbial abundances within a three-way equal-weight multimodal integration?

### 2. What held up
- **Positive controls replicate across assays:** In 157 paired TCGA-HNSC primary tumors with both RNA-Seq and whole-genome DNA (WGS; 157/157 matching sample UUIDs, 0/157 matching aliquot UUIDs, 0/157 matching submitting centers), *Alphapapillomavirus* (HPV) correlates inversely with the Basal Composite Score in **both** RNA-Seq (raw ρ = −0.4314; Voom −0.4015) and matched WGS DNA (raw ρ = −0.3543; Voom −0.3479; see Figure 1), and direct RNA-vs-WGS concordance is strong for both HPV (ρ = +0.5052) and oral *Fusobacterium* (ρ = +0.8153). These controls confirm detectability for those taxa across assays and centers, though they cannot establish equal sensitivity across all bacteria.
- **Established human RNA and methylation biology stands separately:** Host basal gene expression (*KRT14* log2FC = +2.04) and established HPV+/NSD1/EMT+ axes are distinct human-biology conclusions not refuted by this audit.

### 3. What invalidates the headline claim
- **All three headline basal bacterial gradients fail to reproduce in matched WGS DNA (n = 157):** Reconstructing the paper's Basal Composite Score from TCGA-HNSC HiSeqV2 RNA-Seq reproduces strong positive RNA-Seq correlations for *Lactobacillus* (+0.5051 raw / +0.5571 Voom), *Wolbachia* (+0.5346 / +0.5925), and *Mannheimia* (+0.5733 / +0.6546). In **matched WGS DNA from the 157 paired tumors**, none of the three reproduces the positive RNA gradient: raw WGS correlations are −0.1050 (p = 0.1908), −0.1260 (p = 0.1159), and −0.0935 (p = 0.2439); Voom WGS correlations are +0.1228 (p = 0.1253), +0.0191 (p = 0.8124), and +0.0850 (p = 0.2901) — **minimum p = 0.1159** across all six WGS tests (see Figure 1).
- **Weak/negative direct RNA-vs-WGS concordance (distinct from basal-score gradients):** Four of the five highlighted genera are detected in 100% of samples on both assays with median depths up to 3,160 reads, yet their direct cross-assay concordance has median ρ = **−0.0709** (*Lactobacillus* −0.0709, p = 0.3777; *Mannheimia* −0.0583, p = 0.4682; *Microvirga* +0.0308, p = 0.7018; *Wolbachia* −0.1583, nominal p = 0.04767; *Prosthecomicrobium* −0.1726, nominal p = 0.03063). Because paired samples share 0/157 aliquot UUIDs and 0/157 submitting centers, assay and center differences remain unresolved. Relative-abundance normalization strengthens the RNA-Seq basal gradient (+0.5437 to +0.6068), which is consistent with a host-read misclassification hypothesis (e.g., human basal/keratin transcripts misassigned by Kraken), though establishing that mechanism requires independent read-level evidence.
- **Voom-SNM alters clustering under equal 1/3 fusion weight:** On the exact 1,406 genera across 519 HNSC tumors, switching between raw counts and Voom-SNM substantially alters k = 9 KMeans assignments (ARI = **0.1703**), while the authors' Spectrum integration script assigns the microbiome matrix an equal 1/3 kernel weight alongside RNA and methylation.
- **Minor repository discrepancies:** *TWIST1* (cited in prose as rising along B1–B4) is absent from the authors' B1–B4 differential-expression spreadsheet at q ≤ 0.05, and the GitHub Figure 7 PDF retains leftover *Lorem ipsum* placeholder text.

### 4. Clinical and editorial implications
For clinicians and oncology researchers, basal HNSC subtyping should rely on validated host transcriptomic/epigenetic markers and HPV status rather than Poore-derived bacterial abundances (*Lactobacillus*, *Wolbachia*, *Mannheimia*). For editors at *Frontiers in Oncology*, the failure of the headline bacterial basal gradients to reproduce in matched WGS DNA and the weak cross-assay concordance undermine the paper's central microbiome-subtyping claim.

### 5. What evidence would resolve uncertainty
Demonstrating genuine bacterial gradients across basal HNSC subtypes would require re-aligning raw reads against updated human references (directly testing the host-transcript cross-mapping hypothesis), controlling for submitting-center and aliquot effects, and confirming concordant gradients in matched DNA or direct tissue assays.

### Figure 1 · Plain-English Summary: Highlighted Basal Gradients Do Not Reproduce in DNA

![Figure 1 · Plain-English Summary: Highlighted Basal Gradients Do Not Reproduce in DNA](./figures/fig1_layer1_plain_english.png)

*Across 157 paired head-and-neck tumor samples (157/157 same sample UUID; 0/157 same aliquot or center), positive-control HPV tracks the basal score in both assays (−0.40 RNA, −0.35 DNA), whereas Lactobacillus, Wolbachia, and Mannheimia do not reproduce their positive RNA gradients in paired DNA (+0.02 to +0.12, p ≥ 0.1253; raw DNA −0.13 to −0.09, minimum p = 0.1159).*

> [!NOTE]
> **Why the Verdict Is 'Invalidated'**
>
> The paper's central novel multimodal claim—that intratumoral bacterial gradients (*Lactobacillus*, *Wolbachia*, *Mannheimia*) define biological structure across basal HNSC subtypes—fails to reproduce in matched WGS DNA across 157 paired tumors (raw WGS ρ = −0.1260 to −0.0935, Voom WGS +0.0191 to +0.1228; minimum p = 0.1159), with weak/negative direct RNA-vs-WGS concordance (5-genus median −0.0709 vs. HPV +0.5052 and *Fusobacterium* +0.8153). Established human RNA and methylation findings remain separate.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All numbers below are computed directly on Poore's exact 1,406-genus `All-Putative-Contaminants-Removed` Voom-SNM matrix, Poore Raw counts, and real TCGA-HNSC `HiSeqV2` RNA-Seq across n = 157 paired RNA-Seq + WGS tumors and n = 519 HNSC RNA-Seq tumors (see Figure 2).

### Table 2.1 · Paired RNA-Seq vs. WGS DNA Basal Gradients & Direct Cross-Assay Concordance

| Genus / Check | Evidence Type | RNA-Seq vs. Basal (n = 157) | Matched WGS vs. Basal (n = 157) | RNA vs. WGS Raw ρ (n = 157) |
| --- | --- | --- | --- | --- |
| **Alphapapillomavirus** (HPV ctrl) | Paired RNA+WGS + Basal | Raw **−0.431** (p = 1.7×10⁻⁸); Voom **−0.402** | Raw **−0.354** (p = 5.3×10⁻⁶); Voom **−0.348** | **+0.5052** (p = 1.5×10⁻¹¹) |
| **Fusobacterium** (oral ctrl) | Paired RNA+WGS | — | — | **+0.8153** (p = 1.3×10⁻³⁸) |
| **Lactobacillus** *(headline)* | Paired RNA+WGS + Basal | Raw **+0.5051** (p = 1.5×10⁻¹¹); Voom **+0.5571** | Raw **−0.1050** (p = 0.1908); Voom **+0.1228** (p = 0.1253) | **−0.0709** (p = 0.3777; 100%/100% prev.) |
| **Wolbachia** *(arthropod symbiont)* | Paired RNA+WGS + Basal | Raw **+0.5346** (p = 5.5×10⁻¹³); Voom **+0.5925** | Raw **−0.1260** (p = 0.1159); Voom **+0.0191** (p = 0.8124) | **−0.1583** (nominal p = 0.04767; 100%/100%) |
| **Mannheimia** *(headline)* | Paired RNA+WGS + Basal | Raw **+0.5733** (p = 4.3×10⁻¹⁵); Voom **+0.6546** | Raw **−0.0935** (p = 0.2439); Voom **+0.0850** (p = 0.2901) | **−0.0583** (p = 0.4682; 100%/100% prev.) |
| **Prosthecomicrobium / Microvirga** | Paired RNA+WGS | — | — | −0.1726 (p = 0.03063; 27% WGS) / +0.0308 (100%) |
| **Exact Raw vs. Voom-1406** | Same-feature comparison | HNSC PT RNA-Seq (n = 519): Mantel **0.7660** | k = 9 KMeans **ARI = 0.1703** | Equal 1/3 kernel weight (`integrate_and_reduce.R` L46) |

### 1. Reconstructing the Basal Composite Score & Paired WGS Check
- **Question answered:** Do the strong positive RNA-Seq bacterial gradients reported across basal HNSC clusters reproduce in matched WGS DNA from paired TCGA-HNSC primary tumors?
- **Method & pairing structure:** Using UCSC Xena TCGA-HNSC `HiSeqV2` RNA-Seq matched to 157 paired RNA-Seq + WGS primary tumors (**157/157** matching sample UUIDs, **0/157** matching aliquot UUIDs, and **0/157** matching submitting centers), we computed the paper's Basal Composite Score (Z-scored sum of 12 basal markers minus 6 mesenchymal and 5 epithelial markers) and correlated it against microbial abundances in Raw RNA-Seq, relative-abundance RNA-Seq, Voom-1406 RNA-Seq, Raw WGS DNA, and Voom-1406 WGS DNA.
- **What happened:** In RNA-Seq, *Lactobacillus*, *Wolbachia*, and *Mannheimia* correlate strongly with the Basal Score (+0.5051 to +0.5733 raw; +0.5571 to +0.6546 Voom), and normalizing by total RNA microbial reads strengthens the correlation (+0.5437 to +0.6068), arguing against simple sequencing-depth confounding. In matched WGS DNA across the 157 paired tumors, none of the three reproduces the strong positive RNA gradient: raw WGS correlations are −0.1050 (p = 0.1908), −0.1260 (p = 0.1159), and −0.0935 (p = 0.2439); Voom WGS correlations are +0.1228 (p = 0.1253), +0.0191 (p = 0.8124), and +0.0850 (p = 0.2901; minimum p = 0.1159). Positive-control `Alphapapillomavirus` (HPV) reproduces its inverse basal gradient in both RNA-Seq (−0.4314 raw / −0.4015 Voom) and WGS DNA (−0.3543 raw / −0.3479 Voom; see Figure 2). Because aliquot UUIDs and submitting centers never match across assays (0/157), assay and center differences remain unresolved; host-read misclassification is a plausible hypothesis requiring independent read-level evidence rather than a mechanism proven by paired concordance alone.

### 2. Direct Cross-Assay Concordance, TSS Variance & Voom-1406 Clustering Shift
- **Direct cross-assay concordance (distinct from basal-score gradients):** Across 760 prevalent background taxa, median direct RNA-vs-WGS log2-CPM correlation is +0.0233; across the 5 highlighted genera it is **−0.0709**, despite 100% prevalence in both assays for *Lactobacillus* (−0.0709, p = 0.3777; median 1,186 RNA / 3,160 WGS reads), *Wolbachia* (−0.1583, nominal p = 0.04767; 211 / 105), *Mannheimia* (−0.0583, p = 0.4682; 96 / 69), and *Microvirga* (+0.0308, p = 0.7018; 49 / 36). By contrast, positive controls HPV (+0.5052) and *Fusobacterium* (+0.8153) show strong direct concordance, demonstrating detectability for those taxa across assays and centers without establishing equal sensitivity for all bacteria.
- **TSS batch variance & clustering shift:** Across 519 HNSC RNA-Seq tumors (26 TSS levels), TSS explains substantial adjusted variance in *Lactobacillus* (adj R² 0.1344), *Mannheimia* (0.1341), and *Wolbachia* (0.1086). Comparing Raw vs. Voom-1406 on the exact 1,406 genera yields Euclidean Mantel ρ = **0.7660** and k = 9 KMeans ARI = **0.1703**, showing Voom-SNM materially alters cluster structure before equal-weight 1/3 fusion in `Spectrum::Spectrum` (`integrate_and_reduce.R` L46).
- **Scope boundaries:** We did not re-run the authors' R `Spectrum` multi-omics clustering end-to-end on raw methylation arrays, and established human RNA/methylation HNSC subtypes stand separately from the invalidated microbiome gradient claim.

### Figure 2 · Paired RNA-vs-WGS Basal Gradients & Direct Taxon Concordance

![Figure 2 · Paired RNA-vs-WGS Basal Gradients & Direct Taxon Concordance](./figures/fig2_layer2_basal_and_concordance.png)

*A: Voom-1406 Spearman ρ vs. Basal Composite Score across 157 paired tumors (157/157 same sample UUID; 0/157 same aliquot or submitting center); raw WGS correlations are −0.1260 to −0.0935 (minimum p = 0.1159). B: Direct RNA-vs-WGS log2-CPM concordance: positive controls Fusobacterium (+0.8153) and HPV (+0.5052) replicate strongly, whereas the 5 highlighted genera show weak/negative concordance (median ρ = −0.0709; Wolbachia −0.1583, nominal p = 0.04767).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All 135 computed metrics below are deterministically reproduced offline by `uv run --frozen python case_04/reproduce_audit.py` (`audit_metrics.json`) using unmodified Poore matrices, UCSC Xena TCGA-HNSC `HiSeqV2`, GDC UUID mapping, and `jebard/multimodal-tcga-hnsc` in `data/case_04/` (SHA-256 checksums pinned in `data_manifest.json`).

### 1. Input Artifacts & Author Repository Verification
- **Manuscript:** Bard et al., *Frontiers in Oncology* 12:892207 (2022), DOI `10.3389/fonc.2022.892207`, PMCID `PMC9326399` (unretracted).
- **Cohort:** N = 691 TCGA-HNSC primary tumor aliquots (519 RNA-Seq across 26 TSS levels; 172 WGS); n = 157 unique paired primary-tumor RNA-Seq/WGS pairs (**157/157** matching sample UUIDs, **0/157** matching aliquot UUIDs, **0/157** matching submitting centers, leaving assay and center differences unresolved), all 157 matched to UCSC Xena `HNSC_HiSeqV2.gz`.
- **Author repo (`jebard/multimodal-tcga-hnsc`):** `scripts/integrate_and_reduce.R` L46 passes equal 1/3 kernel weight via `Spectrum::Spectrum(list(hnsc_rna,hnsc_meth,hnsc_micro),method = 2,tunekernel = T)`; `output/B1_B4_DEGS.xlsx` has 7,387 rows (`KRT14` log2FC = +2.04, q = 1.72×10⁻³³; `VIM` and `SNAI2` present; `TWIST1` absent); `figs/figure7.pdf` retains leftover *Lorem ipsum* placeholder text alongside log-rank p = 0.038.

### 2. Model Specifications
- **Cross-assay & Basal correlations:** Spearman rank correlation on log2-CPM counts, relative abundances, and exact 1,406-genus `Voom-SNM-All-Putative` values across n = 157 paired tumors.
- **Clustering shift:** `StandardScaler` + `KMeans(n_clusters=9, random_state=42, n_init=10)` ARI and pairwise Euclidean Mantel ρ on the exact 1,406 overlapping genera (n = 519 RNA-Seq tumors).

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_04
uv run --frozen python case_04/reproduce_audit.py
uv run --frozen python case_04/make_figures.py
```

### Table 3.1 · Cohort & Repository Accounting

| Subset / Artifact | Unit & Count | Metric Key(s) | Role in Audit |
| --- | --- | --- | --- |
| TCGA-HNSC primary tumors | 691 aliquots (519 RNA-Seq, 172 WGS; 26 RNA TSS) | `n_hnsc_pt_total`, `n_hnsc_pt_rna`, `n_hnsc_pt_wgs` | TSS ANOVA & Raw-vs-Voom-1406 clustering |
| Matched primary-tumor RNA + WGS pairs | 157 pairs (157/157 sample UUIDs; 0/157 aliquot UUIDs; 0/157 centers) | `n_matched_rna_wgs_pairs`, `n_pairs_different_center` | Paired Basal gradient & direct taxon concordance |
| Exact Voom-1406 overlapping genera | 1,406 genera (760 prevalent background) | `voom1406_feature_count`, `background_prevalent_taxa_count` | Mantel ρ & k = 9 KMeans ARI |
| `jebard/multimodal-tcga-hnsc` checks | 7,387 DEGs; `TWIST1` absent; `figure7.pdf` Lorem ipsum | `b1_b4_deg_count`, `twist1_in_b1_b4_degs`, `fig7_has_lorem_placeholder` | Author repository audit |

### Table 3.2 · Exact Computed Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification / Notes |
| --- | --- | --- | --- |
| HPV vs. Basal (Raw RNA / Raw WGS / Voom WGS) | `alphapapillomavirus_raw_rna_vs_basal_rho` / `alphapapillomavirus_raw_wgs_vs_basal_rho` / `alphapapillomavirus_voom1406_wgs_vs_basal_rho` | −0.4314 / −0.3543 / −0.3479 | Positive control: all p ≤ 8.01 × 10⁻⁶ (n = 157) |
| Lactobacillus vs. Basal (Raw RNA / Voom RNA → Raw WGS / Voom WGS) | `lactobacillus_raw_rna_vs_basal_rho` / `lactobacillus_voom1406_rna_vs_basal_rho` → `lactobacillus_raw_wgs_vs_basal_rho` / `lactobacillus_voom1406_wgs_vs_basal_rho` | +0.5051 / +0.5571 → −0.1050 / +0.1228 | WGS raw p = 0.1908, Voom p = 0.1253 (NS) |
| Wolbachia vs. Basal (Raw RNA / Voom RNA → Raw WGS / Voom WGS) | `wolbachia_raw_rna_vs_basal_rho` / `wolbachia_voom1406_rna_vs_basal_rho` → `wolbachia_raw_wgs_vs_basal_rho` / `wolbachia_voom1406_wgs_vs_basal_rho` | +0.5346 / +0.5925 → −0.1260 / +0.0191 | WGS raw p = 0.1159, Voom p = 0.8124 (NS) |
| Mannheimia vs. Basal (Raw RNA / Voom RNA → Raw WGS / Voom WGS) | `mannheimia_raw_rna_vs_basal_rho` / `mannheimia_voom1406_rna_vs_basal_rho` → `mannheimia_raw_wgs_vs_basal_rho` / `mannheimia_voom1406_wgs_vs_basal_rho` | +0.5733 / +0.6546 → −0.0935 / +0.0850 | WGS raw p = 0.2439, Voom p = 0.2901 (NS) |
| Direct RNA-vs-WGS concordance (HPV / Fusobacterium vs. Highlighted 5) | `alphapapillomavirus_rna_wgs_rho` / `fusobacterium_rna_wgs_rho` / `highlighted5_median_rho` | +0.5052 / +0.8153 / −0.0709 | Wolbachia −0.1583 (p = 0.04767); 760 background median +0.0233 |
| Raw vs. Voom-1406 clustering & distance shift | `raw_vs_voom1406_kmeans9_ari` / `raw_vs_voom1406_mantel_rho` | 0.1703 / 0.7660 | n = 519 HNSC RNA-Seq tumors across 1,406 genera |
