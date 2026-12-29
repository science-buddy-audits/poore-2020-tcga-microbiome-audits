# Multimodal Dimension Reduction and Subtype Classification of Head and Neck Squamous Cell Tumors

**Independent Audit Brief · `CASE_04`** — **Recommendation: Retraction / Major Correction**

- **Paper:** Bard et al., Frontiers in Oncology (2022) · Unretracted
- **Published:** Frontiers in Oncology (2022)
- **DOI:** [10.3389/fonc.2022.892207](https://doi.org/10.3389/fonc.2022.892207)
- **Full Text:** [PMC9326399](https://pmc.ncbi.nlm.nih.gov/articles/PMC9326399/)
- **Audit Date:** 2026-12-29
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
| **Basal Gradient (RNA-Seq)** | `ρ = +0.51 to +0.65` | Lactobacillus, Wolbachia, Mannheimia (n=157, p < 1.5×10⁻¹¹) |
| **Same 157 Tumors (WGS DNA)** | `ρ = −0.09 to −0.13` | All 3 vanish in tumor DNA (p ≥ 0.12); HPV control replicates (−0.35) |
| **Raw vs. Voom-1406 Shift** | `ARI = 0.170` | Mantel ρ = 0.766 on same 1,406 genera (HNSC RNA-Seq, n=519, k=9) |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Frontiers in Oncology* (2022, `PMC9326399`), which integrates RNA-seq, DNA methylation, and Poore et al. (2020) TCGA-HNSC microbiome data (514 tumors, 1,406 genera from `All-Putative-Contaminants-Removed`) into 9 subtypes and highlights bacterial gradients (*Lactobacillus*, *Wolbachia*, *Mannheimia*, *Prosthecomicrobium*, *Microvirga*) across four basal clusters.
>
> - **Layer 1 (Plain English):** Direct test of the paper's **basal composite score** on real TCGA-HNSC RNA-Seq and the exact 1,406-genus Voom-SNM matrix across **157 paired RNA-Seq + WGS DNA tumors**—proving the basal microbiome gradient is an RNA-Seq-only artifact absent from matched tumor DNA.
> - **Layer 2 (Methodological Walkthrough):** Side-by-side comparison of HPV/*Fusobacterium* positive controls vs. the highlighted genera across RNA-Seq, WGS DNA, and exact Voom-1406.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_04/reproduce_audit.py` (`audit_metrics.json`) and GitHub repo checks.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

The authors combined human gene expression, DNA methylation, and Poore et al. (2020) microbiome counts to divide head-and-neck tumors into 9 subtypes, highlighting bacterial gradients (*Lactobacillus*, *Wolbachia*, *Mannheimia*) across four basal clusters. Using the exact 1,406-genus microbiome matrix, real TCGA-HNSC host RNA-Seq to reconstruct the paper's Basal Composite Score, and **157 tumors sequenced by both RNA-Seq and whole-genome DNA (WGS)**, we tested this claim directly (see Figure 1).

Testing those 157 matched tumors cleanly separates real tumor microbes from RNA-Seq-only artifacts:

1. **The headline bacterial gradients vanish in matched DNA from the exact same 157 tumors:** In RNA-Seq, all three headline genera correlate strongly with the paper's Basal Score (*Lactobacillus* +0.51 raw / +0.56 Voom, *Wolbachia* +0.54 / +0.59, *Mannheimia* +0.57 / +0.66). **In matched WGS DNA from the exact same 157 tumors, all three gradients disappear** (raw WGS −0.11, −0.13, −0.09; all non-significant). By contrast, true tumor virus **HPV** (*Alphapapillomavirus*) correlates strongly with the Basal Score in **both** RNA-Seq (−0.43) and matched WGS DNA (−0.35).
2. **Zero RNA-vs-DNA agreement despite 100% prevalence and high read counts:** Positive controls **HPV** (+0.51) and oral **Fusobacterium** (+0.82) agree strongly between RNA-Seq and WGS DNA of the same tumors. The five highlighted genera have median RNA-vs-DNA correlation −0.071—indistinguishable from noise—even though four are detected in 100% of samples on both assays with thousands of reads. Normalizing by total read depth makes the RNA-Seq gradient *stronger*, pointing to Kraken misclassifying human basal/keratin RNA transcripts as bacteria.
3. **Normalization alters subtype clustering under equal-weight fusion:** On the exact 1,406 genera (519 tumors), switching between raw counts and Voom-SNM shifts 9-cluster assignments substantially (ARI = 0.170), yet the authors' integration script gives the microbiome view equal 1/3 weight alongside RNA and methylation.
4. **Minor repository discrepancies:** `TWIST1` (described in text as rising along the basal trajectory) is absent at q ≤ 0.05 in `B1_B4_DEGS.xlsx`, and the GitHub copy of `figs/figure7.pdf` retains leftover *Lorem ipsum* placeholder text.

### Figure 1 · Plain-English Summary: Highlighted Basal Gradient Vanishes in DNA

![Figure 1 · Plain-English Summary: Highlighted Basal Gradient Vanishes in DNA](./figures/fig1_layer1_plain_english.png)

*In 157 head-and-neck tumors with both RNA and DNA sequencing, HPV replicates cleanly in both assays (−0.40 RNA, −0.35 DNA), whereas Lactobacillus, Wolbachia, and Mannheimia vanish in paired DNA (+0.02 to +0.12).*

> [!NOTE]
> **Scope of Invalidation — Multimodal Microbiome Gradient vs. Host Subtypes**
>
> The automated pipeline verdict is **Invalidated** because the paper's central novel multimodal claim—that intratumoral bacterial gradients (*Lactobacillus*, *Wolbachia*, *Mannheimia*) define biological structure across basal HNSC clusters—fails orthogonal cross-assay validation in matched WGS DNA of the exact same 157 tumors (ρ = −0.094 to −0.126, all p ≥ 0.12), while true HPV replicates cleanly in both assays (ρ = −0.431 RNA / −0.354 WGS). Established **human RNA and DNA-methylation axes** (HPV+, NSD1/H3K36, EMT+, and `KRT14` basal expression) are not refuted here.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All numbers below are computed on the exact 1,406-genus Poore Voom-SNM matrix, Poore Raw counts, and real TCGA-HNSC `HiSeqV2` RNA-Seq across n = 157 paired RNA-Seq + WGS tumors (see Figure 2).

| Genus / Check | Evidence Type | RNA-Seq vs. Basal (n=157) | Matched WGS vs. Basal (n=157) | RNA vs. WGS Raw ρ (n=157) |
| --- | --- | --- | --- | --- |
| **Alphapapillomavirus** (HPV ctrl) | Paired RNA+WGS + Basal | Raw **−0.431** (p=1.7× 10⁻⁸); Voom **−0.402** | Raw **−0.354** (p=5.3× 10⁻⁶); Voom **−0.348** | **+0.5052** (p=1.5× 10⁻¹¹) |
| **Fusobacterium** (oral ctrl) | Paired RNA+WGS | — | — | **+0.8153** (p=1.3× 10⁻³⁸) |
| **Lactobacillus** *(headline)* | Paired RNA+WGS + Basal | Raw **+0.505** (p=1.5× 10⁻¹¹); Voom **+0.557** | Raw **−0.105** (p=0.19, NS); Voom **+0.123** (p=0.13, NS) | **−0.0709** (p=0.378; 100%/100% prev.) |
| **Wolbachia** *(arthropod symbiont)* | Paired RNA+WGS + Basal | Raw **+0.535** (p=5.5× 10⁻¹³); Voom **+0.593** | Raw **−0.126** (p=0.12, NS); Voom **+0.019** (p=0.81, NS) | **−0.1583** (p=0.048; 100%/100% prev.) |
| **Mannheimia** *(headline)* | Paired RNA+WGS + Basal | Raw **+0.573** (p=4.3× 10⁻¹⁵); Voom **+0.655** | Raw **−0.094** (p=0.24, NS); Voom **+0.085** (p=0.29, NS) | **−0.0583** (p=0.468; 100%/100% prev.) |
| **Prosthecomicrobium / Microvirga** | Paired RNA+WGS | — | — | −0.1726 (27% WGS) / +0.0308 (100% prev.) |
| **Exact Raw vs. Voom-1406 (1,406)** | Same-feature comparison | HNSC PT RNA-Seq (n=519): Mantel **0.7660** | k = 9 KMeans **ARI = 0.1703** | Equal 1/3 kernel weight (`integrate_and_reduce.R` L46) |

### Figure 2 · Paired RNA-vs-WGS Basal Gradient & Direct Taxon Concordance

![Figure 2 · Paired RNA-vs-WGS Basal Gradient & Direct Taxon Concordance](./figures/fig2_layer2_basal_and_concordance.png)

*Positive controls Fusobacterium (+0.815) and HPV (+0.505) replicate strongly between paired RNA-Seq and WGS, whereas all 5 highlighted genera have median concordance ρ=−0.071.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

All cross-assay concordance, exact 1,406-genus Voom-SNM comparisons, Basal Composite Score paired RNA-vs-WGS tests, TSS ANOVA, and GitHub repository checks are reproduced offline by `uv run python case_04/reproduce_audit.py` (`audit_metrics.json`) using unmodified Poore matrices, UCSC Xena TCGA-HNSC `HiSeqV2`, GDC UUID mapping, and `jebard/multimodal-tcga-hnsc` in `data/case_04/` (SHA-256 checksums in `data_manifest.json`).

### 1. Complete-Data Independent Script (`case_04/reproduce_audit.py` → `audit_metrics.json`)
- **Cohort:** N = 691 TCGA-HNSC primary tumor aliquots (519 RNA-Seq across 26 TSS levels; 172 WGS); n = 157 unique matched same-tumor RNA-Seq/WGS pairs (157 / 157 sequenced at different submitting centers), all 157 matched to UCSC Xena `HNSC_HiSeqV2.gz` via GDC `case_uuid` → TCGA barcode.
- **Exact 1,406-Genus Raw vs. Voom-SNM (`All-Putative-Contaminants-Removed`, n = 519 RNA-Seq):** 1,406 exact overlapping genera; Standardized Euclidean Mantel ρ = 0.7660; k = 9 KMeans ARI = 0.1703.
- **Paired Basal Composite Score (Z-scored sum of 12 basal markers minus 6 mesenchymal + 5 epithelial markers, n = 157 paired tumors):**
    - `Alphapapillomavirus` (HPV control): Raw-RNA ρ = -0.4314 (p = 1.70 × 10⁻⁸), Rel-RNA -0.4253, **Raw-WGS -0.3543 (p = 5.31 × 10⁻⁶)**, Voom1406-RNA -0.4015, **Voom1406-WGS -0.3479 (p = 8.01 × 10⁻⁶)**.
    - `Lactobacillus`: Raw-RNA +0.5051 (p = 1.52 × 10⁻¹¹), Rel-RNA +0.5437 (p = 1.86 × 10⁻¹³), **Raw-WGS -0.1050 (p = 0.1908)**, Voom1406-RNA +0.5571 (p = 3.52 × 10⁻¹⁴), **Voom1406-WGS +0.1228 (p = 0.1253)**.
    - `Wolbachia`: Raw-RNA +0.5346 (p = 5.51 × 10⁻¹³), Rel-RNA +0.5675 (p = 9.25 × 10⁻¹⁵), **Raw-WGS -0.1260 (p = 0.1159)**, Voom1406-RNA +0.5925 (p = 2.97 × 10⁻¹⁶), **Voom1406-WGS +0.0191 (p = 0.8124)**.
    - `Mannheimia`: Raw-RNA +0.5733 (p = 4.29 × 10⁻¹⁵), Rel-RNA +0.6068 (p = 3.68 × 10⁻¹⁷), **Raw-WGS -0.0935 (p = 0.2439)**, Voom1406-RNA +0.6546 (p = 1.43 × 10⁻²⁰), **Voom1406-WGS +0.0850 (p = 0.2901)**.
- **Cross-Assay Concordance (n = 157, Raw log2-CPM):** Positive controls `Alphapapillomavirus` +0.5052 (p = 1.50 × 10⁻¹¹) and `Fusobacterium` +0.8153 (p = 1.30 × 10⁻³⁸); prevalent background (760 taxa) median +0.0233; highlighted 5 genera median -0.0709.

### 2. Direct Audit of `jebard/multimodal-tcga-hnsc`
- **`scripts/integrate_and_reduce.R` (L46):** `integrated_kernel <- Spectrum::Spectrum(list(hnsc_rna,hnsc_meth,hnsc_micro),method = 2,tunekernel = T)` — disclosed equal 1/3 kernel weight.
- **`output/B1_B4_DEGS.xlsx`:** 7,387 rows (q ≤ 0.05); `KRT14` confirmed (`log2(B1/B4) = +2.04`, p = 3.47 × 10⁻³⁷, q = 1.72 × 10⁻³³); `VIM` and `SNAI2` present; `TWIST1` absent.
- **`figs/figure7.pdf` (GitHub copy):** Displays log-rank p = 0.038 alongside leftover *Lorem ipsum* placeholder text.
