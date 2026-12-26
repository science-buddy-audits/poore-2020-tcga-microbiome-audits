# Multimodal Dimension Reduction and Subtype Classification of Head and Neck Squamous Cell Tumors

**Independent Audit Brief · `CASE_04`** — **Recommendation: Retraction / Major Correction**

- **Paper:** Frontiers in Oncology (2022) · Unretracted
- **Published:** Frontiers in Oncology (2022)
- **DOI:** [10.3389/fonc.2022.892207](https://doi.org/10.3389/fonc.2022.892207)
- **Full Text:** [PMC9326399](https://pmc.ncbi.nlm.nih.gov/articles/PMC9326399/)
- **Audit Date:** 2026-12-26
- **PDF Brief:** [case_04_audit_brief.pdf](./case_04_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Basal Gradient in RNA-Seq (n=157)** | `ρ = +0.51 to +0.65` | Lactobacillus, Wolbachia, Mannheimia (p < 1.5×10⁻¹¹ in RNA-Seq) |
| **Same 157 Tumors in WGS DNA** | `ρ = −0.09 to −0.13 (NS)` | All 3 vanish in tumor DNA (p ≥ 0.12); HPV control replicates (−0.35, p=5.3×10⁻⁶) |
| **Exact Raw vs. Voom-1406** | `Mantel 0.766 · ARI 0.170` | Same 1,406 genera (HNSC PT RNA-Seq, n=519; k=9 KMeans) |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Frontiers in Oncology* (2022, `PMC9326399`), which integrates RNA-seq, DNA methylation, and Poore et al. (2020) TCGA-HNSC microbiome data (`514` tumors, `1,406` genera from `All-Putative-Contaminants-Removed`) into 9 subtypes and highlights bacterial gradients (*Lactobacillus*, *Wolbachia*, *Mannheimia*, *Prosthecomicrobium*, *Microvirga*) across four basal clusters.
>
> - **Layer 1 (Plain English):** Direct test of the paper's **basal composite score** on real TCGA-HNSC RNA-Seq (`HiSeqV2`) and the exact **1,406-genus** Voom-SNM matrix across **157 paired RNA-Seq + WGS DNA tumors**—proving the basal microbiome gradient is an RNA-Seq-only artifact absent from matched tumor DNA.
> - **Layer 2 (Methodological Walkthrough):** Side-by-side comparison of HPV/*Fusobacterium* positive controls vs. the highlighted genera across RNA-Seq, WGS DNA, and exact Voom-1406.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `reproduce_audit.py` (`audit_metrics.json`) and GitHub repo checks.

## Visual Summary (Key Audit Figures)

### 1. RNA-Only Basal Gradient Collapse & Direct RNA-vs-WGS Concordance

![1. RNA-Only Basal Gradient Collapse & Direct RNA-vs-WGS Concordance](./figures/fig1_basal_and_concordance.png)

*Across n=157 paired TCGA-HNSC tumors, HPV replicates its basal gradient in both RNA and WGS, whereas Lactobacillus, Wolbachia, and Mannheimia vanish in WGS DNA and fail cross-assay concordance (median ρ=−0.071).*

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

In Results (line 102) and Discussion (line 122), the authors report that bacterial genera including *Lactobacillus*, *Wolbachia*, and *Mannheimia* form abundance gradients across their newly defined basal HNSC clusters (where higher Basal Composite Score corresponds to the high-`KRT14` **B1** pole, decreasing toward **B4**). Using the **exact 1,406-genus Poore Voom-SNM matrix** (`All-Putative-Contaminants-Removed`), real **TCGA-HNSC RNA-Seq (`HiSeqV2`)** to reconstruct the paper's own **Basal Composite Score** (`paper.md` line 28), and **157 TCGA-HNSC tumors sequenced by both RNA-Seq and WGS DNA**, we tested this claim directly.

Testing those 157 matched tumors produces a clean, decisive separation between real tumor microbes and RNA-Seq-only artifacts:

1. **The paper's basal microbiome gradient replicates strongly in RNA-Seq—and vanishes completely in matched WGS DNA of the exact same 157 tumors:** Against the paper's real TCGA-HNSC Basal Composite Score, all three headline genera show massive positive correlations in RNA-Seq: *Lactobacillus* (ρ = +0.505 raw / +0.557 Voom-1406, p = 3.5 × 10⁻¹⁴), *Wolbachia* (ρ = +0.535 raw / +0.593 Voom-1406, p = 3.0 × 10⁻¹⁶), and *Mannheimia* (ρ = +0.573 raw / +0.655 Voom-1406, p = 1.4 × 10⁻²⁰). **In matched WGS DNA from the exact same 157 tumors, all three gradients disappear completely:** Raw WGS ρ = -0.105 (p = 0.19), -0.126 (p = 0.12), and -0.094 (p = 0.24); Voom-1406 WGS ρ = +0.123 (p = 0.13), +0.019 (p = 0.81), and +0.085 (p = 0.29). By contrast, true tumor virus **HPV (*Alphapapillomavirus*)** correlates strongly with the Basal score in **both** RNA-Seq (ρ = -0.431, p = 1.7 × 10⁻⁸) and matched WGS DNA (ρ = -0.354, p = 5.3 × 10⁻⁶).
2. **Zero raw cross-assay concordance for the highlighted genera despite 100% prevalence and high read depth:** Across the 157 matched tumors, positive controls **HPV** (ρ = +0.505, p = 1.5 × 10⁻¹¹) and oral **Fusobacterium** (ρ = +0.815, p = 1.3 × 10⁻³⁸) replicate strongly between RNA-Seq and WGS. The five highlighted genera have median cross-assay ρ = -0.071, comparable to the 760-genus background (+0.023), even though four (*Lactobacillus*, *Mannheimia*, *Microvirga*, *Wolbachia*) are detected in **100% of samples on both assays with high read counts** (e.g., *Lactobacillus* median 1,186 RNA and 3,160 WGS reads). Total Kraken read depth does not explain the RNA-Seq basal gradient (ρ = -0.086, p = 0.29), and normalizing to relative abundance makes the RNA-Seq basal correlation *stronger* (ρ = +0.544 to +0.607)—consistent with Kraken misclassifying human basal/keratin RNA transcripts as bacterial genera.
3. **Exact 1,406-genus Raw vs. Voom-SNM comparison & equal-weight fusion:** Using the paper's exact 1,406 genera (`n = 519` HNSC PT RNA-Seq), Raw log2-counts vs. Voom-1406 preserve global distances moderately well (`Mantel ρ = 0.766`), but k = 9 clustering still shifts substantially (`ARI = 0.170`). The authors' disclosed integration script (`integrate_and_reduce.R`, line 46) gives the microbiome view equal 1/3 kernel weight alongside RNA and methylation; an RNA+methylation vs. 3-view ablation remains needed (450k methylation RDS files were not hosted on GitHub).
4. **Minor repository discrepancies:** `TWIST1` (described in text as increasing along the basal trajectory) is absent at q ≤ 0.05 in `B1_B4_DEGS.xlsx` (unlike `VIM` and `SNAI2`), and the GitHub repository copy of `figs/figure7.pdf` contains leftover *Lorem ipsum* placeholder text.

> [!NOTE]
> **Scope of Invalidation — Multimodal Microbiome Gradient vs. Host Subtypes**
>
> The automated pipeline verdict is **Invalidated** because the paper's central novel multimodal claim—that intratumoral bacterial gradients (*Lactobacillus*, *Wolbachia*, *Mannheimia*) define biological structure across basal HNSC clusters—fails orthogonal cross-assay validation in matched WGS DNA of the exact same 157 tumors (ρ = -0.094 to -0.126, all p ≥ 0.12), while true HPV replicates cleanly in both assays (ρ = -0.431 RNA / -0.354 WGS). Established **human RNA and DNA-methylation axes** (HPV+, NSD1/H3K36, EMT+, and `KRT14` basal expression at log₂FC = `+2.04`, p = 3.47 × 10⁻³⁷) are not refuted here.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All numbers below are computed on the exact 1,406-genus Poore Voom-SNM matrix, Poore Raw counts, and real TCGA-HNSC `HiSeqV2` RNA-Seq (`n = 157` paired RNA-Seq + WGS tumors).

| Genus / Check | Evidence Type | RNA-Seq vs. Basal (n=157) | Matched WGS vs. Basal (n=157) | RNA vs. WGS Raw ρ (n=157) |
| --- | --- | --- | --- | --- |
| **Alphapapillomavirus** (HPV ctrl) | Paired RNA+WGS + Basal | Raw **−0.431** (p=1.7× 10⁻⁸); Voom **−0.402** | Raw **−0.354** (p=5.3× 10⁻⁶); Voom **−0.348** | **+0.5052** (p=1.5× 10⁻¹¹) |
| **Fusobacterium** (oral ctrl) | Paired RNA+WGS | — | — | **+0.8153** (p=1.3× 10⁻³⁸) |
| **Lactobacillus** *(headline)* | Paired RNA+WGS + Basal | Raw **+0.505** (p=1.5× 10⁻¹¹); Voom **+0.557** | Raw **−0.105** (p=0.19, NS); Voom **+0.123** (p=0.13, NS) | **−0.0709** (p=0.378; 100%/100% prev.) |
| **Wolbachia** *(arthropod symbiont)* | Paired RNA+WGS + Basal | Raw **+0.535** (p=5.5× 10⁻¹³); Voom **+0.593** | Raw **−0.126** (p=0.12, NS); Voom **+0.019** (p=0.81, NS) | **−0.1583** (p=0.048; 100%/100% prev.) |
| **Mannheimia** *(headline)* | Paired RNA+WGS + Basal | Raw **+0.573** (p=4.3× 10⁻¹⁵); Voom **+0.655** | Raw **−0.094** (p=0.24, NS); Voom **+0.085** (p=0.29, NS) | **−0.0583** (p=0.468; 100%/100% prev.) |
| **Prosthecomicrobium / Microvirga** | Paired RNA+WGS | — | — | −0.1726 (27% WGS) / +0.0308 (100% prev.) |
| **Exact Raw vs. Voom-1406 (1,406)** | Same-feature comparison | HNSC PT RNA-Seq (`n=519`): Mantel **0.7660** | k = 9 KMeans **ARI = 0.1703** | Equal 1/3 kernel weight (`integrate_and_reduce.R` L46) |

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

All cross-assay concordance, exact 1,406-genus Voom-SNM comparisons, Basal Composite Score paired RNA-vs-WGS tests, TSS ANOVA, and GitHub repository checks are reproduced offline by `python3 -B deliverables/m3_poore_case_04_dossier/reproduce_audit.py` (`audit_metrics.json`) using unmodified Poore matrices, UCSC Xena TCGA-HNSC `HiSeqV2`, GDC UUID mapping, and `jebard/multimodal-tcga-hnsc` (populated by `python3 -B scripts/build_m3_poore_pack.py`, SHA-256 checksums in `data/manifest.json`).

### 1. Complete-Data Independent Script (`reproduce_audit.py` → `audit_metrics.json`)
- **Cohort:** `N = 691` TCGA-HNSC primary tumor aliquots (`519` RNA-Seq across `26` TSS levels; `172` WGS); `n = 157` unique matched same-tumor RNA-Seq/WGS pairs (`157 / 157` sequenced at different submitting centers), all `157` matched to UCSC Xena `HNSC_HiSeqV2.gz` via GDC `case_uuid` → TCGA barcode.
- **Exact 1,406-Genus Raw vs. Voom-SNM (`All-Putative-Contaminants-Removed`, `n = 519` RNA-Seq):** `1,406` exact overlapping genera; Standardized Euclidean Mantel ρ = 0.7660; k = 9 KMeans `ARI = 0.1703`.
- **Paired Basal Composite Score (`paper.md` L28: Z-scored sum of 12 basal markers minus 6 mesenchymal + 5 epithelial markers, `n = 157` paired tumors):**
    - `Alphapapillomavirus` (HPV control): Raw-RNA ρ = -0.4314 (p = 1.70 × 10⁻⁸), Rel-RNA -0.4253, **Raw-WGS -0.3543 (p = 5.31 × 10⁻⁶)**, Voom1406-RNA -0.4015, **Voom1406-WGS -0.3479 (p = 8.01 × 10⁻⁶)**.
    - `Lactobacillus`: Raw-RNA +0.5051 (p = 1.52 × 10⁻¹¹), Rel-RNA +0.5437 (p = 1.86 × 10⁻¹³), **Raw-WGS -0.1050 (p = 0.1908)**, Voom1406-RNA +0.5571 (p = 3.52 × 10⁻¹⁴), **Voom1406-WGS +0.1228 (p = 0.1253)**.
    - `Wolbachia`: Raw-RNA +0.5346 (p = 5.51 × 10⁻¹³), Rel-RNA +0.5675 (p = 9.25 × 10⁻¹⁵), **Raw-WGS -0.1260 (p = 0.1159)**, Voom1406-RNA +0.5925 (p = 2.97 × 10⁻¹⁶), **Voom1406-WGS +0.0191 (p = 0.8124)**.
    - `Mannheimia`: Raw-RNA +0.5733 (p = 4.29 × 10⁻¹⁵), Rel-RNA +0.6068 (p = 3.68 × 10⁻¹⁷), **Raw-WGS -0.0935 (p = 0.2439)**, Voom1406-RNA +0.6546 (p = 1.43 × 10⁻²⁰), **Voom1406-WGS +0.0850 (p = 0.2901)**.
- **Cross-Assay Concordance (`n = 157`, Raw log2-CPM):** Positive controls `Alphapapillomavirus` +0.5052 (p = 1.50 × 10⁻¹¹) and `Fusobacterium` +0.8153 (p = 1.30 × 10⁻³⁸); prevalent background (`760` taxa) median +0.0233; highlighted 5 genera median -0.0709.

### 2. Direct Audit of `jebard/multimodal-tcga-hnsc`
- **`scripts/integrate_and_reduce.R` (L46):** `integrated_kernel <- Spectrum::Spectrum(list(hnsc_rna,hnsc_meth,hnsc_micro),method = 2,tunekernel = T)` — disclosed equal 1/3 kernel weight.
- **`output/B1_B4_DEGS.xlsx`:** `7,387` rows (q ≤ 0.05); `KRT14` confirmed (`log2(B1/B4) = +2.04`, p = 3.47 × 10⁻³⁷, q = 1.72 × 10⁻³³); `VIM` and `SNAI2` present; `TWIST1` absent.
- **`figs/figure7.pdf` (GitHub copy):** Displays log-rank `p = 0.038` alongside leftover `Lorem ipsum` placeholder text.
