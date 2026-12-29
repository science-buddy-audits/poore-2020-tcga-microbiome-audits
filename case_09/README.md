# Microbial and Molecular Differences According to the Location of Head and Neck Cancers

**Independent Audit Brief · `CASE_09`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Kim et al., Cancer Cell International (2022) · Unretracted
- **Published:** Cancer Cell International (2022)
- **DOI:** [10.1186/s12935-022-02554-6](https://doi.org/10.1186/s12935-022-02554-6)
- **Full Text:** [PMC8962034](https://pmc.ncbi.nlm.nih.gov/articles/PMC8962034/)
- **Audit Date:** 2026-12-29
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
| **Oral Genera & Host Genes** | `4/4 & 12/12 Hold` | Clustered CLR+HCT: RNA max p=8.2×10⁻⁴, WGS max p=0.014; OralPos r=+0.290 |
| **Non-Oral Confounders** | `HPV 66% · Ctr 43%` | WGS Clostridium null (p=0.156); Pseudoalteromonas TSS+HCT p=0.838 |
| **RNA/WGS Patient Overlap** | `157 / 157 (100%)` | All WGS patients are in RNA-Seq; Table 3 pastes DAVID % as P-values |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Kim et al.* (*Cancer Cell International*, 2022, `PMC8962034`), which uses Poore et al. (2020) TCGA-HNSC raw Kraken counts (N = 691: 519 RNA-Seq, 172 WGS) and TCGA RNA-Seq to compare oral vs. non-oral head and neck squamous cell carcinomas.
>
> - **Layer 1 (Plain English):** Separates **genuine oral-cavity biology that survives full adjustment** (*Fusobacterium*, *Leptotrichia*, *Selenomonas*, *Treponema* + 12/12 oral host genes) from **five verified fragilities** (100% RNA/WGS patient overlap, HPV-confounded *Clostridium*, center-confounded marine *Pseudoalteromonas*, and Table 1/Table 3 reporting errors).
> - **Layer 2 (Methodological Walkthrough):** Side-by-side patient-clustered `CLR+HCT` / `log1p(TSS)+HCT` / `Voom+HCT` models for all 6 headline genera across RNA-Seq and WGS, artifact diagnostics, and complete symmetric Table 3 gene sets (12/12, 56/56, 97/97).
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_09/reproduce_audit.py` (`audit_metrics.json`) on unmodified Poore Kraken matrices and UCSC Xena TCGA-HNSC.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

We reconstructed the exact 691-sample TCGA head-and-neck cancer cohort (519 RNA-Seq: 314 Oral, 205 Non-oral; 172 WGS DNA: 115 Oral, 57 Non-oral) and tested both oral-enriched and non-oral-enriched microbial and host-gene claims after adjusting for HPV virus load, sequencing center, and hospital site (see Figure 1).

This study illustrates why careful auditing separates genuine anatomical microbiome biology from Poore-pipeline artifacts:

1. **What genuinely holds (oral-cavity microbes & 12 oral host genes):** All four oral-enriched genera (*Fusobacterium*, *Leptotrichia*, *Selenomonas*, *Treponema*) survive full adjustment for HPV, sequencing center, and hospital site in **both** RNA-Seq (all p ≤ 0.0008) and WGS DNA (all p ≤ 0.014; deduplicated p ≤ 0.037). Likewise, all 12 of 12 Table 3 oral-positive host genes hold under full adjustment.
2. **Non-oral *Clostridium* is driven by HPV and vanishes in WGS DNA:** In WGS DNA, *Clostridium* counts tightly track HPV virus reads (r = +0.775), and across pan-TCGA HPV-positive tumors, HPV explains **66.0%** of *Clostridium* variance. Once adjusted for HPV, center, and hospital site, *Clostridium* disappears in WGS (p = 0.16–0.73).
3. **Non-oral marine *Pseudoalteromonas* is a sequencing-center contaminant:** Sequencing center explains **42.6%** of *Pseudoalteromonas* variance in WGS DNA. Across 14 duplicate WGS pairs of the **exact same tumors** sequenced at different centers, *Pseudoalteromonas* jumps 2.18× (up to 25.7×, p = 0.0012). Relative abundance after adjustment is completely null (p = 0.84), and non-oral host gene sets collapse (from 55/56 down to 3/56, and 95/97 down to 3/97).
4. **WGS is not an independent validation cohort (100% overlap) & verified table errors:** Every single unique WGS patient (157/157, 100%) is already in the RNA-Seq cohort. Furthermore, Table 1 Pathologic Stage becomes non-significant once missing (`NA`) rows are excluded (RNA p = 0.14, WGS p = 0.31), WGS Gender misprints 6 non-oral females as 0, and all 7 non-oral pathway "P-values" in Table 3 are actually DAVID percentage values pasted into the P-value column.

### Figure 1 · Plain-English Summary: Oral Signals Hold; Non-Oral Pathways Collapse

![Figure 1 · Plain-English Summary: Oral Signals Hold; Non-Oral Pathways Collapse](./figures/fig1_layer1_plain_english.png)

*All 12 oral-tumor host gene correlations survive HPV and lab-center adjustment (100%), while 95%–97% of highlighted non-oral pathway genes disappear once HPV and lab batch are controlled.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> The automated pipeline verdict is **Fragile** because the core oral-cavity enrichment (*Fusobacterium*, *Leptotrichia*, *Selenomonas*, *Treponema* and 12/12 oral host genes) survives full patient-clustered HPV + Center + TSS adjustment across RNA-Seq and WGS (p ≤ 0.0136; N = 157 dedup ≤ 0.0368). However, the non-oral claims (*Clostridium* HPV R² = 0.660; *Pseudoalteromonas* center R² = 0.426, `log1p(TSS)+HCT` p = 0.838), independent WGS validation (157/157 overlap), and Table 1/Table 3 statistics are compromised.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are computed directly by `case_09/reproduce_audit.py` (`audit_metrics.json`) on N = 691 primary TCGA-HNSC samples using patient-clustered SEs (`cov_type="cluster"`; see Figure 2).

| Genus / Check | Role | RNA-Seq CLR+HCT (N=519) | WGS CLR+HCT (N=172) | Assessment |
| --- | --- | --- | --- | --- |
| **Fusobacterium** | Oral-enriched | **β = +0.700** (p = 1.2×10⁻⁵) | **β = +1.831** (p = 1.9×10⁻³; dedup 0.0086) | Robust after full adj. |
| **Leptotrichia** | Oral-enriched | **β = +0.478** (p = 9.1×10⁻⁶) | **β = +1.072** (p = 3.5×10⁻⁴; dedup 0.0035) | Robust after full adj. |
| **Selenomonas / Treponema** | Oral-enriched | **+0.396 / +0.402** (p ≤ 8.2×10⁻⁴) | **+0.829 / +1.110** (p ≤ 0.0136; dedup ≤0.0368) | Robust after full adj. |
| **Clostridium** | Non-oral-enriched | β = −0.251 (p = 2.1×10⁻⁴; HPV≤5 p=0.20) | **β = −0.091 (p = 0.156, NS)**; TSS p=0.725 | HPV artifact (WGS r=+0.775) |
| **Pseudoalteromonas** | Non-oral-enriched | β = −0.118 (p = 0.006; TSS p=0.097) | CLR+HCT −0.107 (p=0.0116); **TSS+HCT +0.017 (0.838)** | Center R²=0.426; CLR closure |
| **Table 3 Host Pathways** | Oral (12) vs. NonOral (56/97) | OralPos adj: **12/12** (`CLR` & `Voom`) | NonOralPos **3/56**; NonOralNeg **3/97 CLR / 10/97 Voom** | Oral holds; non-oral collapses |
| **Overlap & Tables 1/3** | Validation & reporting | **157 / 157 (100%)** WGS in RNA-Seq | Stage excl-NA 0.136/0.306; DAVID % err 4.7×10⁻⁹ | Non-independent + table bugs |

### Figure 2 · Adjusted Oral vs. Non-Oral Microbial Effects & Pathway FDR Collapse

![Figure 2 · Adjusted Oral vs. Non-Oral Microbial Effects & Pathway FDR Collapse](./figures/fig2_layer2_oral_vs_nonoral_collapse.png)

*Four oral anaerobes replicate across RNA-Seq and deduplicated WGS after CLR+HPV+center adjustment, while Clostridium (HPV r=0.775) and Pseudoalteromonas (center R²=0.426) collapse alongside non-oral host pathways.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline (byte-identical `audit_metrics.json`, zero stderr warnings) by `uv run python case_09/reproduce_audit.py` on Poore Kraken matrices and UCSC Xena TCGA-HNSC in `data/case_09/` (SHA-256 checksums in `data_manifest.json`).

### 1. Cohort, Overlap & Table 1 / Table 3 Audits (`audit_metrics.json`)
- **Cohort:** N = 691 primary TCGA-HNSC samples: 519 RNA-Seq (314 Oral, 205 Non-oral) and 172 WGS (115 Oral, 57 Non-oral; 157 unique WGS patients, 15 duplicate aliquots; 157/157 = 100.0% WGS patients in RNA-Seq).
- **Table 1 & 3:** WGS Non-oral Female count = 6 (χ² p = 9.704e-04); misprinting as 0 (`[[41, 0], [74, 51]]`) gives p = 2.372e-06. Cleaning `"[Discrepancy]"` → `NaN`, Pathologic Stage Pearson χ² excl. vs. incl. `NA`: RNA p = 0.135677 vs. 6.171e-07 (paper reported 4.998e-4 MC χ²); WGS p = 0.306374 vs. 2.931e-05 (paper 2.733e-5). Table 3 DAVID `%` error: `max_abs_err = 4.744e-09`.

### 2. Patient-Clustered Adjusted Models (`cov_type="cluster"`) & Artifact Diagnostics
- **Oral genera (RNA / WGS `CLR+HCT`; N=157 dedup WGS):** *Fusobacterium* +0.6998 (1.23e-05) / +1.8313 (1.89e-03; dedup 8.58e-03); *Leptotrichia* +0.4776 (9.08e-06) / +1.0721 (3.52e-04; dedup 3.55e-03); *Selenomonas* +0.3961 (1.05e-04) / +0.8288 (0.0136; dedup 0.0205); *Treponema* +0.4019 (8.21e-04) / +1.1100 (4.26e-03; dedup 0.0368).
- **Non-oral genera (WGS):** *Clostridium* `CLR+HC` p = 0.299, `CLR+HCT` p = 0.156 (dedup 0.242), `log1p(TSS)+HCT` p = 0.725, `Voom+HCT` p = 0.515, HPV ≤ 5 p = 0.542; *Clostridium*–HPV Spearman r = +0.7752 (9.49e-36 WGS), +0.4638 (4.84e-29 RNA); pan-TCGA WGS (HPV ≥ 100, N = 119) R² = 0.6599 (3.56e-29). *Pseudoalteromonas* `CLR+HCT` β = −0.1074 (p = 0.0116, dedup 0.0220, compositional closure), `log1p(TSS)+HCT` β = +0.0173 (p = 0.838), `CLR+HC` p = 0.251, `Voom+HCT` p = 0.234, HPV ≤ 5 p = 0.576, Center R² = 0.4264 (2.57e-19); 14 cross-center duplicate WGS pairs: Baylor/Broad median 21,814 vs. Harvard/MDA 11,873 CPM (2.18× median, 25.7× max, Wilcoxon p = 0.00122).
- **External Matched Tumor-vs-Normal check (not a paper claim):** RNA (43 pairs) Voom min p = 0.247, TSS min p = 0.341. WGS (24 pairs) *Treponema* Voom 0.00124 / TSS 0.00590, *Clostridium* Voom 0.00481 / TSS 0.790, *Pseudoalteromonas* Voom 0.00065 / TSS 0.277.

### 3. Complete Symmetric Host mRNA–Microbe Correlations (`HNSC_HiSeqV2.gz`; audit-level BH-FDR q < 0.05 vs. paper nominal P < 0.05)
- **OralPos (12/12):** Raw 12/12 (r = +0.2857); `CLR_adj` **12/12** (+0.2896, 4.63e-15); `Voom_adj` **12/12** (+0.2831, 1.01e-15).
- **NonOralPos (56/56 with hg19 aliases):** Raw 55/56 (+0.3171); `CLR_adj` **3/56** (+0.1263); `Voom_adj` **3/56** (+0.1117).
- **NonOralNeg (97/97 across all pathways):** Raw 95/97 (−0.3343); `CLR_adj` **3/97** (−0.1470); `Voom_adj` **10/97** (−0.1694).
