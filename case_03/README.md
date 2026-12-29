# Predictable Regulation of Survival by Intratumoral Microbe-Immune Crosstalk in Patients with Lung Adenocarcinoma

**Independent Audit Brief · `CASE_03`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Shi et al., Microbial Cell (2024) · Unretracted
- **Published:** Microbial Cell (2024)
- **DOI:** [10.15698/mic2024.02.813](https://doi.org/10.15698/mic2024.02.813)
- **Full Text:** [PMC10876218](https://pmc.ncbi.nlm.nih.gov/articles/PMC10876218/)
- **Audit Date:** 2026-12-29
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
| **Lachnoclostridium × M1 (n=138)** | `r = +0.307 → +0.001` | Strong in RNA-Seq (p=2.6×10⁻⁴), zero in matched WGS DNA (p=0.989) |
| **Decontamination Survival** | `4 / 9 Putative · 0 / 9 Strict` | 5 of 9 headline genera removed by Poore All-Putative & Plate-Center filters |
| **Real LUAD Cox Split (n=502)** | `C = 0.785 → 0.658` | Inflated in-sample (p=9.7×10⁻²³), real out-of-sample (5-fold CV p=1.9×10⁻⁷) |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Microbial Cell* (2024, `PMC10876218`), which builds an immune-gene Cox survival risk score in TCGA lung adenocarcinoma (LUAD, N = 478), compares intratumoral microbiota between high- and low-risk groups, and reports microbe–immune crosstalk networks using 22 CIBERSORT immune cell types and the top 50 bacterial genera.
>
> - **Layer 1 (Plain English):** Using **real** TCGA-LUAD RNA-Seq, survival, 22-cell CIBERSORT, all 6 Poore decontamination tiers, and **138 matched RNA-Seq + WGS DNA tumors**, we separate what holds up (host immune survival) from what fails validation (the RNA-Seq-only microbiome–immune correlations).
> - **Layer 2 (Methodological Walkthrough):** Exact real-data table across all 6 Poore decontamination tiers, full-cohort CIBERSORT correlations, TSS/depth controls, and paired RNA-vs-WGS DNA checks.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_03/reproduce_audit.py` (`audit_metrics.json`) across all real TCGA-LUAD inputs.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Using the complete public TCGA lung adenocarcinoma (LUAD) datasets—host RNA-Seq, overall survival, 22-cell immune fractions, all 6 Poore decontamination tiers, and **138 LUAD tumors sequenced by both RNA-Seq and WGS DNA**—we audited every major claim directly on real patient data (see Figure 1).

The complete-data audit cleanly separates the paper's **real host immune survival signal** from its **unreplicated microbiome–immune claims**:

1. **Headline microbe–immune correlations replicate in RNA-Seq—and vanish in matched DNA of the exact same tumors:** In RNA-Seq (491 patients), all five named microbe–immune pairs replicate in the reported direction—most strongly *Lachnoclostridium* (r = +0.332), *Acinetobacter* (+0.270), and *Paenibacillus* (+0.207) with M1 macrophages. **Yet in the exact same 138 tumors sequenced by whole-genome DNA (WGS)**, *Lachnoclostridium* vs. M1 drops from +0.307 to **+0.001** (literally zero), and *Acinetobacter* and *Paenibacillus* become non-significant. None of the three M1-linked genera even agree with themselves between RNA and DNA of the same tumor, and the two Treg pairs lose significance after adjusting for hospital site and sequencing depth.
2. **Five of the nine headline genera are flagged as contaminants by Poore's own filters:** While raw and unfiltered tables keep all 9 headline genera, Poore's standard **All-Putative-Contaminants-Removed** and **Plate-Center** filters remove **5 of the 9** (*Pseudomonas*, *Acinetobacter*, *Paenibacillus*, *Streptococcus*, *Escherichia*), and the strictest filter keeps 0 of 9.
3. **The host immune-gene survival score is real, but overstated in-sample:** Running the paper's immune-gene survival model on 502 LUAD patients yields an in-sample concordance of 0.785; strict 5-fold cross-validation lowers it to **0.658**, which still separates patient survival strongly (p = 1.9 × 10⁻⁷).
4. **Microbial diversity tracks hospital site rather than survival, and the network edge gap is sampling noise:** Hospital site explains 12.6% of microbial beta-diversity variance versus 0.25% for survival (non-significant), Shannon diversity does not differ between out-of-sample risk groups (p = 0.82), and the reported 161-vs-134 network edge gap falls well inside random split noise (p = 0.51).

### Figure 1 · Plain-English Summary: RNA-Seq Microbe–Immune Links Vanish in DNA

![Figure 1 · Plain-English Summary: RNA-Seq Microbe–Immune Links Vanish in DNA](./figures/fig1_layer1_plain_english.png)

*Across 138 lung tumors sequenced by both RNA and DNA, the study's flagship Lachnoclostridium–M1 macrophage link (+0.307 in RNA) drops to +0.001 in paired DNA from the exact same tumors.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> - **What holds up:** Host immune gene expression genuinely predicts TCGA-LUAD overall survival out-of-sample (5-fold CV C-index = 0.658, p = 1.85 × 10⁻⁷), and the paper's reported RNA-Seq correlations between *Lachnoclostridium*/*Acinetobacter*/*Paenibacillus* and M1 macrophages are numerically real in Poore's raw RNA-Seq counts.
> - **Why the microbiome claims are fragile:** Those M1-macrophage correlations **disappear completely in matched WGS DNA of the exact same 138 tumors** (r = +0.001 for *Lachnoclostridium*), none of the M1-linked genera replicate across RNA-Seq and WGS of the same tumors, and 5 of the 9 headline genera are flagged and removed by Poore's own `All-Putative-Contaminants-Removed` and `Plate-Center-Filtering` tiers.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All checks below use real TCGA-LUAD patient data (RNA-Seq, WGS DNA, OS survival, Thorsson 2018 CIBERSORT, and all 6 Poore decontamination tiers; see Figure 2).

| Component / Pair | Evidence Type | Full RNA-Seq (n=491) | Paired RNA vs. WGS (n=138) | Assessment |
| --- | --- | --- | --- | --- |
| **Lachnoclostridium × M1** | Real CIBERSORT + paired WGS | Raw ρ = +0.332 (FDR 5.1× 10⁻¹¹); Partial \|TSS+reads +0.358 | RNA +0.307 (p=2.6× 10⁻⁴) → **WGS +0.001 (p=0.989)**; RNA-vs-WGS +0.110 (NS) | RNA-Seq-only artifact; zero signal in tumor DNA |
| **Acinetobacter × M1** | Real CIBERSORT + paired WGS | Raw ρ = +0.270 (FDR 6.4× 10⁻⁷); Partial +0.259 | RNA +0.238 (p=0.005) → **WGS +0.119 (p=0.164)**; RNA-vs-WGS +0.031 (NS) | RNA-Seq-only; removed by All-Putative filter |
| **Paenibacillus × M1** | Real CIBERSORT + paired WGS | Raw ρ = +0.207 (FDR 0.0013); Partial +0.227 | RNA +0.130 (NS) → **WGS +0.090 (NS)**; RNA-vs-WGS -0.112 (NS) | Not replicated in WGS; removed by Likely filter |
| **Aeromonas / Vibrio × Tregs** | Real CIBERSORT + TSS control | Raw -0.148 / -0.190 (FDR 0.029 / 0.005) → Partial **FDR 0.165 / 0.055** | RNA -0.017 / -0.066 (NS); WGS -0.086 (NS) / -0.168 (p=0.049) | Lose FDR significance after TSS + depth control |
| **6-Tier Decontamination** | All 6 Poore tiers | Raw 9/9 (1,524); Full 9/9 (1,517); Likely 8/9 (1,296) | **All-Putative 4/9 (1,206)**; **Plate-Center 4/9 (1,093)**; Most-Stringent 0/9 (96) | 5/9 headline genera removed as putative contaminants |
| **Real LUAD Cox Survival** | Real TCGA-LUAD (n=502) | In-sample C = **0.7853** (p = 9.7× 10⁻²³, 124 uni-sig) | **5-fold CV OOF C = 0.6578** (p = 1.85× 10⁻⁷) | Real host immune signal, inflated in-sample |
| **TSS Beta-Diversity & Risk Diversity** | Real TCGA-LUAD (n=491) | Bray-Curtis PERMANOVA: TSS R² = 0.1259 (p=0.002) vs. OS R² = 0.0025 (p=0.258) | OOF risk Shannon 3.533 vs. 3.515 (p=0.818); 1,000 half-splits P(\|Δ E\|≥ 27)=0.508 | Strong TSS confounding; null OS & network gap |

### Figure 2 · Decontamination Attrition & Paired RNA-vs-WGS Correlation Check

![Figure 2 · Decontamination Attrition & Paired RNA-vs-WGS Correlation Check](./figures/fig2_layer2_tiers_and_paired_wgs.png)

*All 9/9 headline genera are removed under Poore's Most-Stringent filter (only 4/9 survive All-Putative), and paired RNA-Seq microbe–immune correlations fail to replicate in WGS DNA.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

All real-data CIBERSORT, paired RNA-vs-WGS, 6-tier decontamination, and TCGA-LUAD 5-fold CV Cox metrics are reproduced offline by `uv run python case_03/reproduce_audit.py` (`audit_metrics.json`) using unmodified Poore matrices, UCSC Xena TCGA-LUAD RNA-Seq/survival, GDC UUID mapping, and Thorsson et al. (2018) CIBERSORT in `data/case_03/` (SHA-256 checksums in `data_manifest.json`; see Figure 3).

### 1. Complete-Data Independent Script (`case_03/reproduce_audit.py` → `audit_metrics.json`)
- **Exact Patient-Level Cohort Joins (via GDC `case_uuid` → TCGA barcode):** n = 491 unique LUAD Primary Tumor patients with Poore RNA-Seq + CIBERSORT + OS (`OS.time > 0`); n = 138 paired same-tumor patients with both RNA-Seq and WGS DNA + CIBERSORT; n = 502 TCGA-LUAD patients (182 OS events) with `HiSeqV2` RNA-Seq + OS.
- **All 6 Poore Decontamination Tiers (9 headline genera / top-50 raw LUAD genera):**
    - `Raw` (1,524 bacterial genera): 9/9 headline, 50/50 top-50.
    - `Voom-SNM-Full` (1,517): 9/9 headline, 50/50 top-50.
    - `Likely-Contaminants-Removed` (1,296): 8/9 headline (`Paenibacillus` removed), 42/50 top-50.
    - `All-Putative-Contaminants-Removed` (1,206): 4/9 headline (`Lachnoclostridium`, `Aeromonas`, `Vibrio`, `Klebsiella` kept; `Pseudomonas`, `Acinetobacter`, `Paenibacillus`, `Streptococcus`, `Escherichia` removed), 32/50 top-50.
    - `Plate-Center-Filtering` (1,093): 4/9 headline (same 4), 35/50 top-50.
    - `Most-Stringent-Filtering` (96): 0/9 headline, 7/50 top-50.
- **Real 22-Cell CIBERSORT × Top-50 Bacteria (1,100 pairs, n = 491):** Raw 206 pairs at p < 0.05 (57 at BH-FDR < 0.05); rank-residualized controlling for 31 TSS + `log1p(total_bacterial_reads)`: 169 at p < 0.05 (23 at BH-FDR < 0.05); 1,000 random half-splits null SD = 38.52, P(|Δ E| ≥ 27) = 0.508.
- **Paired Same-Tumor RNA-Seq vs. WGS DNA (n = 138):** `Lachnoclostridium × M1`: RNA ρ = +0.3065 (p = 2.56 × 10⁻⁴) vs. WGS ρ = +0.0012 (p = 0.9891), RNA-vs-WGS ρ = +0.1103 (p = 0.1978); `Acinetobacter × M1`: RNA +0.2379 (p = 0.00495) vs. WGS +0.1192 (p = 0.1636), RNA-vs-WGS +0.0313 (p = 0.7155); `Paenibacillus × M1`: RNA +0.1297 (p = 0.1295) vs. WGS +0.0904 (p = 0.2917), RNA-vs-WGS -0.1115 (p = 0.1928).
- **Real TCGA-LUAD Cox Survival (n = 502, 297 canonical immune genes, `penalizer=0.1`):** In-sample 124 univariate p < 0.05 genes, C-index 0.7853, log-rank p = 9.727 × 10⁻²³; 5-fold CV out-of-sample C-index 0.6578, log-rank p = 1.85 × 10⁻⁷.
- **Real N = 491 Bray-Curtis PERMANOVA & Risk-Group Shannon Diversity:** TSS R² = 0.1259 (p = 0.0020) vs. OS R² = 0.0025 (p = 0.2580); OOF Cox high- vs. low-risk median Shannon 3.5332 vs. 3.5152 (Mann-Whitney p = 0.8181).
- **Matrix Precision Note:** Only `Raw` and `Voom-SNM-Full` retain all 9/9 headline genera (`Likely-Contaminants-Removed` retains *Proteobacteria* #1 and *Pseudomonas* #1 in raw subset, but drops *Paenibacillus*; `All-Putative` and `Plate-Center` drop 5/9 including *Pseudomonas*).

### Figure 3 · Hospital-Driven Beta Diversity & In-Sample vs. OOF Cox Survival

![Figure 3 · Hospital-Driven Beta Diversity & In-Sample vs. OOF Cox Survival](./figures/fig3_layer3_permanova_and_cox.png)

*Bray-Curtis beta diversity is driven by Tissue Source Site (R²=0.126, p=0.002) rather than OS (R²=0.0025, p=0.258); host immune-gene Cox drops from C=0.785 in-sample to 0.658 under 5-fold OOF CV.*
