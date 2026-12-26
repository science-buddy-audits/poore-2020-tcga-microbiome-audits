# Predictable Regulation of Survival by Intratumoral Microbe-Immune Crosstalk in Patients with Lung Adenocarcinoma

**Independent Audit Brief · `CASE_03`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Microbial Cell (2024) · Unretracted
- **Published:** Microbial Cell (2024)
- **DOI:** [10.15698/mic2024.02.813](https://doi.org/10.15698/mic2024.02.813)
- **Full Text:** [PMC10876218](https://pmc.ncbi.nlm.nih.gov/articles/PMC10876218/)
- **Audit Date:** 2026-12-26
- **PDF Brief:** [case_03_audit_brief.pdf](./case_03_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Lachnoclostridium × M1 (n=138)** | `r = +0.307 → +0.001` | Strong in RNA-Seq (p=2.6×10⁻⁴), literally zero in matched WGS DNA (p=0.989) |
| **Decontamination Survival** | `4/9 (Putative) · 0/9 (Stringent)` | 5 of 9 headline genera removed by Poore All-Putative & Plate-Center filters |
| **Real LUAD Cox Split (n=502)** | `C = 0.785 → 0.658` | Inflated in-sample (p=9.7×10⁻²³), real out-of-sample (5-fold CV p=1.9×10⁻⁷) |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Microbial Cell* (2024, `PMC10876218`), which builds an immune-gene Cox survival risk score in TCGA lung adenocarcinoma (LUAD, N = 478), compares intratumoral microbiota between high- and low-risk groups, and reports microbe–immune crosstalk networks using 22 CIBERSORT immune cell types and the top 50 bacterial genera.
>
> - **Layer 1 (Plain English):** Using **real** TCGA-LUAD RNA-Seq, survival, 22-cell CIBERSORT, all 6 Poore decontamination tiers, and **138 matched RNA-Seq + WGS DNA tumors**, we separate what is real (host immune survival) from what fails validation (the RNA-Seq-only microbiome–immune correlations).
> - **Layer 2 (Methodological Walkthrough):** Exact real-data table across all 6 Poore decontamination tiers, full-cohort CIBERSORT correlations, TSS/depth controls, and paired RNA-vs-WGS DNA checks.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `reproduce_audit.py` (`audit_metrics.json`) and `verify_finding.py`.

## Visual Summary (Key Audit Figures)

### 1. Decontamination Attrition & Paired RNA-vs-WGS Collapse

![1. Decontamination Attrition & Paired RNA-vs-WGS Collapse](./figures/fig1_tiers_and_paired_wgs.png)

*All 9/9 headline genera are removed under Most-Stringent filtering, and flagship RNA-Seq microbe–immune correlations (Lachnoclostridium × M1: +0.307) vanish in paired WGS DNA (+0.001, n=138).*

### 2. Batch-Driven Beta Diversity & In-Sample vs. Out-of-Fold Cox Survival

![2. Batch-Driven Beta Diversity & In-Sample vs. Out-of-Fold Cox Survival](./figures/fig2_permanova_and_cox.png)

*Bray-Curtis beta diversity is driven by Tissue Source Site (R²=0.126, p=0.002) rather than OS (R²=0.0025, p=0.258); host immune-gene Cox drops from C=0.785 in-sample to 0.658 OOF.*

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Using the complete public TCGA-LUAD datasets—host RNA-Seq (`HiSeqV2`), overall survival (`UCSC Xena`), Thorsson et al. (2018) 22-cell CIBERSORT immune fractions, all 6 Poore et al. (2020) Kraken decontamination tiers, and **138 LUAD tumors sequenced by both RNA-Seq and WGS DNA**—we audited every major claim directly on real patient data (zero synthetic immune simulations).

The complete-data audit cleanly separates the paper's **host immune findings** from its **microbiome–immune crosstalk claims**:

1. **The paper's headline microbe–immune correlations replicate in RNA-Seq—and vanish in matched WGS DNA of the exact same tumors:** On real TCGA-LUAD CIBERSORT data (N = 491), all five named microbe–immune pairs replicate in the reported direction at BH-FDR < 0.05 in RNA-Seq—most strongly *Lachnoclostridium* (ρ = +0.332, FDR = 5.1 × 10⁻¹¹), *Acinetobacter* (ρ = +0.270, FDR = 6.4 × 10⁻⁷), and *Paenibacillus* (ρ = +0.207, FDR = 1.3 × 10⁻³) with M1 macrophages (and they survive controlling for 31 hospital sites and total bacterial reads). **However, in the 138 exact same LUAD tumors with matched WGS DNA**, *Lachnoclostridium* vs. M1 drops from RNA-Seq ρ = +0.307 (p = 2.6 × 10⁻⁴) to **WGS ρ = +0.001 (p = 0.989)**, *Acinetobacter* drops to ρ = +0.119 (p = 0.164), and *Paenibacillus* drops to ρ = +0.090 (p = 0.292). None of the three M1-linked genera even agree with themselves between RNA-Seq and WGS DNA of the same tumors (ρ = -0.11 to +0.11, all p > 0.19). The two Treg pairs (*Aeromonas*, *Vibrio*) lose FDR significance after controlling for hospital site and bacterial read depth (FDR = 0.165, 0.055).
2. **Five of the nine headline genera are removed by Poore's own standard decontamination filters:** Checking all 6 Poore decontamination tiers shows that while Raw (`1,524` genera) and Voom-SNM-Full (`1,517`) retain all `9 / 9` headline genera, **All-Putative-Contaminants-Removed (`1,206` genera, retaining 79% of taxa)** and **Plate-Center-Filtering (`1,093` genera)** both remove **5 of the 9 headline genera** (*Pseudomonas*, *Acinetobacter*, *Paenibacillus*, *Streptococcus*, *Escherichia*). Most-Stringent (`96` genera) retains `0 / 9`.
3. **The host immune-gene survival signal is real, but substantially inflated in-sample:** Running the paper's univariate-then-multivariate Cox workflow on real TCGA-LUAD RNA-Seq and overall survival (N = 502, `182` deaths, `297` canonical immune genes) yields an **in-sample** C-index of **0.785** (log-rank p = 9.7 × 10⁻²³). Strict **5-fold cross-validation** (screening and fitting inside training folds) lowers C-index to **0.658**, which **still separates survival significantly** (p = 1.85 × 10⁻⁷). Thus the host immune survival signal is real, while the in-sample p < 0.001 overstates out-of-sample discrimination.
4. **Microbial diversity and network edge counts show strong hospital-site confounding and sampling noise:** Across the matched `N = 491` cohort, Bray-Curtis PERMANOVA shows large hospital-site confounding (R² = 0.1259, p = 0.002) versus no significant separation by overall survival (R² = 0.0025, p = 0.258), and Shannon diversity does not differ between out-of-fold high- vs. low-risk groups (median `3.533` vs. `3.515`, Mann-Whitney p = 0.818). In 1,000 random half-splits of the real 50×22 Spearman matrix (p < 0.05), the paper's 161-vs-134 edge gap (Δ = 27) falls inside sampling noise (null SD = `38.52`, P(|Δ| ≥ 27) = 0.508).

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> - **What holds up:** Host immune gene expression genuinely predicts TCGA-LUAD overall survival out-of-sample (5-fold CV C-index = `0.658`, p = 1.85 × 10⁻⁷), and the paper's reported RNA-Seq correlations between *Lachnoclostridium*/*Acinetobacter*/*Paenibacillus* and M1 macrophages are numerically real in Poore's raw RNA-Seq counts.
> - **Why the microbiome claims are fragile:** Those M1-macrophage correlations **disappear completely in matched WGS DNA of the exact same 138 tumors** (ρ = +0.001 for *Lachnoclostridium*), none of the M1-linked genera replicate across RNA-Seq and WGS of the same tumors, and 5 of the 9 headline genera are flagged and removed by Poore's own `All-Putative-Contaminants-Removed` and `Plate-Center-Filtering` tiers.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All checks below use real TCGA-LUAD patient data (RNA-Seq, WGS DNA, OS survival, Thorsson 2018 CIBERSORT, and all 6 Poore decontamination tiers).

| Component / Pair | Evidence Type | Full RNA-Seq (n=491) | Paired RNA vs. WGS (n=138) | Assessment |
| --- | --- | --- | --- | --- |
| **Lachnoclostridium × M1** | Real CIBERSORT + paired WGS | Raw ρ = +0.332 (FDR 5.1× 10⁻¹¹); Partial \|TSS+reads +0.358 | RNA +0.307 (p=2.6× 10⁻⁴) → **WGS +0.001 (p=0.989)**; RNA-vs-WGS +0.110 (NS) | RNA-Seq-only artifact; zero signal in tumor DNA |
| **Acinetobacter × M1** | Real CIBERSORT + paired WGS | Raw ρ = +0.270 (FDR 6.4× 10⁻⁷); Partial +0.259 | RNA +0.238 (p=0.005) → **WGS +0.119 (p=0.164)**; RNA-vs-WGS +0.031 (NS) | RNA-Seq-only; removed by All-Putative filter |
| **Paenibacillus × M1** | Real CIBERSORT + paired WGS | Raw ρ = +0.207 (FDR 0.0013); Partial +0.227 | RNA +0.130 (NS) → **WGS +0.090 (NS)**; RNA-vs-WGS -0.112 (NS) | Not replicated in WGS; removed by Likely filter |
| **Aeromonas / Vibrio × Tregs** | Real CIBERSORT + TSS control | Raw -0.148 / -0.190 (FDR 0.029 / 0.005) → Partial **FDR 0.165 / 0.055** | RNA -0.017 / -0.066 (NS); WGS -0.086 (NS) / -0.168 (p=0.049) | Lose FDR significance after TSS + depth control |
| **6-Tier Decontamination** | All 6 Poore tiers | Raw `9/9` (`1,524`); Full `9/9` (`1,517`); Likely `8/9` (`1,296`) | **All-Putative `4/9` (`1,206`)**; **Plate-Center `4/9` (`1,093`)**; Most-Stringent `0/9` (`96`) | 5/9 headline genera removed as putative contaminants |
| **Real LUAD Cox Survival** | Real TCGA-LUAD (n=502) | In-sample C = **0.7853** (p = 9.7× 10⁻²³, `124` uni-sig) | **5-fold CV OOF C = 0.6578** (p = 1.85× 10⁻⁷) | Real host immune signal, inflated in-sample |
| **TSS Beta-Diversity & Risk Diversity** | Real TCGA-LUAD (n=491) | Bray-Curtis PERMANOVA: TSS R² = 0.1259 (p=0.002) vs. OS R² = 0.0025 (p=0.258) | OOF risk Shannon `3.533` vs. `3.515` (p=0.818); 1,000 half-splits P(\|Δ E\|≥ 27)=0.508 | Strong TSS confounding; null OS & network gap |

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

All real-data CIBERSORT, paired RNA-vs-WGS, 6-tier decontamination, and TCGA-LUAD 5-fold CV Cox metrics are reproduced offline by `python3 -B deliverables/m3_poore_case_03_dossier/reproduce_audit.py` (`audit_metrics.json`) using unmodified Poore matrices, UCSC Xena TCGA-LUAD RNA-Seq/survival, GDC UUID mapping, and Thorsson et al. (2018) CIBERSORT (populated by `python3 -B scripts/build_m3_poore_pack.py`, SHA-256 checksums in `data/manifest.json`).

### 1. Complete-Data Independent Script (`reproduce_audit.py` → `audit_metrics.json`)
- **Exact Patient-Level Cohort Joins (via GDC `case_uuid` → TCGA barcode):** `n = 491` unique LUAD Primary Tumor patients with Poore RNA-Seq + CIBERSORT + OS (`OS.time > 0`); `n = 138` paired same-tumor patients with both RNA-Seq and WGS DNA + CIBERSORT; `n = 502` TCGA-LUAD patients (`182` OS events) with `HiSeqV2` RNA-Seq + OS.
- **All 6 Poore Decontamination Tiers (`9` headline genera / `top-50` raw LUAD genera):**
    - `Raw` (`1,524` bacterial genera): `9/9` headline, `50/50` top-50.
    - `Voom-SNM-Full` (`1,517`): `9/9` headline, `50/50` top-50.
    - `Likely-Contaminants-Removed` (`1,296`): `8/9` headline (`Paenibacillus` removed), `42/50` top-50.
    - `All-Putative-Contaminants-Removed` (`1,206`): `4/9` headline (`Lachnoclostridium`, `Aeromonas`, `Vibrio`, `Klebsiella` kept; `Pseudomonas`, `Acinetobacter`, `Paenibacillus`, `Streptococcus`, `Escherichia` removed), `32/50` top-50.
    - `Plate-Center-Filtering` (`1,093`): `4/9` headline (same 4), `35/50` top-50.
    - `Most-Stringent-Filtering` (`96`): `0/9` headline, `7/50` top-50.
- **Real 22-Cell CIBERSORT × Top-50 Bacteria (`1,100` pairs, `n = 491`):** Raw `206` pairs at p < 0.05 (`57` at BH-FDR < 0.05); rank-residualized controlling for 31 TSS + `log1p(total_bacterial_reads)`: `169` at p < 0.05 (`23` at BH-FDR < 0.05); 1,000 random half-splits null SD = `38.52`, P(|Δ E| ≥ 27) = 0.508.
- **Paired Same-Tumor RNA-Seq vs. WGS DNA (`n = 138`):** `Lachnoclostridium × M1`: RNA ρ = +0.3065 (p = 2.56 × 10⁻⁴) vs. WGS ρ = +0.0012 (p = 0.9891), RNA-vs-WGS ρ = +0.1103 (p = 0.1978); `Acinetobacter × M1`: RNA +0.2379 (p = 0.00495) vs. WGS +0.1192 (p = 0.1636), RNA-vs-WGS +0.0313 (p = 0.7155); `Paenibacillus × M1`: RNA +0.1297 (p = 0.1295) vs. WGS +0.0904 (p = 0.2917), RNA-vs-WGS -0.1115 (p = 0.1928).
- **Real TCGA-LUAD Cox Survival (`n = 502`, `297` canonical immune genes, `penalizer=0.1`):** In-sample `124` univariate p < 0.05 genes, C-index `0.7853`, log-rank p = 9.727 × 10⁻²³; 5-fold CV out-of-sample C-index `0.6578`, log-rank p = 1.85 × 10⁻⁷.
- **Real `N = 491` Bray-Curtis PERMANOVA & Risk-Group Shannon Diversity:** TSS R² = 0.1259 (p = 0.0020) vs. OS R² = 0.0025 (p = 0.2580); OOF Cox high- vs. low-risk median Shannon `3.5332` vs. `3.5152` (Mann-Whitney p = 0.8181).
- **Matrix Precision Note:** Only `Raw` and `Voom-SNM-Full` retain all `9/9` headline genera (`Likely-Contaminants-Removed` retains *Proteobacteria* #1 and *Pseudomonas* #1 in raw subset, but drops *Paenibacillus*; `All-Putative` and `Plate-Center` drop `5/9` including *Pseudomonas*).
