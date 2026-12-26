# The Microbiome Types of Colorectal Tissue Are Potentially Associated with the Prognosis of Patients with Colorectal Cancer

**Independent Audit Brief · `CASE_08`** — **Recommendation: Retraction / Major Correction**

- **Paper:** Xu et al., Frontiers in Microbiology (2023) · Unretracted
- **Published:** Frontiers in Microbiology (2023)
- **DOI:** [10.3389/fmicb.2023.1100873](https://doi.org/10.3389/fmicb.2023.1100873)
- **Full Text:** [PMC10072283](https://pmc.ncbi.nlm.nih.gov/articles/PMC10072283/)
- **Audit Date:** 2026-12-26
- **PDF Brief:** [case_08_audit_brief.pdf](./case_08_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Post-Hoc 5→2 Cluster Merge Null** | `P = 0.0605 (Bonf. 0.101)` | 50,000-rep correlated null at N=533 across 15 merges for reported p=0.0067 |
| **Unsupervised PAM k=2 Survival** | `p = 0.654 (RNA) · 0.642 (PT)` | Full-adj Cox p = 0.950 (N=561) & 0.228 (N=563); snooping perm p = 0.817 |
| **PAM k=2 vs. Sequencing Batch** | `χ² = 451.5 (p = 3.4×10⁻¹⁰⁰)` | All un-dedup PT strategy (N=1,050); RNA-Seq platform χ² = 75.4 (p = 3.8×10⁻¹⁸) |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Xu et al.* (*Frontiers in Microbiology*, 2023, `PMC10072283`), which uses Poore et al. (2020) TCGA colorectal cancer (`TCGA-COAD` / `TCGA-READ`) Kraken raw matrices (`N = 533` reported) to claim two prognostic microbiome clusters (`log-rank p = 0.0067`), three prognostic phyla (*Proteobacteria* `p = 0.0025`, *Firmicutes* `p = 0.035`, *Bacteroidetes* `p = 0.048`), and predominantly negative within-cluster bacterial phylum networks (`88.4%` / `87.0%`).
>
> - **Layer 1 (Plain English):** Shows that (1) Supplementary Table S1 documents **post-hoc outcome-guided merging of 5 PAM clusters into 2** (`50,000`-rep correlated null `P = 0.0605`), (2) unsupervised PAM `k = 2` is strongly driven by **sequencing strategy and Illumina platform** (`p = 3.4 × 10⁻¹⁰⁰` across all `N = 1,050` PT samples; `p = 3.8 × 10⁻¹⁸` within RNA-Seq) and is null for survival (`p = 0.654`, adjusted `p = 0.950`), (3) all three headline phyla are null in unadjusted and adjusted Cox models, and (4) within-cluster 33-bacterial-phyla networks are **`86.0%–90.6%` positive** (only `9.4%–14.0%` negative).
> - **Layer 2 (Methodological Walkthrough):** Side-by-side table across all three unified `OS.time > 0` cohorts (`RNA-Seq N=575`, `All PT WGS-pref N=577`, `Filename-only N=267`), Table S1 null, phylum Cox models, batch tests, within-cluster 33-phylum networks, and all 5 linearized Voom-SNM tiers.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `reproduce_audit.py` (`audit_metrics.json`) on unmodified Poore Kraken matrices and UCSC Xena COAD/READ.

## Visual Summary (Key Audit Figures)

### 1. Compositional CLR Sign Flip & Biomarker Attrition (Null Survival Across All Tiers)

![1. Compositional CLR Sign Flip & Biomarker Attrition (Null Survival Across All Tiers)](./figures/fig1_clr_flip_and_biomarkers.png)

*Negative co-occurrence edges jump from 5.6%–12.3% (raw relative) to 53.2%–62.9% under CLR; only 1/9 named biomarkers survives Most-Stringent filtering, and PAM-2 survival is null across every cohort and tier.*

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

We linked `600 / 617` (`97.2%`) TCGA-COAD/READ patients in Poore's Kraken matrix to UCSC Xena survival using all `289` exact filename barcodes plus clinical-signature matching (`99.64%` precision on the `276`-patient benchmark) and tested every survival, phylum, batch, and network claim across three unified `OS.time > 0` cohorts (`RNA-Seq N = 575`, `All PT WGS-preferring N = 577`, and `Filename-only N = 267`).

Four converging lines of evidence invalidate the paper's prognostic and ecological claims:

1. **Post-hoc outcome-guided merging of 5 clusters into 2 explains the reported `p = 0.0067`:** Supplementary Table S1 shows the authors originally partitioned `533` CRC samples into `5` PAM clusters (`240, 71, 96, 86, 40`) and merged them post-hoc into two survival groups. Under a `50,000`-replicate correlated null simulation preserving those exact 5 cluster sizes (`N = 533`), the probability of finding `min p ≤ 0.0067` by pure chance across the `15` possible 5→2 bipartitions is **`0.0605`** (Bonferroni `0.1005`; `0.0368` across the 8 Table S1 merges). On our linked cohorts, unsupervised PAM `k = 2` is completely null (`RNA-Seq N = 575` log-rank `p = 0.654`, full-adjusted Cox `p = 0.950`; `All PT N = 577` log-rank `p = 0.642`, full-adjusted `p = 0.228`; `Filename-only N = 267` `p = 0.572`), and snooping-corrected permutation tests across all `15` PAM `k = 5` merges are null (`p = 0.817` RNA-Seq, `0.940` All PT, `0.937` Filename-only).
2. **The PAM clusters track sequencing strategy and Illumina platform, not biological enterotypes:** Across all un-deduplicated CRC primary tumor samples with OS (`N = 1,050`, independent of any deduplication tie-breaker), PAM `k = 2` is massively confounded with WGS vs. RNA-Seq (`χ² = 451.5, p = 3.35 × 10⁻¹⁰⁰`; `All PT WGS-pref N = 577`: `χ² = 316.1, p = 1.01 × 10⁻⁷⁰`). Even restricted to RNA-Seq (`N = 575`), PAM `k = 2` strongly tracks Illumina HiSeq vs. Illumina GA (`χ² = 75.4, p = 3.75 × 10⁻¹⁸`).
3. **None of the three headline phyla predict survival, and all 5 Voom-SNM tiers are null:** Across `RNA-Seq` (`N = 575` / `561` adjusted), `All PT` (`N = 577` / `563`), and `Filename-only` (`N = 267` / `265`), median-split Cox survival models for *Proteobacteria*, *Firmicutes*, *Actinobacteria*, and *Bacteroidetes* are **null** unadjusted and adjusted (RNA-Seq adjusted: *Proteobacteria* `p = 0.165`, *Firmicutes* `p = 0.930`, *Bacteroidetes* `p = 0.409`). Linearized (`2^x`) phylum relative-abundance PAM `k = 2` across **all 5** Poore Voom-SNM tiers is likewise null (`Full p = 0.631`, `Likely p = 0.187`, `Plate-Center p = 0.576`, `All-Putative p = 0.843`, `Most-Stringent p = 0.176`).
4. **Within-cluster 33-bacterial-phyla networks are overwhelmingly positive (sign-label swap):** Recomputing separate within-cluster `k__Bacteria` (`33`-phylum) networks (`|r| > 0.2, p < 0.01`) on raw relative abundances yields only **`9.4%` negative** (Pearson) / **`14.0%` negative** (Spearman) in Cluster 0 (`N = 473`) and **`12.3%` negative** (Pearson) / **`10.9%` negative** (Spearman) in Cluster 1 (`N = 102`)—meaning **`86%–91%` positive**, directly opposite the paper's `88.4%` / `87.0%` negative claim.

> [!WARNING]
> **Why the Verdict Is 'Invalidated'**
>
> The automated pipeline verdict is **Invalidated** because the reported `p = 0.0067` survival split fails snooping correction across 15 post-hoc 5→2 merges (`50,000`-rep null `P = 0.0605`, Bonferroni `0.1005`), unsupervised PAM `k = 2` is null across every cohort and all 5 linearized Voom-SNM tiers (`p = 0.176–0.843`) while tracking sequencing strategy/platform (`p = 3.4 × 10⁻¹⁰⁰` / `3.8 × 10⁻¹⁸`), all three headline phyla are null, and within-cluster 33-phylum networks are `86%–91%` positive.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are computed directly by `reproduce_audit.py` (`audit_metrics.json`) on unmodified Poore Kraken matrices and UCSC Xena TCGA-COAD/READ clinical/survival files (`OS.time > 0` uniformly).

| Check / Cohort | Paper Claim | RNA-Seq (`N=575`) | All PT WGS-Pref (`N=577`) | Assessment |
| --- | --- | --- | --- | --- |
| **Table S1 5→2 Merge Null** | Cluster 1 vs. 2 `p = 0.0067` (`N=533`) | 50k null (15 merges): **`P = 0.0605`** | Bonferroni (15 merges): **`0.1005`** (8 merges `0.0368`) | Fails multiplicity correction |
| **Unsupervised PAM k=2 OS** | Two prognostic enterotypes | LR **`p = 0.654`**; Full-adj **`p = 0.950`** (`N=561`) | LR **`p = 0.642`**; Full-adj **`p = 0.228`** (`N=563`) | Null across all cohorts |
| **15-Merge Perm Snooping Test** | Post-hoc 5→2 merge significant | Obs min `p = 0.267`; **perm `p = 0.817`** | Obs min `p = 0.429`; **perm `p = 0.940`** | Null under permutation |
| **PAM k=2 vs. Batch / Strategy** | Biological tissue enterotypes | Platform χ² = **`75.4`** (`p = 3.8×10⁻¹⁸`) | All un-dedup PT (`N=1,050`): χ² = **`451.5`** (`3.4×10⁻¹⁰⁰`) | Massive batch confounding |
| **Headline Phyla Adjusted Cox** | Prot `0.0025`, Firm `0.035`, Bact `0.048` | Prot **`0.165`**, Firm **`0.930`**, Bact **`0.409`** | Prot **`0.310`**, Firm **`0.590`**, Bact **`0.510`** | 0 / 3 phyla replicate |
| **All 5 Linearized Voom Tiers** | Prognostic clusters hold | Full `0.631`, Likely `0.187`, PC `0.576` | All-Put **`0.843`**, Most-Str **`0.176`** (`1/9` named) | Null across all 5 tiers |
| **Within-Cluster 33-Phyla Nets** | `88.4%` & `87.0%` negative edges | Clust 0 (`N=473`): **`9.4%` P / `14.0%` S neg** | Clust 1 (`N=102`): **`12.3%` P / `10.9%` S neg** | 86%–91% positive (sign swap) |

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline (byte-identical `audit_metrics.json`, zero stderr warnings) by `python3 -B deliverables/m3_poore_case_08_dossier/reproduce_audit.py` on Poore Kraken matrices and UCSC Xena TCGA-COAD/READ.

### 1. Cohort Linkage & Table S1 Correlated Null (`audit_metrics.json`)
- **Linkage:** All `289` exact Poore `filename` TCGA barcodes (extracted prior to deduplication) + tiered clinical-signature matching link `600 / 617` CRC cases with OS (`99.6377%` benchmark precision, `276` matched).
- **Table S1 50,000-Replicate Correlated Null (`N = 533`, cluster counts `240, 71, 96, 86, 40`):** `P(min p ≤ 0.0067 | 8 Table S1 merges) = 0.036800`; `P(min p ≤ 0.0067 | all 15 bipartitions) = 0.060520`; Bonferroni(15) = `0.100500`.

### 2. Cohort Survival, Batch & Phylum Models (Unified `OS.time > 0`, Explicit Tie-Breakers)
- **All Un-Deduplicated PT (`N = 1,050`):** PAM `k = 2` vs. strategy `χ² = 451.530047` (`p = 3.351e-100`).
- **RNA-Seq Unique (`N = 575`, `122` deaths; `N = 561` full-adjusted):** PAM `k = 2` unadj `HR = 1.104257` (`log-rank p = 0.653645`), full-adj `HR = 0.984752` (`p = 0.949899`); best 15-merge obs min `p = 0.267036` (300-perm snooping `p = 0.816667`, full-adj `p = 0.265130`); PAM `k = 2` vs. platform `χ² = 75.447817` (`p = 3.752e-18`). Full-adj phylum Cox `p`: *Proteobacteria* `0.164956`, *Firmicutes* `0.929620`, *Actinobacteria* `0.854822`, *Bacteroidetes* `0.409345`.
- **All PT Unique WGS-Pref (`N = 577`, `123` deaths; `N = 563` full-adj):** PAM `k = 2` log-rank `p = 0.641932`, full-adj `p = 0.227515`, 300-perm `p = 0.940000`, strategy `χ² = 316.129367` (`p = 1.009e-70`). **Filename-Only (`N = 267`, `53` deaths):** PAM `k = 2` log-rank `p = 0.572492`, full-adj `p = 0.396683`, 300-perm `p = 0.936667`, platform `χ² = 173.545` (`1.24e-39`), strategy `χ² = 194.761` (`2.91e-44`).

### 3. Within-Cluster 33-Bacterial-Phyla Networks & All 5 Linearized Voom-SNM Tiers (`N = 575`)
- **Within-cluster `k__Bacteria` (`33` phyla, `|r| > 0.2, p < 0.01`):** Cluster 0 (`N = 473`): raw Pearson `16/171 = 9.36%` neg (`90.64%` pos), Spearman `25/178 = 14.04%` neg (`85.96%` pos); Cluster 1 (`N = 102`): raw Pearson `15/122 = 12.30%` neg, Spearman `15/137 = 10.95%` neg; Pooled 33-phyla raw Pearson `9/160 = 5.63%` neg, pooled all-37-phyla raw Pearson `13/191 = 6.81%` neg (CLR Pearson `60.80%` neg).
- **Linearized (`2^x`) Voom-SNM PAM `k = 2` OS log-rank `p` (named biomarker genera of 9; base rate vs. 1,993 Raw):** `Full` (`1,795`, `90.07%`, `9/9`) `p = 0.631139`; `Likely` (`1,558`, `78.17%`, `9/9`) `p = 0.186554`; `Plate-Center` (`1,287`, `64.58%`, `4/9`) `p = 0.575669`; `All-Putative` (`1,411`, `70.80%`, `4/9`) `p = 0.842988`; `Most-Stringent` (`176`, `8.83%`, `1/9`) `p = 0.176184`.
