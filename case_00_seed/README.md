# Microbiome Analyses of Blood and Tissues Suggest Cancer Diagnostic Approach (Retracted Seed Paper)

**Independent Audit Brief · `CASE_00`** — **Retracted Seed Paper · Root-Cause Audit**

- **Paper:** Poore et al., Nature (2020) · Retracted June 26, 2024 (doi:10.1038/s41586-024-07656-x)
- **Published:** Nature (2020)
- **DOI:** [10.1038/s41586-020-2095-1](https://doi.org/10.1038/s41586-020-2095-1)
- **Full Text:** [PMC7500457](https://pmc.ncbi.nlm.nih.gov/articles/PMC7500457/)
- **Audit Date:** 2026-12-29
- **PDF Brief:** [case_00_poore_2020_audit_brief.pdf](./case_00_poore_2020_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_00
uv run python case_00_seed/reproduce_audit.py
uv run python case_00_seed/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Voom-SNM Zero-Cell Leakage** | `MCC 0.764 / 0.548` | In-fold medians: SHOGUN (97.3% raw zeros) & Kraken-Full (55.7% raw zeros) at raw-zero cells only |
| **3 of 5 Synthetic Spike-Ins Alone** | `MCC 0.553 (UNC 0.468)` | Patient-grouped CV across 32 cancers (vs. UNC total read-count baseline MCC 0.011) |
| **Cross-Center & Cross-Assay** | `MCC ≤ 0.092 / ≤ 0.076` | WGS LOCO (0.008–0.092) & same-specimen RNA→WGS (−0.012–0.076) vs. WGS CV 0.672–0.764 |

> [!CAUTION]
> **At a Glance — Why the Retracted Seed Dataset Fails & How It Propagates**
>
> This brief independently audits the unmodified TCGA microbial tables released by *Poore et al.* (2020, *Nature*, PMC7500457, retracted June 26, 2024 following *Gihawi et al.* 2023 *mBio*): Kraken (17,625 samples × 1,993 features across 32 cancer types) and SHOGUN (13,517 × 1,594), plus all five normalized decontamination tiers. It serves as the root-cause reference for the **9 unretracted TCGA-reuse downstream studies (Cases 01–09)** and **2 non-TCGA negative-control studies (Cases 10–11)** in this cluster.
>
> - **Layer 1 (Plain English):** Four direct reasons the released dataset fails as a cancer diagnostic—and which real tumor microbes *do* replicate cleanly.
> - **Layer 2 (Methodological Walkthrough):** Diagnostic comparison table and figures covering label leakage, batch variance, cross-center/same-specimen collapse, and paired positive controls.
> - **Layer 3 (Technical & Reproducibility Proof):** Full 6-tier decontamination table, per-center breakdown, and exact deterministic output of `case_00_seed/reproduce_audit.py` (`audit_metrics.json`).

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Poore et al. (2020) analyzed 18,116 TCGA tumor and blood sequencing files (17,625 samples after quality filtering across 32 cancer types and 10,183 patients) and reported near-perfect pan-cancer classification from microbial reads. Although *Nature* retracted the paper on June 26, 2024, its pre-computed tables are still widely reused in unretracted follow-up studies. Directly re-testing those unmodified tables exposes four clear failures (see Figure 1):

1. **Fake control columns and empty cells carry hidden cancer labels:** Because Poore et al.'s batch-correction step used cancer type as a protected input across the whole dataset, even cells with zero detected microbial reads—and three artificial spike-in control columns—received cancer-specific numeric shifts. Those three fake control columns alone predict cancer type with strong skill (0.55 above random chance across 32 cancers, and 0.47 even inside a single hospital), whereas a total read-count baseline scores 0.01.
2. **Hospital and lab batch effects outweigh cancer biology:** In TCGA RNA sequencing, zero of 32 cancer types were sequenced at more than one center, permanently tangling lab identity with cancer type. Even in DNA whole-genome sequencing (where 18 of 24 cancers span multiple centers), sequencing center explains more microbial variation than cancer type for 79% of microbes—and 92% across the full dataset.
3. **Models collapse on new hospitals and on DNA from the exact same tissue:** Using Poore et al.'s own normalized Kraken table (`All-Putative`), a classifier scores 0.67 when tested within the same sequencing centers—but collapses to 0.02 on held-out centers and 0.02 when trained on RNA and tested on DNA from the exact same physical tissue specimen (see Figure 1).
4. **Real tumor pathogens replicate, yet stringent filtering deletes them:** In 157 head-and-neck tumors with paired RNA and DNA sequencing, genuine pathogens replicate strongly in raw counts (HPV and *Fusobacterium*), while the typical microbe in the pan-cancer table shows near-zero agreement. Worse, Poore et al.'s strictest decontamination filter deletes *both* real pathogens while keeping three fake control columns.

### Figure 1 · Plain-English Summary: Normalized Kraken-Voom Model vs. Fake Controls

![Figure 1 · Plain-English Summary: Normalized Kraken-Voom Model vs. Fake Controls](./figures/fig1_layer1_plain_english.png)

*All bars show skill above random chance (MCC, 0 = random guess, 1 = perfect) on Poore et al.'s normalized Voom-SNM tables. Same-hospital testing scores 0.67, yet 3 fake synthetic control columns alone score 0.55. Testing on held-out hospitals (0.02) or on DNA from the exact same physical tissue specimen (0.02) collapses to the total read-count floor (0.01).*

> [!NOTE]
> **What This Means for Downstream Studies (Cases 01–09 & Negative Controls 10–11)**
>
> - **Root cause vs. genuine signal:** Poore et al.'s released tables cannot support pan-cancer microbial diagnostics because they are dominated by lab batch structure and batch-correction label leakage. At the same time, genuine pathogens such as HPV (*Alphapapillomavirus*) and *Fusobacterium* *are* reproducibly detectable in raw TCGA counts.
> - **Propagation into unretracted literature:** Every TCGA-reuse study in this cluster (Cases 01–09) inherits one or more of these defects—zero-cell/spike-in leakage (Cases 01, 05), label-informed normalization and batch-confounded survival (Cases 02, 06, 08), pre-split leakage and un-decontaminated counts (Cases 03, 07), and cross-assay failure of putative subtype gradients (Cases 04, 09)—contrasted against two non-TCGA negative controls (Cases 10–11).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All diagnostics below were executed offline on the unmodified Poore et al. (2020) Kraken (17,625 × 1,993) and SHOGUN (13,517 × 1,594) matrices using 3-fold patient-grouped cross-validation (`GroupKFold` on `case_uuid`, 100-tree Random Forest) with in-fold imputation and zero synthetic data or manual overrides (see Figures 2–3).

| Diagnostic Test | Matrix / Cohort | Control / In-Distribution | Audit Result | Interpretation |
| --- | --- | --- | --- | --- |
| **3 of 5 Synthetic Spike-Ins Only** | Most-Stringent (N=17,625 / UNC N=10,835) | Within-UNC read-count baseline: MCC **0.0109** (6.89% ACC) | All samples: MCC **0.5526** (57.44%); Within UNC: MCC **0.4684** (50.10%) | Voom-SNM injects cancer labels into synthetic control columns |
| **SHOGUN-Voom Raw-Zeros Only** | SHOGUN-Voom (13,517 × 1,594, 97.33% raw zeros) | Raw binary presence/absence: MCC **0.5533** (57.94%) | In-fold Voom at raw zeros only: MCC **0.7637** (77.70%, Δ = +0.2104) | Target leakage into zero-read cells beats actual presence/absence |
| **Kraken-Voom-Full Raw-Zeros Only** | Kraken-Voom-Full (17,625 × 1,795, 55.68% raw zeros) | Raw binary presence/absence: MCC **0.4449** (47.33%) | In-fold Voom at raw zeros only: MCC **0.5478** (57.04%, Δ = +0.1029) | Same supervised zero-cell leakage occurs in Kraken Voom-SNM |
| **Batch vs. Cancer-Type Variance** | Kraken-Raw log1p (WGS N=4,649; All N=17,625) | Fewer batch df (6 vs. 24; 18 vs. 32) | WGS: **78.80%** center > cancer (adj R² **0.279** vs. **0.159**); All: **92.17%** batch > cancer | Technical batch dominates even with far fewer degrees of freedom |
| **Patient-Disjoint WGS-Only LOCO** | 18 multi-center WGS cancers (Kraken N=4,069; SHOGUN N=3,078) | Within-WGS GroupCase CV: MCC **0.6886** / **0.6721** / **0.7642** | LOCO MCC: Kraken-Raw **0.0077**, All-Putative **0.0231**, SHOGUN-Voom **0.0922** | Models fail to transfer across sequencing centers |
| **Same-Specimen Cross-Assay (RNA→WGS)** | Matched `sample_uuid` (Kraken N=2,382; SHOGUN N=1,575) | Same-specimen biological invariance | RNA→WGS MCC: Kraken-Raw **−0.0115**, All-Putative **0.0224**, SHOGUN-Voom **0.0760** | Signatures are assay-specific on the exact same tissue specimen |
| **Paired HNSC Positive Controls** | TCGA-HNSC Primary Tumors (n=157 RNA + WGS) | Genome-wide median raw ρ = **+0.0033** (5.03% > 0.2) | Raw log-CPM: `Alphapapillomavirus` ρ = **+0.5059** (p=1.40×10⁻¹¹); `Fusobacterium` ρ = **+0.8107** (p=7.20×10⁻³⁸) | Real pathogens replicate cleanly across assays; genome-wide matrix does not |
| **Decontamination Tier Audit** | All 5 Kraken Voom-SNM tiers vs. Raw (1,993) | Retain real pathogens, remove 5 spike-ins | `All-Putative` (1,406 bio + 5 spike-ins) drops `Fusobacterium`; `Most-Stringent` (176) drops **both** while keeping **3/5** spike-ins | Filtering removes validated pathogens while preserving leaked controls |

### Structural Confounding in the TCGA Cohort
- **RNA-Seq (N = 12,976):** Every single one of the 32 cancer types (0/32 with ≥2 centers) was sequenced at a single submitting center, meaning any RNA-Seq-trained classifier conflates center identity with cancer type.
- **WGS (N = 4,649):** 18/24 cancer types span ≥2 sequencing centers; patient-disjoint WGS LOCO drops Kraken-Raw MCC from 0.6886 to 0.0077 and Kraken Voom-SNM All-Putative from 0.6721 to 0.0231.
- **Multi-sample patients:** 37.87% of the 10,183 unique patients contribute ≥2 samples across tissue/blood or RNA/WGS, so ungrouped random CV leaks patient identity across folds.

### Figure 2 · Supervised Voom-SNM Target Leakage & Technical Batch Dominance

![Figure 2 · Supervised Voom-SNM Target Leakage & Technical Batch Dominance](./figures/fig2_layer2_leakage_and_batch.png)

*Left: In-fold Voom values at exact raw-zero cells alone beat true binary presence/absence, and 3 synthetic spike-ins score MCC 0.468 even within a single center (UNC). Right: Technical batch Adjusted R² exceeds cancer type for 78.8% of genera in WGS (6 centers vs. 24 cancers) and 92.2% overall (18 batches vs. 32 cancers).*

### Figure 3 · Cross-Center (WGS LOCO) & Cross-Assay Collapse Across All 3 Matrices

![Figure 3 · Cross-Center (WGS LOCO) & Cross-Assay Collapse Across All 3 Matrices](./figures/fig3_layer2_transfer_collapse.png)

*In-distribution WGS CV (MCC 0.67–0.76) collapses to near-zero under patient-disjoint WGS LOCO and same-patient/same-specimen RNA → WGS across Kraken-Raw, Kraken-Voom All-Putative, and SHOGUN-Voom.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric is deterministically reproduced offline via `uv run python case_00_seed/reproduce_audit.py` on unmodified public CSVs in `data/case_00/` (`audit_metrics.json` SHA-256 `76adebbe7090beec161be09be7127e086b47470baa8912ada3af2450610ec3db`; byte-identical on the locked Python 3.11 `arm64` environment, within floating-point tolerance across CPU architectures). See Figure 4 for per-center LOCO and paired HNSC positive-control diagnostics.

| Decontamination Tier | Total Features | % of Raw | Synthetic Spike-Ins Kept | Retains HPV (Alphapapillomavirus) | Retains Fusobacterium |
| --- | --- | --- | --- | --- | --- |
| `Kraken-Raw` | 1,993 | 100.00% | 0 / 5 | YES | YES |
| `Voom-SNM-Full` | 1,795 | 90.07% | 0 / 5 | YES | YES |
| `Likely-Contaminants-Removed` | 1,558 | 78.17% | 5 / 5 | YES | YES |
| `All-Putative-Contaminants-Removed` | 1,411 | 70.80% | 5 / 5 | YES | **DROPPED** |
| `Plate-Center-Filtering` | 1,287 | 64.58% | 3 / 5 | YES | YES |
| `Most-Stringent-Filtering` | 176 | 8.83% | 3 / 5 | **DROPPED** | **DROPPED** |

### 1. Cohort & Decontamination Tier Inventory (`audit_metrics.json`)
- **Kraken-Raw:** 17,625 samples (12,976 RNA-Seq, 4,649 WGS), 1,993 features, 32 cancers, 10,183 patients (37.87% multi-sample), 8 centers, 60.00% exact raw zeros; multi-center cancers: 0/32 RNA-Seq, 18/24 WGS. **SHOGUN:** 13,517 × 1,594, 32 cancers, 97.33% exact raw zeros.
- **Synthetic spike-ins:** Poore et al. injected 5 synthetic pseudo-contaminant columns (`contaminant1Harvard` … `contaminant5RandomSpikes1000`); `All-Putative` contains 1,406 biological genera + 5 spike-ins (1,411 total columns), while `Most-Stringent` retains 3/5 spike-ins while deleting both HPV and *Fusobacterium*.

### 2. Supervised Voom-SNM Target Leakage (3-Fold `GroupKFold` by `case_uuid`, 100-Tree RF)
- **3 (of 5) synthetic spike-ins retained in `Most-Stringent`:** All 17,625 samples ACC 0.5744 / MCC 0.5526; within UNC (N=10,835, 28 cancers) ACC 0.5010 / MCC 0.4684; within-UNC total read-count baseline ACC 0.0689 / MCC 0.0109.
- **Exact raw-count zeros only (non-zero raw cells replaced with training-fold Voom column medians):** `SHOGUN-Voom-SNM-Quantile` (1,594 features, 97.33% raw zeros) ACC 0.7770 / MCC 0.7637 vs. raw binary ACC 0.5794 / MCC 0.5533; `Kraken-Voom-SNM-Full` (1,795 shared features, 55.68% raw zeros) ACC 0.5704 / MCC 0.5478 vs. raw binary ACC 0.4733 / MCC 0.4449.

### 3. Batch Variance, Patient-Disjoint WGS-Only LOCO & Cross-Assay Transfer
- **One-way ANOVA R² & Adjusted R² (`Kraken-Raw` log1p):** Within WGS (N = 4,649, 1,958 active genera): 6 centers median R² 0.2799 (adj 0.2792) vs. 24 cancers median R² 0.1632 (adj 0.1590; 78.80% center > cancer). All 17,625 samples: 18 batch combos median R² 0.3518 (adj 0.3512) vs. 32 cancers median R² 0.1024 (adj 0.1008; 92.17% batch > cancer).
- **Patient-Disjoint WGS-Only LOCO (18 multi-center cancers) vs. In-Distribution WGS GroupCase CV:** `Kraken-Raw` in-dist 0.7045 / MCC 0.6886 → LOCO (N = 4,069) 0.0681 / MCC 0.0077; `Kraken-All-Putative` in-dist 0.6896 / MCC 0.6721 → LOCO (N = 4,069) 0.0782 / MCC 0.0231; `SHOGUN-Voom` in-dist 0.7784 / MCC 0.7642 → LOCO (N = 3,078) 0.1417 / MCC 0.0922.
- **Same-Specimen (`sample_uuid`), Same-Patient (`case_uuid`) `RNA → WGS` & Disjoint `WGS → RNA`:** `Kraken-Raw` (2,143 shared specimens / 1,979 shared patients) same-specimen (N = 2,382) ACC 0.0428 / MCC −0.0115, same-patient (N = 4,473) ACC 0.0440 / MCC −0.0094, disjoint `WGS → RNA` (N = 9,256) 0.0530 / MCC 0.0039; `Kraken-All-Putative` same-specimen 0.0672 / MCC 0.0224, same-patient 0.0619 / MCC 0.0178, `WGS → RNA` 0.0580 / MCC 0.0139; `SHOGUN-Voom` (1,413 shared specimens / 1,381 shared patients) same-specimen (N = 1,575) 0.0895 / MCC 0.0760, same-patient (N = 2,976) 0.0931 / MCC 0.0784, `WGS → RNA` (N = 7,301) 0.1037 / MCC 0.0236.

### 4. Paired Same-Tumor RNA-Seq vs. WGS DNA Concordance (TCGA-HNSC, n = 157)
- **Genome-wide (1,406 biological `All-Putative` genera):** Raw log-CPM (1,351 non-zero finite genera; 55 all-zero) median Spearman ρ = 0.0033 (5.03% > 0.2); `Voom-SNM-All-Putative` median ρ = 0.1141 (19.06% > 0.2).
- **Positive controls:** `Alphapapillomavirus` raw ρ = 0.5059 (p = 1.399e-11), Voom-Full ρ = 0.5232 (p = 2.075e-12), Voom-All-Putative ρ = 0.5263 (p = 1.446e-12), `Most-Stringent` = False. `Fusobacterium` raw ρ = 0.8107 (p = 7.195e-38), Voom-Full ρ = 0.8462 (p = 3.25e-44), `All-Putative` = False, `Most-Stringent` = False.

### Figure 4 · Per-Center WGS LOCO & Paired HNSC Positive Controls

![Figure 4 · Per-Center WGS LOCO & Paired HNSC Positive Controls](./figures/fig4_layer3_technical_diagnostics.png)

*Left: Held-out center MCC collapses across every major TCGA WGS center (Harvard, Broad, WashU, MD Anderson IACS, Baylor); note that MD Anderson RPPA (marked \*) is a tiny 11-sample, 5-cancer subset. Right: Known pathogens (Fusobacterium ρ=+0.811, HPV ρ=+0.506) replicate across paired RNA-Seq & WGS while the 1,351 non-zero raw genera have a median of +0.0033 (55 genera are all-zero in HNSC).*
