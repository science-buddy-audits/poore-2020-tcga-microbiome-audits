# Microbiome Analyses of Blood and Tissues Suggest Cancer Diagnostic Approach (Retracted Seed Paper)

**Independent Audit Brief · `CASE_00`** — **Recommendation: Retraction / Major Correction**

- **Paper:** Poore et al., Nature (2020) · Retracted June 26, 2024 (doi:10.1038/s41586-024-07656-x)
- **Published:** Nature (2020)
- **DOI:** [10.1038/s41586-020-2095-1](https://doi.org/10.1038/s41586-020-2095-1)
- **Full Text:** [PMC7500457](https://pmc.ncbi.nlm.nih.gov/articles/PMC7500457/)
- **Audit Date:** 2026-12-26
- **PDF Brief:** [case_00_poore_2020_audit_brief.pdf](./case_00_poore_2020_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Voom-SNM Zero-Cell Leakage** | `MCC 0.764 / 0.548` | In-fold medians: SHOGUN (97.3% raw zeros) & Kraken-Full (55.7% raw zeros) at raw-zero cells only |
| **3 of 5 Synthetic Spike-Ins Alone** | `MCC 0.553 (UNC 0.468)` | GroupCase CV across 32 cancers (vs. UNC library-size baseline MCC 0.011) |
| **WGS LOCO / Same-Specimen RNA→WGS** | `MCC 0.008–0.092 / −0.012–0.076` | Leak-free LOCO & same-specimen (sample_uuid) collapse from WGS MCC 0.672–0.764 |

> [!CAUTION]
> **At a Glance — Why the Retracted Seed Dataset Fails & How It Propagates**
>
> This brief independently audits the unmodified TCGA microbial matrices released by *Poore et al.* (2020, *Nature*, `PMC7500457`, retracted June 26, 2024 following *Gihawi et al.* 2023 *mBio*): Kraken (`17,625 × 1,993` across 32 cancer types) and SHOGUN (`13,517 × 1,594`), plus all five Voom-SNM decontamination tiers. It serves as the root-cause reference for the **9 unretracted TCGA-reuse downstream studies (`Cases 01–09`)** and **2 non-TCGA negative-control studies (`Cases 10–11`)** in our Poore cluster.
>
> - **Layer 1 (Plain English):** Four direct empirical failures in the released matrices—and what genuine microbial biology *is* still detectable in raw TCGA counts.
> - **Layer 2 (Methodological Walkthrough):** Side-by-side table of supervised Voom-SNM leakage, batch variance (with ANOVA degrees of freedom & adjusted R²), leak-free cross-center/same-specimen transfer, and paired same-tumor RNA-vs-WGS concordance.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `deliverables/m3_poore_case_00_seed_dossier/reproduce_audit.py` (`audit_metrics.json`), verified byte-identical across repeat runs.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Poore et al. (2020) scanned `18,116` TCGA tumor and blood sequencing files (`17,625` samples after QC across `32` cancer types and `10,183` patients; `12,976` RNA-Seq and `4,649` WGS) with Kraken and a bacterial subset (`13,517` samples) with SHOGUN, applied supervised Voom-SNM batch correction, and reported near-perfect pan-cancer microbial classification. The paper was formally retracted on June 26, 2024 (`doi:10.1038/s41586-024-07656-x`), yet its pre-computed CSV matrices remain widely reused in unretracted downstream papers. Re-auditing the unmodified matrices directly shows four mechanical failure modes:

1. **Supervised Voom-SNM writes cancer-type labels into zero-read cells and synthetic spike-in controls:** Because Poore et al. fit Voom-SNM on the full cohort using cancer type (`investigation`) as the protected biological variable, samples with **zero** raw reads receive distinct, cancer-specific continuous values. Poore et al. injected **5** synthetic pseudo-contaminant columns (`contaminant1Harvard` … `contaminant5RandomSpikes1000`); across all `17,625` samples, the **3 (of 5) synthetic spike-in controls retained in `Most-Stringent`** alone classify 32 cancer types at **MCC = 0.5526** (`57.44%` accuracy, 3-fold patient-grouped CV)—and **MCC = 0.4684** (`50.10%` accuracy) even inside a single sequencing center (UNC, `N = 10,835`), compared to **MCC = 0.0109** for a CV-matched library-size baseline. Masking out every non-zero raw count (using training-fold Voom column medians inside each CV split) and keeping Voom-SNM values **solely at exact raw zeros** classifies 32 cancers at **MCC = 0.7637** on `SHOGUN-Voom-SNM-Quantile` (`97.33%` exact raw zeros; vs. **0.5533** for raw binary presence) and **MCC = 0.5478** on `Kraken-Voom-SNM-Full` (`55.68%` raw zeros; vs. **0.4449** for raw binary presence).
2. **Sequencing-center and assay batch effects dominate raw microbial counts despite having far fewer degrees of freedom:** In TCGA RNA-Seq, **0 of 32** cancer types were sequenced at more than one center, making center and cancer type structurally confounded. Even within **WGS alone** (`N = 4,649`, where `18/24` cancer types span multiple centers), `6` sequencing centers explain more variance than `24` cancer types for **78.80%** of active genera (median one-way R² = **0.2799** / adj R² **0.2792** for center vs. **0.1632** / adj R² **0.1590** for cancer type). Across all `17,625` samples, `18` technical batch combinations (`center | strategy | platform`) exceed `32` cancer types for **92.17%** of genera (median R² = **0.3518** / adj R² **0.3512** vs. **0.1024** / adj R² **0.1008**).
3. **Classifiers collapse across sequencing centers and across assays of the exact same physical specimens:** Within WGS, 3-fold patient-grouped CV achieves **MCC = 0.6886** (`Kraken-Raw`), **0.6721** (`Kraken-Voom-SNM-All-Putative`), and **0.7642** (`SHOGUN-Voom-SNM-Quantile`). Holding out sequencing centers (patient-disjoint WGS-only LOCO across 18 multi-center cancers, excluding held-out center patients from training) drops performance to **MCC = 0.0077**, **0.0231**, and **0.0922**, respectively. Training on RNA-Seq and testing on WGS DNA from the **exact same physical tissue specimens** (`sample_uuid` match, `N = 2,382` Kraken / `1,575` SHOGUN) collapses to **MCC = −0.0115** (`Kraken-Raw`), **0.0224** (`Kraken-All-Putative`), and **0.0760** (`SHOGUN-Voom`), matching same-patient `case_uuid` transfer (`−0.0094`, `0.0178`, `0.0784`).
4. **Paired same-tumor RNA-Seq and WGS agree on known pathogens, not on the pan-cancer matrix—and stringent filtering deletes the real pathogens:** Across `157` `TCGA-HNSC` primary tumors profiled by both RNA-Seq and WGS, known tumor-associated microbes replicate cleanly in raw log-CPM (`Alphapapillomavirus`/HPV ρ = **+0.5059**, p = 1.40×10⁻¹¹; `Fusobacterium` ρ = **+0.8107**, p = 7.20×10⁻³⁸). Across all `1,406` biological genera in `All-Putative` (`1,411` total columns minus `5` synthetic spike-ins), however, the median raw paired RNA-vs-WGS correlation is **ρ = +0.0033** (only **5.03%** > 0.2), while Voom-SNM artificially lifts the median to **ρ = +0.1141** (**19.06%** > 0.2). Worse, `All-Putative` drops `Fusobacterium` while keeping **5/5** synthetic spike-ins, and `Most-Stringent` (`176` features, `8.83%` of raw) drops **both** `Alphapapillomavirus` and `Fusobacterium` while retaining **3/5** synthetic spike-ins.

### Figure 1 · Plain-English Summary: Why the Model Fails Real-World Tests

![Figure 1 · Plain-English Summary: Why the Model Fails Real-World Tests](./figures/fig1_layer1_plain_english.png)

*On the same sequencing centers, accuracy looks high (70.5%), yet 3 fake synthetic control columns alone score 57.4%. When tested on a held-out center (6.8%) or on DNA from the exact same patients (4.4%), accuracy collapses to the library-size floor (6.9%).*

> [!NOTE]
> **What This Means for Downstream Studies (Cases 01–09 & Negative Controls 10–11)**
>
> - **Root cause vs. genuine signal:** This audit confirms why Poore et al. (2020) cannot support pan-cancer microbial diagnostics or broad genus-level tissue biomarkers: the released matrices are dominated by sequencing-center/assay batch structure and supervised Voom-SNM target leakage. At the same time, genuine biological signals such as HPV (`Alphapapillomavirus`) and `Fusobacterium` *are* strongly concordant between paired RNA-Seq and WGS in raw TCGA counts.
> - **Propagation into unretracted literature:** Every TCGA-reuse study in our cluster (`Cases 01–09`) inherits one or more of these defects—Voom-SNM zero-cell/spike-in leakage (`Cases 01, 05`), label-informed SNM and batch-confounded survival (`Cases 02, 06, 08`), pre-split leakage & un-decontaminated raw counts (`Cases 03, 07`), and cross-assay failure of putative subtype/anatomic gradients (`Cases 04, 09`), contrasted against two non-TCGA negative controls (`Cases 10–11`).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All diagnostics below were executed offline on the unmodified Poore et al. (2020) Kraken (`17,625 × 1,993`) and SHOGUN (`13,517 × 1,594`) matrices using 3-fold patient-grouped cross-validation (`GroupKFold` on `case_uuid`, 100-tree Random Forest) with in-fold imputation and zero synthetic data or manual overrides.

| Diagnostic Test | Matrix / Cohort | Control / In-Distribution | Audit Result | Interpretation |
| --- | --- | --- | --- | --- |
| **3 of 5 Synthetic Spike-Ins Only** | Most-Stringent (`N=17,625` / UNC `N=10,835`) | Within-UNC lib-size baseline: MCC **0.0109** (`6.89%` ACC) | All samples: MCC **0.5526** (`57.44%`); Within UNC: MCC **0.4684** (`50.10%`) | Voom-SNM injects cancer labels into synthetic control columns |
| **SHOGUN-Voom Raw-Zeros Only** | SHOGUN-Voom (`13,517 × 1,594`, `97.33%` raw zeros) | Raw binary presence/absence: MCC **0.5533** (`57.94%`) | In-fold Voom at raw zeros only: MCC **0.7637** (`77.70%`, Δ = +0.2104) | Target leakage into zero-read cells beats actual presence/absence |
| **Kraken-Voom-Full Raw-Zeros Only** | Kraken-Voom-Full (`17,625 × 1,795`, `55.68%` raw zeros) | Raw binary presence/absence: MCC **0.4449** (`47.33%`) | In-fold Voom at raw zeros only: MCC **0.5478** (`57.04%`, Δ = +0.1029) | Same supervised zero-cell leakage occurs in Kraken Voom-SNM |
| **Batch vs. Cancer-Type Variance** | Kraken-Raw log1p (WGS `N=4,649`; All `N=17,625`) | Fewer batch df (`6` vs `24`; `18` vs `32`) | WGS: **78.80%** center > cancer (adj R² **0.279** vs **0.159**); All: **92.17%** batch > cancer | Technical batch dominates even with far fewer degrees of freedom |
| **Patient-Disjoint WGS-Only LOCO** | 18 multi-center WGS cancers (Kraken `N=4,069`; SHOGUN `N=3,078`) | Within-WGS GroupCase CV: MCC **0.6886** / **0.6721** / **0.7642** | LOCO MCC: Kraken-Raw **0.0077**, All-Putative **0.0231**, SHOGUN-Voom **0.0922** | Models fail to transfer across sequencing centers |
| **Same-Specimen Cross-Assay (RNA→WGS)** | Matched `sample_uuid` (Kraken `N=2,382`; SHOGUN `N=1,575`) | Same-specimen biological invariance | RNA→WGS MCC: Kraken-Raw **−0.0115**, All-Putative **0.0224**, SHOGUN-Voom **0.0760** | Signatures are assay-specific on the exact same tissue specimen |
| **Paired HNSC Positive Controls** | `TCGA-HNSC` Primary Tumors (`n=157` RNA + WGS) | Genome-wide median raw ρ = **+0.0033** (`5.03%` > 0.2) | Raw log-CPM: `Alphapapillomavirus` ρ = **+0.5059** (p=1.40×10⁻¹¹); `Fusobacterium` ρ = **+0.8107** (p=7.20×10⁻³⁸) | Real pathogens replicate cleanly across assays; genome-wide matrix does not |
| **Decontamination Tier Audit** | All 5 Kraken Voom-SNM tiers vs. Raw (`1,993`) | Retain real pathogens, remove 5 spike-ins | `All-Putative` (`1,406` bio + `5` spike-ins) drops `Fusobacterium`; `Most-Stringent` (`176`) drops **both** while keeping **3/5** spike-ins | Filtering removes validated pathogens while preserving leaked controls |

### Structural Confounding in the TCGA Cohort
- **RNA-Seq (`N = 12,976`):** Every single one of the `32` cancer types (`0/32` with ≥2 centers) was sequenced at a single submitting center, meaning any RNA-Seq-trained classifier conflates center identity with cancer type.
- **WGS (`N = 4,649`):** `18/24` cancer types span ≥2 sequencing centers; patient-disjoint WGS LOCO drops Kraken-Raw MCC from `0.6886` to `0.0077` and Kraken Voom-SNM All-Putative from `0.6721` to `0.0231`.
- **Multi-sample patients:** `37.87%` of the `10,183` unique patients contribute ≥2 samples across tissue/blood or RNA/WGS, so ungrouped random CV leaks patient identity across folds.

### Figure 2 · Supervised Voom-SNM Leakage & Technical Batch Dominance

![Figure 2 · Supervised Voom-SNM Leakage & Technical Batch Dominance](./figures/fig2_layer2_leakage_and_batch.png)

*Left: Voom values at exact raw-zero cells alone beat true binary presence/absence, and 3 synthetic spike-ins score MCC 0.468 even within a single center (UNC). Right: Technical batch exceeds cancer type for 78.8% of genera in WGS and 92.2% overall.*

### Figure 3 · Cross-Center (WGS LOCO) & Cross-Assay Collapse Across All 3 Matrices

![Figure 3 · Cross-Center (WGS LOCO) & Cross-Assay Collapse Across All 3 Matrices](./figures/fig3_layer2_transfer_collapse.png)

*In-distribution WGS CV (MCC 0.67–0.76) collapses to near-zero under patient-disjoint WGS LOCO and same-patient/same-specimen RNA → WGS across Kraken-Raw, Kraken-Voom All-Putative, and SHOGUN-Voom.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric is deterministically reproduced offline via `python3 -B deliverables/m3_poore_case_00_seed_dossier/reproduce_audit.py` on unmodified `data_raw/poore_tcga/` CSVs (`audit_metrics.json` SHA-256 `76adebbe7090beec161be09be7127e086b47470baa8912ada3af2450610ec3db`).

### 1. Cohort & Decontamination Tier Inventory (`audit_metrics.json`)
- **Kraken-Raw:** `17,625` samples (`12,976` RNA-Seq, `4,649` WGS), `1,993` features, `32` cancers, `10,183` patients (`37.87%` multi-sample), `8` centers, `60.00%` exact raw zeros; multi-center cancers: `0/32` RNA-Seq, `18/24` WGS. **SHOGUN:** `13,517 × 1,594`, `32` cancers, `97.33%` exact raw zeros.
- **Kraken Voom-SNM Tiers (5 synthetic spike-ins injected by Poore et al.):** `Full` (`1,795`, `90.07%`, `0/5` spike-ins, HPV+/Fuso+), `Likely` (`1,558`, `78.17%`, `5/5` spike-ins, HPV+/Fuso+), `All-Putative` (`1,411` = `1,406` biological genera + `5/5` spike-ins, `70.80%`, HPV+/Fuso−), `Plate-Center` (`1,287`, `64.58%`, `3/5` spike-ins, HPV+/Fuso+), `Most-Stringent` (`176`, `8.83%`, `3/5` spike-ins, HPV−/Fuso−).

### 2. Supervised Voom-SNM Target Leakage (3-Fold `GroupKFold` by `case_uuid`, 100-Tree RF)
- **3 (of 5) synthetic spike-ins retained in `Most-Stringent`:** All `17,625` samples ACC `0.5744` / MCC `0.5526`; within UNC (`10,835`, 28 cancers) ACC `0.5010` / MCC `0.4684`; within-UNC library-size baseline ACC `0.0689` / MCC `0.0109`.
- **Exact raw-count zeros only (non-zero raw cells replaced with training-fold Voom column medians):** `SHOGUN-Voom-SNM-Quantile` (`1,594` features, `97.33%` raw zeros) ACC `0.7770` / MCC `0.7637` vs. raw binary ACC `0.5794` / MCC `0.5533`; `Kraken-Voom-SNM-Full` (`1,795` shared features, `55.68%` raw zeros) ACC `0.5704` / MCC `0.5478` vs. raw binary ACC `0.4733` / MCC `0.4449`.

### 3. Batch Variance, Patient-Disjoint WGS-Only LOCO & Cross-Assay Transfer
- **One-way ANOVA R² & Adjusted R² (`Kraken-Raw` log1p):** Within WGS (`N = 4,649`, `1,958` active genera): `6` centers median R² `0.2799` (adj `0.2792`) vs. `24` cancers median R² `0.1632` (adj `0.1590`; `78.80%` center > cancer). All `17,625` samples: `18` batch combos median R² `0.3518` (adj `0.3512`) vs. `32` cancers median R² `0.1024` (adj `0.1008`; `92.17%` batch > cancer).
- **Patient-Disjoint WGS-Only LOCO (`18` multi-center cancers) vs. In-Distribution WGS GroupCase CV:** `Kraken-Raw` in-dist `0.7045` / MCC `0.6886` → LOCO (`N = 4,069`) `0.0681` / MCC `0.0077`; `Kraken-All-Putative` in-dist `0.6896` / MCC `0.6721` → LOCO (`N = 4,069`) `0.0782` / MCC `0.0231`; `SHOGUN-Voom` in-dist `0.7784` / MCC `0.7642` → LOCO (`N = 3,078`) `0.1417` / MCC `0.0922`.
- **Same-Specimen (`sample_uuid`), Same-Patient (`case_uuid`) `RNA → WGS` & Disjoint `WGS → RNA`:** `Kraken-Raw` (`2,143` shared specimens / `1,979` shared patients) same-specimen (`N = 2,382`) ACC `0.0428` / MCC `-0.0115`, same-patient (`N = 4,473`) ACC `0.0440` / MCC `-0.0094`, disjoint `WGS → RNA` (`N = 9,256`) `0.0530` / MCC `0.0039`; `Kraken-All-Putative` same-specimen `0.0672` / MCC `0.0224`, same-patient `0.0619` / MCC `0.0178`, `WGS → RNA` `0.0580` / MCC `0.0139`; `SHOGUN-Voom` (`1,413` shared specimens / `1,381` shared patients) same-specimen (`N = 1,575`) `0.0895` / MCC `0.0760`, same-patient (`N = 2,976`) `0.0931` / MCC `0.0784`, `WGS → RNA` (`N = 7,301`) `0.1037` / MCC `0.0236`.

### 4. Paired Same-Tumor RNA-Seq vs. WGS DNA Concordance (`TCGA-HNSC`, `n = 157`)
- **Genome-wide (`1,406` biological `All-Putative` genera):** Raw log-CPM (`1,351` finite) median Spearman ρ = `0.0033` (`5.03%` > 0.2); `Voom-SNM-All-Putative` median ρ = `0.1141` (`19.06%` > 0.2).
- **Positive controls:** `Alphapapillomavirus` raw ρ = `0.5059` (p = `1.399e-11`), Voom-Full ρ = `0.5232` (p = `2.075e-12`), Voom-All-Putative ρ = `0.5263` (p = `1.446e-12`), `Most-Stringent` = `False`. `Fusobacterium` raw ρ = `0.8107` (p = `7.195e-38`), Voom-Full ρ = `0.8462` (p = `3.25e-44`), `All-Putative` = `False`, `Most-Stringent` = `False`.

### Figure 4 · Per-Center WGS LOCO & Paired HNSC Positive Controls

![Figure 4 · Per-Center WGS LOCO & Paired HNSC Positive Controls](./figures/fig4_layer3_technical_diagnostics.png)

*Left: Held-out center MCC collapses across every major TCGA WGS center (Harvard, Broad, WashU, MD Anderson IACS, Baylor). Right: Known pathogens (Fusobacterium ρ=+0.811, HPV ρ=+0.506) replicate across paired RNA-Seq & WGS while the genome-wide median is +0.0033.*
