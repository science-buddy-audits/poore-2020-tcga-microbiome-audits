# The Microbiome Types of Colorectal Tissue Are Potentially Associated with the Prognosis of Patients with Colorectal Cancer

**Independent Audit Brief · `CASE_08`** — **Recommendation: Retraction / Major Correction**

*Outcome-informed cluster merging weakens the survival claim, clusters track sequencing assays, and raw networks are mostly positive.*

- **Paper:** Xu et al., Frontiers in Microbiology (2023) · Unretracted
- **DOI:** [10.3389/fmicb.2023.1100873](https://doi.org/10.3389/fmicb.2023.1100873)
- **Full Text:** [PMC10072283](https://pmc.ncbi.nlm.nih.gov/articles/PMC10072283/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_08_audit_brief.pdf](./case_08_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_08
uv run python case_08/reproduce_audit.py
uv run python case_08/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Outcome-guided merge** | `37 vs. 61 / 1,000` | A split that strong appears in approximately 37 vs. 61 per 1,000 simulated no-link trials (8 documented vs. all 15 merges). |
| **Batch association** | `Tracks lab & assay` | Unsupervised 2-group clusters showed no detectable survival gap while strongly tracking DNA vs. RNA and machines. |
| **Bacterial networks** | `86%–91% positive` | In the 575-patient RNA cohort, raw within-cluster links were mostly positive—opposite the 87%–88% negative claim. |

> [!CAUTION]
> **What did we find?**
>
> This unretracted colorectal-cancer study uses raw bacterial counts from the retracted 2020 dataset to report two prognostic microbiome groups, three survival-linked bacterial phyla, and mostly negative bacterial links. Across linked overlapping colorectal cohorts (575 RNA, 577 primary-tumor, 267 filename-matched; plus 1,050 repeated tumor rows for descriptive assay checks), the paper's survival-informed 5-to-2 regrouping is fragile to search scope (approximately 37 vs. 61 per 1,000 simulated no-link trials across 8 documented vs. all 15 merges), unsupervised clustering and all three phyla show no detectable survival difference while tracking sequencing methods, and raw 575-patient RNA networks run mostly positive rather than negative.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, stress tests, and comparisons.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Researchers used colorectal cancer bacterial counts from the retracted 2020 dataset to ask whether tumors fall into two "microbiome types" that predict survival, whether three major bacterial families (phyla) predict survival, and whether bacteria inside each group mostly show negative or positive links.

### What was measured and how

We linked **600 of 617** colorectal patients to public survival records and evaluated three overlapping one-sample-per-patient cohorts: **575 RNA-sequenced** (122 deaths; 561 complete clinical), **577 primary-tumor** DNA+RNA (123 deaths; 563 complete), and **267 exact-filename** patients (53 deaths; 265 complete). We used all **1,050 primary tumor rows** (including repeats) for a descriptive assay check and built bacterial networks inside the **575-patient RNA cohort**.

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Outcome-informed regrouping** | Splitting patients into 5 groups, checking survival, and merging them into 2 camps based on those curves. Trying multiple merges after seeing survival inflates false alarms. |
| **Positive vs. negative microbial links** | A **positive link** means two bacterial families tend to rise and fall together; a **negative link** means when one is high, the other tends to be low. |
| **Sequencing batch effect** | Count shifts tied to DNA vs. RNA sequencing or machine model. Strong batch links show confounding without proving biology plays zero role. |
| **Compositional data (sums to 100%)** | When counts become percentages summing to 100%, one group rising forces others down. Composition-adjusted scaling can change both which links survive and their signs. |
| **Decontamination filtering** | Removing suspected lab contaminants. Robust tumor-microbe markers and survival patterns should persist under standard contaminant filters. |

### What our audit found

1. **Outcome-informed regrouping weakens the survival split, and direct clustering detected no gap.** The paper merged 5 groups (240, 71, 96, 86, 40; 533 patients) into 2 (326 vs. 207, score 0.0067) using survival. In **50,000 null simulations**, the **8 documented merges** yield a result that strong **3.69%** of the time (0.03692), while an **expanded 15-merge sensitivity check** yields **6.09%** (0.06086; Bonferroni 0.1005)—a sensitivity bound, not proof of the authors' search history. Direct 2-group clustering without peeking detected no survival difference in any overlapping cohort or contaminant-filtered tier.
2. **Clusters strongly tracked sequencing methods and machines.** Across 1,050 repeated tumor rows (descriptive), clusters aligned heavily with DNA vs. RNA, and in the 575-patient RNA cohort they tracked machine model—heavy confounding, though not excluding biological contributions.
3. **None of the three headline phyla replicated.** Neither *Proteobacteria*, *Firmicutes*, nor *Bacteroidetes* predicted survival after clinical adjustment in any cohort, and 8 of 9 named biomarker genera dropped under the strictest contaminant filter.
4. **Raw 575-patient RNA networks were mostly positive, not negative.** Within-cluster 33-phylum links were **86%–91% positive** across Pearson and Spearman (only 9%–14% negative), opposite the paper's 87%–88% negative claim. Composition-adjusted scaling shifts links to 53%–63% negative and alters which edges are retained.

> [!NOTE]
> **What should I take away?**
>
> The reported colorectal microbiome survival types do not hold up: the survival split relied on outcome-informed regrouping sensitive to search scope, direct clustering detected no survival gap while tracking sequencing assays and machines, 0 of 3 headline phyla replicated, and raw 575-patient RNA networks ran opposite to what was published.
>
> Our verdict is **Invalidated**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Xu et al.* (*Frontiers in Microbiology*, 2023; PMC10072283; unretracted), which analyzes Poore et al. (2020) TCGA colorectal cancer (TCGA-COAD/TCGA-READ) raw Kraken matrices (N = 533 reported) to claim two prognostic microbiome types (log-rank p = 0.0067), three survival-associated phyla (*Proteobacteria*, *Firmicutes*, *Bacteroidetes*), and predominantly negative within-cluster bacterial phylum networks (88.4% / 87.0%).

### 1. Clinical and scientific question
Do colorectal tumor microbiota define reproducible, clinically distinct prognostic enterotypes with predominantly negative inter-phylum links, or are the reported findings undermined by survival-informed cluster merging, heavy sequencing-platform confounding, failed phylum replication, and network-direction discrepancies?

### 2. What held up
- **High-precision cohort linkage:** Combining exact Poore filename TCGA barcodes with clinical-signature matching links 600 of 617 CRC cases to UCSC Xena OS (benchmark precision 275/276 = 99.6% among matches from 289 known). However, none of the paper's prognostic or network-sign claims replicated in our linked cohorts.

### 3. What invalidates the headline claim
- **Survival-informed 5→2 merge is fragile to search scope, and unsupervised clustering detects no survival gap:** The paper explicitly describes survival-informed merging of 5 clusters (sizes 240, 71, 96, 86, 40; N = 533) into 2 (326 vs. 207, log-rank p = 0.0067). Under a 50,000-replicate correlated Gaussian null, the **8 merges documented in Supplementary Table S1** yield P(min p ≤ 0.0067) = **0.03692**, whereas an **expanded 15-bipartition sensitivity analysis** yields **0.06086** (Bonferroni = **0.1005**; searching all 15 is a sensitivity bound and is not established as the authors' actual search history). Across our three overlapping deduplicated cohorts, unsupervised PAM k = 2 detects no survival difference: RNA-Seq (N = 575, log-rank p = 0.654; adjusted Cox N = 561, HR = 0.985, p = 0.950), All PT WGS-preferred (N = 577, p = 0.642; adjusted N = 563, HR = 0.666, p = 0.228), and Filename-Only (N = 267, p = 0.572; adjusted N = 265, HR = 1.502, p = 0.397), with 300-permutation 15-merge snooping p = 0.817–0.940. Failure to detect a difference does not prove zero effect, but provides no support for prognostic enterotypes.
- **Strong assay and platform confounding:** Across all 1,050 repeated CRC primary tumor rows (treated as a descriptive check due to repeated aliquots per patient), PAM k = 2 aligns strongly with WGS vs. RNA-Seq (χ² = **451.53**, p = 3.4×10⁻¹⁰⁰), and remains strongly associated in deduplicated All PT (N = 577, χ² = 316.1). Within the deduplicated RNA-Seq cohort alone (N = 575), PAM k = 2 strongly tracks Illumina HiSeq vs. Illumina GA platform (χ² = **75.45**, p = 3.8×10⁻¹⁸). While strong batch associations do not exclude biological contributions, they show raw counts are severely confounded.
- **Zero of three headline phyla replicate, and all 5 Voom-SNM tiers detect no survival gap:** Full-adjusted Cox models do not replicate survival associations for *Proteobacteria* (p = 0.165 RNA / 0.310 All PT), *Firmicutes* (p = 0.930 / 0.590), or *Bacteroidetes* (p = 0.409 / 0.510). In the 575-patient RNA cohort, PAM k = 2 across all 5 linearized Poore Voom-SNM decontamination tiers likewise detects no survival difference (p = 0.176–0.843), while Most-Stringent retains only **1 of 9** named biomarker genera.
- **Within-cluster 33-phylum networks in the 575-patient RNA cohort are 86%–91% positive:** Raw Pearson and Spearman networks within Cluster 0 (N = 473: 16/171 = 9.4% raw Pearson negative, 14.0% Spearman) and Cluster 1 (N = 102: 15/122 = 12.3% raw Pearson negative, 10.9% Spearman) are **86%–91% positive**, directly opposite the paper's 87.0%–88.4% negative claim (see Figure 1). Applying centered log-ratio (CLR) transformation shifts networks to 100/159 (62.9%) and 67/126 (53.2%) negative edges and alters the retained edge sets themselves (see Figure 1 and Figure 2).

### 4. Clinical and editorial implications
For clinicians, these TCGA-derived colorectal microbiome clusters and phylum markers have no demonstrated prognostic value. For editors at *Frontiers in Microbiology*, the combination of unadjusted survival-informed 5→2 merging, severe assay/platform confounding, non-replicated cluster and phylum survival across linked cohorts and decontamination tiers, and inverted raw network signs invalidates the study's central conclusions.

### 5. What evidence would resolve uncertainty
Credible colorectal tumor-microbiome subtyping requires single-platform, host-depleted sequencing with contamination controls, prespecified unsupervised clustering (never outcome-guided cluster merging), adjustment for sequencing platform and tumor stage, and compositionally valid network inference.

### Figure 1 · Plain-English Summary: Raw 575-RNA Microbial Networks Are Mostly Positive

![Figure 1 · Plain-English Summary: Raw 575-RNA Microbial Networks Are Mostly Positive](./figures/fig1_layer1_plain_english.png)

*In the 575-patient RNA-Seq cohort, contrary to the paper's 87%–88% negative claim, uncorrected relative percentages yield only 5.6%–12.3% negative links (88%–94% positive), whereas compositionally valid CLR alters the retained edge sets and shifts networks to 53.2%–62.9% negative links.*

> [!NOTE]
> **Why the Verdict Is 'Invalidated'**
>
> The headline p = 0.0067 survival split relied on survival-informed 5→2 merging (50,000-rep correlated null 0.03692 for the 8 documented merges, rising to 0.06086 across all 15 bipartitions, Bonferroni 0.1005), unsupervised PAM k = 2 detects no survival difference across overlapping linked cohorts or all 5 linearized Voom-SNM tiers (p = 0.176–0.843) while strongly tracking sequencing assay and platform, 0/3 headline phyla replicate, and raw within-cluster 33-phylum networks in the 575-patient RNA cohort are 86%–91% positive.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All checks below are computed offline across three overlapping deduplicated `OS.time > 0` TCGA-COAD/READ cohorts—RNA-Seq unique (N = 575; adjusted Cox N = 561), All PT WGS-preferred (N = 577; adjusted N = 563), and Filename-Only (N = 267; adjusted N = 265)—plus all 1,050 repeated primary tumor rows (descriptive assay check) and all 5 linearized Poore Voom-SNM decontamination tiers on the 575-patient RNA cohort (see Figure 2).

### Table 2.1 · Snooping Null, Multi-Cohort Survival, Batch Confounding & Network Checks

| Check / Cohort | Paper Claim | RNA-Seq (N = 575) | All PT WGS-Pref (N = 577) | Assessment |
| --- | --- | --- | --- | --- |
| **Table S1 5→2 Merge Null** | 326 vs. 207 p = 0.0067 (N = 533) | 8 documented merges: **0.03692** | 15-merge sensitivity: **0.06086** (Bonf **0.1005**) | Sensitive to search scope |
| **Unsupervised PAM k = 2 OS** | Two prognostic enterotypes | LR **p = 0.654**; Adj HR **0.985** (p = 0.950, N = 561) | LR **p = 0.642**; Adj HR **0.666** (p = 0.228, N = 563) | No detected OS gap |
| **15-Merge Perm Snooping Test** | Outcome-guided 5→2 merge | Obs min p = 0.267; **perm p = 0.817** | Obs min p = 0.429; **perm p = 0.940** | No signal under perm |
| **PAM k = 2 vs. Batch / Strategy** | Tissue enterotypes | Platform χ² = **75.45** (p = 3.8×10⁻¹⁸) | 1,050 PT rows (desc.): χ² = **451.53** (3.4×10⁻¹⁰⁰) | Severe batch confounding |
| **Headline Phyla Adjusted Cox** | Prot 0.0025, Firm 0.035, Bact 0.048 | Prot **0.165**, Firm **0.930**, Bact **0.409** | Prot **0.310**, Firm **0.590**, Bact **0.510** | 0 / 3 phyla replicate |
| **All 5 Linearized Voom Tiers** | Prognostic clusters hold | Full 0.631, Likely 0.187, PC 0.576 | All-Put **0.843**, Most-Str **0.176** (1/9 named) | No detected OS gap (RNA) |
| **575-RNA 33-Phyla Networks** | 88.4% & 87.0% negative edges | Clust 0 (N = 473): **16/171 (9.4%) P / 14.0% S** | Clust 1 (N = 102): **15/122 (12.3%) P / 10.9% S** | 86%–91% positive (sign swap) |

### 1. Survival-Informed 5→2 Cluster Merging Multiplicity Audit
- **Question answered:** How robust is the paper's log-rank p = 0.0067 (326 vs. 207, N = 533) once multiplicity from survival-informed merging of 5 initial clusters into 2 is accounted for?
- **What we found:** Using the exact cluster counts from Supplementary Table S1 (240, 71, 96, 86, 40), a 50,000-replicate correlated Gaussian null yields **0.03692** across the **8 documented Supplementary Table S1 merges**, versus **0.06086** (Bonferroni = **0.1005**) under an **expanded 15-bipartition sensitivity analysis** over all non-empty 5-into-2 splits. Searching all 15 bipartitions is a sensitivity bound rather than proof of the authors' actual search history, and selection alone does not establish zero true survival difference. Running exact PAM k = 5 followed by a 300-permutation 15-merge snooping test on our overlapping linked cohorts yields snooping-adjusted p = **0.817** (RNA-Seq N = 575), **0.940** (All PT N = 577), and **0.937** (Filename-Only N = 267; adjusted PAM k = 2 HR = 1.502, p = 0.397, N = 265).

### 2. Batch Confounding, Phylum Cox Models & 5-Tier Decontamination
- **Assay & platform confounding:** Exact PAM k = 2 on the 4 dominant phyla tracks WGS vs. RNA-Seq with χ² = **451.53** (p = 3.35×10⁻¹⁰⁰) across all 1,050 repeated primary tumor rows (treated as descriptive because repeated aliquots from the same patients are included), and remains strongly associated in deduplicated All PT (N = 577, χ² = 316.13, p = 1.01×10⁻⁷⁰) and Filename-Only (N = 267, χ² = 194.76). Within the deduplicated RNA-Seq cohort (N = 575), PAM k = 2 tracks Illumina HiSeq vs. Illumina GA (χ² = **75.45**, p = 3.75×10⁻¹⁸). Strong batch associations indicate heavy confounding without excluding biological contributions.
- **Phylum & Voom-tier survival:** Neither unadjusted nor full-adjusted Cox models replicate any of the 3 headline phyla across any linked cohort (RNA-Seq N = 561 full-adj: *Proteobacteria* p = 0.165, *Firmicutes* p = 0.930, *Bacteroidetes* p = 0.409). Linearizing (2ˣ) all 5 Poore Voom-SNM decontamination tiers on the 575-patient RNA cohort yields no detected PAM k = 2 OS difference at any tier (p = 0.176–0.843), while `Plate-Center`/`All-Putative` drop 5/9 named biomarker genera and `Most-Stringent` retains only **1/9** (see Figure 2).

### 3. Compositional Network Sign Flip & Scope Boundaries
- **Network sign audit (575-patient RNA cohort):** Computing within-cluster 33-bacterial-phylum correlation networks (`|r| > 0.2`, p < 0.01) on raw relative abundances yields only **16/171 (9.36%) negative** (Pearson) / **14.04% negative** (Spearman) edges in Cluster 0 (N = 473) and **15/122 (12.30%) / 10.95% negative** in Cluster 1 (N = 102)—so the 86%–91% positive range spans both Pearson and Spearman and runs directly opposite the published 88.4% / 87.0% negative claim. Transforming the same counts with centered log-ratio (CLR) changes both the retained edge sets and their signs: **100/159 (62.89%)** negative in Cluster 0, **67/126 (53.17%)** in Cluster 1, and **61.68%** pooled (see Figure 2).
- **Scope qualification:** Because the paper did not deposit its exact 533-sample ID list, we evaluated three overlapping deduplication/linkage definitions (RNA-Seq N = 575, All PT WGS-pref N = 577, Filename-Only N = 267). These overlapping cohorts, the 575-patient RNA network checks, and the five Voom-SNM filtering checks provide sensitivity coverage rather than independent replications.

### Figure 2 · CLR Network Sign Flip & Biomarker Attrition (575-Patient RNA Cohort)

![Figure 2 · CLR Network Sign Flip & Biomarker Attrition (575-Patient RNA Cohort)](./figures/fig2_layer2_clr_and_biomarkers.png)

*Left: In the 575-patient RNA cohort, CLR alters retained edge sets (Cluster 0: 171→159; Cluster 1: 122→126) and shifts negative edge share from 5.6%–12.3% to 53.2%–62.9%. Right: Only 1/9 named biomarkers survives Most-Stringent filtering, and PAM-2 detects no survival gap (p=0.18–0.84) at any tier.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All 202 computed metrics below are deterministically reproduced offline by `uv run --frozen python case_08/reproduce_audit.py` (`audit_metrics.json`) using unmodified Poore Kraken matrices and UCSC Xena TCGA-COAD/READ clinical/survival files in `data/case_08/` (SHA-256 checksums pinned in `data_manifest.json`).

### 1. Input Artifacts & Cohort Linkage
- **Manuscript:** Xu et al., *Frontiers in Microbiology* 14:1100873 (2023), DOI `10.3389/fmicb.2023.1100873`, PMCID `PMC10072283` (unretracted).
- **Linkage:** 289 exact Poore `filename` TCGA barcodes + tiered clinical-signature matching link 600/617 CRC cases with OS (`linkage_signature_benchmark_precision` = 0.996377, 276 matched). Three unified `OS.time > 0` cohorts: RNA-Seq unique (N = 575, 122 deaths, N = 561 full-adj), All PT unique WGS-pref (N = 577, 123 deaths, N = 563 full-adj), Filename-Only (N = 267, 53 deaths, N = 265 full-adj), plus All un-deduplicated PT (N = 1,050).

### 2. Model Specifications
- **Clustering & survival:** Exact PAM k = 2 & k = 5 on the 4 dominant phyla; log-rank & `CoxPHFitter(penalizer=0.0 -> 0.1)`; 50,000-replicate correlated Gaussian null (`seed=2024`) on Table S1 sizes `(240, 71, 96, 86, 40)`; 300-permutation 15-merge snooping test (`seed=7`).
- **Networks & decontamination:** Within-cluster & pooled 33-bacterial-phylum (`k__Bacteria`) and all-37-phylum Pearson, Spearman, and CLR Pearson networks (`|r| > 0.2`, p < 0.01); linearized (2ˣ) PAM k = 2 across all 5 Poore Voom-SNM tiers.

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_08
uv run --frozen python case_08/reproduce_audit.py
uv run --frozen python case_08/make_figures.py
```

### Table 3.1 · Cohort Linkage, Deduplication Denominators & Network Provenance

| Cohort / Analysis Unit | Unit & Denominator | Metric Key(s) | Analytical Role |
| --- | --- | --- | --- |
| TCGA-COAD/READ clinical linkage | 600 / 617 Poore CRC cases linked to Xena OS (benchmark precision 99.64%, 276/289) | `linkage_total_crc_cases_in_poore`, `linkage_linked_crc_cases_with_os`, `linkage_signature_benchmark_precision` | Deterministic patient linkage across filename barcodes + clinical signatures |
| RNA-Seq unique cohort (`OS.time > 0`) | N = 575 unique patients (122 deaths; N = 561 complete-case full-adjusted Cox) | `rna575_n`, `rna575_pam2_full_adj_n` | Primary single-assay PAM k = 2, phylum Cox, platform χ², & 5-tier Voom audit |
| All PT WGS-preferred & Filename-Only | All PT: N = 577 (123 deaths, 563 adj.); Filename-Only: N = 267 (53 deaths, 265 adj.) | `all577_n`, `all577_deaths`, `all577_pam2_full_adj_n`, `fn267_n`, `fn267_deaths`, `fn267_pam2_full_adj_n` | Cross-deduplication robustness verification of null survival & 15-merge snooping |
| Un-deduplicated primary tumors | N = 1,050 CRC primary tumor aliquots (WGS + RNA-Seq) | `all_pt_n_samples`, `all_pt_chi2_pam2_vs_strategy` | PAM k = 2 vs. sequencing strategy (WGS vs. RNA-Seq) confounding check |
| Within-cluster bacterial networks | 33 bacterial phyla (`k__Bacteria`): Cluster 0 (N = 473), Cluster 1 (N = 102) | `net_cluster0_bact33_n_samples`, `net_cluster0_bact33_n_phyla`, `net_cluster0_bact33_raw_pearson_edges`, `net_cluster0_bact33_clr_pearson_edges` | Raw relative-abundance vs. CLR Pearson/Spearman network sign-flip verification |

### Table 3.2 · Multi-Cohort Survival, Batch & Network Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification / Notes |
| --- | --- | --- | --- |
| Table S1 50k correlated null (8 doc. / 15 sensitivity) | `table_s1_p_min_le_00067_given_8_merges` / `table_s1_p_min_le_00067_given_15_merges` | 0.036920 / 0.060860 | Bonferroni(15) = 0.100500 (N = 533, split 326 vs. 207) |
| RNA-Seq PAM k = 2 OS (unadj → full-adj) | `rna575_pam2_logrank_p` / `rna575_pam2_full_adj_hr` (`rna575_pam2_full_adj_p`) | 0.653645 / 0.984752 (0.949899) | N = 575 (122 deaths); 15-merge perm p = 0.816667 |
| All PT & Filename-Only PAM k = 2 OS | `all577_pam2_logrank_p` / `fn267_pam2_logrank_p` | 0.641932 / 0.572492 | Adj HR/p: 0.665555/0.227515 (563/577); 1.502297/0.396683 (265/267) |
| PAM k = 2 vs. Strategy (desc.) & Platform | `all_pt_chi2_pam2_vs_strategy` / `rna575_chi2_pam2_vs_platform` | 451.53 / 75.45 | p = 3.35 × 10⁻¹⁰⁰ (1,050 repeated rows) / p = 3.75 × 10⁻¹⁸ (575 RNA) |
| Headline phyla full-adj Cox p (RNA N = 561) | `rna575_proteobacteria_full_p` / `rna575_firmicutes_full_p` / `rna575_bacteroidetes_full_p` | 0.164956 / 0.929620 / 0.409345 | All PT (N = 563): 0.310 / 0.590 / 0.510 |
| 575-RNA 33-phyla neg edge share (Raw → CLR) | `net_cluster0_bact33_raw_pearson_neg_prop` / `net_pooled_bact33_clr_pearson_neg_prop` | 0.093567 (16/171) / 0.616766 (61.7%) | Clust 0 CLR 100/159 (62.9%); Clust 1 raw 15/122 (12.3%) → CLR 67/126 (53.2%) |
| Voom-SNM PAM k = 2 OS p & named biomarkers (of 9) | `voom_all_putative_pam2_logrank_p` / `voom_most_stringent_named_biomarker_genera_retained_of_9` | 0.842988 / 1 (of 9) | Full 0.631 (9/9), Likely 0.187 (9/9), PC 0.576 (4/9), Most-Str 0.176 (1/9) |
