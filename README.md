# Poore et al. (2020) TCGA Microbiome Reproducibility Audits

Independent computational reproducibility audits of the retracted Poore et al. (2020) Nature seed dataset, nine downstream studies reusing its TCGA microbiome matrices, and two non-TCGA control studies.

**Seed Reference:** Poore et al., Nature (2020) — Retracted June 26, 2024 · DOI: [10.1038/s41586-020-2095-1](https://doi.org/10.1038/s41586-020-2095-1) · Retraction: [10.1038/s41586-024-07656-x](https://doi.org/10.1038/s41586-024-07656-x)

**Documentation:** [Methodology & Decision Rules](./METHODOLOGY.md) · [Registration Record](./PREREGISTRATION.md) · [Revision History](./REVISION_HISTORY.md)

## Audited Cases

| Case | Paper | Journal | Impact Factor | Verdict | Key Finding | Artifacts |
| --- | --- | --- | ---: | --- | --- | --- |
| `case_00` | [Poore et al., Nature (2020) · Retracted June 26, 2024 (doi:10.1038/s41586-024-07656-x)](https://doi.org/10.1038/s41586-020-2095-1) | Nature | 56.1 | **INVALIDATED** | Cancer labels leaked into adjusted empty cells and fake control columns during normalization, while sequencing-center and lab-batch differences outweigh cancer type and break cross-center testing. | [Brief](./case_00_seed/README.md) · [PDF](./case_00_seed/case_00_poore_2020_audit_brief.pdf) · [Code](./case_00_seed/reproduce_audit.py) · [Metrics](./case_00_seed/audit_metrics.json) · [Evidence](./case_00_seed/evidence.json) · [Intermediates](./case_00_seed/intermediate_results.json) · [Claims](./case_00_seed/claims_metadata.json) · [Analysis](./case_00_seed/analysis.ipynb) · [Explore](./case_00_seed/explore.ipynb) |
| `case_01` | [Chen et al., Frontiers in Molecular Biosciences (2020) · Unretracted](https://doi.org/10.3389/fmolb.2020.604794) | Frontiers in Molecular Biosciences | 4.4 | **INVALIDATED** | Independent patient-grouped refits without oversampling drop nearest-neighbor MCC scores by 37%–55%, replacing nonzero counts with training-fold medians while retaining SHOGUN-Voom values at raw-zero positions still classifies 32 cancers above binary presence, and both pipelines collapse on held-out sequencing centers and same-patient DNA. | [Brief](./case_01/README.md) · [PDF](./case_01/case_01_audit_brief.pdf) · [Code](./case_01/reproduce_audit.py) · [Metrics](./case_01/audit_metrics.json) · [Evidence](./case_01/evidence.json) · [Intermediates](./case_01/intermediate_results.json) · [Claims](./case_01/claims_metadata.json) · [Analysis](./case_01/analysis.ipynb) · [Explore](./case_01/explore.ipynb) |
| `case_02` | [Yue et al., Microbiology Spectrum (2023) · Unretracted](https://doi.org/10.1128/spectrum.00904-23) | Microbiology Spectrum | 4.1 | **INVALIDATED** | Four line-level defects in the authors' public code—a hardcoded mediation loop repeating one pair 741 times, outcome-informed pre-split normalization, explicit fold-5 selection, and 9 misspelled contaminant entries—plus a 24.2× stronger collection-site association invalidate the computational claims. | [Brief](./case_02/README.md) · [PDF](./case_02/case_02_audit_brief.pdf) · [Code](./case_02/reproduce_audit.py) · [Metrics](./case_02/audit_metrics.json) · [Evidence](./case_02/evidence.json) · [Intermediates](./case_02/intermediate_results.json) · [Claims](./case_02/claims_metadata.json) · [Analysis](./case_02/analysis.ipynb) · [Explore](./case_02/explore.ipynb) |
| `case_03` | [Shi et al., Microbial Cell (2024) · Unretracted](https://doi.org/10.15698/mic2024.02.813) | Microbial Cell | 4.1 | **FRAGILE** | An independently constructed 297-gene human immune proxy survival model retains above-chance internal cross-validation discrimination, but headline RNA-based microbe-immune links attenuate in paired DNA from matched patients and most headline bacteria are flagged as candidate contaminants. | [Brief](./case_03/README.md) · [PDF](./case_03/case_03_audit_brief.pdf) · [Code](./case_03/reproduce_audit.py) · [Metrics](./case_03/audit_metrics.json) · [Evidence](./case_03/evidence.json) · [Intermediates](./case_03/intermediate_results.json) · [Claims](./case_03/claims_metadata.json) · [Analysis](./case_03/analysis.ipynb) · [Explore](./case_03/explore.ipynb) |
| `case_04` | [Bard et al., Frontiers in Oncology (2022) · Unretracted](https://doi.org/10.3389/fonc.2022.892207) | Frontiers in Oncology | 3.4 | **INVALIDATED** | The three bacteria highlighted across basal head-and-neck tumor subtypes correlate strongly in RNA counts (+0.51 to +0.57 raw; +0.56 to +0.65 Voom) but fail to reproduce in matched DNA from 157 paired tumors (157/157 same sample UUID, 0/157 same aliquot or center), while HPV replicates in both. | [Brief](./case_04/README.md) · [PDF](./case_04/case_04_audit_brief.pdf) · [Code](./case_04/reproduce_audit.py) · [Metrics](./case_04/audit_metrics.json) · [Evidence](./case_04/evidence.json) · [Intermediates](./case_04/intermediate_results.json) · [Claims](./case_04/claims_metadata.json) · [Analysis](./case_04/analysis.ipynb) · [Explore](./case_04/explore.ipynb) |
| `case_05` | [Li et al., iMeta (2023) · Expression of Concern (2024, doi:10.1002/imt2.255)](https://doi.org/10.1002/imt2.102) | iMeta | 44.4 | **INVALIDATED** | 105 bacterial genera with zero raw detections in all 77 adrenal tumors rank the Putative cluster labels at AUC 1.000 (73/77 PAM agreement), while raw counts show non-significant survival splits in 14 of 15 clustering specs and drop the fixed 15-genus model to near-chance CV AUC 0.529. | [Brief](./case_05/README.md) · [PDF](./case_05/case_05_audit_brief.pdf) · [Code](./case_05/reproduce_audit.py) · [Metrics](./case_05/audit_metrics.json) · [Evidence](./case_05/evidence.json) · [Intermediates](./case_05/intermediate_results.json) · [Claims](./case_05/claims_metadata.json) · [Analysis](./case_05/analysis.ipynb) · [Explore](./case_05/explore.ipynb) |
| `case_06` | [Zhou et al., Journal of Translational Medicine (2023) · Unretracted](https://doi.org/10.1186/s12967-023-04582-w) | Journal of Translational Medicine | 9.7 | **INVALIDATED** | Zero of 1,553 blood microbial groups survive BH-FDR correction, 60 of 100 modified shuffled-survival stress runs match or exceed the published in-sample C-index, and 5×5 patient-grouped nested CV refits drop to below-0.50 point estimates. | [Brief](./case_06/README.md) · [PDF](./case_06/case_06_audit_brief.pdf) · [Code](./case_06/reproduce_audit.py) · [Metrics](./case_06/audit_metrics.json) · [Evidence](./case_06/evidence.json) · [Intermediates](./case_06/intermediate_results.json) · [Claims](./case_06/claims_metadata.json) · [Analysis](./case_06/analysis.ipynb) · [Explore](./case_06/explore.ipynb) |
| `case_07` | [Zhou et al., Microbiology Spectrum (2023) · Unretracted](https://doi.org/10.1128/spectrum.03738-22) | Microbiology Spectrum | 4.1 | **INVALIDATED** | In Python reconstructions on overlapping 3-year cohorts (DFI N=105, PFI N=182), pre-split selection lets shuffled labels score 0.856 while training-fold selection drops to 0.587; 34 noise variables reach 0.82–0.97 fitted survival AUROCs before falling to 0.44–0.52 held-out; and no recurrence microbial difference was detected. | [Brief](./case_07/README.md) · [PDF](./case_07/case_07_audit_brief.pdf) · [Code](./case_07/reproduce_audit.py) · [Metrics](./case_07/audit_metrics.json) · [Evidence](./case_07/evidence.json) · [Intermediates](./case_07/intermediate_results.json) · [Claims](./case_07/claims_metadata.json) · [Analysis](./case_07/analysis.ipynb) · [Explore](./case_07/explore.ipynb) |
| `case_08` | [Xu et al., Frontiers in Microbiology (2023) · Unretracted](https://doi.org/10.3389/fmicb.2023.1100873) | Frontiers in Microbiology | 5.8 | **INVALIDATED** | Survival-informed 5-to-2 cluster merging is sensitive to search scope (0.03692 for 8 documented merges; 0.06086 across all 15 bipartitions), unsupervised 2-group clustering showed no detectable survival difference while tracking assay and platform, 0/3 phyla replicated, and raw 575-patient RNA networks were 86%–91% positive. | [Brief](./case_08/README.md) · [PDF](./case_08/case_08_audit_brief.pdf) · [Code](./case_08/reproduce_audit.py) · [Metrics](./case_08/audit_metrics.json) · [Evidence](./case_08/evidence.json) · [Intermediates](./case_08/intermediate_results.json) · [Claims](./case_08/claims_metadata.json) · [Analysis](./case_08/analysis.ipynb) · [Explore](./case_08/explore.ipynb) |
| `case_09` | [Kim et al., Cancer Cell International (2022) · Unretracted](https://doi.org/10.1186/s12935-022-02554-6) | Cancer Cell International | 7.0 | **FRAGILE** | All four oral-enriched genera and 12/12 oral host gene hits hold after adjustment, whereas non-oral Clostridium tracks HPV, marine Pseudoalteromonas shows strong sequencing-center batch sensitivity and model-dependent contrasts, non-oral host gene hits drop sharply, and 100% of DNA patients overlap RNA patients. | [Brief](./case_09/README.md) · [PDF](./case_09/case_09_audit_brief.pdf) · [Code](./case_09/reproduce_audit.py) · [Metrics](./case_09/audit_metrics.json) · [Evidence](./case_09/evidence.json) · [Intermediates](./case_09/intermediate_results.json) · [Claims](./case_09/claims_metadata.json) · [Analysis](./case_09/analysis.ipynb) · [Explore](./case_09/explore.ipynb) |
| `case_10` | [Kartal et al., Gut (2022)](https://doi.org/10.1136/gutjnl-2021-324755) | Gut | 24.6 | **FRAGILE** | Model 1 (0.836 Spanish; 0.784 German; 13.42% external flags) and Model 2 (0.711 Spanish; 0.708 German; 0.68% external flags) represent distinct trade-offs; neither achieves both headline numbers, both drop sharply in non-jaundiced patients, and neither shows a clear gain over a continuous blood test under the tested combination rule. | [Brief](./case_10/README.md) · [PDF](./case_10/case_10_audit_brief.pdf) · [Code](./case_10/reproduce_audit.py) · [Metrics](./case_10/audit_metrics.json) · [Evidence](./case_10/evidence.json) · [Intermediates](./case_10/intermediate_results.json) · [Claims](./case_10/claims_metadata.json) · [Analysis](./case_10/analysis.ipynb) · [Explore](./case_10/explore.ipynb) |
| `case_11` | [Zhu et al., The ISME Journal (2021) · Unretracted Independent Control](https://doi.org/10.1038/s41396-021-01016-7) | The ISME Journal | 10.2 | **FRAGILE** | Within-cohort three-group gut differences across Hainan participants hold up (adjusted R² = 0.0625, p = 0.0025, N = 162), but the deposited combined model (2-fold CV, 8,044 features, AUROC 0.9261) leaves the claimed 32-biomarker 0.9808 model unverified under unequal evaluation designs, and healthy Hainan controls separate from external healthy controls at AUROC 0.9990. | [Brief](./case_11/README.md) · [PDF](./case_11/case_11_audit_brief.pdf) · [Code](./case_11/reproduce_audit.py) · [Metrics](./case_11/audit_metrics.json) · [Evidence](./case_11/evidence.json) · [Intermediates](./case_11/intermediate_results.json) · [Claims](./case_11/claims_metadata.json) · [Analysis](./case_11/analysis.ipynb) · [Explore](./case_11/explore.ipynb) |

*Impact Factors reflect 2025 Clarivate Journal Citation Reports (JCR) 2-year JIFs.*

## Quickstart (Verify & Reproduce with `uv`)

**Prerequisites:** [`git`](https://git-scm.com/), [`uv`](https://docs.astral.sh/uv/), and Python `3.11` (`.python-version` selects `3.11`; tested on `3.11.11` and `3.11.12`). This repository stores **no raw third-party datasets** in Git. Downloads are deduplicated via SHA-256 hardlinks (`~2.5 GB` for `case_00`; `~3.3 GB` for the full cluster).

### 1. Offline Static Verification (Fastest — No Raw Data Download Required)

Validates lockfile consistency, recursive public schemas, claim-to-metric bindings, figure manifests, and PDF/notebook hygiene in seconds:

```bash
uv lock --check
uv sync --frozen
uv run --frozen python verify_publication.py
```

### 2. Single-Case Online Reproduction (Downloads Upstream Data + Isolated Replay)

Requires internet access to fetch SHA-256 verified upstream datasets into `./data/` (gitignored), then executes `reproduce_audit.py`, notebooks, and `make_figures.py` inside a temporary isolated copy (leaving your tracked checkout untouched):

```bash
uv run --frozen python download_data.py --case case_04
uv run --frozen python verify_publication.py --case case_04 --with-data
```

To fetch all cases, resume an interrupted download, verify local checksums without re-downloading, or regenerate a case script directly in-place:

```bash
# Download all cases (or resume after transient HTTP/network errors)
uv run --frozen python download_data.py

# Verify existing local datasets against SHA-256 manifest without re-downloading
uv run --frozen python download_data.py --verify-only

# Optional: execute a case script directly (regenerates tracked JSON outputs in-place)
uv run --frozen python case_00_seed/reproduce_audit.py
```

### Pinned Environment & Determinism

- **Python:** `3.11` (`.python-version` specifies `3.11`; `requires-python = ">=3.11,<3.14"`; verified on Python `3.11.11` and `3.11.12` on macOS `arm64`).
- **Pinned packages:** `lifelines==0.30.3`, `matplotlib==3.11.2`, `numpy==2.4.6`, `openpyxl==3.1.5`, `pandas==2.3.3`, `pillow==11.2.1`, `pypdf==6.1.1`, `rdata==1.1.0`, `scikit-learn==1.7.0`, `scipy==1.16.0`, `statsmodels==0.15.0`
- **Determinism & tolerances:** `verify_publication.py --with-data` enforces `locked_env_abs_tol` (`1e-6`) on the reference Python 3.11 `arm64` environment (or when `--strict-tol` is passed) and `cross_platform_abs_tol` (`1e-4`) across other CPU/BLAS architectures, with exact equality on integer counts.

## Scope & Corrections

- **Independent computational reproducibility audit:** All analyses in this repository are independent, non-commercial computational reproducibility checks executed solely on publicly available datasets, published supplementary tables, and public author code repositories. Findings evaluate specific methodological claims and computational outputs as published; they do not allege intent or misconduct.
- **Errata & author right-of-reply:** If you are an author, editor, or reader who identifies a factual error, alternative preprocessing convention, missing covariate, or newly released data/code that changes any result above, please open a **GitHub Issue** (or Pull Request) in this repository. Verified corrections and author responses are incorporated transparently and logged in Git history.
- **License:** Code is licensed under **MIT** and audit briefs/figures under **CC-BY-4.0** (see [`LICENSE`](./LICENSE)).
