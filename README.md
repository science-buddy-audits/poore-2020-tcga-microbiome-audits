# Poore et al. (2020) TCGA Microbiome Reproducibility Audits

Independent computational reproducibility audits of the retracted Poore et al. (2020) Nature seed dataset and downstream studies citing or reusing its TCGA microbiome matrices.

**Seed Reference:** Poore et al., Nature (2020) — Retracted June 26, 2024 · DOI: [10.1038/s41586-020-2095-1](https://doi.org/10.1038/s41586-020-2095-1) · Retraction: [10.1038/s41586-024-07656-x](https://doi.org/10.1038/s41586-024-07656-x)

## Audited Cases

| Case | Paper | Verdict | Key Finding | Artifacts |
| --- | --- | --- | --- | --- |
| `case_00` | [Poore et al., Nature (2020) · Retracted June 26, 2024 (doi:10.1038/s41586-024-07656-x)](https://doi.org/10.1038/s41586-020-2095-1) | **INVALIDATED** | Voom-SNM Zero-Cell Leakage: `MCC 0.764 / 0.548` | [Brief](./case_00_seed/README.md) · [PDF](./case_00_seed/case_00_poore_2020_audit_brief.pdf) · [Code](./case_00_seed/reproduce_audit.py) · [Metrics](./case_00_seed/audit_metrics.json) · [Notebook](./case_00_seed/explore.ipynb) |
| `case_01` | [Chen et al., Frontiers in Molecular Biosciences (2020) · Unretracted](https://doi.org/10.3389/fmolb.2020.604794) | **INVALIDATED** | Exact Table S1/S2 kNN Drop: `0.804→0.363 / 0.889→0.562` | [Brief](./case_01/README.md) · [PDF](./case_01/case_01_audit_brief.pdf) · [Code](./case_01/reproduce_audit.py) · [Metrics](./case_01/audit_metrics.json) · [Notebook](./case_01/explore.ipynb) |
| `case_02` | [Microbiology Spectrum (2023) · Unretracted](https://doi.org/10.1128/spectrum.00904-23) | **INVALIDATED** | Core Code Defects: `4 Verified` | [Brief](./case_02/README.md) · [PDF](./case_02/case_02_audit_brief.pdf) · [Code](./case_02/reproduce_audit.py) · [Metrics](./case_02/audit_metrics.json) · [Notebook](./case_02/explore.ipynb) |
| `case_03` | [Microbial Cell (2024) · Unretracted](https://doi.org/10.15698/mic2024.02.813) | **FRAGILE** | Lachnoclostridium × M1 (n=138): `r = +0.307 → +0.001` | [Brief](./case_03/README.md) · [PDF](./case_03/case_03_audit_brief.pdf) · [Code](./case_03/reproduce_audit.py) · [Metrics](./case_03/audit_metrics.json) · [Notebook](./case_03/explore.ipynb) |
| `case_04` | [Frontiers in Oncology (2022) · Unretracted](https://doi.org/10.3389/fonc.2022.892207) | **INVALIDATED** | Basal Gradient in RNA-Seq (n=157): `ρ = +0.51 to +0.65` | [Brief](./case_04/README.md) · [PDF](./case_04/case_04_audit_brief.pdf) · [Code](./case_04/reproduce_audit.py) · [Metrics](./case_04/audit_metrics.json) · [Notebook](./case_04/explore.ipynb) |
| `case_05` | [Li et al., iMeta (2023) · Unretracted](https://doi.org/10.1002/imt2.102) | **INVALIDATED** | 105 Absent Genera Alone (zb_PR): `AUC = 1.000 vs. MS1` | [Brief](./case_05/README.md) · [PDF](./case_05/case_05_audit_brief.pdf) · [Code](./case_05/reproduce_audit.py) · [Metrics](./case_05/audit_metrics.json) · [Notebook](./case_05/explore.ipynb) |
| `case_06` | [Journal of Translational Medicine (2023) · Unretracted](https://doi.org/10.1186/s12967-023-04582-w) | **INVALIDATED** | 100-Perm Cardinality-Matched Null: `Median C = 0.8864` | [Brief](./case_06/README.md) · [PDF](./case_06/case_06_audit_brief.pdf) · [Code](./case_06/reproduce_audit.py) · [Metrics](./case_06/audit_metrics.json) · [Notebook](./case_06/explore.ipynb) |
| `case_07` | [Zhou et al., Microbiology Spectrum (2023) · Unretracted](https://doi.org/10.1128/spectrum.03738-22) | **INVALIDATED** | Leaky vs. Nested 5-Fold RF AUC: `0.835 → 0.587` | [Brief](./case_07/README.md) · [PDF](./case_07/case_07_audit_brief.pdf) · [Code](./case_07/reproduce_audit.py) · [Metrics](./case_07/audit_metrics.json) · [Notebook](./case_07/explore.ipynb) |
| `case_08` | [Xu et al., Frontiers in Microbiology (2023) · Unretracted](https://doi.org/10.3389/fmicb.2023.1100873) | **INVALIDATED** | Post-Hoc 5→2 Cluster Merge Null: `P = 0.0605 (Bonf. 0.101)` | [Brief](./case_08/README.md) · [PDF](./case_08/case_08_audit_brief.pdf) · [Code](./case_08/reproduce_audit.py) · [Metrics](./case_08/audit_metrics.json) · [Notebook](./case_08/explore.ipynb) |
| `case_09` | [Kim et al., Cancer Cell International (2022) · Unretracted](https://doi.org/10.1186/s12935-022-02554-6) | **FRAGILE** | Oral Genera & Host Signature: `4 / 4 & 12 / 12 Survive` | [Brief](./case_09/README.md) · [PDF](./case_09/case_09_audit_brief.pdf) · [Code](./case_09/reproduce_audit.py) · [Metrics](./case_09/audit_metrics.json) · [Notebook](./case_09/explore.ipynb) |
| `case_10` | [Kartal et al., Gut (2022) · Unretracted (Non-TCGA Control)](https://doi.org/10.1136/gutjnl-2021-324755) | **FRAGILE** | Leak-Free Discovery & Specificity: `AUC 0.836 (SIAMCAT) · FPR 0.68%` | [Brief](./case_10/README.md) · [PDF](./case_10/case_10_audit_brief.pdf) · [Code](./case_10/reproduce_audit.py) · [Metrics](./case_10/audit_metrics.json) · [Notebook](./case_10/explore.ipynb) |
| `case_11` | [The ISME Journal (2021) · Unretracted (Non-TCGA Control)](https://doi.org/10.1038/s41396-021-01016-7) | **INVALIDATED** | Authors' Saved Combined .RData: `AUC 0.9261 vs. 0.9474 MAGs` | [Brief](./case_11/README.md) · [PDF](./case_11/case_11_audit_brief.pdf) · [Code](./case_11/reproduce_audit.py) · [Metrics](./case_11/audit_metrics.json) · [Notebook](./case_11/explore.ipynb) |

## Quickstart (Reproduce Everything with `uv`)

This repository stores **no raw third-party datasets** in Git. All public source datasets are fetched deterministically with SHA-256 verification via `download_data.py` + `data_manifest.json`, and executed in a locked [`uv`](https://docs.astral.sh/uv/) environment.

```bash
# 1. Sync the exact locked Python environment
uv sync --frozen

# 2. Download & SHA-256 verify public raw datasets into ./data/ (gitignored)
uv run python download_data.py

# 3. Reproduce any case deterministically
uv run python case_00_seed/reproduce_audit.py
```

To verify existing local datasets without re-downloading:

```bash
uv run python download_data.py --verify-only
```

### Pinned Environment

- **Python:** `3.11.11`
- **Core packages:** `lifelines==0.30.3`, `numpy==1.26.4`, `openpyxl==3.1.5`, `pandas==2.2.0`, `pypdf==6.1.1`, `rdata==1.1.0`, `scikit-learn==1.7.0`, `scipy==1.16.0`, `statsmodels==0.15.0`

## Scope & Corrections

- **Independent computational reproducibility audit:** All analyses in this repository are independent, non-commercial computational reproducibility checks executed solely on publicly available datasets, published supplementary tables, and public author code repositories. Findings evaluate specific methodological claims and computational outputs as published; they do not allege intent or misconduct.
- **Errata & author right-of-reply:** If you are an author, editor, or reader who identifies a factual error, alternative preprocessing convention, missing covariate, or newly released data/code that changes any result above, please open a **GitHub Issue** (or Pull Request) in this repository. Verified corrections and author responses are incorporated transparently and logged in Git history.
- **License:** Code is licensed under **MIT** and audit briefs/figures under **CC-BY-4.0** (see [`LICENSE`](./LICENSE)).
