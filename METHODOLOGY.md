# Retracted-Seed Citation-Cascade Audit Methodology & Governance (`poore_2020`)

This document specifies the scientific methodology, study selection rules, analytical taxonomy, verdict criteria, numerical tolerances, and amendment governance for the **`poore-2020-tcga-microbiome-audits`** repository.

- **Pre-Execution Study Slate & Scope:** [`PREREGISTRATION.md`](./PREREGISTRATION.md) (retracted Poore et al., *Nature* 2020 seed dataset, 9 downstream studies reusing its TCGA microbiome matrices, and 2 non-TCGA control studies).
- **Amendments & Revision Log:** [`REVISION_HISTORY.md`](./REVISION_HISTORY.md).

---

## 1. Purpose & Scope of the Citation-Cascade Audit

On June 26, 2024, *Nature* retracted Poore et al. (2020; DOI `10.1038/s41586-020-2095-1`, retraction DOI `10.1038/s41586-024-07656-x`) following independent demonstrations that its TCGA pan-cancer microbial abundance matrices suffered from severe human-read misalignment, Kraken database contamination, and Voom-SNM normalization artifacts that imprinted batch and cancer-type structure onto non-biological counts.

This repository audits **12 studies** (`100%` substantive adjudication coverage; `0` abstentions):

- **Retracted seed paper (`case_00`, folder `case_00_seed/`):** Direct computational audit of the original Poore et al. (2020) TCGA Kraken and Voom-SNM matrices (`INVALIDATED`).
- **Nine downstream TCGA-reusing studies (`case_01`–`case_09`):** Published studies that directly ingested Poore et al. (2020) TCGA microbial matrices (or BIC/TCMA derivatives) to claim pan-cancer subtype classification, tumor-microbiome-host mediation, prognostic signatures, or immune-microenvironment prediction (`7 INVALIDATED`, `2 FRAGILE`).
- **Two non-TCGA control studies (`case_10`, `case_11`):** Studies citing Poore et al. (2020) while analyzing independent non-TCGA metagenomic cohorts (pancreatic cancer faecal microbiota in `case_10`, Graves' disease gut microbiome in `case_11`), included to evaluate whether audit findings reflect genuine dataset-specific or methodological issues rather than citation association alone (`case_10` `FRAGILE`, `case_11` `INVALIDATED` on independent methodological grounds).
- **Overall outcome summary (`12 / 12` substantively adjudicated):** `0 HOLDS`, `3 FRAGILE` (`case_03`, `case_09`, `case_10`), `9 INVALIDATED` (`case_00`, `case_01`, `case_02`, `case_04`, `case_05`, `case_06`, `case_07`, `case_08`, `case_11`).

---

## 2. Analytical Taxonomy & Verdict Criteria

Every claim, sensitivity challenge, and counterevidence check in `evidence.json` and `claims_metadata.json` is tagged by `analysis_type` and `execution_mode`:

- `original_model_reexecution` / `original_model_refit`: Re-executes the authors' primary pipeline or refits the stated estimator on staged public matrices.
- `saved_prediction_rescoring`: Recomputes performance metrics from author-deposited prediction tables or supplementary score sheets.
- `alternative_specification`: Stress-tests sensitivity to plausible methodological choices (e.g., raw vs. Voom-SNM normalized matrices, batch/center/plate adjustment, decontaminated subsets, non-leaky cross-validation, or independent host-gene baselines).
- `published_summary_recalculation`: Recomputes summary statistics directly from published supplementary tables.
- `simulation`: Evaluates synthetic, permutation, or random-label controls under the same pipeline.
- `static_code_inspection`: Verifies upstream analysis scripts, preprocessing flags, or data-linkage paths.

Verdicts follow the four-category scale used across all audit clusters:
- **`HOLDS`**: Primary empirical claims reproduce from staged public artifacts and remain directionally robust under stress tests.
- **`FRAGILE`**: Headline computations reproduce, but substantive conclusions depend materially on specific modeling assumptions, unadjusted confounders, or partially contaminated/unstable inputs.
- **`INVALIDATED`**: A core headline empirical or validation claim is directly refuted by verified methodological invalidity, severe data-artifact dependence, or data-leakage collapse.
- **`UNDERSPECIFIED_CANNOT_DECIDE` / `UNVERIFIED`**: Primary inputs or comparator bindings are insufficient for substantive adjudication (none in this 12-study cluster).

---

## 3. Data Access, Tolerances & Privacy Boundaries

1. **No raw third-party datasets in Git:** `download_data.py` fetches every public upstream artifact with strict SHA-256 verification against `data_manifest.json`, with bounded retries and exponential backoff on transient HTTP/network errors.
2. **Numerical tolerances & portability limits:**
   - **Reference environment (`uv sync --frozen`, macOS `arm64`, Python 3.11) or `--strict-tol`:** `verify_publication.py --with-data` enforces `locked_env_abs_tol` (`1e-6`) on regenerated JSON metrics and intermediates.
   - **Other CPU/BLAS architectures:** `verify_publication.py --with-data` enforces `cross_platform_abs_tol` (`1e-4`) on regenerated JSON scalars, with exact equality on integer counts. Note that notebook stdout text and decoded figure RGBA pixels are compared exactly against checked-in reference outputs, so font/rendering or BLAS formatting differences on non-reference platforms may still surface during full `--with-data` replay.
3. **Strict recursive allowlists:** Public exports contain only aggregate statistics, provenance, executed notebooks, and 300-DPI figures verified by `verify_publication.py` and GitHub Actions CI. No patient-level records, credentials, or internal orchestration files are published.

