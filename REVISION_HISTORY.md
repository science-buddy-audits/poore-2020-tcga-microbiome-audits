# Revision History & Amendment Log (`poore_2020`)

Original study selection details are preserved in [`PREREGISTRATION.md`](./PREREGISTRATION.md).

## Public Releases (`science-buddy-audits/poore-2020-tcga-microbiome-audits`)

- **Rev. 1 (2026-12-26):** Initial public release of 12 audit dossiers covering the retracted Poore et al. (2020) seed paper (`case_00_seed/`), 9 downstream TCGA-reusing studies (`case_01`–`case_09`), and 2 non-TCGA control studies (`case_10`–`case_11`).
- **Rev. 2 — Traceable Publication Rollout (2026-12-29):** Upgraded all 12 dossiers (`case_00`–`case_11`) to the traceable publication standard:
  - Modularized `reproduce_audit.py` across all 12 dossiers with explicit `DATA_DIR` support, deterministic seeds, reviewed flat scalar `audit_metrics.json` registries (zero nested dicts/lists or unreviewed string fields), and allowlisted `intermediate_results.json` summaries.
  - Added canonical `claims_metadata.json` (`v2.0`), `evidence.json` (`public_evidence_v1`) with verified manuscript comparators, single-unit cohort accounting, canonical single-statement `reproduction_command` bindings, and executable `analysis.ipynb` notebooks for all 12 cases.
  - Added full 12-case traceable verification contracts, `publication_inventory.json` registered-slate/scorecard cross-checks, and standalone `verify_publication.py` (`--with-data --strict-tol`) enforcement.

