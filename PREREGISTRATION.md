# Study Selection & Scope Record (`poore_2020`)

This document records the 12-study citation-cascade audit slate locked internally prior to publication. *(Historical selection commits reside in the private build repository; future clusters will use a publicly timestamped archival deposit.)*

## 1. Selection Criteria
- **Seed study (`case_00`):** Poore et al., *Nature* (2020; retracted June 26, 2024), whose public TCGA Kraken and Voom-SNM matrices served as the upstream data source.
- **Downstream TCGA-reusing studies (`case_01`–`case_09`):** Peer-reviewed open-access papers (2020–2024) citing Poore et al. (2020) and reusing its TCGA microbiome matrices (or directly derived TCGA microbial abundance tables) with sufficient public data/code to reproduce and stress-test primary claims.
- **Non-TCGA control studies (`case_10`–`case_11`):** Peer-reviewed open-access microbiome studies citing Poore et al. (2020) without reusing the retracted TCGA matrices, included to test whether audit outcomes depend on dataset-specific evidence rather than citation linkage alone.

## 2. Registered 12-Study Audit Slate

| Case | Role | Citation | DOI | PMCID |
| --- | --- | --- | --- | --- |
| `case_00` | Retracted seed | Poore et al., *Nature* (2020) · Retracted 2024 | `10.1038/s41586-020-2095-1` | `PMC7500457` |
| `case_01` | Downstream TCGA | Chen et al., *Frontiers in Molecular Biosciences* (2020) | `10.3389/fmolb.2020.604794` | `PMC7672214` |
| `case_02` | Downstream TCGA | Yue et al., *Microbiology Spectrum* (2023) | `10.1128/spectrum.00904-23` | `PMC10434028` |
| `case_03` | Downstream TCGA | Shi et al., *Microbial Cell* (2024) | `10.15698/mic2024.02.813` | `PMC10876218` |
| `case_04` | Downstream TCGA | Bard et al., *Frontiers in Oncology* (2022) | `10.3389/fonc.2022.892207` | `PMC9326399` |
| `case_05` | Downstream TCGA | Li et al., *iMeta* (2023) · Expression of Concern 2024 | `10.1002/imt2.102` | `PMC10989844` |
| `case_06` | Downstream TCGA | Zhou et al., *Journal of Translational Medicine* (2023) | `10.1186/s12967-023-04582-w` | `PMC10636862` |
| `case_07` | Downstream TCGA | Zhou et al., *Microbiology Spectrum* (2023) | `10.1128/spectrum.03738-22` | `PMC10269859` |
| `case_08` | Downstream TCGA | Xu et al., *Frontiers in Microbiology* (2023) | `10.3389/fmicb.2023.1100873` | `PMC10072283` |
| `case_09` | Downstream TCGA | Kim et al., *Cancer Cell International* (2022) | `10.1186/s12935-022-02554-6` | `PMC8962034` |
| `case_10` | Non-TCGA control | Kartal et al., *Gut* (2022) | `10.1136/gutjnl-2021-324755` | `PMC9185815` |
| `case_11` | Non-TCGA control | Zhu et al., *The ISME Journal* (2021) | `10.1038/s41396-021-01016-7` | `PMC8528855` |

