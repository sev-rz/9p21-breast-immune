# Immune-cold breast cancer and loss of 9p21.3

[![Reproduce](https://github.com/sev-rz/9p21-breast-immune/actions/workflows/reproduce.yml/badge.svg)](https://github.com/sev-rz/9p21-breast-immune/actions/workflows/reproduce.yml)

**Question.** Does loss of chromosome region 9p21.3 (*CDKN2A/B*, *MTAP*, type-I interferon genes) make breast tumours "immune cold", or is the link explained by tumour purity and overall DNA damage?

**Answer.** No detectable effect, in 915 TCGA breast tumours:

- Purity explains most of the immune share: 0.55 of a total R² of 0.67.
- After adjusting for subtype, copy-number burden and purity, 9p21.3 loss changes logit(leukocyte fraction) by 0.06 (95% CI −0.02 to 0.13). The interval does not rule out the pre-registered smallest effect of 0.10, so the study is underpowered, not proof of zero.
- 9p21.3 ranks 104th of 756 regions in a genome-wide scan. The same model does find effects in the positive-control cancers (head and neck, melanoma).

Authors: Sevinch Rakhmon-Zoda (ORCID [0009-0009-5944-4320](https://orcid.org/0009-0009-5944-4320)) and Jenna Khanfar. Course project (CBIO 7102, Fall 2026).

## Publication

None. The code is archived on the Zenodo sandbox, a test service whose DOIs do not resolve at doi.org: [10.5072/zenodo.651477](https://sandbox.zenodo.org/records/651477) (all versions). The submitted report is `reports/pdf/Midterm_Project_Report_Sevinch_Jenna.pdf`. The immune outcome comes from Thorsson et al. (2018), *Immunity* 48:812–830, <https://doi.org/10.1016/j.immuni.2018.03.023>.

## Reproduce the results

Needs [Pixi](https://pixi.prefix.dev/latest/) and an internet connection. Tested on Linux (GitHub Actions) and macOS on Apple silicon. Intel macOS (osx-64) is in the lock file but untested. Windows: use WSL2.

```bash
git clone https://github.com/sev-rz/9p21-breast-immune.git
cd 9p21-breast-immune
pixi install --locked     # exact software versions from pixi.lock
pixi run reproduce        # download data, check checksums, run Snakemake, render the report
```

The Reproduce GitHub Action runs the same commands on a fresh machine on every push. Other tasks: `pixi run download` (data only), `pixi run run-snakemake` (pipeline only), `pixi task list` (all). A container of the same environment: `containers/README.md`.

## Hardware

Measured on 2026-11-29 on an Apple M5 laptop (10 cores, 16 GB RAM), from a fresh clone:

| | |
|---|---|
| Software environment (`.pixi/`) | 2.0 GB disk |
| Raw data (`data/raw/`) | 784 MB disk |
| Processed data and results | 290 MB disk |
| Run time of `pixi run reproduce` | 7 min (4 min 40 s of it downloading) |
| Peak memory (largest step) | 4.5 GB |

On GitHub's Linux runner the Reproduce job takes 4 to 7 minutes. The genome scan (1,000 label shuffles) is the slowest analysis step; for a quick test lower `n_permutations` in `config/config.yaml`.

## Outputs

| Path | Content |
|---|---|
| `reports/9p21-report.html` | The report. Every number, table and figure is computed from `results/` when it renders. |
| `reports/pdf/9p21-report.pdf` | The same report as a PDF (committed) |
| `results/*.csv` | Result tables, one set per analysis script |
| `results/figures/`, `results/tables/`, `results/numbers.tex` | Figures, LaTeX tables and quoted numbers of the submitted report |

Numbers to compare: 915 tumours, R² 0.67 (purity 0.55), adjusted 9p21.3 effect 0.06 (−0.02 to 0.13), rank 104 of 756.

## Method

- Outcome: logit of the leukocyte fraction, estimated from DNA methylation. Exposure: GISTIC call ≤ −1 at *CDKN2A* (320 of 915 tumours).
- Model: `logit(LF) ~ loss + PAM50 subtype + copy-number burden + purity`, least squares with robust (HC3) errors.
- Fixed before the final fits (`docs/PREREGISTRATION.md`): smallest effect of interest 0.10; positive-control cancers LUAD, LUSC, HNSC, SKCM.
- Checks: four rival explanations, 15 model variations, a genome-wide scan, arm-level and band-expression tests, METABRIC and cell lines.

## Data

All data are public and none are stored in this repository. `pixi run download` fetches them and checks their checksums.

- TCGA PanCanAtlas files from the GDC (leukocyte fraction, ABSOLUTE purity, GISTIC copy number)
- cBioPortal study `brca_tcga_pan_can_atlas_2018` (PAM50 subtype, RNA, gene-level copy number); METABRIC and CCLE through the cBioPortal API
- MSigDB 2024.1 C1 chromosome-band gene sets

Links, access date (2026-10-16) and checksums: `metadata/sources.tsv`, `metadata/checksums.sha256`, `metadata/README.md`.

**Data availability.** Every input is openly available from the sources above. Code, environment and workflow are in this repository (release v1.0.3) and archived on the Zenodo sandbox (10.5072/zenodo.651477).

## Repository contents

| Folder | Content |
|---|---|
| `metadata/` | Data sources, checksums, file descriptions |
| `data/raw/`, `data/processed/` | Downloaded and derived data (not in Git) |
| `scripts/` | Analysis code, one script per step (`scripts/README.md`) |
| `workflow/`, `config/` | Snakemake pipeline and its settings |
| `reports/` | Quarto report, bibliography, PDF copies |
| `results/` | Everything the pipeline writes (not in Git) |
| `docs/` | Pre-registration and decision log |
| `notebooks/` | Early exploration, not part of the pipeline |
| `envs/`, `containers/` | Conda exports of `pixi.lock`; Docker and Apptainer recipes |

## Cite

See `CITATION.cff` (on GitHub: "Cite this repository").

## License

Code: MIT (`LICENSE`). Report text and figures: CC BY 4.0. The data are not ours to license and keep their providers' terms:

- TCGA PanCanAtlas files from the GDC: open access, no login needed. The NIH Genomic Data Sharing policy asks users to cite the dataset and repository ([GDC policies](https://gdc.cancer.gov/access-data/data-access-policies)).
- cBioPortal data (TCGA breast, METABRIC, CCLE): Open Database License (ODbL) unless a study states otherwise; cite the original studies ([cBioPortal FAQ](https://docs.cbioportal.org/user-guide/faq/)).
- MSigDB C1 gene sets (v2024.1): CC BY 4.0 ([MSigDB license](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp)).

## Contact

Questions or problems: open an issue on GitHub.
