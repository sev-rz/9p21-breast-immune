# Immune-cold breast cancer and loss of 9p21.3

[![Reproduce](https://github.com/sev-rz/9p21-breast-immune/actions/workflows/reproduce.yml/badge.svg)](https://github.com/sev-rz/9p21-breast-immune/actions/workflows/reproduce.yml)

**Questions.** Does loss of chromosome region 9p21.3 (*CDKN2A/B*, *MTAP*, type-I interferon genes) make breast tumours "immune cold" once tumour purity, copy-number burden and subtype are held fixed? If not, which chromosome change does, and does it repeat in an independent cohort?

**Answers** (final report, 915 TCGA breast tumours):

- 9p21.3 loss changes logit(leukocyte fraction) by 0.058 (95% CI −0.020 to 0.136). Any drop it brings is at most 0.020 on the logit scale.
- The same model finds the cold effect where it is expected: head and neck cancer −0.135 (−0.213 to −0.056), melanoma −0.202 (−0.340 to −0.063).
- Of 82 chromosome-arm tests, only 1q gain passes the Benjamini–Hochberg correction (q = 0.002). It changes the immune share of the non-cancer cells by −0.294 logit (−0.435 to −0.153).
- In 1,608 METABRIC tumours, 1q gain goes with lower PTPRC, CD8A and cytolytic-score expression; 9p21.3 loss goes with none of them.

Authors: Sevinch Rakhmon-Zoda (ORCID [0009-0009-5944-4320](https://orcid.org/0009-0009-5944-4320)) and Jenna Khanfar. Course project (CBIO 7102, Fall 2026).

## Reports

| File | Content |
|---|---|
| `reports/pdf/final_report.pdf` | Final report, single-column layout with title page |
| `reports/pdf/final_article.pdf` | The same final report in a two-column journal layout |
| `reports/final/` | LaTeX sources of both (shared text in `body.tex`) |
| `reports/pdf/Midterm_Project_Report_Sevinch_Jenna.pdf` | Submitted midterm report |
| `reports/pdf/9p21-report.pdf` | Midterm analysis report rendered by Quarto (`reports/9p21-report.qmd`) |

The code is archived on the Zenodo sandbox, a test service whose DOIs do not resolve at doi.org: [10.5072/zenodo.651477](https://sandbox.zenodo.org/records/651477). The immune outcome comes from Thorsson et al. (2018), *Immunity* 48:812–830, <https://doi.org/10.1016/j.immuni.2018.03.023>.

## Reproduce the results

Needs [Pixi](https://pixi.prefix.dev/latest/) and an internet connection. Tested on Linux (GitHub Actions) and macOS on Apple silicon. Intel macOS (osx-64) is in the lock file but untested. Windows: use WSL2.

```bash
git clone https://github.com/sev-rz/9p21-breast-immune.git
cd 9p21-breast-immune
pixi install --locked     # exact software versions from pixi.lock
pixi run reproduce        # download data, check checksums, run every analysis, render the midterm report
pixi run final-report     # build both PDFs of the final report into reports/pdf/
```

`pixi run final` runs only the final-report analyses (and whatever pipeline steps they need) and writes `results/final/`. A script inserts every number of the final report from `results/final/numbers.json`, so no number is typed by hand. The two-column layout uses macOS system fonts (Charter, Avenir Next, Menlo); on Linux build `final_report.tex` only.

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
| Final-report analyses (`scripts/final_analysis.py`, measured 2026-12-18) | 32 s, 2.9 GB peak memory, METABRIC download included |

On GitHub's Linux runner the Reproduce job takes 4 to 7 minutes. The genome scan (1,000 label shuffles) is the slowest analysis step; for a quick test lower `n_permutations` in `config/config.yaml`.

## Outputs

| Path | Content |
|---|---|
| `reports/9p21-report.html` | The report. Every number, table and figure is computed from `results/` when it renders. |
| `reports/pdf/9p21-report.pdf` | The same report as a PDF (committed) |
| `results/*.csv` | Result tables, one set per analysis script |
| `results/figures/`, `results/tables/`, `results/numbers.tex` | Figures, LaTeX tables and quoted numbers of the midterm report |
| `results/final/` | Final report: `numbers.json`, `numbers.tex`, `checks_table.tex`, `arm_scan.csv`, `fig/fig1`–`fig5` |

Where each part of the final report comes from:

| Report item | Made by |
|---|---|
| Figures 1–5, Table 2, all numbers in the text | `scripts/final_analysis.py` (analyses, figures, `numbers.json`), then `scripts/final_numbers.py` (`numbers.tex`, `checks_table.tex`) |
| Band expression scores behind Figure 4b | `scripts/x20_band_scores.R`, `scripts/x21_band_tests.R` (BASE, adapted from Prof. Yanding Zhao's R code) |
| Tumour table (outcome, purity, burden, subtype) | `scripts/x00_assemble.py` |

Numbers to compare: 915 tumours; 9p21.3 effect 0.058 (−0.020 to 0.136); 1q gain on the non-cancer share −0.294 (−0.435 to −0.153); METABRIC 1,608 tumours. Midterm numbers: R² 0.67 (purity 0.55), rank 104 of 756 in the gene-region scan.

## Method

- Outcome: logit of the leukocyte fraction, estimated from DNA methylation. Exposure: GISTIC call ≤ −1 at *CDKN2A* (320 of 915 tumours); deep deletion: call −2 (37 tumours).
- Main model: `logit(LF) ~ loss + PAM50 subtype + copy-number burden outside 9p + purity`, ordinary least squares, read through the whole 95% CI.
- Checks: deep deletion alone, each subtype, positive-control cancers (HNSC, LUSC, LUAD, SKCM), a scan of 41 chromosome arms (gain and loss, BH correction), gene dosage, 1q gain with two outcomes (total LF and the immune share of non-cancer cells), and METABRIC.
- The midterm analysis (`docs/PREREGISTRATION.md`) used robust HC3 errors and a smallest effect of interest of 0.10. The final report uses ordinary errors and the 95% CI; the HC3 interval (−0.016 to 0.133) gives the same conclusion. See `docs/decisions.md`.

## Use of generative AI

Claude (Anthropic), through Claude Code, wrote and ran much of the code that downloads, merges and processes the data and fits the models the authors chose, and it drafted the text of the final report. The authors set the questions and analysis decisions and reviewed the results and text.

## Data

All data are public and none are stored in this repository. `pixi run download` fetches them and checks their checksums.

- TCGA PanCanAtlas files from the GDC (leukocyte fraction, ABSOLUTE purity, GISTIC copy number)
- cBioPortal study `brca_tcga_pan_can_atlas_2018` (PAM50 subtype, RNA, gene-level copy number); METABRIC and CCLE through the cBioPortal API
- MSigDB 2024.1 C1 chromosome-band gene sets

Links, access date (2026-10-16) and checksums: `metadata/sources.tsv`, `metadata/checksums.sha256`, `metadata/README.md`.

**Data availability.** Every input is openly available from the sources above. Code, environment and workflow are in this repository (version 1.1.0).

## Repository contents

| Folder | Content |
|---|---|
| `metadata/` | Data sources, checksums, file descriptions |
| `data/raw/`, `data/processed/` | Downloaded and derived data (not in Git) |
| `scripts/` | Analysis code, one script per step (`scripts/README.md`) |
| `workflow/`, `config/` | Snakemake pipeline and its settings |
| `reports/` | Final report sources (`final/`), midterm Quarto report, bibliography, PDF copies (`pdf/`) |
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
