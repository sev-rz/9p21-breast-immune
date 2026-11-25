# Decision log

- 2026-11-19: project reorganised like the LTEE project: Pixi environment (`pixi.toml`,
  `pixi.lock`), Snakemake pipeline (`workflow/Snakefile`), Docker/Apptainer recipes
  (`containers/`), GitHub Action that runs `pixi run reproduce` from a fresh clone.
- 2026-11-19: `scripts/x03_scan.py` used the name `P` for both the processed-data path
  (from `common.py`) and the number of shuffles, which fails on a clean run. The shuffle
  count is now `NPERM` (default 1000, unchanged); results are not affected.
- 2026-11-26: the report is kept as a PDF as well as Quarto. PDFs live in their own folder, `reports/pdf/`
  (`pixi run report-pdf` writes `9p21-report.pdf` there; the submitted report is stored beside it).
  Added a `typst` PDF format to `reports/9p21-report.qmd`. Not yet rendered here: the Quarto report needs the
  full pipeline results (`pixi run reproduce`), which are not on this laptop.
