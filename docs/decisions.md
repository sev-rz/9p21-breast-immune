# Decision log

- 2026-11-19: project reorganised like the LTEE project: Pixi environment (`pixi.toml`,
  `pixi.lock`), Snakemake pipeline (`workflow/Snakefile`), Docker/Apptainer recipes
  (`containers/`), GitHub Action that runs `pixi run reproduce` from a fresh clone.
- 2026-11-19: `scripts/x03_scan.py` used the name `P` for both the processed-data path
  (from `common.py`) and the number of shuffles, which fails on a clean run. The shuffle
  count is now `NPERM` (default 1000, unchanged); results are not affected.
- 2026-11-26: the report is kept as a PDF as well as Quarto. PDFs live in their own folder, `reports/pdf/`
  (`pixi run report-pdf` writes `9p21-report.pdf` there; the submitted report is stored beside it).
  Added a LaTeX `pdf` format (engine: tectonic) to `reports/9p21-report.qmd`. Not yet rendered here: the Quarto report needs the
  full pipeline results (`pixi run reproduce`), which are not on this laptop.
- 2026-11-26: the committed `reports/pdf/9p21-report.pdf` was rendered from the five older result tables
  (x1a_shapley, x14_robust, x8_percancer_9p, x5_scan, x2b_rivals) copied from the earlier analysis package, plus the new
  x20-x24 tables. Its numbers match the submitted report (915 tumours, R2 0.67, 9p21.3 effect 0.06, rank 104 of 756).
  `pixi run reproduce` replaces it with a PDF built entirely from a fresh run. The band-expression and whole-arm scripts
  (x20-x24, R) and `scripts/download_expression.py` are now Snakemake rules; R and tectonic (LaTeX) were added to pixi.
- 2026-11-29: repository tidied for the capstone. `scripts/cbp.py` and `scripts/cbp2.py` removed: `scripts/download_cbioportal.py`
  runs the same queries. `scripts/pilot.py` and `scripts/audit.py` moved to `notebooks/` (exploration, not in the pipeline;
  the pre-registration text is left as written). Figures, tables and `numbers.tex` now go to `results/`, not `report/`.
  Unused tools (jupyterlab, papermill, snakefmt, graphviz) removed from `pixi.toml`.
- 2026-11-29: `reports/pdf/9p21-report.pdf` replaced by the one built by `pixi run reproduce` in a fresh clone (macOS,
  Apple M5). Every result table matches the earlier copies to within 2e-13; headline numbers unchanged.
- 2026-11-29: Zenodo sandbox connected after v1.0.0; v1.0.1 (same code) was archived, concept DOI 10.5072/zenodo.651477.
  The sandbox DOI is in the README only, not in `CITATION.cff`: test DOIs do not resolve, so nobody should cite one.
- 2026-12-18: final-report analyses added: `scripts/final_analysis.py` and `scripts/final_numbers.py`, Snakemake rule
  `final_analysis` (in the default target), pixi tasks `final` and `final-report`, sources in `reports/final/`, PDFs in
  `reports/pdf/`. The final report uses ordinary OLS errors and reads the 95% CI only (decided 2026-12-10/11 for the final
  report; the midterm used HC3 errors and a smallest effect of interest of 0.10). Han's unadjusted HD-vs-WT comparison is
  still computed (`results/final/han_lf.csv`) but appears in one sentence of the Discussion only. A fresh run from this
  repository, METABRIC downloaded again, gave a `numbers.tex` byte-identical to the one the report was built from (339 macros).
- 2026-12-18: the pinned checksum of `data/raw/cbp_clinical.csv` is updated. The cBioPortal API now prints some numbers in
  another format (`8.0E-4` as `0.0008`, `0.534` as `0.5340`), which changed the file bytes in 118 rows. The content is the
  same: 1,084 samples, 18 columns, 0 changed values after parsing. The PAM50 table `cbp_patient.csv` is unchanged.
- 2026-12-18: the final report keeps one layout, the two-column article (`reports/final/final_report.tex`,
  `reports/pdf/final_report.pdf`). The single-column version with a title page was removed. Midterm files are unchanged.
