# PDF copies of the report

The report is written in Quarto (`reports/9p21-report.qmd`). A formatted LaTeX PDF of it is always kept here,
in its own folder, next to the Quarto source.

- `9p21-report.pdf`: the Quarto report as a LaTeX PDF (engine: tectonic). `pixi run report-pdf` rebuilds it and
  moves it here. It includes the whole-arm and band-expression section.
- `Midterm_Project_Report_Sevinch_Jenna.pdf`: the report as submitted (7 pages), the base the later work builds on.

The PDFs are committed to Git. The HTML version is not (`reports/*.html` is ignored).
