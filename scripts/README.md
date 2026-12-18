# scripts

Analysis code. Snakemake (`workflow/Snakefile`) runs it in this order. Run from the project folder; paths are relative to it. Random seeds are fixed in the scripts.

| Script | What it does |
|---|---|
| `download_data.py`, `download_cbioportal.py`, `download_expression.py` | Download raw data (GDC, cBioPortal, MSigDB) and check checksums |
| `pack_gistic.py` | Pack the 589 MB GISTIC table into a small int8 array |
| `x00_assemble.py` | One row per tumour: outcome, purity, burden, subtype |
| `x01_brca_core.py` | Breast: variance split, adjustment ladder, rivals, dose and gain, doubly robust estimate |
| `x02_pancancer.py`, `x02b_classes_pos.py`, `x02c_arm_pos.py` | Other cancers, positive controls, deletion classes, gene vs arm loss |
| `x03_scan.py`, `x03b_symmetry.py` | Genome scan with label shuffles; loss vs gain |
| `x04_external.py` | Tumour RNA, METABRIC and cell lines (cBioPortal API) |
| `x05_robust.py` | 15 variations of the main estimate |
| `x20_band_scores.R` … `x24_arm_tests.R` | Band expression scores, band and whole-arm tests |
| `make_figs.py`, `make_tables.py`, `make_numbers.py` | Figures, tables and numbers of the midterm report (`results/`) |
| `final_analysis.py`, `final_numbers.py` | Analyses, figures and numbers of the final report (`results/final/`) |
| `common.py` | Shared paths and helpers |
