# workflow

`Snakefile`: one rule per script in `scripts/`, from download to report assets. Settings: `config/config.yaml`.

```bash
pixi run run-snakemake         # whole pipeline (downloads ~1.1 GB the first time)
pixi run snakemake -n          # dry run: what would be rebuilt
```

The genome scan (`x03_scan`) is the slow step. For a quick test lower `n_permutations` in `config/config.yaml`; use 1000 for real results.
