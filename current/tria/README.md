# Therna / ARC Tria — current dataset route

30 task versions; 3′UTR; H. sapiens (cell-line host); designed library.

Label: `-ln(1 + k / (1 h^-1))`; dimensionless negative ln1p decay rate. Higher (closer to 0) = slower decay / greater stability.

QC: Author official rates plus dPCR time courses; structural PASS, finite official k>0, at least 4 positive timepoints including 0 h or 2 h; positive-count ln-OLS decay lower 95% CI>0. Preserve selected 30 cells and existing label version; no refitting the official label.

See the [dataset catalog](../../README.md) and [source/QC protocol](../../docs/DATASET_QC_REPRODUCIBILITY.md#tria) for task counts, units and reproduction boundaries.

```bash
bash current/tria/run.sh /path/to/new/tria_output
```

Use a fresh output directory. Protected rows remain excluded from CV/training. Technical replay is separate from scientific admission; historical registries and splits are preserved.
