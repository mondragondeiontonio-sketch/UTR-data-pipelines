# Therna / ARC Penta — current dataset route

16 task versions; 5′UTR; H. sapiens (cell-line host); designed library.

Label: `ln(1 + E_24h)`; dimensionless ln1p(author normalized expression). Higher = greater normalized reporter expression at 24 h; not isolated TE.

QC: Author normalized pooled counts; DNA_T0≥600, canonical unique 50 nt, E24>0. Preserve selected 16 cells, zero-removed 24 h label and protected lockbox; no admission/threshold retuning.

See the [dataset catalog](../../README.md) and [source/QC protocol](../../docs/DATASET_QC_REPRODUCIBILITY.md#penta) for task counts, units and reproduction boundaries.

```bash
bash current/penta/run.sh /path/to/new/penta_output
```

Use a fresh output directory. Protected rows remain excluded from CV/training. Technical replay is separate from scientific admission; historical registries and splits are preserved.
