# Akirtava 2025 — current dataset route

1 task versions; 5′UTR; S. cerevisiae.

Label: `mean(Rep1YFP, Rep2YFP, Rep3YFP)`; normalized YFP (relative units). Higher = greater normalized reporter fluorescence.

QC: Use supplied native mean-YFP annotation; finite labels, canonical sequences, exact-duplicate mean. No RankGauss target.

See the [dataset catalog](../../README.md) and [source/QC protocol](../../docs/DATASET_QC_REPRODUCIBILITY.md#yeast_leaders) for task counts, units and reproduction boundaries.

```bash
bash current/yeast_leaders/run.sh /path/to/new/yeast_leaders_output
```

Use a fresh output directory. Protected rows remain excluded from CV/training. Technical replay is separate from scientific admission; historical registries and splits are preserved.
