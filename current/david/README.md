# Siegel 2022 (David) — current dataset route

2 task versions; 3′UTR; H. sapiens (host); human/designed inserts.

Label: `q4 / (q4 + q0); qt = RNAt / (RNAt + DNAt)`; dimensionless retention index [0,1]. Higher = greater relative RNA retention at 4 h.

QC: Author-QC ratios_T4T0 retained; finite [0,1], valid DNA; same-cell exact-sequence endpoint mean. No GC residualization.

See the [dataset catalog](../../README.md) and [source/QC protocol](../../docs/DATASET_QC_REPRODUCIBILITY.md#david) for task counts, units and reproduction boundaries.

```bash
bash current/david/run.sh /path/to/new/david_output
```

Use a fresh output directory. Protected rows remain excluded from CV/training. Technical replay is separate from scientific admission; historical registries and splits are preserved.
