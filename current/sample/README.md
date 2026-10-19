# Sample 2019 — current dataset route

8 task versions; 5′UTR; H. sapiens (host); synthetic/human inserts.

Label: `AM_available_reps[AM_same-sequence-within-rep(author MRL)]`; MRL: author mean ribosome-load scale. Higher = greater reporter ribosome load.

QC: Use supplied audited RL measurements. Unmodified eGFP and mCherry: first 50 nt, depth≥100. Designed/varying-length: finite valid measurements and supplied positive-depth checks, no invented depth≥100 gate. Library categories stay separate; no old read-weighted mean.

See the [dataset catalog](../../README.md) and [source/QC protocol](../../docs/DATASET_QC_REPRODUCIBILITY.md#sample) for task counts, units and reproduction boundaries.

```bash
bash current/sample/run.sh /path/to/new/sample_output
```

Use a fresh output directory. Protected rows remain excluded from CV/training. Technical replay is separate from scientific admission; historical registries and splits are preserved.
