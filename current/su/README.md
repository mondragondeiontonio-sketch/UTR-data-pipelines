# Su 2025 — current dataset route

2 task versions; 3′UTR; H. sapiens (host); human/designed inserts.

Label: `ln(author half_life_min / 1 min)`; natural-log half-life relative to 1 min. Higher = longer half-life.

QC: Use approved native annotations; verify ln against half_life_min_author; no local OLS substitute. Public SH-SY5Y counterpart additionally verifies mean 3-replicate count≥100.

See the [dataset catalog](../../README.md) and [source/QC protocol](../../docs/DATASET_QC_REPRODUCIBILITY.md#su) for task counts, units and reproduction boundaries.

```bash
bash current/su/run.sh /path/to/new/su_output
```

Use a fresh output directory. Protected rows remain excluded from CV/training. Technical replay is separate from scientific admission; historical registries and splits are preserved.
