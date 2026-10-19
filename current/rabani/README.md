# Rabani 2017 — current dataset route

8 task versions; 3′UTR; D. rerio (host); endogenous/designed inserts.

Label: `AM[ln((ln(2)/beta_r) / 1 h)]; beta_r = -slope_r × ln(2)`; natural-log half-life relative to 1 h. Higher = longer half-life / slower decay.

QC: Published normalized time courses → inherited early/piecewise decay fits → positive-rate fit QC → equal available-replicate mean of ln half-life. A− and A+ remain separate.

See the [dataset catalog](../../README.md) and [source/QC protocol](../../docs/DATASET_QC_REPRODUCIBILITY.md#rabani) for task counts, units and reproduction boundaries.

```bash
bash current/rabani/run.sh /path/to/new/rabani_output
```

The six supplementary views are separate; median-beta uses `current/rabani_median/run.sh`.

Use a fresh output directory. Protected rows remain excluded from CV/training. Technical replay is separate from scientific admission; historical registries and splits are preserved.
