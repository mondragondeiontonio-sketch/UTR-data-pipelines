# Geisberg 2014 — current dataset route

1 task versions; 3′UTR; S. cerevisiae.

Label: `supplied native isoform half-life`; h (researcher-approved annotation convention). Higher = longer transcript half-life.

QC: Use supplied annotated 21,244-sequence layer. Preserve numeric values; unit recorded as hours per researcher ruling, without a ×60 or ÷60 conversion. Public GEO sequence/decimal reconstruction remains unresolved.

See the [dataset catalog](../../README.md) and [source/QC protocol](../../docs/DATASET_QC_REPRODUCIBILITY.md#geisberg) for task counts, units and reproduction boundaries.

```bash
bash current/geisberg/run.sh /path/to/new/geisberg_output
```

Use a fresh output directory. Protected rows remain excluded from CV/training. Technical replay is separate from scientific admission; historical registries and splits are preserved.
