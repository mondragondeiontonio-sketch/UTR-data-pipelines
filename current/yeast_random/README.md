# Cuperus 2017 — current dataset route

1 task versions; 5′UTR; S. cerevisiae (host); random inserts.

Label: `author growth/enrichment score`; author growth score (unchanged). Higher = greater growth/enrichment; translation proxy, not direct TE.

QC: Author processed growth → valid ACGT, finite values, length≤50; conflicting duplicate endpoints withheld.

See the [dataset catalog](../../README.md) and [source/QC protocol](../../docs/DATASET_QC_REPRODUCIBILITY.md#yeast_random) for task counts, units and reproduction boundaries.

```bash
bash current/yeast_random/run.sh /path/to/new/yeast_random_output
```

Use a fresh output directory. Protected rows remain excluded from CV/training. Technical replay is separate from scientific admission; historical registries and splits are preserved.
