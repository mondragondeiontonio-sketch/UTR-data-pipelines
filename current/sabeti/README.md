# Griesemer 2021 / Sabeti — current dataset route

6 task versions; 3′UTR; H. sapiens-derived alleles.

Label: `AM_same-context-and-cell(author own-allele log2 RNA/DNA activity)`; log2 RNA/DNA reporter activity. Higher = greater reporter RNA abundance relative to DNA; not measured half-life.

QC: Public FASTA + official activity workbook; adapter-anchored variable insert extraction (16–101 nt), pair/source validation; exact-sequence own-allele endpoint AM within identical reporter context. No Skew, ALT−REF target or z-score.

See the [dataset catalog](../../README.md) and [source/QC protocol](../../docs/DATASET_QC_REPRODUCIBILITY.md#sabeti) for task counts, units and reproduction boundaries.

```bash
bash current/sabeti/run.sh /path/to/new/sabeti_output
```

Use a fresh output directory. Protected rows remain excluded from CV/training. Technical replay is separate from scientific admission; historical registries and splits are preserved.
