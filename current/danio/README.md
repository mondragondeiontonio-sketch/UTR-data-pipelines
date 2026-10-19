# Reimão-Pinto / DaniO5P — current dataset route

4 task versions; 5′UTR; D. rerio.

Label: `log2(author MRL at task hpf)`; log2(MRL / native MRL unit). Higher = greater ribosome load at the specified developmental time.

QC: Use author annotation at 2, 4, 6, 10 hpf; verify log2(MRL) numerically; finite labels and canonical sequences. Historical z_log2 IDs do not mean current z-scored targets.

See the [dataset catalog](../../README.md) and [source/QC protocol](../../docs/DATASET_QC_REPRODUCIBILITY.md#danio) for task counts, units and reproduction boundaries.

```bash
bash current/danio/run.sh /path/to/new/danio_output
```

Use a fresh output directory. Protected rows remain excluded from CV/training. Technical replay is separate from scientific admission; historical registries and splits are preserved.
