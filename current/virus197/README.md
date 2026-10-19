# Virus197 — current dataset route

2 task versions; 3′UTR; Viral inserts; human assay host.

Label: `log2((mean4 CPM_36h + 1) / (mean4 CPM_0h + 1))`; log2 CPM retention ratio; pseudocount 1 CPM. Higher = greater 36 h RNA retention relative to 0 h.

QC: Secondary: approved DESeq2 baseMean>10 table, 4,508 observations → 4,505 sequences; retain fixed full-mother-library CPM denominators, no subset renormalization. Mutation: supplied UMI matrix → native 36/0 score, 4,655 sequences. Exact duplicate endpoint AM; no read-level/DESeq2 rerun claimed.

See the [dataset catalog](../../README.md) and [source/QC protocol](../../docs/DATASET_QC_REPRODUCIBILITY.md#virus197) for task counts, units and reproduction boundaries.

```bash
bash current/virus197/run.sh /path/to/new/virus197_output
```

Use a fresh output directory. Protected rows remain excluded from CV/training. Technical replay is separate from scientific admission; historical registries and splits are preserved.
