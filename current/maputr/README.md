# Fu 2024 / MapUTR — current dataset route

6 task versions; 3′UTR; H. sapiens-derived alleles.

Label: `AM_distinct-pools[mean_r=1..3 ln(RNA_own,r / DNA_own,r)]`; natural-log RNA/DNA reporter activity. Higher = greater reporter RNA abundance relative to plasmid DNA; not half-life.

QC: Public allele oligos + UMI tables; expand merged FASTA keys, preserve multiallelic keys; paired SNV/complete counts/all-positive PASS3 gate. Collapse aliases of identical physical (sequence, subpool) measurements before equal-pool AM. Six single-sequence tasks, not REF/ALT effect prediction.

See the [dataset catalog](../../README.md) and [source/QC protocol](../../docs/DATASET_QC_REPRODUCIBILITY.md#maputr) for task counts, units and reproduction boundaries.

```bash
bash current/maputr/run.sh /path/to/new/maputr_output
```

Use a fresh output directory. Protected rows remain excluded from CV/training. Technical replay is separate from scientific admission; historical registries and splits are preserved.
