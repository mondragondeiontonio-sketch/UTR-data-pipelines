# Castillo-Hair 2024 — current dataset route

4 task versions; 5′UTR; H. sapiens (host); synthetic/designed inserts.

Label: `AM_available_reps(MRL_r); MRL_r = sum_j(p_rj × w_rj)`; MRL: released polysome-fraction weighted ribosome-load scale. Higher = greater reporter ribosome load; translation output proxy.

QC: Use author processed fraction/MRL tables. N25 admission: at least one replicate total≥100, then equal available valid positive-depth replicate MRL mean; N50 total≥100. HepG2 total≥100. T-cell Rep1 only; no Rep2 pooling.

See the [dataset catalog](../../README.md) and [source/QC protocol](../../docs/DATASET_QC_REPRODUCIBILITY.md#castillo) for task counts, units and reproduction boundaries.

```bash
bash current/castillo/run.sh /path/to/new/castillo_output
```

Use a fresh output directory. Protected rows remain excluded from CV/training. Technical replay is separate from scientific admission; historical registries and splits are preserved.
