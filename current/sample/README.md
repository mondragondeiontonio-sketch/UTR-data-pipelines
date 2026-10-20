# Sample 2019 — four full-library tasks

| Library | N_samples | N_unique_sequences | N_CV | Protected |
|---|---:|---:|---:|---:|
| Designed | 100,017 | 100,017 | 99,301 | 716 |
| Unmodified eGFP | 308,882 | 308,882 | 308,882 | 0 |
| mCherry | 210,641 | 210,641 | 210,641 | 0 |
| Varying length 25–100 nt | 106,530 | 106,530 | 106,522 | 8 |

Native author MRL is retained. The varying-length five categories are now the
`subset` column of one merged task. Its existing verified per-subset Random IID
folds are reused; protected rows remain excluded from CV/training. No label or
model performance is used for fold allocation. Other three tasks are unchanged.

```bash
bash current/sample/run.sh /path/to/new/sample_output
bash current/sample/run.sh /path/to/new/sample_output --verify-only
```

The first command replays the approved bundled measurements for all four tasks,
runs their source/QC/fold checks and confirms a total of 726,070 sequence-label
rows. The second re-verifies an existing output without rewriting it. Neither
claims raw-read reproduction.
See [current catalog](../../README.md) and
[QC/reproduction](../../docs/DATASET_QC_REPRODUCIBILITY.md#sample).
Historical sample_local/profile and 85/91-task indexes remain historical evidence.
