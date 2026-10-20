# Sample merged varying-length source → QC → subset-stratified IID

Run through `current/sample/run.sh` for all four Sample tasks, or independently:

```bash
bash integrations/sample_varying_merged/run.sh --data-root /path/to/new/output
bash integrations/sample_varying_merged/run.sh --data-root /path/to/new/output --verify-only
```

`--verify-only` recomputes the merged cohort and manifest from the pinned sources
and compares them with the existing output without rewriting it.

The SHA-pinned bundled varying-length measurement table is independently cleaned
before joining the five historical subset manifests. Native rl (MRL) is retained;
no z-score, rank transform, new count threshold or target-dependent allocation.
The cohort must be exactly 106,530 canonical sequences; unknown/conflicting subset
membership, missing identities or invalid roles fail closed. Existing verified
random ten-fold assignments and all protected identities are retained. Each subset
is balanced to at most one CV sample difference across folds.

Output includes seq_label.csv (with subset), iid_10fold_manifest.csv (with subset),
SUBSET_MEMBERSHIP.csv, source/split provenance and independent VALIDATION.json.
The full variable library is one task. The five former tasks are history only.
