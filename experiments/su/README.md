# Su — Batch1 partial family reconstruction

## 1. Study
Su et al., eLife2025, DOI10.7554/eLife.97682; GEO GSE217518.
## 2. Tasks
F029 SHSY5Y,3′UTR is independently reconstructed; F028 HEK293T remains BLOCKED.
## 3. Public starting point
Author Figure4 SHdiNT_U3.csv (fitted halfLife and sequence) plus public GEO SH U3
counts. Exact URLs/bytes/SHA are pinned in sources.yaml.
## 4. Biological context
Fixed reporter assayed in SH-SY5Y. Source construct IDs identify author reporter
sequences; no genome reconstruction or alternative sequence window is substituted.
## 5. Sequence identity
Canonical remove whitespace, upper case,U→T. Source seqName joins author sequence
and public counts. Duplicate canonical sequence requires review rather than a new
aggregation rule. All3,198outputs are unique.
## 6. Native label
ln(author halfLife/1minute), with source logHalfLife checked against natural log.
No zscore/rank and no local decay fitting substitutes for the published endpoint.
## 7. QC
Mean of three HS-3U-020 replicate counts>=100, inclusive. Public counts6235rows,
gate5072; author fitted/sequence table3275rows; mapped QC output3198, rejects77.
Every accepted author row has count and label lineage; rejects have explicit reasons.
## 8. Provenance and rights
Fresh original implementation; no excluded source imported, executed or republished.
Methods were attributed/read as evidence. Author datasets are downloaded locally,
not redistributed in the code candidate. MIT covers original code only.
## 9. Split
F029 actual historical fresh branch: sorted canonical SHA256, legacy MT19937seed42,
shuffle, modulo10. No old manifest, global identities or labels enter allocation.
External comparison after generation found zero logical fold assignment differences;
manifest literal bytes differ. Status HISTORICAL_IID_REPRODUCED is external evidence,
not a claim made by the standalone generator before comparison.
## 10. Commands
```bash
bash experiments/su/run.sh --task F029 --stage all --data-root ./work/su_sh
bash experiments/su/run.sh --task F029 --stage all --offline --data-root ./work/su_sh
```
Default task=all returns3 because F028 remains blocked; a partial family never fakes
an all-task success. download/qc/split/verify stages are independently callable.
## 11. Outputs
Local seq_label.csv, LABEL_LINEAGE.csv, QC_REJECTION_LEDGER.csv, COUNT_GATE_LEDGER.csv,
qc_summary.json, independent split and verification receipts. No outputs in the code ZIP.
## 12. Independent validation
Fresh actual network run, isolated old comparison and raw-only detached offline
replay passed. All source, identity, native values and folds reproduced. See external
Batch1 audit receipts; public code does not read historical comparison tables.
## 13. Authorization
Candidate only; no active benchmark promotion, training, data publication or Git
push. F028 author source-to-sequence/cohort closure is unresolved and returns nonzero.
