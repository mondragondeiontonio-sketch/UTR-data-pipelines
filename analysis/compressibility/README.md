# Held-out 6-mer Huffman pilot references

- [English method and scope](../../docs/SEQUENCE_COMPRESSIBILITY.md).
- [中文原理、范围与限制](../../docs/SEQUENCE_COMPRESSIBILITY_ZH.md).
- `protocol.json`: unchanged frozen calculation parameters.
- `contract.json`: evaluation identities and five source-function AST hashes.
- `compute.py` / `core.py`: portable label-value-free reproduction on authorized inputs.
- `catalog.py`: stable-UID catalog links and README display helpers; no base-catalog edits.
- `results/pilot_summary.csv`: 81 non-CoM pilot dataset aggregates.
- `results/pilot_folds.csv`: 243 measured folds, original identities 0/3/7.
- `results/pilot_tasks.csv`: source pilot pool sizes and sequence/split identity hashes.
- `results/catalog_characteristics.csv`: all 87 current catalog rows, with 18 cohort
  count flags and six unmeasured supplementary views; these are not measurements
  of every current release cohort.
- `results/category_summary.csv`: fresh non-CoM macro aggregation, rather than the
  full 102-task source rollup that also includes CoM.
- `provenance.json`: source/result scope, exported counts and catalog hashes.

Lower `R₆ = bits_per_consumed_nt / 2` means more compressible under this estimator.
No raw observations, per-sequence coding arrays, CoM measurements or weights are
included. Learnability is intentionally not published in this update.

Reference numerical validation uses CPython 3.10.20 and NumPy 1.26.4 in a
separate analysis environment; it does not replace the pipeline core lock.
