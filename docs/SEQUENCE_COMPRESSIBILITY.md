# Label-free sequence compressibility: method and interpretation

[中文说明](SEQUENCE_COMPRESSIBILITY_ZH.md)

## Why include this variable?

Datasets differ not only in labels, assay, cell, sample size and split, but also in
input-sequence distribution. Random libraries, constrained designs and repeated
backbones can have different local sequence redundancy. A fixed coding statistic
provides a label-value-free descriptor of that input layer, approximately a
property of `P(X)` under the chosen code family.

Learnability concerns the relationship between sequence and label, `P(Y | X)`,
and the models, training sample size, noise and evaluation protocol. A repetitive
library can still have difficult or noisy labels; a near-uniform sequence library
can have a predictable motif-dependent target. **Lower coding cost does not imply
higher predictive accuracy, better data quality or scientific admission.** This
variable is descriptive, not an automatic exclusion rule or a causal explanation.

Later, report compressibility and observed learnability as separate axes with
cohort, split, model coverage, label definition and protocol identities attached.
Do not correlate a current-release learning score with an unmatched historical
input cohort. No partial `L_pilot` or unfinished model sweep is imported here.

## Frozen estimator, not file compression

This is **not gzip/ZIP size**, a thermodynamic measurement, full-sequence entropy,
or an assertion of reproducing another benchmark's implementation. The immutable
[protocol](../analysis/compressibility/protocol.json) and
[contract](../analysis/compressibility/contract.json) define this estimator:

1. Canonicalize uppercase RNA, T→U, using A/C/G/U. Retain the given observations
   and existing outer identities. No labels or target statistics are used.
2. Evaluate original ten-fold test identities **0, 3, 7**, not a newly created
   three-way split. For each selected fold, train on the other nine outer folds.
3. Deduplicate **full canonical training sequences** for codebook fitting. Test
   observations remain as supplied; training deduplication is not a new data QC.
4. Starting at each sequence's 5′ end, split into non-overlapping 6-mers, stride 6.
   Omit the final 0–5 nt. Here frame 0 is a chunk origin, not a coding reading frame.
5. Use the complete alphabet of `4^6 = 4096` tokens. Fit a separate Huffman codebook
   for each dataset/fold, adding **one pseudocount to every token**, including unseen
   ones. Ties use weight, minimum numeric leaf ID, then node insertion ID; numeric
   token IDs follow A/C/G/U base-4 order.
6. Fit with the same **token budget within each inherited pilot category**. The
   budget is the minimum available unique-training-token capacity over all
   declared category datasets and the three selected folds, capped at 1,000,000.
   No token upsampling or replacement is allowed. Codebook budgets are shared;
   the codebooks themselves are not pooled across datasets.
7. Deterministic sampling uses `seed = 20261021 + original_fold_index`. After a
   seeded permutation of unique training sequences, use all available tokens
   until the budget is reached; only a partially consumed final sequence needs
   token-position subsampling without replacement.

For a held-out sequence `s`, let `m_s = floor(length(s)/6)` and let `ell_k(w)` be
the fold-specific Huffman code length. Define

```text
B_s        = sum_{j=1..m_s} ell_k(w_sj)
b_s        = B_s / (6 m_s)                 [bits / consumed nucleotide]
R_s        = B_s / (12 m_s) = b_s / 2      [coded fraction of 2-bit/nt baseline]
b_k        = mean_{valid held-out rows} b_s
b_dataset  = (b_0 + b_3 + b_7) / 3
R_dataset  = b_dataset / 2
SD_dataset = sample SD(b_0, b_3, b_7), ddof=1
```

Sequences shorter than six are excluded from the metric and counted explicitly.
Undefined fold metrics are missing, never zero. A token-weighted statistic is
retained as a separate fold field; it must not replace the primary row/sequence
mean. Three-fold SD is descriptive, not uncertainty from independent biological
replicates. The training pools overlap.

**Lower `R` means more compressible under this code; `R=1` equals 2 bits/consumed nt.
`R>1` is possible on held-out data and must not be clipped.** Codebook/header costs
and discarded suffixes are not counted, so this is not a complete lossless storage
rate for the original full-length sequence. Add-one smoothing, integer code
lengths, finite budget, sample composition and sequence length all affect it.
Cross-category comparisons are not budget-matched. Changing the category members
can change its common budget; do not silently mix configurations.

Inherited category strings are frozen computation keys, not a biological
reannotation. In particular, the pilot key `3UTR::viral_genome_proxy` must not be
read as a new claim that Virus197 inputs are complete viral genomes. Current
study/source descriptions remain authoritative for biological interpretation.

## Published coverage and version boundaries

The local completed source contains 102 dataset summaries and 306 folds. The
repository retains its **non-CoM** boundary: published pilot aggregates cover
**81 datasets and 243 folds**. No CoM measurements, original sequences, labels,
row maps, per-sequence coding costs, arrays, codebooks or model weights are copied.

Every catalog row is represented in the
[characteristics crosswalk](../analysis/compressibility/results/catalog_characteristics.csv):

- 81 existing handles map through exact `task_uid → registry task_id → catalog
  legacy_task_id`, including the renamed yeast-leaders release handle.
- 63 have equal pilot and current catalog CV row counts. This is **not** proof of
  byte-identical sequences, observations or splits.
- 18 differ in CV row count. README values marked **†** are pilot references only;
  they are not measurements of the current release cohort. `N_pilot` makes that
  scope visible alongside the unchanged current catalog CV/protected counts.
- Six supplementary Rabani views have no authenticated metric for that exact
  view/split. They stay unmeasured; no value is borrowed from a parent or a
  similar-sized cohort.

All published numeric columns are explicitly **pilot** quantities. Current-release
metric identity remains unverified, not asserted from sample-count equality.
These 18 flags use a different comparator from the pre-existing release-version
QC notes; those notes, scientific admission, labels and fold assignments remain
unchanged. A stable task handle alone does not prove immutable data content.

The frozen source category rollup covers 102 tasks, including CoM. It was not
reused for this narrower export. The published category table is regenerated from
the exported 81/243 task/fold records, with dataset-macro averaging and explicit N.
Per-task means, ratios and sample SDs were checked against all source fold rows.
Full-precision values, protocol hashes and scope are retained; README rounds only
for display.

## Reproduce with authorized inputs

Only NumPy is required. Reference numerical validation uses CPython 3.10.20 and
NumPy 1.26.4 in a separate analysis environment; the original pipeline core lock
is unchanged. Run from the repository root:

```bash
python -m pip install -r analysis/compressibility/requirements.txt
```

For an existing ten-fold export, assemble identities without creating a new split:

```bash
python -m analysis.compressibility.compute prepare \
  --fold-dir /authorized/task_tenfold_export \
  --output /tmp/new_compression_input.csv.gz
```

Alternatively supply a CSV with `sequence,outer_fold`, preserving the original
row order and all ten existing outer identities. **Do not use the `fold` column
of a single `fold_k.csv.gz` as a row-level assignment**; it is only that file's
evaluation-fold index. The score program ignores extra numeric label columns.

Score using the frozen published budget for the exact inherited category:

```bash
python -m analysis.compressibility.compute score \
  --input /tmp/new_compression_input.csv.gz \
  --dataset-uid 'SOURCE_DATASET_UID' --category 'SOURCE_PILOT_CATEGORY' \
  --budgets analysis/compressibility/category_budgets.json \
  --output /tmp/new_compression_score
```

Replace the identity/category placeholders with the matching
[pilot task entry](../analysis/compressibility/results/pilot_tasks.csv).
`summary.json` and `folds.csv` contain aggregate outputs only. Existing outputs are
not overwritten. To plan a new cohort collection, provide an external JSON list
of `{dataset_uid, category, input}` records and use `compute plan --inputs ...
--output ...`; changed scope/budgets require separately identified results.
No input files or private input-path manifests are bundled here.

To rebuild only catalog links and both READMEs, without rerunning scores or QC:

```bash
python -m analysis.compressibility.catalog --write
python tools/render_dataset_catalog.py
python tools/render_dataset_catalog.py --lang zh
python -m analysis.compressibility.catalog
python tools/render_dataset_catalog.py --check
python tools/render_dataset_catalog.py --lang zh --check
```

The renderer rejects stale catalog/registry hashes. It does not update the base
catalog or assign missing scientific statuses.

## Background references

- [Huffman (1952), minimum-redundancy prefix codes](https://doi.org/10.1109/JRPROC.1952.273898).
- [Shannon (1948), source coding and information](https://doi.org/10.1002/j.1538-7305.1948.tb01338.x).
- [mRNABench (2026), sequence modeling benchmark background](https://doi.org/10.1038/s41467-026-69267-2).

These motivate an input-coding descriptor; they do not establish equivalence
between this fixed pilot protocol and any other implementation or prediction
that compressibility monotonically determines learnability.
