# Virus197 v3 raw-processing script archive and count replay

[中文说明](README_ZH.md)

This directory organizes nine owner-supplied processing scripts without changing
executable Python ASTs, trimming rules, UMI definitions or the CPM label formula.
It is an optional upstream archive, **not a replacement for the current benchmark
routes, cohorts or ten-fold manifests**. Raw FASTQ/BAM/reference libraries and
row-level count/label tables are not included.

## What runs now

The tested interface replays **mutation exact-UMI counts → merged table → 36 h/0 h
CPM score** in new output directories. The synthetic demonstration needs CPU only,
no aligner, GPU, private data or network download:

```bash
python -m pip install -r integrations/virus197_raw_v3/requirements.txt
python integrations/virus197_raw_v3/demo.py --output /tmp/new_virus_count_demo
```

With separately authorized inputs, run from the repository root:

```bash
python integrations/virus197_raw_v3/replay.py merge \
  --counts-dir /authorized/mutation_counts \
  --reference /authorized/mutation_reference.fa \
  --output /tmp/new_virus_merge
python integrations/virus197_raw_v3/replay.py score \
  --input /tmp/new_virus_merge/merged_umi_matrix.tsv \
  --output /tmp/new_virus_score
```

Counts must be eight `{sample}.txt` files with unique `variant_id` and
`umi_count_exact`; samples are `0h_1`–`0h_4`, `36h_1`–`36h_4`. All counted IDs need
sequences under the exact supplied FASTA headers. Existing output directories,
nonfinite/negative counts, empty sample depths, duplicate IDs and missing sequences
are rejected before replay. This wrapper tightens input checks; on valid inputs it
only redirects the archived scripts' I/O globals. It never executes raw alignment.

## Script map

| Script | Input → output | Preserved scientific behavior |
|---|---|---|
| `01_rename_fastq.py` | paired FASTQ → numeric paired headers | Sequential synchronized read IDs; `--jobs` defaults to 1. |
| `02_extract_rest.sh` | renamed FASTQ → trimmed FASTQ + rest files | R2 first; 5′ adapters `CGACGCTCTTCCGATCT` / `ACTGGCCGCTTCACTG`; overlap 17/16; error rate 0.2; minimum R2/R1 lengths 121/131; 20 threads. |
| `03_build_reference_from_oneline_fa.py` | authorized FASTA → full/insert references + metadata | Strict flank extraction by default; composite variant/accession/coordinate IDs; duplicate composite IDs raise an error. |
| `04_add_umi_to_read_name.py` | trimmed FASTQ + rest → UMI headers | `@readid_UMI`; effective rest length range 9–13 (10–12 ±1); original constants retained. |
| `05_align_and_count.sh` | UMI FASTQ + exact reference → BAM/BEDPE/raw counts | Bowtie2 `--very-sensitive`; proper pairs (`samtools -f 2`); MAPQ ≥5; BEDPE first-column variant counts; 48 threads. |
| `06_umi_dedup_count.py` | BEDPE → exact and corrected UMI counts | A/C/G/T/N, lengths 9–13; correction uses connected components at Hamming distance ≤1 within each UMI length. |
| `06_umi_dedup_count_fast.py` | BEDPE → exact UMI counts | Unique UMI per variant, **not** graph correction; downstream merge uses this exact column. |
| `07_merge_sample_counts.py` | eight exact-count tables + FASTA → merged matrix | Outer merge, absent counts filled with zero; reference sequences retained without extra trimming. |
| `08_compute_stability_score.py` | merged matrix → CPM and scores | Per-sample library-size CPM; equal four-replicate timepoint means; pseudocount 1. |

For each sample `r`, `CPM_ir = count_ir / sum_i(count_ir) × 1,000,000`. The label is

```text
log2((mean(CPM_36h_1, …, CPM_36h_4) + 1) /
     (mean(CPM_0h_1, …, CPM_0h_4) + 1))
```

It is **not** DESeq2 log2FoldChange, half-life or decay rate. No global label
z-scoring, RankGauss, refit, splitting or benchmark admission is performed.
The archived score script coerces invalid counts to zero and handles zero depth;
the safe wrapper deliberately rejects such inputs instead of silently using that
legacy behavior.

## Actual validation and limits

See [existing-result audit](existing_result_audit.json),
[source hashes and encoding normalization](source_manifest.json), and
[validation results](validation.json).

| Evidence layer | Result |
|---|---|
| Mutation count merge | 4,655 rows; same row/sequence identity; maximum numeric difference 0. |
| Mutation CPM formula | 4,655 rows; max absolute error `8.881784197001252e-16`. |
| Secondary CPM formula only | 196,277 rows / 196,272 unique sequences; max absolute error `6.661338147750939e-16`. |
| Archived script integrity | Seven Python ASTs unchanged after encoding/newline cleanup; two shell scripts pass `bash -n`. |
| Raw FASTQ → final matrix | **Not rerun or certified.** Exact historical reference/index provenance and complete tool environment remain unresolved. |
| Secondary complete pipeline | **Not reconstructed.** Historical outputs include IVT and composite IDs; current mutation scripts use eight samples and no IVT scoring. |

The supplied reference metadata has 5,639 rows but 5,547 composite IDs; its IDs do
not equal the mutation FASTA headers, and the `library_reference.fa` used by the
alignment script is absent. Do not blindly execute scripts 01–08 in sequence or
rebuild an index from a similarly named reference. Resolve exact historical
reference identity and the upstream asset mapping first. The two shell scripts
remove existing stage outputs at relative paths: any future raw replay must use a
new dedicated working directory, never the original data directory.

Mutation saved sequences include flanks (224–230 nt); secondary saved sequences
are 197 nt. The archived merge does not strip flanks. These raw processing layers
must not be silently substituted for the current benchmark input sequence/QC
layer. Secondary full-matrix formula agreement does not reproduce either the
historical 3,059-row or later catalog cohort and does not grant admission.

Reference count replay: Python 3.10.20, NumPy 1.26.4, pandas 2.3.3. Historical
cutadapt logs identify cutadapt 5.2 / Python 3.9.25. Full raw processing additionally
requires Bowtie2, SAMtools, BEDTools, gzip, pandas and matplotlib; exact historical
versions of the other tools were not established. Their presence is not a raw
reproduction PASS.

## Sources and rights

The local study attribution points to Jung et al.,
[*RNA stability enhancers for durable base-modified mRNA therapeutics*](https://doi.org/10.1038/s41587-025-02891-7),
and [Zenodo record 17156838](https://zenodo.org/records/17156838).
[Record metadata](source_record.json), checked on 2026-10-22, identifies
`viral_mpra.zip` (17,464,557,343 bytes; MD5
`9fe3b6102e980f5c4b47be0688457a5d`) and CC BY 4.0 at that record. No archive was
downloaded in this check. This does **not** establish a file-by-file mapping from
local v3 inputs to the public archive, screen-specific cell/RNA-modification
conditions, or rights over every local derivative. In particular, an unmodified-RNA
restriction cannot be inferred from this folder or the article title.

The repository owner supplied these scripts for private repository synchronization.
No new license is selected for third-party material; existing project terms and
upstream notices remain applicable. This addition does not change repository
visibility or authorize redistribution of raw data/reference assets.
