# MapUTR — public source → allele sequence → own UMI → PASS3 → per-replicate label

Portable, deterministic, fail-closed rebuild of the six single-sequence activity tables
for the MapUTR 3′UTR reporter assay:

| task  | assayed              | cell line | variant source | pairs   | allele rows |
|-------|----------------------|-----------|----------------|---------|-------------|
| F010A | MapUTR_COSMIC_HeLa    | HeLa      | COSMIC         | 11,929  | 23,858      |
| F011A | MapUTR_gnomAD_HEK293  | HEK293    | gnomAD         | 14,470  | 28,940      |
| F012A | MapUTR_gnomAD_HeLa    | HeLa      | gnomAD         | 14,474  | 28,948      |
|       |                      |           | **total**      | **40,873** | **81,746** |

Citation: Fu T. et al., *Nature Communications* **15**, 3335 (2024),
DOI `10.1038/s41467-024-46795-7`, PMID `38637555`.
Data: GEO **GSE232571** / **GSE232572**; code: `github.com/gxiaolab/MapUTR`.

---

## 1. Why this pipeline exists

The previous tables were built from a mixture of local prebuilt pair tables, a local Codex
work root, and local UMI directories. That was not reproducible from public sources alone,
and two silent parsing bugs had dropped valid pairs:

1. **Only the first key of a merged FASTA header was read.** The author FASTA concatenates
   several variant keys with `;` when one oligo serves several loci. Reading only
   `header.split(";")[0]` loses the rest.
2. **The locus key had no allele base** (`maputr_data_processing.py`: `parts[:5]`), so
   multi-allelic sites collapsed and the earlier ALT allele was dropped.

This pipeline expands every `;` key and keeps the allele base in every key. The result is a
**strict superset** of the frozen 36,348-pair set:

| task  | legacy | public | overlap | public only | legacy missing |
|-------|-------:|-------:|--------:|------------:|---------------:|
| F010A |  8,805 | 11,929 |   8,805 |       3,124 |              0 |
| F011A | 13,769 | 14,470 |  13,769 |         701 |              0 |
| F012A | 13,774 | 14,474 |  13,774 |         700 |              0 |
| total | 36,348 | 40,873 |  36,348 |       4,525 |              0 |

The optional `--legacy-pairs-dir` audit asserts the subset relation and fails if any
previously used pair is missing. `--write-legacy-compat` additionally emits the
36,348-row compatibility tables under `COMPAT_LEGACY_36348/` (never the default).

---

## 2. Sources (all public, all hashed)

| source | location | role |
|---|---|---|
| UMI counts | `github.com/gxiaolab/MapUTR`, commit `513aacbc557ffd3618fd2587e3af01f64c8978f6` | per-variant RNA/DNA UMI counts, 3 replicates |
| Oligo FASTA ×10 | GEO GSE232571 (`C1Sp1–3`, `C2Sp1–4`), GSE232572 (`C4Sp1–3`) | 200 nt author oligos, design sequences |
| Supplementary Data 1 | Springer MOESM4 (`41467_2024_46795_MOESM4_ESM.xlsx`) | variant coordinates, alleles, author lnFC |
| Control library | GEO `C3Sp1` | **excluded** (different header layout, no variants) |

The repository is fetched by **exact commit**, not by branch tip, so the UMI measurement
layer stays reproducible even if upstream advances. A commit mismatch is a hard failure
unless `--allow-repo-drift` is passed.

Every downloaded file is recorded with size and SHA256 in `SOURCE_MANIFEST.csv.gz` and
`SOURCE_SHA256SUMS.txt`. The checksum manifest covers both inputs and every output file.

---

## 3. Definitions

### 3.1 Allele sequences

Each author oligo is `21 nt 5′ constant + 164 nt insert + 15 nt 3′ constant`. The FASTA
header carries an orientation flag:

```
subpool|source|chr:pos|gene|strand|role|allele|orient
```

* `orient = orig` → design = stored sequence.
* `orient = rc`   → design = reverse complement of the stored sequence.
* insert = `design[21:185]` (164 nt), guaranteed ACGT-only and length-checked.
* merged headers: **all** `;` keys are registered against the same oligo.
* REF and ALT oligos must come from the **same subpool**; a pair whose two records appear
  in different subpools is rejected.

Alleles in the FASTA headers and in the XLSX are genomic (+ strand). On `-` strand genes
the insert base is the complement; the build verifies this explicitly.

### 3.2 PASS3 (explicit, this pipeline's definition)

PASS3 is not defined in the public material; here it is a three-part gate:

* **P1 — pairing.** Both the REF and ALT oligo records exist in one subpool, their 164 nt
  inserts differ by **exactly one SNV**, and the differing bases match the genomic
  alleles (strand aware).
* **P2 — completeness.** RNA and DNA UMI counts exist for both alleles in **all three**
  biological replicates.
* **P3 — positivity.** Every RNA and DNA replicate count is `> 0`, so all three
  per-replicate log-ratios are finite.

Every author row is accounted for: it becomes either a PASS3 pair or a row in
`PASS3_REJECTIONS.csv.gz` with a machine-readable reason.

Rejections:

| task  | author rows | PASS3 pairs | no pairable oligo | pair outside task pools |
|-------|------------:|------------:|------------------:|------------------------:|
| F010A |      11,929 |      11,929 |                 0 |                       0 |
| F011A |      17,210 |      14,470 |             2,737 |                       3 |
| F012A |      17,194 |      14,474 |             2,717 |                       3 |

The rejected gnomAD rows are author rows whose REF/ALT oligos are absent from the GEO
FASTA release (or, for three of them, present only in a pool outside that assay).

### 3.3 Formal label

```
label = ( ln(RNA_1/DNA_1) + ln(RNA_2/DNA_2) + ln(RNA_3/DNA_3) ) / 3
```

Each replicate is normalized by its **own DNA** count from the same subpool. The mean is
computed with the same operation order (`(l1 + l2 + l3) / 3`) in the builder and the
verifier, so labels agree bit for bit.

* `label_type = 3UTR_mRNA_abundance`
* **not** an absolute half-life; this is a 24 h reporter abundance ratio.
* `label_ratio_of_sums = ln(Σ RNA / Σ DNA)` is retained as an **audit** column only; it is
  the legacy formal label and is more precise, but the per-replicate mean is the requested
  definition because it propagates replicate noise.
* `label_rep1..3`, `label_sd_reps`, `label_se_reps`, `label_rep_spread` expose the
  replicate structure.
* The author's `lnFC` is **never** written into a task table. It appears only in
  `ACCEPTANCE/` for validation.

DNA source note: F012 (gnomAD HeLa) has no own DNA library; the build uses
`rare_3utr_gnomAD/HEK293` DNA for the corresponding subpool, which is the author's own
design (plasmid library DNA is cell-line independent). This is recorded in
`task_spec.json` (`dna_cross_mapped_from`) and in `BUILD_REPORT.json`.

### 3.4 Subpool batch and duplicate sequences

Activity is dominated by the subpool batch. Two consequences:

* A **candidate view** `candidate_subpool_centered_unsplit.csv.gz` is provided:
  `label − median(label within subpool)`, exactly reversible from
  `ACCEPTANCE/subpool_centering_offsets.csv.gz`. Its role column is
  `CANDIDATE_VIEW_NOT_FORMAL_LABEL`. It is not a formal label.
* The **same 164 nt sequence** can occur in two subpools with different labels. All such
  records are listed in `ACCEPTANCE/sequence_conflicts_unsplit.csv.gz` with group size and
  spread. They must stay in the same fold when a split is eventually made.

---

## 4. Validation against the author's lnFC

Independent check: `label_ALT − label_REF` vs Supplementary Data 1 `lnFC`.

| task  | n | Pearson | Spearman | median bias | sd | slope | \|Δ\|>0.10 |
|-------|---|--------:|---------:|------------:|---:|------:|-----------:|
| F010A | 11,929 | 0.98870 | 0.99120 | +0.00008 | 0.0396 | 1.0003 | 1.64% |
| F011A | 14,470 | 0.97471 | 0.98588 | +0.00006 | 0.0603 | 1.0097 | 3.00% |
| F012A | 14,474 | 0.99439 | 0.99223 | +0.00002 | 0.0312 | 1.0132 | 1.24% |

The per-replicate mean is slightly noisier than `ratio_of_sums` (which reaches
r = 0.99746 / 0.99273 / 0.99868), as expected. No systematic bias.

---

## 5. Run

```bash
# one command: fetch + build + verify into ./output_public
./run_public_build.sh

# explicit directories
./run_public_build.sh /path/to/new_output /path/to/sources

# build only from an existing source tree
python3 -I build_maputr_public.py --stage build \
  --sources /path/to/sources --out /path/to/new_output
```

Optional flags:

| flag | effect |
|---|---|
| `--legacy-pairs-dir DIR` | assert the frozen 36,348-pair set is a strict subset |
| `--write-legacy-compat` | also write the 36,348-row compatibility tables |
| `--allow-repo-drift` | permit a GitHub HEAD different from the pin (audit first) |
| `--allow-count-drift` | do not fail when pair counts leave the anchors |

Expected anchors: **11,929 / 14,470 / 14,474 pairs**. Any drift fails the build unless
explicitly allowed.

### Output tree

```
build/
├── 3UTR/MapUTR/
│   ├── F010A_MapUTR_COSMIC_HeLa/{seq_activity_unsplit,ref_only_unsplit,
│   │     alt_only_unsplit,candidate_subpool_centered_unsplit}.csv.gz + task_spec.json
│   ├── F011A_MapUTR_gnomAD_HEK293/…
│   └── F012A_MapUTR_gnomAD_HeLa/…
├── ACCEPTANCE/
│   ├── acceptance_per_pair_unsplit.csv.gz
│   ├── acceptance_summary_mean_reps.json
│   ├── acceptance_summary_ratio_of_sums.json
│   ├── sequence_conflicts_unsplit.csv.gz
│   └── subpool_centering_offsets.csv.gz
├── BUILD_REPORT.json
├── BENCHMARK_TASKS_UNSPLIT.csv.gz
├── PASS3_MANIFEST.csv.gz
├── PASS3_REJECTIONS.csv.gz
├── SOURCE_MANIFEST.csv.gz
├── SOURCE_SHA256SUMS.txt
└── VERIFY.log          (written by run_public_build.sh; excluded from the manifest)
```

`ref_only` and `alt_only` are **subsets of the same assay**; they must never be counted as
separate assays or double-weighted. `BENCHMARK_TASKS_UNSPLIT.csv.gz` states this.

---

## 6. Determinism and verification

* CSV output uses `float_format="%.17g"`, gzip is written with `mtime=0`, rows are sorted
  on stable keys. Two runs from the same sources are **byte-identical**.
* `verify_public_build.py` does not import the builder. It re-parses the FASTA (all `;`
  keys, orig/rc), re-loads the raw UMI files, re-derives PASS3 from scratch, recomputes
  every label with `math.log`, and compares **bit for bit** via `uint64` views. It also
  checks the checksum manifest, the leakage contract, the subset partition, and the
  legacy subset relation.
* The verifier passes on a build produced from freshly downloaded public sources.

## 7. Contract

This pipeline **does not**:

* split, fold, or assign train/test/validation;
* z-score or otherwise rescale the label;
* train any model;
* write the author's lnFC into a task table;
* modify raw data, upstream files, historical outputs, or the canonical benchmark
  registry.

`split`, `zscore`, and `training` are recorded as `NOT_STARTED` / `NONE` / `NONE`.
When a split is made, the pre-registered key is `(pair_id, subpool)`; a REF/ALT pair and
all copies of an identical sequence must stay in one fold.
