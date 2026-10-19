# castillo — source coverage and reconstruction status

Track A: 15 Python references; 11 source-only deliveries. Track B: PUBLIC_RECONSTRUCTION_BLOCKED.

## 1. Paper title / DOI

Optimizing 5’UTRs for mRNA-delivered gene editing using deep learning; 10.1038/s41467-024-49508-2

## 2. Original authors

CastilloHair et al.; no authorship inferred from file names.

## 3. Source and accession

GSE232927; see source_manifest.json. Public metadata does not establish a fully closed source DAG.

## 4. Biological system

Homo_sapiens; HEK293T; HepG2; T_cell

## 5. UTR type

5UTR

## 6. Task count

4; task identities in metadata/code_coverage.csv; not sequence/member identities.

## 7. Input sequence definition

Historical canonicalization and construct context are retained in source-only code/references. No substitute sequence extraction is invented.

## 8. Native labels and units

author Rep1 MRL = sum(fraction proportion r_j * released Rep1 fraction weight_j) [MRL]; author rl [MRL]; mean_available_replicates(mean_QC_author_MRL_same_sequence)); inherited combined total>=100 [MRL]

## 9. Public assets

Pinned sources.yaml records are discovery/source metadata only until an independent reconstruction receipt passes. Missing sources remain BLOCKED.

## 10. QC and rejection rules

Existing QC code is indexed in LEGACY_CODE_REFERENCES.csv. Legacy scripts retain their original scientific AST except local-path literals. Source-only copies have an unconditional execution guard; excluded source has a concrete protection/ownership reason. No new threshold, rank or z-score is introduced.

## 11. Split methodology

Historical split source/protocol evidence is indexed separately. Existing-fold copy/replay is not split regeneration. Public adapter stays BLOCKED_SPLIT_PROVENANCE until task-specific backend and dependencies are closed.

## 12. Commands

`bash experiments/castillo/run.sh --stage all --data-root ./work/castillo` currently returns a nonzero blocker. Source-only scripts are inspection artifacts, not runnable substitutes.

## 13. Implementation and validation

PUBLIC_RECONSTRUCTION_BLOCKED; source coverage is distinct from technical reconstruction, scientific admission and active benchmark status. See metadata/code_coverage.csv and missing_public_dependencies.csv.

## Batch1 actual source readiness

Five selected Rep1/N25replicate/N50 public source files plus GEO metadata were
freshly downloaded and fully gzip/byte/hash verified. Only download acquisition is
implemented in source_preflight.py. QC/split/all return3 with
BLOCKED_COHORT_AND_SPLIT_PROVENANCE. Author source rows are not benchmark cohorts.
No new selected scientific table or historical-manifest-derived output is produced.
