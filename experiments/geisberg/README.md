# geisberg — source coverage and reconstruction status

Track A: 16 Python references; 10 source-only deliveries. Track B: BLOCKED_REQUIRED_ASSET.

## 1. Paper title / DOI

Global Analysis of mRNA Isoform Half-Lives Reveals Stabilizing and Destabilizing Elements in Yeast; 10.1016/j.cell.2013.12.026

## 2. Original authors

Geisberg et al.; no authorship inferred from file names.

## 3. Source and accession

UNKNOWN; see source_manifest.json. Public metadata does not establish a fully closed source DAG.

## 4. Biological system

Scerevisiae; processed_half_life

## 5. UTR type

3UTR

## 6. Task count

1; task identities in metadata/code_coverage.csv; not sequence/member identities.

## 7. Input sequence definition

Historical canonicalization and construct context are retained in source-only code/references. No substitute sequence extraction is invented.

## 8. Native labels and units

Isoform half-life MINUTES; local decimal label; no scaling [min]

## 9. Public assets

Pinned sources.yaml records are discovery/source metadata only until an independent reconstruction receipt passes. Missing sources remain BLOCKED.

## 10. QC and rejection rules

Existing QC code is indexed in LEGACY_CODE_REFERENCES.csv. Legacy scripts retain their original scientific AST except local-path literals. Source-only copies have an unconditional execution guard; excluded source has a concrete protection/ownership reason. No new threshold, rank or z-score is introduced.

## 11. Split methodology

Historical split source/protocol evidence is indexed separately. Existing-fold copy/replay is not split regeneration. Public adapter stays BLOCKED_SPLIT_PROVENANCE until task-specific backend and dependencies are closed.

## 12. Commands

`bash experiments/geisberg/run.sh --stage all --data-root ./work/geisberg` currently returns a nonzero blocker. Source-only scripts are inspection artifacts, not runnable substitutes.

## 13. Implementation and validation

BLOCKED_REQUIRED_ASSET; source coverage is distinct from technical reconstruction, scientific admission and active benchmark status. See metadata/code_coverage.csv and missing_public_dependencies.csv.
