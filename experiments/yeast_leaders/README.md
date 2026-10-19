# yeast_leaders — source coverage and reconstruction status

Track A: 19 Python references; 11 source-only deliveries. Track B: PUBLIC_RECONSTRUCTION_BLOCKED.

## 1. Paper title / DOI

Deciphering the landscape of <i>cis</i>-acting sequences in natural yeast transcript leaders; 10.1093/nar/gkaf165

## 2. Original authors

Akirtava et al.; no authorship inferred from file names.

## 3. Source and accession

UNKNOWN; see source_manifest.json. Public metadata does not establish a fully closed source DAG.

## 4. Biological system

Saccharomyces_cerevisiae; yeast

## 5. UTR type

5UTR

## 6. Task count

1; task identities in metadata/code_coverage.csv; not sequence/member identities.

## 7. Input sequence definition

Historical canonicalization and construct context are retained in source-only code/references. No substitute sequence extraction is invented.

## 8. Native labels and units

mean(Rep1YFP,Rep2YFP,Rep3YFP) [author normalized YFP reporter expression]

## 9. Public assets

Pinned sources.yaml records are discovery/source metadata only until an independent reconstruction receipt passes. Missing sources remain BLOCKED.

## 10. QC and rejection rules

Existing QC code is indexed in LEGACY_CODE_REFERENCES.csv. Legacy scripts retain their original scientific AST except local-path literals. Source-only copies have an unconditional execution guard; excluded source has a concrete protection/ownership reason. No new threshold, rank or z-score is introduced.

## 11. Split methodology

Historical split source/protocol evidence is indexed separately. Existing-fold copy/replay is not split regeneration. Public adapter stays BLOCKED_SPLIT_PROVENANCE until task-specific backend and dependencies are closed.

## 12. Commands

`bash experiments/yeast_leaders/run.sh --stage all --data-root ./work/yeast_leaders` currently returns a nonzero blocker. Source-only scripts are inspection artifacts, not runnable substitutes.

## 13. Implementation and validation

PUBLIC_RECONSTRUCTION_BLOCKED; source coverage is distinct from technical reconstruction, scientific admission and active benchmark status. See metadata/code_coverage.csv and missing_public_dependencies.csv.
