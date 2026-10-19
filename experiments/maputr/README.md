# maputr — source coverage and reconstruction status

Track A: 20 Python references; 11 source-only deliveries. Track B: PUBLIC_RECONSTRUCTION_BLOCKED.

## 1. Paper title / DOI

Massively parallel screen uncovers many rare 3′ UTR variants regulating mRNA abundance of cancer driver genes; 10.1038/s41467-024-46795-7

## 2. Original authors

Fu et al.; no authorship inferred from file names.

## 3. Source and accession

GSE232571;GSE232572; see source_manifest.json. Public metadata does not establish a fully closed source DAG.

## 4. Biological system

Homo_sapiens; HEK293; HeLa

## 5. UTR type

3UTR

## 6. Task count

6; task identities in metadata/code_coverage.csv; not sequence/member identities.

## 7. Input sequence definition

Historical canonicalization and construct context are retained in source-only code/references. No substitute sequence extraction is invented.

## 8. Native labels and units

mean_3_QC_replicates(mean_same_sequence_observations(ln(own_allele_RNA_UMI_rep / own_allele_DNA_UMI_rep))); equal weights [ln RNA/DNA allele activity]

## 9. Public assets

Pinned sources.yaml records are discovery/source metadata only until an independent reconstruction receipt passes. Missing sources remain BLOCKED.

## 10. QC and rejection rules

Existing QC code is indexed in LEGACY_CODE_REFERENCES.csv. Legacy scripts retain their original scientific AST except local-path literals. Source-only copies have an unconditional execution guard; excluded source has a concrete protection/ownership reason. No new threshold, rank or z-score is introduced.

## 11. Split methodology

Historical split source/protocol evidence is indexed separately. Existing-fold copy/replay is not split regeneration. Public adapter stays BLOCKED_SPLIT_PROVENANCE until task-specific backend and dependencies are closed.

## 12. Commands

`bash experiments/maputr/run.sh --stage all --data-root ./work/maputr` currently returns a nonzero blocker. Source-only scripts are inspection artifacts, not runnable substitutes.

## 13. Implementation and validation

PUBLIC_RECONSTRUCTION_BLOCKED; source coverage is distinct from technical reconstruction, scientific admission and active benchmark status. See metadata/code_coverage.csv and missing_public_dependencies.csv.
