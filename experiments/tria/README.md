# tria — source coverage and reconstruction status

Track A: 25 Python references; 10 source-only deliveries. Track B: PUBLIC_RECONSTRUCTION_BLOCKED.

## 1. Paper title / DOI

A massively parallel synthetic gene atlas for learning compact
                  <i>cis</i>
                  -regulatory grammar across cellular contexts; 10.64898/2026.09.13.751267

## 2. Original authors

Hagen et al.; no authorship inferred from file names.

## 3. Source and accession

UNKNOWN; see source_manifest.json. Public metadata does not establish a fully closed source DAG.

## 4. Biological system

Homo_sapiens; A-172; A-427; A498; A549; AsPC-1; BT-474; C-33A; C32; H4; HOP62; HT-29; Hs_766T; J82; KATO_III; LOX-IMVI; LS_180; LoVo; MIA_PaCa-2; NCI-H1792; NCI-H2030; NCI-H2122; NCI-H23; NCI-H460; PANC-1; RPMI-7951; SW48; SW480; SW_1271; SW_900; hTERT-HPNE

## 5. UTR type

3UTR

## 6. Task count

30; task identities in metadata/code_coverage.csv; not sequence/member identities.

## 7. Input sequence definition

Historical canonicalization and construct context are retained in source-only code/references. No substitute sequence extraction is invented.

## 8. Native labels and units

-ln(1 + official_k numerical value in h^-1), only inherited strict k>0 observations [dimensionless negative log1p decay-rate score]

## 9. Public assets

Pinned sources.yaml records are discovery/source metadata only until an independent reconstruction receipt passes. Missing sources remain BLOCKED.

## 10. QC and rejection rules

Existing QC code is indexed in LEGACY_CODE_REFERENCES.csv. Legacy scripts retain their original scientific AST except local-path literals. Source-only copies have an unconditional execution guard; excluded source has a concrete protection/ownership reason. No new threshold, rank or z-score is introduced.

## 11. Split methodology

Historical split source/protocol evidence is indexed separately. Existing-fold copy/replay is not split regeneration. Public adapter stays BLOCKED_SPLIT_PROVENANCE until task-specific backend and dependencies are closed.

## 12. Commands

`bash experiments/tria/run.sh --stage all --data-root ./work/tria` currently returns a nonzero blocker. Source-only scripts are inspection artifacts, not runnable substitutes.

## 13. Implementation and validation

PUBLIC_RECONSTRUCTION_BLOCKED; source coverage is distinct from technical reconstruction, scientific admission and active benchmark status. See metadata/code_coverage.csv and missing_public_dependencies.csv.
