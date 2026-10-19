## 1. Study

Deep learning of the regulatory grammar of yeast 5′ untranslated regions from 500,000 random sequences; original DOI in sources.yaml; processed author measurements, not read-level reproduction.

## 2. Tasks

1 audited tasks. F133____growth_rate; GROWTH_PROXY; candidate only; no scientific admission conversion.

## 3. Sources and rights

Specific assets and SHA256 in sources.yaml. Download does not authorize redistribution. No third-party code included.

## 4. Reproducibility boundary

Starts from author-processed public values. Geisberg requires additional authenticated reference/precision assets; other unimplemented packages fail closed.

## 5. Environment

CPython 3.12.3, standard library only. Approximately 2 GB free working storage for the growth pilot, 100 MB for measurement-only inspection. No GPUs.

## 6. Commands

`./experiments/yeast_random/run.sh --stage all --data-root ./work`

Stages: download, qc, split, verify. Add --offline after download. --help documents flags. Failures return nonzero and write BLOCKER.json.

## 7. Data flow

public asset SHA → source row IDs → sequence/condition → native label → explicit candidate/rejection ledger → independently generated IID → verification. DAG in sources.yaml and qc provenance.

## 8. QC

Growth: canonical ACGT, finite author growth, maximum length 50 inherited from approved reconstruction, conflicting duplicate endpoints withheld; identical repeats consolidated. No newly tuned count threshold. Full author read QC is not reconstructed. Other pilots blocked until source/rules resolved.

## 9. Replicates and example

No cross-condition/replicate pooling. Growth worked example is generated from downloaded first valid row in worked_label_example.json; it is deliberately absent from code fixtures. Geisberg has no fabricated label example.

## 10. Split

Canonical exact sequence stays in one test fold. Growth uses seed42 MT19937 legacy-compatible shuffle of sorted sequence hashes, then minimum-load/lowest-index bin. No labels or historical folds in generator. Historical identity equivalence requires separate comparator and is not assumed.

## 11. Outputs

Raw assets stay outside code tree under --data-root/raw. Per-task processed seq_label.csv, candidate_ledger.csv, qc_rejections.csv, qc_summary.json, rebuild_provenance.json, split manifests/protocol and verification report. UTF-8 LF, sorted identity order, .17g float representation.

## 12. Blockers

Publish NOT_AUTHORIZED. Rights and scientific roles independent. Invalid or unresolved source, unimplemented handler, missing protocol, or protected data fail closed. Empty interfaces are not reconstruction PASS.

## 13. Citation and contact

Cite original source DOI. Code-license selection pending investigator. Use researcher-approved contact route; do not post internal data or paths in public issues.
