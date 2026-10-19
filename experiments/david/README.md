# DAVID_SIEGEL_AUTHOR_QC_PUBLIC_V1

Replay level: AUTHOR_PROCESSED_SOURCE_TO_BENCHMARK_QC_AND_IID. Legacy: DAVID_SIEGEL_LEGACY_COHORT_V1, comparison only.

## 1. Study and purpose

Siegel et al., G3 (2022), DOI 10.1093/g3journal/jkab404. Fixed reporter measures retention after transcriptional shutoff for designed/human 3′UTR fragments in Beas2B and Jurkat.

## 2. Task definitions

F004 Beas2B and F005 Jurkat; source seq is the released 5′→3′ reporter fragment. Native dimensionless ratios_T4T0 is retained; no GC-residualized score, variant effect-size delta or whole-table zscore. CANDIDATE_ONLY, not admitted.

## 3. Specific sources and rights

source_manifest.json lists two official author CSV files plus column-description and provenance documents, HTTPS URLs, bytes and SHA256. README/author metadata are downloaded as source assets; no author code is copied or executed. Redistribution rights remain unresolved.

## 4. Starting point boundary

Starts from author-processed sequence-level pooled-clone endpoints. It does not reconstruct FASTQ, barcode read QC or count pooling. The investigator accepted the author-published QC table as the starting point; no historical cohort mask is applied.

## 5. Environment

CPython 3.12.3 standard library only. Allow at least 300 MB workspace for two independent runs and audit outputs; source assets total approximately 34 MB. No GPU or machine-specific dependencies.

## 6. Commands

`bash non_com_public_staging/experiments/david/run.sh --stage all --data-root ./work/david_new` downloads then derives candidate QC/split and self-checks; the author-QC starting point is approved for reconstruction; historical differences remain audit-only. Individual stages download/qc/split/verify and --offline are supported. Use a fresh dedicated data-root; no inherited cohort fallback.

## 7. Data flow and formula

seq + ratios_T4T0 + ids from the authenticated source → source-row ledger → canonical DNA, finite native ratio → same-cell exact-sequence endpoint AM → stable sample IDs → independent Random10. Author definition: ratios_T4T0 = ratios_T4/(ratios_T4+ratios_T0), ratios_Tx = RNA/(RNA+DNA). Public fields already embody that derivation.

## 8. QC and actual counts

No new tuned threshold. Missing/nonfinite ratios and invalid DNA reject with reasons; impossible finite values outside [0,1] block rather than disappear. First independent run: 41,255 author rows each; Beas2B 7,613 candidates/33,642 rejections; Jurkat 30,253/11,002. Historical reference has 7,231/28,739; do not remove extras using historical IDs.

## 9. Context, repeats and example

Distinct cell tables remain separate. Author values pool clones; identical sequence rows within one cell aggregate equal native endpoint values, never different cells. Runtime lineage records source row IDs, construct IDs, input SHA and formula. No real measurement fixture is embedded in this code tree; synthetic tests demonstrate native versus GC-residualized field selection.

## 10. Split protocol and historical comparison

Existing IID build branch for these tasks sorts sequence SHA256, uses legacy MT19937 seed42 shuffle, then modulo10; every exact sequence is in only one held-out fold. split.py reads only new QC output/config. Current new candidate universe yields VALID_IID_NEW_SPLIT_ONLY; independent historical comparator reports mismatches. No official fold replacement or BYTE_IDENTICAL_MANIFEST claim.

## 11. Output contract

Per-task seq_label.csv, LABEL_LINEAGE.csv, candidate_ledger.csv, QC_REJECTION_LEDGER.csv, qc_summary.json, rebuild_provenance.json, split/iid_10fold_manifest.csv and split_protocol.json are under external data-root. UTF-8 LF, .17g numeric representation, stable-ID ordering. All actual data remain outside prospective code ZIP.

## 12. Known blockers

AUTHOR_PUBLISHED_QC_START_ACCEPTED: public finite native endpoints strictly contain the reference cohort. Labels on shared identities agree within the pre-existing numerical tolerance; historical membership and fold assignment do not. No rule is inferred to force equality. Historical subset and fold differences are retained as audit results and no longer block candidate reconstruction. Official dataset/split replacement remains unauthorized. HISTORICAL_FOLD_NOT_APPLICABLE_TO_NEW_VERSION; historical comparison is informational and cannot gate the author-public version.

## 13. Citation and release

Cite DOI above and official david-a-siegel/AU-Rich-Elements repository. Publication, training, registry/current-pointer changes and license selection remain NOT_AUTHORIZED. Researcher-approved contact only; do not post internal data in public issues.
