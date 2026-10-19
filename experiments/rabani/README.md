## 1. Study

Rabani et al., Molecular Cell 2017; DOI 10.1016/j.molcel.2017.11.014; GEO GSE106677.

## 2. Tasks

F018 embryo and F019 oocyte, 00A/A− only. No pre-adenylated tail. 40A/A+ is excluded.

## 3. Sources and rights

Five pinned assets in sources.yaml: headerless oligo map, three 00A normalized time courses, GEO metadata. Rights unresolved; no author data or code redistributed.

## 4. Replay boundary

Published processed, normalized longitudinal abundance → decay fit → QC → ln(half-life/hour). No FASTQ, alignment or UMI reconstruction is claimed.

## 5. Environment

Python 3.12 and numpy==2.2.6 (requirements.lock). Install with python -m pip install -r experiments/rabani/requirements.lock. Two runs require approximately 2 GB disk. No GPU.

## 6. Commands

PYTHON_BIN=python bash experiments/rabani/run.sh --stage all --data-root ./work/rabani

Stages download/qc/split/verify. --offline uses SHA-verified cache. Choose a fresh dedicated data-root.

## 7. Time-course lineage

Headerless map contains EMPTY and 90,000 mapped oligos. Extract the authenticated 110 nt variable region. Median technical columns sharing an hour. 0417/1022 embryo and 0514 oocyte remain separate until final equal-replicate aggregation. Native log2 abundance is preserved.

## 8. Fitting and QC

OLS early decay and continuous piecewise late decay, grid and strict BIC tie rules in fit.py. beta=-slope*ln(2); half-life=ln(2)/beta hours. min dynamic range 0.2 log2, min R2 0.70, beta>1e-6, half-life [0.05,100] h. Embryo min4 timepoints, oocyte min3, late model min5; delta BIC>=2 and late R2>=0.5 for model selection. No threshold tuning to endpoint counts.

## 9. Replicates and endpoints

Mean valid ln(half-life/hour) for a canonical sequence within each file; equal mean across available files. Keep one-replicate endpoints. Actual retained F018=79,759; F019=66,430. Every fit and exclusion is retained.

## 10. Reference gate and IID

Independent fitting precedes isolated historical comparison. The C2 external comparison observed zero member, stable-ID and numeric differences. Frozen normalized label hashes are verification-only oracles, never selection inputs. Split requires current R3 PASS: sorted sequence SHA256, legacy MT19937 seed42 shuffle, modulo10. No historical folds or labels enter allocation. External fold comparison observed zero differences; historical logical assignments reproduced, manifest bytes differ.

## 11. Outputs

Per-task seq_label.csv, LABEL_LINEAGE.csv, QC_REJECTION_LEDGER.csv, FIT_DIAGNOSTICS.csv, TIMECOURSE_LINEAGE.csv, QC summaries and independent IID manifest. Source and derived data stay outside code tree. R3 receipts distinguish full external comparison from standalone hash verification.

## 12. Authorization and blockers

Engineering candidate only. active_benchmark=false, training_authorization=false, public_release_authorization=false. Rights unresolved. Invalid sources, condition, numerical fit, stale R3 or leakage fail closed. Existing official manifests remain frozen.

## 13. Citation and reporting

Cite original paper and GEO. Report 00A/A− and ln(half-life/hour); do not describe this as read-level reproduction. UTC receipt timestamps are not deterministic artifacts.
