# Current release extensions — 2026-10-18

These versioned entrypoints supplement the historical Phase3 code. No original benchmark registry or split is replaced. No model training is run.

## Current researcher decisions

- Publish both Rabani 00A/A− and 40A/A+ as separate conditions. The supplied zebrafish degradation directory is Rabani 3′UTR, not DaniO5P 5′UTR.
- Geisberg supplied annotation values are released as **hours**, unchanged numerically, under the researcher's explicit unit ruling. The previous minutes metadata remains historical and is not the current release annotation. No 60-fold conversion was performed. This is a native transcript context proxy, not a fixed reporter assay.
- All non-CoM families, including Penta, are in public packaging scope. CoM data and private code remain excluded. Data publication authorization does not automatically establish third-party redistribution terms.

## Run

Use CPython 3.12 and `numpy==2.2.6` from requirements.lock. Standard-library-only annotated-table entrypoints need no NumPy. Run from the repository root:

```bash
PYTHON_BIN=python3 bash extensions/rabani_plus/run.sh --data-root /path/to/new-rabani-plus-work
PYTHON_BIN=python3 bash extensions/castillo_defined/run.sh --data-root /path/to/new-castillo-work
PYTHON_BIN=python3 bash extensions/penta_public/run.sh --data-root /path/to/new-penta-work
PYTHON_BIN=python3 bash extensions/tria_public/run.sh --data-root /path/to/new-tria-work
python3 extensions/runner.py --experiment geisberg_annotated --data-root /path/to/new-geisberg-work
python3 extensions/runner.py --experiment yeast_leaders_annotated --data-root /path/to/new-leaders-work
```

Each supports `--stage download|qc|split|verify|all`; default all. `--offline` uses only hash-verified cached input and blocks network. Original A− is preserved at `experiments/rabani/run.sh`, including its frozen logical reference gate.

## Replay boundaries

- Rabani A+: public normalized longitudinal curves → audited early/late decay fitting → existing QC → equal-file mean ln(half-life/hour) → independent exact-sequence IID. Five embryo files and one oocyte file. This is a new AM version; the older A+ median-beta table is not asserted to be numerically equivalent. A− remains its existing two tasks. Oligo 176nt; target `[33:143]` (110nt). The source is author-processed normalized time courses, not FASTQ.
- Castillo defined: public author measurement table `rl`; HepG2 `total>=100`; T-cell Rep1 only with its approved full-source cohort, no old Rep1/Rep2 merge or old RL-dependent minimum. Finite canonical same-sequence observations receive an arithmetic mean before split. Reconstructed count/fraction-weighting is not claimed by this entrypoint; author MRL is the source endpoint. Random N25/N50 historical split/eligibility tasks remain separately reported.
- Penta: pinned public normalized expression matrix → unique canonical 50nt and DNA_T0>=600 → E24>0 → ln(1+E24). Published E24 is already DNA normalized; do not divide again. Preserve the previously admitted 16-cell list, whose admission used development model performance; this run does not reproduce that selection or train a model. Reuse the released frozen IID artifact only after independently generated cohort equality. Protect the historical lockbox: blank outer_fold plus PROTECTED_HISTORICAL_LOCKBOX. Lockbox publication permission does not authorize training on it.
- Tria: two pinned public author matrices → independently recomputed six-timepoint structural QC and positive-count ln OLS lower95% confidence bound → finite positive official k → -ln(1+k). Preserve the previously selected30 cells and existing HOLD statuses for the other17. No refitting of the author's official k is claimed. Positive-count OLS is a QC diagnostic, not a substitute label. Global exact IID artifacts are reused as immutable public protocol assets after complete independently computed cohort equality; the global allocator is not approximated using a local seed.
- Geisberg: researcher-supplied annotated21244-row starting table → finite canonical/native-value checks → exact sequence IID. GEO supplies rounded isoform measurements without authenticated UTR sequences. This is a **bundled-source local replay**, not an independently public-download-verified sequence reconstruction.
- Yeast Leaders: researcher-supplied11027-row native meanYFP layer → finite canonical checks → new version IID. This differs from the legacy9382-row RankGauss version; it does not silently relabel or promote that old task.

## Outputs and status

The data root receives raw assets, per-task seq_label.csv, QC summaries, IID manifests, provenance and validation receipts. Code and generated data stay separate. A public-source pipeline PASS means the specified public starting layer through the declared QC and split was actually executed. It does not mean scientific admission, active benchmark promotion, FASTQ reconstruction, public hosting, or third-party redistribution rights clearance. Local-only layers and unfinished tasks remain explicit in the current release overview.

## Castillo random and protected T-cell identity

`extensions/castillo_random_public/run.sh` downloads the three released N25 Rep1/Rep2 and N50 Rep1 files. Keep finite positive-depth observations; sum depth by canonical sequence and require combined total>=100; average duplicate MRLs within each replicate and then average available replicate means equally. This preserves the approved combined-depth gate rather than inventing a separate100-read gate for every N25 replicate. Frozen IID artifacts are applied only after cohort equality.

The defined entrypoint also reuses exact frozen IID artifacts. T-cell has349633 source sequences but only349632 CV-eligible sequences: one identity is protected by the existing historical lockbox convention. The initial all-row fresh split was a rejected engineering draft; the delivered entrypoint preserves the approved protected identity and all official fold assignments.
