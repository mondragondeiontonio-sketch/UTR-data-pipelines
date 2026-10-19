# QC implementation scope

Cuperus/yeast_random: author growth endpoint, canonical ACGT, finite value,
maximum insert length50, identical duplicates consolidated and conflicting labels
withheld. Growth remains a proxy.

David: public author-QC native ratios_T4T0, canonical sequence, finite [0,1] ratio,
same-cell exact-sequence arithmetic mean and complete row/rejection lineage.
Version DAVID_SIEGEL_AUTHOR_QC_PUBLIC_V1; no legacy cohort trimming.

Rabani: public normalized log2 time courses, deterministic early/late decay fits,
approved finite/range/R2/timepoint QC and replicate aggregation. Only 00A/A−;
final label ln(half-life/hour). See experiments/rabani/README.md and fit.py.

Other packages do not have a completed independent QC path in this preview.
Raw-read QC is not reconstructed. Historical target tables are not generator inputs.
