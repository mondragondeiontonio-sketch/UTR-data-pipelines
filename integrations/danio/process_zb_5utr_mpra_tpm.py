#!/usr/bin/env python3
"""
process_zb_5utr_mpra_tpm.py

Process zebrafish 5'UTR MPRA TPM data into RRS/MRL labels for 5UTR-FM fine-tuning.

Usage:
    python scripts/process_zb_5utr_mpra_tpm.py \
        --tpm tpm_data_all_samples.tsv \
        --anno Zb_5UTR_MPRA_Annadata.tsv \
        --outdir processed \
        --plotdir plots \
        --qcdir qc \
        --docdir docs \
        --logdir logs \
        --eps 1e-6 \
        --seed 2026

Author: Zhihao's Lab AI Pipeline
"""

import argparse
import os
import sys
import re
import logging
import time
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import seaborn as sns

# ──────────────────────────────────────────────────────────────────────
# Global settings
# ──────────────────────────────────────────────────────────────────────

plt.rcParams.update({
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.labelsize": 11,
    "figure.facecolor": "white",
})

FRACTION_MAP = {"input": "total", "frac1": "80S", "frac2": "LMW", "frac3": "HMW"}
FRACTIONS = ["total", "80S", "LMW", "HMW"]
FRACTIONS_RRS = ["80S", "LMW", "HMW"]
TIMES = [2, 4, 6, 10]
REPS = ["A", "B", "C"]
MRL_WEIGHTS = {"80S": 1.0, "LMW": 3.5, "HMW": 8.0}

LABELS_LOG2_RRS = [f"log2_RRS_{frac}_{t}hpf" for t in TIMES for frac in FRACTIONS_RRS]
LABELS_LOG2_MRL = [f"log2_MRL_{t}hpf" for t in TIMES]
LABELS_MRL = [f"MRL_{t}hpf" for t in TIMES]
ALL_LABELS = LABELS_LOG2_RRS + LABELS_LOG2_MRL + LABELS_MRL
ZSCORE_LABELS = LABELS_LOG2_RRS + LABELS_LOG2_MRL


# ──────────────────────────────────────────────────────────────────────
# Logging
# ──────────────────────────────────────────────────────────────────────

def setup_logging(logdir):
    os.makedirs(logdir, exist_ok=True)
    logfile = os.path.join(logdir, "process_zb_5utr_mpra_tpm.log")

    logger = logging.getLogger("zb_5utr_mpra")
    logger.setLevel(logging.DEBUG)

    # file handler
    fh = logging.FileHandler(logfile, mode="w")
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(logging.Formatter("%(asctime)s [%(levelname)s] %(message)s"))
    logger.addHandler(fh)

    # console handler
    ch = logging.StreamHandler(sys.stdout)
    ch.setLevel(logging.INFO)
    ch.setFormatter(logging.Formatter("[%(levelname)s] %(message)s"))
    logger.addHandler(ch)

    return logger


log = logging.getLogger("zb_5utr_mpra")  # placeholder, replaced by setup


def section(msg):
    log.info("=" * 70)
    log.info(msg)
    log.info("=" * 70)


# ──────────────────────────────────────────────────────────────────────
# Helpers
# ──────────────────────────────────────────────────────────────────────

def ensure_dir(path):
    os.makedirs(path, exist_ok=True)
    return path


def save_tsv(df, path, index=False):
    df.to_csv(path, sep="\t", index=index, compression="infer")
    log.info(f"  → Saved {len(df)} rows → {path}")


def log_df_info(df, label=""):
    log.info(f"  [{label}] shape={df.shape}, columns={len(df.columns)}, "
             f"insert_id_uniq={df['insert_id'].nunique() if 'insert_id' in df.columns else 'N/A'}")


# ──────────────────────────────────────────────────────────────────────
# Step 1: Read TPM, keep only TPM_mapped columns
# ──────────────────────────────────────────────────────────────────────

def step1_read_tpm(args):
    section("Step 1: Read TPM table and retain TPM_mapped_* columns")

    log.info(f"Reading: {args.tpm}")
    df = pd.read_csv(args.tpm, sep="\t")
    n0 = len(df)
    log.info(f"  Raw rows (excl header): {n0}")
    log.info(f"  Raw columns: {list(df.columns[:5])} ... ({len(df.columns)} total)")

    # Check duplicate insert_id
    dup_ids = df["insert_id"].duplicated().sum()
    if dup_ids:
        log.warning(f"  Found {dup_ids} duplicate insert_id(s)!")

    # Separate nd_TPM vs TPM_mapped
    nd_cols = [c for c in df.columns if c.startswith("nd_TPM_mapped_") or c == "insert_id"]
    tp_cols = [c for c in df.columns if c.startswith("TPM_mapped_") or c == "insert_id"]

    col_summary = {
        "total_raw_columns": len(df.columns),
        "nd_TPM_columns": len(nd_cols) - 1,  # exclude insert_id
        "TPM_mapped_columns": len(tp_cols) - 1,
        "retained_columns": len(tp_cols),
        "n_inserts": n0,
        "duplicate_insert_ids": int(dup_ids),
    }

    log.info(f"  nd_TPM_* columns: {col_summary['nd_TPM_columns']}")
    log.info(f"  TPM_mapped_* columns: {col_summary['TPM_mapped_columns']}")
    log.info(f"  Retained columns: {col_summary['retained_columns']}")

    df_mapped = df[tp_cols].copy()
    log_df_info(df_mapped, "TPM_mapped only")

    out_path = os.path.join(args.outdir, "01_tpm_mapped_only.tsv.gz")
    save_tsv(df_mapped, out_path)

    # QC: column summary
    qc_col = os.path.join(args.qcdir, "column_summary.tsv")
    pd.DataFrame([col_summary]).to_csv(qc_col, sep="\t", index=False)
    log.info(f"  → Saved column summary → {qc_col}")

    return df_mapped, col_summary


# ──────────────────────────────────────────────────────────────────────
# Step 2: Parse column names → long format, rename fractions
# ──────────────────────────────────────────────────────────────────────

def step2_to_long(df_mapped, args):
    section("Step 2: Parse column names and reshape to long format")

    # Expected pattern: TPM_mapped_{fraction}_{time}hpf_rep{rep}
    pattern = re.compile(r"^TPM_mapped_(\w+)_(\d+)hpf_rep([ABC])$")

    records = []
    unrecognized = []
    expected_set = set()

    for col in df_mapped.columns:
        if col == "insert_id":
            continue
        m = pattern.match(col)
        if m:
            frac_raw, time_str, rep = m.groups()
            time_hpf = int(time_str)
            records.append({"col": col, "fraction_raw": frac_raw, "time_hpf": time_hpf, "rep": rep})
            expected_set.add((frac_raw, time_hpf, rep))
        else:
            unrecognized.append(col)

    if unrecognized:
        log.warning(f"  Unrecognized columns ({len(unrecognized)}): {unrecognized}")
        qc_bad = os.path.join(args.qcdir, "unrecognized_columns.tsv")
        pd.DataFrame({"unrecognized_column": unrecognized}).to_csv(qc_bad, sep="\t", index=False)

    # Check for missing expected columns
    all_fractions_raw = ["input", "frac1", "frac2", "frac3"]
    all_times = [2, 4, 6, 10]
    all_reps = ["A", "B", "C"]
    expected_all = {(f, t, r) for f in all_fractions_raw for t in all_times for r in all_reps}
    missing = expected_all - expected_set

    if missing:
        log.warning(f"  Missing {len(missing)} expected (fraction, time, rep) combos:")
        for m in sorted(missing):
            log.warning(f"    {m}")
        qc_miss = os.path.join(args.qcdir, "missing_expected_tpm_columns.tsv")
        pd.DataFrame(sorted(missing), columns=["fraction_raw", "time_hpf", "rep"]).to_csv(qc_miss, sep="\t", index=False)
    else:
        log.info("  All 48 expected TPM_mapped columns are present!")
        # write empty file
        qc_miss = os.path.join(args.qcdir, "missing_expected_tpm_columns.tsv")
        pd.DataFrame(columns=["fraction_raw", "time_hpf", "rep"]).to_csv(qc_miss, sep="\t", index=False)

    # Melt to long format
    id_vars = ["insert_id"]
    value_vars = [r["col"] for r in records]
    log.info(f"  Melting {len(value_vars)} TPM columns to long format...")
    df_long = df_mapped.melt(id_vars=id_vars, value_vars=value_vars,
                             var_name="col", value_name="TPM")

    # Merge parsed info
    col_info = pd.DataFrame(records)
    df_long = df_long.merge(col_info, on="col", how="left").drop(columns="col")
    # Rename fraction
    df_long["fraction"] = df_long["fraction_raw"].map(FRACTION_MAP)
    assert df_long["fraction"].notna().all(), "Some fraction_raw not mapped!"

    # Reorder
    df_long = df_long[["insert_id", "time_hpf", "fraction_raw", "fraction", "rep", "TPM"]]
    df_long = df_long.sort_values(["insert_id", "time_hpf", "fraction", "rep"]).reset_index(drop=True)

    log_df_info(df_long, "Long format")
    log.info(f"  fraction values: {sorted(df_long['fraction'].unique())}")
    log.info(f"  time values: {sorted(df_long['time_hpf'].unique())}")
    log.info(f"  rep values: {sorted(df_long['rep'].unique())}")

    out_path = os.path.join(args.outdir, "02_tpm_long.tsv.gz")
    save_tsv(df_long, out_path)

    return df_long


# ──────────────────────────────────────────────────────────────────────
# Step 3: Geometric mean across replicates
# ──────────────────────────────────────────────────────────────────────

def step3_geometric_mean(df_long, args):
    section("Step 3: Geometric mean across replicates")

    eps = args.eps
    log.info(f"  Using eps = {eps}")

    # Gather replicates into columns per insert_id × time × fraction
    log.info("  Pivoting reps into columns...")
    df_wide = df_long.pivot_table(
        index=["insert_id", "time_hpf", "fraction"],
        columns="rep",
        values="TPM",
    ).reset_index()
    df_wide.columns.name = None
    df_wide = df_wide.rename(columns={r: f"TPM_rep{r}" for r in REPS})

    # Count non-zero per replicate set
    rep_cols = [f"TPM_rep{r}" for r in REPS]
    df_wide["n_reps"] = 3
    df_wide["n_nonzero_reps"] = (df_wide[rep_cols] > 0).sum(axis=1)

    # Geometric mean: exp(mean(log(x + eps)))
    log_vals = np.log(df_wide[rep_cols].values + eps)
    gm_log = np.mean(log_vals, axis=1)
    df_wide["GM_TPM"] = np.exp(gm_log)
    # Do NOT subtract eps

    # Reorder
    cols_out = ["insert_id", "time_hpf", "fraction", "n_reps", "n_nonzero_reps"] + rep_cols + ["GM_TPM"]
    df_gm = df_wide[cols_out].sort_values(["insert_id", "time_hpf", "fraction"]).reset_index(drop=True)

    log_df_info(df_gm, "Geometric mean long")
    log.info(f"  GM_TPM range: [{df_gm['GM_TPM'].min():.6g}, {df_gm['GM_TPM'].max():.6g}]")
    log.info(f"  Entries with all-zero reps: {(df_gm['n_nonzero_reps'] == 0).sum()}")

    out_path = os.path.join(args.outdir, "03_tpm_geomean_long.tsv.gz")
    save_tsv(df_gm, out_path)

    # Also make wide format (GM_TPM only)
    df_gm_wide = df_gm.pivot_table(
        index="insert_id",
        columns=["fraction", "time_hpf"],
        values="GM_TPM",
    )
    df_gm_wide.columns = [f"GM_TPM_{frac}_{t}hpf" for frac, t in df_gm_wide.columns]
    df_gm_wide = df_gm_wide.reset_index()

    # Ensure all expected columns exist
    expected_gm_cols = [f"GM_TPM_{frac}_{t}hpf" for t in TIMES for frac in FRACTIONS]
    for c in expected_gm_cols:
        if c not in df_gm_wide.columns:
            df_gm_wide[c] = np.nan
    df_gm_wide = df_gm_wide[["insert_id"] + expected_gm_cols]

    log_df_info(df_gm_wide, "Geometric mean wide")
    out_path2 = os.path.join(args.outdir, "04_tpm_geomean_wide.tsv.gz")
    save_tsv(df_gm_wide, out_path2)

    # QC: replicate nonzero summary
    qc_rep = os.path.join(args.qcdir, "tpm_nonzero_replicate_summary.tsv")
    rep_summary = df_gm.groupby(["time_hpf", "fraction"])["n_nonzero_reps"].describe().reset_index()
    save_tsv(rep_summary, qc_rep)

    return df_gm, df_gm_wide


# ──────────────────────────────────────────────────────────────────────
# Step 4-6: log2_TPM, log2_RRS, MRL & log2_MRL
# ──────────────────────────────────────────────────────────────────────

def steps_4_5_6_compute_labels(df_gm_wide, args):
    section("Step 4-5-6: Compute log2_TPM, log2_RRS, MRL, log2_MRL")

    eps = args.eps
    df = df_gm_wide.copy()

    # ── Step 4: log2_TPM ──
    log.info("  Computing log2_TPM...")
    for t in TIMES:
        for frac in FRACTIONS:
            src_col = f"GM_TPM_{frac}_{t}hpf"
            out_col = f"log2_TPM_{frac}_{t}hpf"
            df[out_col] = np.log2(df[src_col].values + eps)

    # ── Step 5: log2_RRS ──
    log.info("  Computing log2_RRS...")
    for t in TIMES:
        log2_total = df[f"log2_TPM_total_{t}hpf"].values
        for frac in FRACTIONS_RRS:
            col = f"log2_RRS_{frac}_{t}hpf"
            df[col] = df[f"log2_TPM_{frac}_{t}hpf"].values - log2_total
            # mean_log2_RRS version (same here since GM already averaged reps)
            df[f"mean_{col}"] = df[col]

    # ── Step 6: MRL & log2_MRL ──
    log.info("  Computing MRL and log2_MRL...")
    for t in TIMES:
        # ratio = (GM_TPM_fraction + eps) / (GM_TPM_total + eps)
        total_eps = df[f"GM_TPM_total_{t}hpf"].values + eps
        mrl = np.zeros(len(df), dtype=float)
        for frac in FRACTIONS_RRS:
            ratio = (df[f"GM_TPM_{frac}_{t}hpf"].values + eps) / total_eps
            mrl += ratio * MRL_WEIGHTS[frac]

        df[f"MRL_{t}hpf"] = mrl
        df[f"log2_MRL_{t}hpf"] = np.log2(mrl + eps)

    # Select output columns
    gm_cols = [c for c in df.columns if c.startswith("GM_TPM_")]
    log2_cols = [c for c in df.columns if c.startswith("log2_TPM_")]
    rrs_cols = [c for c in df.columns if c.startswith("log2_RRS_") or c.startswith("mean_log2_RRS_")]
    mrl_cols = [c for c in df.columns if c.startswith("MRL_") or c.startswith("log2_MRL_")]

    out_cols = ["insert_id"] + gm_cols + log2_cols + rrs_cols + mrl_cols
    df_out = df[out_cols].copy()

    log_df_info(df_out, "RRS+MRL labels")

    out_path = os.path.join(args.outdir, "05_rrs_mrl_labels.tsv.gz")
    save_tsv(df_out, out_path)

    # QC: basic label statistics
    qc_stats = []
    for col in ALL_LABELS:
        if col in df_out.columns:
            vals = df_out[col].dropna()
            qc_stats.append({
                "label": col,
                "n_nonmissing": len(vals),
                "mean": vals.mean(),
                "std": vals.std(),
                "min": vals.min(),
                "max": vals.max(),
                "median": vals.median(),
            })
    qc_df = pd.DataFrame(qc_stats)
    qc_path = os.path.join(args.qcdir, "label_missingness_summary.tsv")
    save_tsv(qc_df, qc_path)

    return df_out


# ──────────────────────────────────────────────────────────────────────
# Step 7: Merge with annotation
# ──────────────────────────────────────────────────────────────────────

def step7_merge_annotation(df_labels, args):
    section("Step 7: Merge with annotation table")

    log.info(f"Reading: {args.anno}")
    df_anno = pd.read_csv(args.anno, sep="\t")
    log.info(f"  Annotation rows: {len(df_anno)}, columns: {len(df_anno.columns)}")
    log.info(f"  Annotation columns: {list(df_anno.columns)}")

    # Keep essential annotation columns + insert_seq for duplicate check
    keep_cols = ["insert_id"]
    for c in ["chr", "strand", "external_gene_name", "utr_length",
              "insert_length", "n_uORFs", "GC_content", "insert_seq"]:
        if c in df_anno.columns:
            keep_cols.append(c)
        else:
            log.warning(f"  Column '{c}' not found in annotation; skipping")
    df_anno_sub = df_anno[keep_cols].copy()
    log_df_info(df_anno_sub, "Annotation (subset)")

    # Inner join
    df_merged = df_labels.merge(df_anno_sub, on="insert_id", how="inner")
    log_df_info(df_merged, "Merged (inner join)")

    # Unmatched
    ids_tpm = set(df_labels["insert_id"])
    ids_anno = set(df_anno_sub["insert_id"])
    only_tpm = ids_tpm - ids_anno
    only_anno = ids_anno - ids_tpm

    if only_tpm:
        log.warning(f"  {len(only_tpm)} insert_ids only in TPM (not in annotation)")
        pd.DataFrame(sorted(only_tpm), columns=["insert_id"]).to_csv(
            os.path.join(args.qcdir, "insert_ids_only_in_tpm.tsv"), sep="\t", index=False)
    else:
        log.info("  All TPM insert_ids found in annotation!")
        pd.DataFrame(columns=["insert_id"]).to_csv(
            os.path.join(args.qcdir, "insert_ids_only_in_tpm.tsv"), sep="\t", index=False)

    if only_anno:
        log.warning(f"  {len(only_anno)} insert_ids only in annotation (not in TPM)")
        pd.DataFrame(sorted(only_anno), columns=["insert_id"]).to_csv(
            os.path.join(args.qcdir, "insert_ids_only_in_annotation.tsv"), sep="\t", index=False)
    else:
        log.info("  All annotation insert_ids found in TPM!")
        pd.DataFrame(columns=["insert_id"]).to_csv(
            os.path.join(args.qcdir, "insert_ids_only_in_annotation.tsv"), sep="\t", index=False)

    out_path = os.path.join(args.outdir, "06_Zb_5UTR_MPRA_labels_merged.tsv.gz")
    save_tsv(df_merged, out_path)

    return df_merged


# ──────────────────────────────────────────────────────────────────────
# Step 8: Check duplicate insert_seq
# ──────────────────────────────────────────────────────────────────────

def step8_check_duplicate_seq(df_merged, args):
    section("Step 8: Check duplicate insert_seq")

    if "insert_seq" not in df_merged.columns:
        log.warning("  No insert_seq column found — skipping duplicate check")
        return

    seq_counts = df_merged["insert_seq"].value_counts()
    dup_seq = seq_counts[seq_counts > 1]
    n_dup = len(dup_seq)
    n_dup_rows = dup_seq.sum()

    log.info(f"  Unique insert_seq: {len(seq_counts)}")
    log.info(f"  Duplicate insert_seq sequences: {n_dup}")
    log.info(f"  Total rows affected: {n_dup_rows}")

    if n_dup > 0:
        # Summary table
        dup_records = []
        for seq, cnt in dup_seq.items():
            sub = df_merged[df_merged["insert_seq"] == seq]
            dup_records.append({
                "insert_seq": seq,
                "n_duplicates": cnt,
                "insert_id_list": ",".join(sub["insert_id"].astype(str)),
                "external_gene_name_list": ",".join(sub["external_gene_name"].astype(str)) if "external_gene_name" in sub.columns else "",
                "chr_list": ",".join(sub["chr"].astype(str)) if "chr" in sub.columns else "",
            })
        dup_summary = pd.DataFrame(dup_records).sort_values("n_duplicates", ascending=False)
        save_tsv(dup_summary, os.path.join(args.qcdir, "duplicate_insert_seq.tsv"))

        # Expanded
        dup_expanded = df_merged[df_merged["insert_seq"].isin(dup_seq.index)].copy()
        dup_expanded = dup_expanded.sort_values(["insert_seq", "insert_id"])
        save_tsv(dup_expanded, os.path.join(args.qcdir, "duplicate_insert_seq_expanded.tsv"))
    else:
        log.info("  No duplicate insert_seq found — saving empty files")
        pd.DataFrame(columns=["insert_seq", "n_duplicates", "insert_id_list",
                              "external_gene_name_list", "chr_list"]).to_csv(
            os.path.join(args.qcdir, "duplicate_insert_seq.tsv"), sep="\t", index=False)
        pd.DataFrame(columns=df_merged.columns).to_csv(
            os.path.join(args.qcdir, "duplicate_insert_seq_expanded.tsv"), sep="\t", index=False)

    return n_dup


# ──────────────────────────────────────────────────────────────────────
# Step 9: Train-set z-score
# ──────────────────────────────────────────────────────────────────────

def step9_zscore(df_merged, args):
    section("Step 9: Train-set z-score normalization")

    np.random.seed(args.seed)
    log.info(f"  Random seed: {args.seed}")

    # Determine split
    split_file = os.path.join(args.outdir, "zscore", "07_split_assignment.tsv")

    if "chr" in df_merged.columns:
        chrs = list(df_merged["chr"].unique())
        np.random.shuffle(chrs)
        n_chr = len(chrs)
        n_train_chr = max(1, int(n_chr * 0.8))
        n_valid_chr = max(1, int(n_chr * 0.1))
        train_chrs = set(chrs[:n_train_chr])
        valid_chrs = set(chrs[n_train_chr:n_train_chr + n_valid_chr])
        test_chrs = set(chrs[n_train_chr + n_valid_chr:])
        log.info(f"  Chr-based split: {len(train_chrs)} train, {len(valid_chrs)} valid, {len(test_chrs)} test chroms")

        def assign_set(chr_val):
            if chr_val in train_chrs:
                return "train"
            elif chr_val in valid_chrs:
                return "valid"
            else:
                return "test"

        df_merged["split"] = df_merged["chr"].apply(assign_set)
    else:
        log.info("  No chr column — using hash-based random split")
        ids = df_merged["insert_id"].unique()
        np.random.shuffle(ids)
        n_ids = len(ids)
        n_train = int(n_ids * 0.8)
        n_valid = int(n_ids * 0.1)
        train_ids = set(ids[:n_train])
        valid_ids = set(ids[n_train:n_train + n_valid])
        test_ids = set(ids[n_train + n_valid:])

        def assign_set(iid):
            if iid in train_ids:
                return "train"
            elif iid in valid_ids:
                return "valid"
            else:
                return "test"

        df_merged["split"] = df_merged["insert_id"].apply(assign_set)

    # Report split sizes
    split_counts = df_merged["split"].value_counts()
    for s in ["train", "valid", "test"]:
        log.info(f"  {s}: {split_counts.get(s, 0)}")

    # Save split assignments
    split_df = df_merged[["insert_id", "chr" if "chr" in df_merged.columns else "insert_id", "split"]].copy()
    split_df.columns = ["insert_id", "split_key", "split"]
    save_tsv(split_df, split_file)

    # Compute train-set stats
    train_mask = df_merged["split"] == "train"
    log.info(f"  Training set size: {train_mask.sum()}")

    zscore_labels = [c for c in ZSCORE_LABELS if c in df_merged.columns]
    log.info(f"  Computing z-score for {len(zscore_labels)} labels")

    train_stats = []
    for col in zscore_labels:
        train_vals = df_merged.loc[train_mask, col].dropna()
        mu = train_vals.mean()
        sigma = train_vals.std()
        n_nm = len(train_vals)
        train_stats.append({
            "label": col,
            "mean_train": mu,
            "std_train": sigma,
            "n_train_nonmissing": n_nm,
        })
        z_col = f"z_{col}"
        df_merged[z_col] = (df_merged[col].values - mu) / sigma

    stats_df = pd.DataFrame(train_stats)
    stats_path = os.path.join(args.outdir, "zscore", "07_zscore_stats_train_only.tsv")
    save_tsv(stats_df, stats_path)

    # Save z-score table
    z_cols = [f"z_{c}" for c in zscore_labels]
    out_cols = ["insert_id", "split"] + zscore_labels + z_cols
    optional_cols = ["chr", "external_gene_name", "utr_length", "insert_length", "GC_content", "n_uORFs"]
    for c in optional_cols:
        if c in df_merged.columns and c not in out_cols:
            out_cols.append(c)

    df_z = df_merged[[c for c in out_cols if c in df_merged.columns]].copy()
    z_path = os.path.join(args.outdir, "zscore", "07_Zb_5UTR_MPRA_labels_trainset_zscore.tsv.gz")
    save_tsv(df_z, z_path)

    return df_merged


# ──────────────────────────────────────────────────────────────────────
# QC: Basic summary table
# ──────────────────────────────────────────────────────────────────────

def make_basic_summary(df_labels, df_merged, n_dup, args):
    section("Final QC: Basic summary")

    summary = {
        "raw_tpm_inserts": len(pd.read_csv(args.tpm, sep="\t")),
        "annotation_inserts": len(pd.read_csv(args.anno, sep="\t")),
        "merged_inserts": len(df_merged),
        "duplicate_insert_ids": int(df_labels["insert_id"].duplicated().sum()),
        "duplicate_insert_seq_count": n_dup,
    }

    # Per-timepoint non-missing counts for log2_MRL
    for t in TIMES:
        col = f"log2_MRL_{t}hpf"
        n_nm = df_merged[col].notna().sum() if col in df_merged.columns else 0
        summary[f"n_nonmissing_log2_MRL_{t}hpf"] = n_nm

    summary_df = pd.DataFrame([summary])
    qc_path = os.path.join(args.qcdir, "basic_summary.tsv")
    save_tsv(summary_df, qc_path)

    for k, v in summary.items():
        log.info(f"  {k}: {v}")

    return summary


# ──────────────────────────────────────────────────────────────────────
# Visualizations
# ──────────────────────────────────────────────────────────────────────

def make_plots(df_merged, args):
    section("Generating Plots")

    ensure_dir(args.plotdir)
    eps = args.eps

    # Helper: PNG + PDF
    def save_fig(base_name, fig=None, dpi=300):
        if fig is None:
            fig = plt.gcf()
        for ext in ["png", "pdf"]:
            path = os.path.join(args.plotdir, f"{base_name}.{ext}")
            fig.savefig(path, dpi=dpi, bbox_inches="tight")
            log.info(f"  → Saved {path}")
        plt.close(fig)

    # ── 1. TPM distribution ──
    log.info("Plot 1: TPM distribution by fraction & time")
    gm_tpm_cols = [f"GM_TPM_{frac}_{t}hpf" for t in TIMES for frac in FRACTIONS]
    gm_tpm_cols = [c for c in gm_tpm_cols if c in df_merged.columns]

    plot_data = []
    for c in gm_tpm_cols:
        parts = c.replace("GM_TPM_", "").split("_")
        frac, t_str = parts[0], parts[1]
        vals = df_merged[c].dropna().values
        if len(vals):
            plot_data.append(pd.DataFrame({
                "fraction": frac,
                "time": t_str,
                "log10_TPM_plus_eps": np.log10(vals + eps),
            }))
    if plot_data:
        pdf = pd.concat(plot_data, ignore_index=True)
        fig, ax = plt.subplots(figsize=(10, 6))
        sns.boxplot(data=pdf, x="time", y="log10_TPM_plus_eps", hue="fraction", ax=ax)
        ax.set_title("log10(GM_TPM + eps) by fraction and time")
        ax.set_xlabel("Time (hpf)")
        ax.set_ylabel("log10(TPM + 1e-6)")
        save_fig("TPM_distribution_total_80S_LMW_HMW_by_time", fig)

    # ── 2. log2_RRS distribution ──
    log.info("Plot 2: log2_RRS distribution by fraction & time")
    rrs_cols = [c for c in LABELS_LOG2_RRS if c in df_merged.columns]
    plot_data2 = []
    for c in rrs_cols:
        parts = c.replace("log2_RRS_", "").split("_")
        frac, t_str = parts[0], parts[1]
        vals = df_merged[c].dropna().values
        if len(vals):
            plot_data2.append(pd.DataFrame({
                "fraction": frac,
                "time": t_str,
                "log2_RRS": vals,
            }))
    if plot_data2:
        pdf2 = pd.concat(plot_data2, ignore_index=True)
        fig, ax = plt.subplots(figsize=(10, 6))
        sns.boxplot(data=pdf2, x="time", y="log2_RRS", hue="fraction", ax=ax)
        ax.axhline(0, color="grey", linestyle="--", linewidth=0.5)
        ax.set_title("log2 RRS distribution by fraction and time")
        ax.set_xlabel("Time (hpf)")
        save_fig("log2_RRS_distribution_by_fraction_time", fig)

    # ── 3. log2_MRL distribution ──
    log.info("Plot 3: log2_MRL distribution by time")
    mrl_cols_plot = [c for c in LABELS_LOG2_MRL if c in df_merged.columns]
    plot_data3 = []
    for c in mrl_cols_plot:
        t_str = c.replace("log2_MRL_", "")
        vals = df_merged[c].dropna().values
        if len(vals):
            plot_data3.append(pd.DataFrame({
                "time": t_str,
                "log2_MRL": vals,
            }))
    if plot_data3:
        pdf3 = pd.concat(plot_data3, ignore_index=True)
        fig, ax = plt.subplots(figsize=(8, 5))
        sns.boxplot(data=pdf3, x="time", y="log2_MRL", ax=ax)
        ax.set_title("log2 MRL distribution by time")
        ax.set_xlabel("Time (hpf)")
        save_fig("log2_MRL_distribution_by_time", fig)

    # ── 4. log2_MRL timepoint correlation heatmap ──
    log.info("Plot 4: log2_MRL timepoint correlation heatmap")
    mrl_wide = df_merged[mrl_cols_plot].dropna()
    if len(mrl_wide) > 1:
        pearson_corr = mrl_wide.corr(method="pearson")
        spearman_corr = mrl_wide.corr(method="spearman")

        fig, axes = plt.subplots(1, 2, figsize=(14, 6))
        for ax, cmat, title in zip(axes, [pearson_corr, spearman_corr],
                                    ["Pearson correlation\n(log2 MRL)", "Spearman correlation\n(log2 MRL)"]):
            sns.heatmap(cmat, annot=True, fmt=".3f", cmap="RdBu_r", center=0,
                        vmin=-1, vmax=1, square=True, ax=ax,
                        cbar_kws={"shrink": 0.8})
            ax.set_title(title)
            ax.set_xlabel("")
            ax.set_ylabel("")
        plt.tight_layout()
        save_fig("log2_MRL_timepoint_correlation_heatmap", fig)

    # ── 5. RRS vs MRL scatter ──
    log.info("Plot 5: RRS vs MRL scatter (one facet per time)")
    rrs_mrl_records = []
    for t in TIMES:
        for frac in FRACTIONS_RRS:
            rrs_c = f"log2_RRS_{frac}_{t}hpf"
            mrl_c = f"log2_MRL_{t}hpf"
            if rrs_c in df_merged.columns and mrl_c in df_merged.columns:
                sub = df_merged[[rrs_c, mrl_c]].dropna()
                if len(sub):
                    rrs_mrl_records.append(pd.DataFrame({
                        "fraction": frac,
                        "time": f"{t}hpf",
                        "log2_RRS": sub[rrs_c].values,
                        "log2_MRL": sub[mrl_c].values,
                    }))
    if rrs_mrl_records:
        pdf5 = pd.concat(rrs_mrl_records, ignore_index=True)
        g = sns.FacetGrid(pdf5, col="time", row="fraction", sharex=False, sharey=False,
                          margin_titles=True, height=3)
        g.map_dataframe(sns.scatterplot, x="log2_RRS", y="log2_MRL", s=5, alpha=0.3)
        g.set_titles(row_template="{row_name}", col_template="{col_name}")
        g.set_axis_labels("log2 RRS", "log2 MRL")
        for ax in g.axes.flat:
            ax.axhline(0, color="grey", ls="--", lw=0.5)
            ax.axvline(0, color="grey", ls="--", lw=0.5)
        plt.tight_layout()
        save_fig("RRS_vs_MRL_scatter", g.fig)

    # ── 6. Sequence features vs log2_MRL ──
    log.info("Plot 6: Sequence features vs log2_MRL")
    feature_cols = []
    for c in ["GC_content", "utr_length", "insert_length", "n_uORFs"]:
        if c in df_merged.columns:
            feature_cols.append(c)

    if feature_cols and mrl_cols_plot:
        # Use mean log2_MRL across timepoints as the y-axis
        mrl_mean = df_merged[mrl_cols_plot].mean(axis=1, skipna=True)
        n_feat = len(feature_cols)
        fig, axes = plt.subplots(1, n_feat, figsize=(5 * n_feat, 4))
        if n_feat == 1:
            axes = [axes]
        for ax, feat in zip(axes, feature_cols):
            sub = pd.DataFrame({feat: df_merged[feat].values, "mean_log2_MRL": mrl_mean}).dropna()
            ax.scatter(sub[feat], sub["mean_log2_MRL"], s=5, alpha=0.3)
            # Add trend line
            if len(sub) > 3:
                from numpy.polynomial.polynomial import polyfit
                coeffs = polyfit(sub[feat].values, sub["mean_log2_MRL"].values, 1)
                x_sorted = np.sort(sub[feat].values)
                ax.plot(x_sorted, coeffs[0] + coeffs[1] * x_sorted, color="red", lw=1)
            ax.set_xlabel(feat)
            ax.set_ylabel("mean log2 MRL")
            ax.set_title(f"{feat} vs log2 MRL (mean across time)")
        plt.tight_layout()
        save_fig("sequence_features_vs_log2_MRL", fig)
    else:
        log.warning("  Not enough feature/MRL columns for plot 6")


# ──────────────────────────────────────────────────────────────────────
# Documentation
# ──────────────────────────────────────────────────────────────────────

def write_methods_doc(args, summary):
    section("Writing methods documentation")

    ensure_dir(args.docdir)
    path = os.path.join(args.docdir, "RRS_MRL_processing_methods.md")

    eps_str = str(args.eps)

    content = f"""# RRS / MRL 数据处理方法说明

## 1. 实验思路简要概括

本实验构建了一个 5′UTR reporter mRNA 文库，其中 5′UTR 是唯一的可变序列，reporter CDS 和 3′UTR 固定不变。
通过体外转录（IVT）合成外源 mRNA 文库，注射到斑马鱼早期胚胎中。
在 2、4、6、10 hpf（hours post-fertilization）四个发育时间点收集胚胎样本，进行 polysome profiling，
将 reporter mRNA 按核糖体负载状态分为四个组分：

- **total/input**：总 RNA / 上样 input
- **80S**：80S 单核糖体组分（原命名 frac1）
- **LMW**：低分子量多聚核糖体组分（原命名 frac2）
- **HMW**：高分子量多聚核糖体组分（原命名 frac3）

随后通过 NGS（next-generation sequencing）定量每条 insert 在不同组分中的 TPM（transcripts per million），
进一步计算 RRS（Ribosome Recruitment Score）和 MRL（Mean Ribosome Load），
用于衡量不同 5′UTR 对核糖体招募和翻译负载的影响。

## 2. 列名含义对照表

| 原始列名模式 | 处理后含义 | 是否用于主分析 |
|---|---|---|
| `nd_TPM_mapped_*` | 未去重 TPM（non-deduplicated） | 否，仅可作 QC |
| `TPM_mapped_input_*` | total RNA / input TPM | 是 |
| `TPM_mapped_frac1_*` | 80S monosome TPM | 是 |
| `TPM_mapped_frac2_*` | LMW polysome TPM | 是 |
| `TPM_mapped_frac3_*` | HMW polysome TPM | 是 |

**命名对应关系：**

```
frac1 → 80S
frac2 → LMW
frac3 → HMW
input → total
```

## 3. Geometric Mean 计算公式

对每个 `insert_id × time_hpf × fraction` 组合，将三个重复（repA / repB / repC）的 TPM 合并为 geometric mean：

```
GM_TPM_{{fraction, t}} = exp(mean(log(TPM_repA + ε), log(TPM_repB + ε), log(TPM_repC + ε)))
```

其中 ε = {eps_str} 为伪计数，用于避免 TPM = 0 导致对数计算失败。
计算后不再减去 ε，以避免出现负值或零值。

## 4. log2_TPM 计算公式

```
log2_TPM_{{fraction, t}} = log2(GM_TPM_{{fraction, t}} + ε)
```

## 5. RRS（Ribosome Recruitment Score）计算公式

RRS 是组分特异性的核糖体招募得分，表示某条 5′UTR reporter mRNA 在某个核糖体相关组分中相对于 total RNA 的富集程度。

```
log2_RRS_{{fraction, t}} = log2_TPM_{{fraction, t}} - log2_TPM_{{total, t}}
```

其中 `fraction ∈ {{80S, LMW, HMW}}`，t ∈ {{2, 4, 6, 10}} hpf。

## 6. MRL（Mean Ribosome Load）计算公式

MRL 是平均核糖体负载指标，将 80S、LMW、HMW 三个组分按估计的核糖体数量加权合并。

**权重：**

| 组分 | 核糖体权重 |
|---|---|
| 80S | 1 |
| LMW | 3.5 |
| HMW | 8 |

**计算公式（由 GM_TPM 出发）：**

```
ratio_fraction_t = (GM_TPM_fraction_t + ε) / (GM_TPM_total_t + ε)

MRL_t = ratio_80S_t × 1 + ratio_LMW_t × 3.5 + ratio_HMW_t × 8
```

**等价形式（由 log2_RRS 出发）：**

```
MRL_t = 2^(log2_RRS_80S_t) × 1 + 2^(log2_RRS_LMW_t) × 3.5 + 2^(log2_RRS_HMW_t) × 8
```

**log2 转换：**

```
log2_MRL_t = log2(MRL_t + ε)
```

## 7. RRS 与 MRL 的区别

| 维度 | RRS | MRL |
|---|---|---|
| 定义 | 组分特异性核糖体招募得分 | 综合平均核糖体负载 |
| 计算方法 | log2(组分 TPM) − log2(total TPM) | 加权合并 80S / LMW / HMW RRS |
| 产出形式 | 每组分 × 每时间点各一个值（3 × 4 = 12 个） | 每时间点一个值（4 个） |
| 生物学含义 | 特定 polysome 组分中相对于 input 的富集 | 整体翻译效率 / 核糖体负载量 |
| 对 fine-tune 的用途 | 可作为多任务学习标签 | 可作为统一的主标签 |

- RRS 更接近实验观测到的组分特异性 readout，直接反映 5′UTR 对特定核糖体状态的招募能力。
- MRL 是从 RRS / TPM 派生的综合翻译负载指标，反映了 5′UTR 的整体翻译效率。
- 对 5UTR-FM fine-tune 来说，log2_RRS 可作为多任务标签（12 个），log2_MRL 可作为统一主标签（4 个时间点）。

## 8. z-score 标准化说明

**重要原则：不要直接对 TPM 做 z-score。**

TPM 是样本内相对丰度，不能直接作为最终功能标签。必须先计算 log2_RRS 和 log2_MRL，
然后仅在训练集上计算均值和标准差，再对训练集、验证集、测试集使用同一组训练集参数进行标准化。

**z-score 计算公式：**

```
z_label = (label − mean_train) / std_train
```

- `mean_train` 和 `std_train` 仅在训练集上计算。
- 验证集和测试集不能单独计算 z-score，否则会产生数据泄漏。
- 标准化的标签可用于 5UTR-FM 的 fine-tune 训练。

## 9. 数据划分策略

优先按染色体（chr）分组划分，避免同一染色体来源的 insert 在训练集和测试集之间产生过强泄漏。
划分比例为 train : valid : test = 80 : 10 : 10。

## 10. 输出文件列表

"""
    # Files listing
    files_list = [
        ("processed/01_tpm_mapped_only.tsv.gz", "仅含 TPM_mapped 列的表达矩阵"),
        ("processed/02_tpm_long.tsv.gz", "长格式 TPM 数据（含 fraction / time / rep 解析）"),
        ("processed/03_tpm_geomean_long.tsv.gz", "长格式 geometric mean TPM（含 rep 信息）"),
        ("processed/04_tpm_geomean_wide.tsv.gz", "宽格式 geometric mean TPM"),
        ("processed/05_rrs_mrl_labels.tsv.gz", "RRS / MRL 标签表"),
        ("processed/06_Zb_5UTR_MPRA_labels_merged.tsv.gz", "标签表与注释合并后的完整数据"),
        ("processed/zscore/07_Zb_5UTR_MPRA_labels_trainset_zscore.tsv.gz", "训练集 z-score 标准化后的标签"),
        ("processed/zscore/07_zscore_stats_train_only.tsv", "训练集各标签的 mean/std 统计"),
        ("processed/zscore/07_split_assignment.tsv", "train / valid / test 划分记录"),
        ("qc/column_summary.tsv", "列处理统计"),
        ("qc/missing_expected_tpm_columns.tsv", "缺失的期望 TPM 列"),
        ("qc/tpm_nonzero_replicate_summary.tsv", "各组合非零重复数统计"),
        ("qc/label_missingness_summary.tsv", "标签缺失情况与基本统计"),
        ("qc/duplicate_insert_seq.tsv", "重复 insert_seq 汇总"),
        ("qc/duplicate_insert_seq_expanded.tsv", "重复 insert_seq 展开明细"),
        ("qc/insert_ids_only_in_tpm.tsv", "仅存在于 TPM 表中的 insert_id"),
        ("qc/insert_ids_only_in_annotation.tsv", "仅存在于注释表中的 insert_id"),
        ("qc/basic_summary.tsv", "核心统计汇总"),
    ]

    for fpath, desc in files_list:
        content += f"- **{fpath}** — {desc}\n"

    with open(path, "w") as f:
        f.write(content)

    log.info(f"  → Saved methods doc → {path}")


# ──────────────────────────────────────────────────────────────────────
# Main
# ──────────────────────────────────────────────────────────────────────

def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Process zebrafish 5'UTR MPRA TPM data into RRS/MRL labels",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=textwrap.dedent("""\
        Example:
          python scripts/process_zb_5utr_mpra_tpm.py \
            --tpm tpm_data_all_samples.tsv \
            --anno Zb_5UTR_MPRA_Annadata.tsv \
            --outdir processed \
            --plotdir plots \
            --qcdir qc \
            --docdir docs \
            --logdir logs \
            --eps 1e-6 \
            --seed 2026
        """),
    )
    parser.add_argument("--tpm", required=True, help="Path to tpm_data_all_samples.tsv")
    parser.add_argument("--anno", required=True, help="Path to Zb_5UTR_MPRA_Annadata.tsv")
    parser.add_argument("--outdir", default="processed", help="Output directory (default: processed)")
    parser.add_argument("--plotdir", default="plots", help="Output directory for plots (default: plots)")
    parser.add_argument("--qcdir", default="qc", help="Output directory for QC files (default: qc)")
    parser.add_argument("--docdir", default="docs", help="Output directory for docs (default: docs)")
    parser.add_argument("--logdir", default="logs", help="Output directory for logs (default: logs)")
    parser.add_argument("--eps", type=float, default=1e-6, help="Pseudo-count for log transforms (default: 1e-6)")
    parser.add_argument("--seed", type=int, default=2026, help="Random seed (default: 2026)")
    return parser.parse_args(argv)


def main():
    args = parse_args()
    global log
    log = setup_logging(args.logdir)
    log.info("Starting Zb 5'UTR MPRA processing pipeline")
    log.info(f"Args: {vars(args)}")

    t0 = time.time()

    # Pre-create directories
    for d in [args.outdir, args.plotdir, args.qcdir, args.docdir, args.logdir,
              os.path.join(args.outdir, "zscore")]:
        ensure_dir(d)

    # ── Step 1 ──
    df_mapped, col_summary = step1_read_tpm(args)

    # ── Step 2 ──
    df_long = step2_to_long(df_mapped, args)

    # ── Step 3 ──
    df_gm, df_gm_wide = step3_geometric_mean(df_long, args)

    # ── Steps 4-6 ──
    df_labels = steps_4_5_6_compute_labels(df_gm_wide, args)

    # ── Step 7 ──
    df_merged = step7_merge_annotation(df_labels, args)

    # ── Step 8 ──
    n_dup = step8_check_duplicate_seq(df_merged, args)

    # ── Step 9 ──
    df_merged = step9_zscore(df_merged, args)

    # ── QC summary ──
    summary = make_basic_summary(df_labels, df_merged, n_dup, args)

    # ── Plots ──
    make_plots(df_merged, args)

    # ── Methods doc ──
    write_methods_doc(args, summary)

    elapsed = time.time() - t0
    log.info("=" * 70)
    log.info("PIPELINE COMPLETE")
    log.info(f"Total time: {elapsed:.1f}s")

    # ── Final summary ──
    print()
    print("=" * 70)
    print("  最终处理摘要")
    print("=" * 70)
    print(f"  输入 insert 数（TPM）:          {summary.get('raw_tpm_inserts', '?')}")
    print(f"  输入 insert 数（注释表）:       {summary.get('annotation_inserts', '?')}")
    print(f"  合并后 insert 数:               {summary.get('merged_inserts', '?')}")
    print(f"  重复 insert_seq 数:             {summary.get('duplicate_insert_seq_count', '?')}")
    print(f"  输出 log2_RRS 标签数量:          {len(LABELS_LOG2_RRS)}")
    print(f"  输出 log2_MRL 标签数量:          {len(LABELS_LOG2_MRL)}")
    print(f"  z-score 文件:                    {os.path.join(args.outdir, 'zscore', '07_Zb_5UTR_MPRA_labels_trainset_zscore.tsv.gz')}")
    print(f"  Markdown 方法文档:               {os.path.join(args.docdir, 'RRS_MRL_processing_methods.md')}")
    print(f"  Plot 目录:                       {args.plotdir}")
    print(f"  Log 文件:                        {os.path.join(args.logdir, 'process_zb_5utr_mpra_tpm.log')}")
    print("=" * 70)


if __name__ == "__main__":
    main()
