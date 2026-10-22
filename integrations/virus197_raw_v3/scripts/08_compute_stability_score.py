#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
08_compute_stability_score.py (FIXED for mutation MPRA, no IVT)

Input
-----
results/merged_umi_matrix.tsv

Required columns
----------------
variant_id
3UTR_seq
0h_1 0h_2 0h_3 0h_4
36h_1 36h_2 36h_3 36h_4

Output
------
results/final_3utr_stability_matrix.tsv
results/08_sample_depth_summary.tsv

Core outputs
------------
CPM normalized counts
0h_mean_cpm / 36h_mean_cpm
stability_score_36h_vs_0h
"""

import numpy as np
import pandas as pd
from pathlib import Path

########################################
# Paths
########################################

INPUT_TSV = Path("results/merged_umi_matrix.tsv")
RESULT_DIR = Path("results")

OUTPUT_TSV = RESULT_DIR / "final_3utr_stability_matrix.tsv"
DEPTH_TSV = RESULT_DIR / "08_sample_depth_summary.tsv"

########################################
# Params
########################################

CPM_SCALE = 1_000_000
PSEUDOCOUNT = 1.0

VARIANT_ID_COL = "variant_id"
SEQ_COL = "3UTR_seq"

ZERO_H_COLS = ["0h_1", "0h_2", "0h_3", "0h_4"]
THIRTYSIX_H_COLS = ["36h_1", "36h_2", "36h_3", "36h_4"]

ALL_SAMPLE_COLS = ZERO_H_COLS + THIRTYSIX_H_COLS

########################################
# Utils
########################################

def check_columns(df):
    required = [VARIANT_ID_COL, SEQ_COL] + ALL_SAMPLE_COLS
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns: {missing}")

def compute_cpm(series):
    total = series.sum()
    if total <= 0:
        return pd.Series(np.zeros(len(series)), index=series.index)
    return series / total * CPM_SCALE

########################################
# Main
########################################

def main():
    RESULT_DIR.mkdir(parents=True, exist_ok=True)

    print("[INFO] Loading matrix...")
    df = pd.read_csv(INPUT_TSV, sep="\t")

    check_columns(df)

    # 确保数值类型
    for col in ALL_SAMPLE_COLS:
        df[col] = pd.to_numeric(df[col], errors="coerce").fillna(0)

    # -----------------------------------
    # 深度统计
    # -----------------------------------
    print("[INFO] Computing depth stats...")
    depth = []
    for col in ALL_SAMPLE_COLS:
        depth.append({
            "sample": col,
            "total_count": df[col].sum(),
            "nonzero_variants": (df[col] > 0).sum()
        })
    pd.DataFrame(depth).to_csv(DEPTH_TSV, sep="\t", index=False)

    # -----------------------------------
    # CPM
    # -----------------------------------
    print("[INFO] Computing CPM...")
    for col in ALL_SAMPLE_COLS:
        df[f"{col}_cpm"] = compute_cpm(df[col])

    zero_cpm = [f"{c}_cpm" for c in ZERO_H_COLS]
    h36_cpm = [f"{c}_cpm" for c in THIRTYSIX_H_COLS]

    df["0h_mean_cpm"] = df[zero_cpm].mean(axis=1)
    df["36h_mean_cpm"] = df[h36_cpm].mean(axis=1)

    # -----------------------------------
    # raw mean（重新算一遍确保一致）
    # -----------------------------------
    df["0h_mean"] = df[ZERO_H_COLS].mean(axis=1)
    df["36h_mean"] = df[THIRTYSIX_H_COLS].mean(axis=1)

    # -----------------------------------
    # Stability（核心）
    # -----------------------------------
    pc = PSEUDOCOUNT

    df["stability_score_36h_vs_0h"] = np.log2(
        (df["36h_mean_cpm"] + pc) /
        (df["0h_mean_cpm"] + pc)
    )

    # -----------------------------------
    # 输出
    # -----------------------------------
    output_cols = [
        VARIANT_ID_COL,
        SEQ_COL,

        *ZERO_H_COLS,
        "0h_mean",

        *THIRTYSIX_H_COLS,
        "36h_mean",

        *zero_cpm,
        "0h_mean_cpm",

        *h36_cpm,
        "36h_mean_cpm",

        "stability_score_36h_vs_0h",
    ]

    df = df[output_cols]

    df.to_csv(OUTPUT_TSV, sep="\t", index=False)

    print("========================================")
    print("[INFO] 08 FIXED finished")
    print(f"[INFO] Output : {OUTPUT_TSV}")
    print(f"[INFO] Rows   : {df.shape[0]}")
    print("========================================")


if __name__ == "__main__":
    main()