#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas as pd
from pathlib import Path

########################################
# Paths
########################################

COUNT_DIR = Path("work/05_counts_umi")
REF_FA = Path("reference/mutagenesis_merged.fa")

OUT_TSV = Path("results/merged_umi_matrix.tsv")

SAMPLES = [
    "0h_1", "0h_2", "0h_3", "0h_4",
    "36h_1", "36h_2", "36h_3", "36h_4",
]

COUNT_COL = "umi_count_exact"

########################################
# Load FASTA
########################################

def load_fasta(fa_path):
    seq_dict = {}
    with open(fa_path) as f:
        name = None
        seqs = []
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    seq_dict[name] = "".join(seqs)
                name = line[1:]
                seqs = []
            else:
                seqs.append(line)
        if name:
            seq_dict[name] = "".join(seqs)
    return seq_dict

########################################
# Load counts
########################################

def load_counts(sample):
    file = COUNT_DIR / f"{sample}.txt"
    df = pd.read_csv(file, sep="\t")
    df = df[["variant_id", COUNT_COL]]
    df = df.rename(columns={COUNT_COL: sample})
    return df

########################################
# Main
########################################

def main():
    print("[INFO] Loading FASTA...")
    seq_dict = load_fasta(REF_FA)

    print("[INFO] Loading counts...")
    dfs = []
    for s in SAMPLES:
        df = load_counts(s)
        dfs.append(df)

    print("[INFO] Merging counts...")
    merged = dfs[0]
    for df in dfs[1:]:
        merged = merged.merge(df, on="variant_id", how="outer")

    merged = merged.fillna(0)

    # 加 sequence
    print("[INFO] Adding sequence...")
    merged["3UTR_seq"] = merged["variant_id"].map(seq_dict)

    # 检查 missing seq
    missing = merged["3UTR_seq"].isna().sum()
    print(f"[WARN] Missing sequences: {missing}")

    # 计算 mean
    zero_cols = ["0h_1", "0h_2", "0h_3", "0h_4"]
    h36_cols = ["36h_1", "36h_2", "36h_3", "36h_4"]

    merged["0h_mean"] = merged[zero_cols].mean(axis=1)
    merged["36h_mean"] = merged[h36_cols].mean(axis=1)

    # 排列列
    cols = [
        "variant_id", "3UTR_seq",
        *zero_cols, "0h_mean",
        *h36_cols, "36h_mean"
    ]

    merged = merged[cols]

    OUT_TSV.parent.mkdir(exist_ok=True)
    merged.to_csv(OUT_TSV, sep="\t", index=False)

    print("====================================")
    print("[INFO] 07 FIXED DONE")
    print(f"[INFO] Output: {OUT_TSV}")
    print(f"[INFO] Rows: {merged.shape[0]}")
    print("====================================")

if __name__ == "__main__":
    main()