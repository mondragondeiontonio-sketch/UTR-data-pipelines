#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
06_umi_dedup_count.py

Input
-----
work/04_beds/{sample}.filtered.bedpe.gz

Output
------
work/05_counts_umi/{sample}.txt

Columns
-------
variant_id
umi_count_exact
umi_count_corrected
raw_read_pairs

Logic
-----
BEDPE first column is reference/variant ID.
BEDPE read name is expected to look like:
    readid_UMI

We deduplicate UMIs per variant using:
1) exact unique UMI count
2) corrected count by collapsing UMIs within Hamming distance <= 1
   using graph connected components, stratified by UMI length

Usage
-----
python scripts/06_umi_dedup_count.py
python scripts/06_umi_dedup_count.py --samples 0h_1
"""

import argparse
import gzip
from collections import defaultdict, Counter
from pathlib import Path
from typing import Dict, List, Set, Tuple

########################################
# Hyperparameters / paths
########################################

THREADS = 48  # reserved for consistency; current implementation is per-sample serial
BED_DIR = Path("work/04_beds")
OUT_DIR = Path("work/05_counts_umi")
QC_DIR = Path("work/05_qc")

SAMPLES = [
    # "ivt",
    "0h_1", "0h_2", "0h_3", "0h_4",
    "36h_1", "36h_2", "36h_3", "36h_4",
]

BED_SUFFIX = ".filtered.bedpe.gz"
OUT_SUFFIX = ".txt"
SUMMARY_TSV = QC_DIR / "06_umi_dedup_summary.tsv"

# UMI filtering
MIN_UMI_LEN = 9
MAX_UMI_LEN = 13
VALID_BASES = set("ACGTN")

########################################
# Argument parser
########################################

def parse_args():
    parser = argparse.ArgumentParser(description="UMI deduplication from BEDPE.")
    parser.add_argument(
        "--samples",
        nargs="*",
        default=None,
        help="Optional subset of samples to process."
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing outputs."
    )
    return parser.parse_args()

########################################
# Helpers
########################################

def hamming_distance_le1(a: str, b: str) -> bool:
    if len(a) != len(b):
        return False
    mismatches = 0
    for x, y in zip(a, b):
        if x != y:
            mismatches += 1
            if mismatches > 1:
                return False
    return True

def parse_readname_for_umi(read_name: str) -> str:
    """
    Expect read name like:
        12345_AGACATACTGG
    Return UMI.
    """
    if "_" not in read_name:
        return ""
    umi = read_name.rsplit("_", 1)[1].strip().upper()
    return umi

def valid_umi(umi: str) -> bool:
    if not umi:
        return False
    if len(umi) < MIN_UMI_LEN or len(umi) > MAX_UMI_LEN:
        return False
    if any(base not in VALID_BASES for base in umi):
        return False
    return True

def connected_components_collapse(umis: List[str]) -> int:
    """
    Collapse UMIs by graph connected components with Hamming distance <= 1.
    Done separately by UMI length outside this function.
    """
    if not umis:
        return 0
    if len(umis) == 1:
        return 1

    # unique nodes
    nodes = list(dict.fromkeys(umis))
    n = len(nodes)
    visited = [False] * n
    components = 0

    # O(n^2), but acceptable for per-variant UMI sets in typical MPRA workflows
    for i in range(n):
        if visited[i]:
            continue
        components += 1
        stack = [i]
        visited[i] = True
        while stack:
            u = stack.pop()
            for v in range(n):
                if not visited[v] and hamming_distance_le1(nodes[u], nodes[v]):
                    visited[v] = True
                    stack.append(v)
    return components

def corrected_umi_count(umis: List[str]) -> int:
    """
    Collapse by connected components within each UMI length bucket.
    """
    by_len = defaultdict(list)
    for umi in umis:
        by_len[len(umi)].append(umi)

    total = 0
    for _, umi_list in by_len.items():
        total += connected_components_collapse(umi_list)
    return total

########################################
# Core
########################################

def process_one_sample(sample: str, overwrite: bool = False) -> Tuple[str, int, int, int]:
    bed_path = BED_DIR / f"{sample}{BED_SUFFIX}"
    out_path = OUT_DIR / f"{sample}{OUT_SUFFIX}"

    if not bed_path.exists():
        raise FileNotFoundError(f"Missing BEDPE: {bed_path}")
    if out_path.exists() and not overwrite:
        raise FileExistsError(f"Output exists: {out_path}. Use --overwrite.")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    QC_DIR.mkdir(parents=True, exist_ok=True)

    variant_to_umis: Dict[str, List[str]] = defaultdict(list)
    total_pairs = 0
    total_pairs_with_valid_umi = 0

    with gzip.open(bed_path, "rt", encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 7:
                continue

            variant_id = parts[0].strip()
            read_name = parts[6].strip()

            total_pairs += 1

            umi = parse_readname_for_umi(read_name)
            if not valid_umi(umi):
                continue

            variant_to_umis[variant_id].append(umi)
            total_pairs_with_valid_umi += 1

    n_variants = 0
    with open(out_path, "wt", encoding="utf-8") as out:
        out.write("variant_id\tumi_count_exact\tumi_count_corrected\traw_read_pairs\n")
        for variant_id in sorted(variant_to_umis.keys()):
            umi_list = variant_to_umis[variant_id]
            exact = len(set(umi_list))
            corrected = corrected_umi_count(umi_list)
            raw_reads = len(umi_list)
            out.write(f"{variant_id}\t{exact}\t{corrected}\t{raw_reads}\n")
            n_variants += 1

    print(
        f"[INFO] {sample}: total_pairs={total_pairs}, "
        f"valid_umi_pairs={total_pairs_with_valid_umi}, "
        f"variants={n_variants}, output={out_path}",
        flush=True
    )

    return sample, total_pairs, total_pairs_with_valid_umi, n_variants

########################################
# Main
########################################

def main():
    args = parse_args()
    samples = args.samples if args.samples else SAMPLES

    results = []
    for sample in samples:
        results.append(process_one_sample(sample, overwrite=args.overwrite))

    with open(SUMMARY_TSV, "wt", encoding="utf-8") as out:
        out.write("sample\ttotal_pairs\tvalid_umi_pairs\tvariants\n")
        for sample, total_pairs, valid_pairs, n_variants in results:
            out.write(f"{sample}\t{total_pairs}\t{valid_pairs}\t{n_variants}\n")

    print("========================================", flush=True)
    print("[INFO] 06 finished successfully.", flush=True)
    print(f"[INFO] Summary TSV: {SUMMARY_TSV}", flush=True)
    print("========================================", flush=True)

if __name__ == "__main__":
    main()