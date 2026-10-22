#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import gzip
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

########################################
# Hyperparameters
########################################

BED_DIR = Path("work/04_beds")
OUT_DIR = Path("work/05_counts_umi")
QC_DIR = Path("work/05_qc")

SAMPLES = [
    "0h_1", "0h_2", "0h_3", "0h_4",
    "36h_1", "36h_2", "36h_3", "36h_4",
]

BED_SUFFIX = ".filtered.bedpe.gz"
OUT_SUFFIX = ".txt"

N_WORKERS =48
MIN_UMI_LEN = 9
MAX_UMI_LEN = 13
VALID_BASES = set("ACGTN")

SUMMARY_TSV = QC_DIR / "06_umi_dedup_fast_summary.tsv"

########################################
# Helpers
########################################

def parse_args():
    parser = argparse.ArgumentParser(description="Fast exact UMI dedup from BEDPE")
    parser.add_argument("--samples", nargs="*", default=None)
    parser.add_argument("--overwrite", action="store_true")
    return parser.parse_args()

def parse_readname_for_umi(read_name: str) -> str:
    if "_" not in read_name:
        return ""
    return read_name.rsplit("_", 1)[1].strip().upper()

def valid_umi(umi: str) -> bool:
    if not umi:
        return False
    if len(umi) < MIN_UMI_LEN or len(umi) > MAX_UMI_LEN:
        return False
    if any(base not in VALID_BASES for base in umi):
        return False
    return True

def process_one_sample(sample: str, overwrite: bool = False):
    bed_path = BED_DIR / f"{sample}{BED_SUFFIX}"
    out_path = OUT_DIR / f"{sample}{OUT_SUFFIX}"

    if not bed_path.exists():
        raise FileNotFoundError(f"Missing BEDPE: {bed_path}")
    if out_path.exists() and not overwrite:
        raise FileExistsError(f"Output exists: {out_path}. Use --overwrite.")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    QC_DIR.mkdir(parents=True, exist_ok=True)

    # variant -> set(UMI)
    variant_to_umis = defaultdict(set)
    # variant -> raw read pairs
    variant_to_raw = defaultdict(int)

    total_pairs = 0
    valid_umi_pairs = 0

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

            valid_umi_pairs += 1
            variant_to_raw[variant_id] += 1
            variant_to_umis[variant_id].add(umi)

    with open(out_path, "wt", encoding="utf-8") as out:
        out.write("variant_id\tumi_count_exact\traw_read_pairs\n")
        for variant_id in sorted(variant_to_raw.keys()):
            out.write(
                f"{variant_id}\t{len(variant_to_umis[variant_id])}\t{variant_to_raw[variant_id]}\n"
            )

    n_variants = len(variant_to_raw)

    print(
        f"[INFO] {sample}: total_pairs={total_pairs}, "
        f"valid_umi_pairs={valid_umi_pairs}, "
        f"variants={n_variants}, output={out_path}",
        flush=True
    )

    return sample, total_pairs, valid_umi_pairs, n_variants

########################################
# Main
########################################

def main():
    args = parse_args()
    samples = args.samples if args.samples else SAMPLES

    results = []
    with ProcessPoolExecutor(max_workers=min(N_WORKERS, len(samples))) as ex:
        futures = {
            ex.submit(process_one_sample, sample, args.overwrite): sample
            for sample in samples
        }
        for fut in as_completed(futures):
            results.append(fut.result())

    results.sort(key=lambda x: samples.index(x[0]))

    with open(SUMMARY_TSV, "wt", encoding="utf-8") as out:
        out.write("sample\ttotal_pairs\tvalid_umi_pairs\tvariants\n")
        for row in results:
            out.write("\t".join(map(str, row)) + "\n")

    print("========================================", flush=True)
    print("[INFO] Fast exact UMI dedup finished.", flush=True)
    print(f"[INFO] Summary TSV: {SUMMARY_TSV}", flush=True)
    print("========================================", flush=True)

if __name__ == "__main__":
    main()