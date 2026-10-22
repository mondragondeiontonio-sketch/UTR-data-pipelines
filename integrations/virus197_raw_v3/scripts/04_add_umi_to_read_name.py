#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
04_add_umi_to_read_name.py
python scripts/04_add_umi_to_read_name.py
Purpose
-------
Read UMI candidates from rest files, match them back to trimmed FASTQ by numeric
read ID, and rewrite FASTQ headers as:

    @read_id_UMI

Input
-----
work/02_trimmed/{sample}.r1.fastq.gz
work/02_trimmed/{sample}.r2.fastq.gz
work/02_rest/{sample}.txt

Output
------
work/03_umi_fastq/{sample}.r1.fastq.gz
work/03_umi_fastq/{sample}.r2.fastq.gz
work/03_qc/04_add_umi_summary.tsv

Usage
-----
python scripts/04_add_umi_to_read_name.py
python scripts/04_add_umi_to_read_name.py --samples 0h_1
python scripts/04_add_umi_to_read_name.py --overwrite
"""

import argparse
import gzip
from pathlib import Path
from typing import Dict, List, Optional, Tuple
from concurrent.futures import ProcessPoolExecutor, as_completed


########################################
# Hyperparameters / paths
########################################

THREADS = 24

TRIMMED_DIR = Path("work/02_trimmed")
REST_DIR = Path("work/02_rest")
OUTPUT_DIR = Path("work/03_umi_fastq")
QC_DIR = Path("work/03_qc")

SAMPLES = [

    "0h_1", "0h_2", "0h_3", "0h_4",
    "36h_1", "36h_2", "36h_3", "36h_4",
]

# UMI length filter
UMI_MIN = 10
UMI_MAX = 12
DISTANCE = 1

# FASTQ chunk size
CHUNK_SIZE = 100000

# Output summary
SUMMARY_TSV = QC_DIR / "04_add_umi_summary.tsv"


########################################
# Argument parser
########################################

def parse_args():
    parser = argparse.ArgumentParser(
        description="Add UMI to FASTQ read names using rest files."
    )
    parser.add_argument(
        "--samples",
        nargs="*",
        default=None,
        help="Optional subset of samples to process."
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing output FASTQ files."
    )
    return parser.parse_args()


########################################
# IO helpers
########################################

def open_gz_text(path: Path, mode: str):
    return gzip.open(path, mode, encoding="utf-8", newline="")


def read_fastq_record(handle) -> Optional[Tuple[str, str, str, str]]:
    header = handle.readline()
    if not header:
        return None
    seq = handle.readline()
    plus = handle.readline()
    qual = handle.readline()
    if not seq or not plus or not qual:
        raise ValueError("Incomplete FASTQ record encountered.")
    return (
        header.rstrip("\n"),
        seq.rstrip("\n"),
        plus.rstrip("\n"),
        qual.rstrip("\n"),
    )


def validate_fastq_record(
    header: str,
    seq: str,
    plus: str,
    qual: str,
    sample: str,
    read_label: str,
    record_num: int
):
    if not header.startswith("@"):
        raise ValueError(
            f"[{sample}][{read_label}] Record {record_num}: invalid FASTQ header: {header}"
        )
    if not plus.startswith("+"):
        raise ValueError(
            f"[{sample}][{read_label}] Record {record_num}: invalid plus line: {plus}"
        )
    if len(seq) != len(qual):
        raise ValueError(
            f"[{sample}][{read_label}] Record {record_num}: "
            f"sequence length {len(seq)} != quality length {len(qual)}"
        )


def extract_numeric_read_id(header: str) -> int:
    """
    Expect header like:
        @123
        @123 some_comment
    We use the first token after '@' and cast to int.
    """
    token = header[1:].split()[0]
    return int(token)


########################################
# Core logic
########################################

def parse_rest_file(
    rest_file: Path,
    sample: str,
    umi_min: int,
    umi_max: int,
    distance: int,
) -> Tuple[Dict[int, str], int, int]:
    """
    Parse rest file:
        UMI_SEQ READ_ID
    using robust whitespace split.

    Returns
    -------
    umi_dict: Dict[int, str]
        Mapping from numeric read_id -> umi_seq
    total_lines: int
    kept_lines: int
    """
    umi_dict: Dict[int, str] = {}
    total_lines = 0
    kept_lines = 0

    if not rest_file.exists():
        raise FileNotFoundError(f"[{sample}] Missing rest file: {rest_file}")

    with open(rest_file, "rt", encoding="utf-8") as f:
        for total_lines, line in enumerate(f, 1):
            line = line.strip()
            if not line:
                continue

            parts = line.split()
            if len(parts) < 2:
                continue

            umi_seq, read_name = parts[0], parts[1]

            if umi_min - distance <= len(umi_seq) <= umi_max + distance:
                try:
                    read_id = int(read_name)
                except ValueError:
                    continue
                umi_dict[read_id] = umi_seq
                kept_lines += 1

    return umi_dict, total_lines, kept_lines


def process_fastq_pair(
    sample: str,
    r1_file: Path,
    r2_file: Path,
    umi_dict: Dict[int, str],
    out_r1: Path,
    out_r2: Path,
    chunk_size: int,
) -> Tuple[int, int]:
    """
    Process trimmed paired FASTQ and rewrite read names with UMI.

    Returns
    -------
    total_pairs_seen: int
    total_pairs_written: int
    """
    total_pairs_seen = 0
    total_pairs_written = 0

    with open_gz_text(r1_file, "rt") as r1_handle, \
         open_gz_text(r2_file, "rt") as r2_handle, \
         open_gz_text(out_r1, "wt") as out1_handle, \
         open_gz_text(out_r2, "wt") as out2_handle:

        while True:
            r1_chunk = []
            r2_chunk = []

            for _ in range(chunk_size):
                rec1 = read_fastq_record(r1_handle)
                rec2 = read_fastq_record(r2_handle)

                if rec1 is None and rec2 is None:
                    break
                if (rec1 is None) != (rec2 is None):
                    raise ValueError(
                        f"[{sample}] R1/R2 FASTQ length mismatch during chunked reading."
                    )

                r1_chunk.append(rec1)
                r2_chunk.append(rec2)

            if not r1_chunk:
                break

            for rec_num, (r1_record, r2_record) in enumerate(zip(r1_chunk, r2_chunk), 1):
                total_pairs_seen += 1

                h1, s1, p1, q1 = r1_record
                h2, s2, p2, q2 = r2_record

                validate_fastq_record(h1, s1, p1, q1, sample, "R1", total_pairs_seen)
                validate_fastq_record(h2, s2, p2, q2, sample, "R2", total_pairs_seen)

                read_id_r1 = extract_numeric_read_id(h1)
                read_id_r2 = extract_numeric_read_id(h2)

                if read_id_r1 != read_id_r2:
                    raise ValueError(
                        f"[{sample}] Read ID mismatch between R1 and R2: "
                        f"{read_id_r1} vs {read_id_r2}"
                    )

                umi = umi_dict.get(read_id_r1)
                if umi is None:
                    continue

                new_header = f"@{read_id_r1}_{umi}"

                out1_handle.write(f"{new_header}\n{s1}\n+\n{q1}\n")
                out2_handle.write(f"{new_header}\n{s2}\n+\n{q2}\n")
                total_pairs_written += 1

    return total_pairs_seen, total_pairs_written


def process_one_sample(
    sample: str,
    overwrite: bool,
    umi_min: int,
    umi_max: int,
    distance: int,
    chunk_size: int,
) -> Tuple[str, int, int, int, int, float]:
    """
    Returns
    -------
    sample,
    rest_total_lines,
    rest_kept_lines,
    trimmed_pairs_seen,
    umi_pairs_written,
    write_rate
    """
    r1_file = TRIMMED_DIR / f"{sample}.r1.fastq.gz"
    r2_file = TRIMMED_DIR / f"{sample}.r2.fastq.gz"
    rest_file = REST_DIR / f"{sample}.txt"
    out_r1 = OUTPUT_DIR / f"{sample}.r1.fastq.gz"
    out_r2 = OUTPUT_DIR / f"{sample}.r2.fastq.gz"

    if not r1_file.exists():
        raise FileNotFoundError(f"[{sample}] Missing trimmed R1: {r1_file}")
    if not r2_file.exists():
        raise FileNotFoundError(f"[{sample}] Missing trimmed R2: {r2_file}")
    if not rest_file.exists():
        raise FileNotFoundError(f"[{sample}] Missing rest file: {rest_file}")

    if (out_r1.exists() or out_r2.exists()) and not overwrite:
        raise FileExistsError(
            f"[{sample}] Output exists. Use --overwrite to replace:\n"
            f"  {out_r1}\n  {out_r2}"
        )

    out_r1.parent.mkdir(parents=True, exist_ok=True)
    QC_DIR.mkdir(parents=True, exist_ok=True)

    umi_dict, rest_total_lines, rest_kept_lines = parse_rest_file(
        rest_file=rest_file,
        sample=sample,
        umi_min=umi_min,
        umi_max=umi_max,
        distance=distance,
    )

    trimmed_pairs_seen, umi_pairs_written = process_fastq_pair(
        sample=sample,
        r1_file=r1_file,
        r2_file=r2_file,
        umi_dict=umi_dict,
        out_r1=out_r1,
        out_r2=out_r2,
        chunk_size=chunk_size,
    )

    write_rate = (umi_pairs_written / trimmed_pairs_seen * 100) if trimmed_pairs_seen > 0 else 0.0

    print(
        f"[INFO] {sample}: rest_total={rest_total_lines}, "
        f"rest_kept={rest_kept_lines}, trimmed_pairs={trimmed_pairs_seen}, "
        f"umi_pairs_written={umi_pairs_written}, write_rate={write_rate:.2f}%",
        flush=True
    )

    return (
        sample,
        rest_total_lines,
        rest_kept_lines,
        trimmed_pairs_seen,
        umi_pairs_written,
        write_rate,
    )


########################################
# Main
########################################

def main():
    args = parse_args()

    selected_samples = args.samples if args.samples else SAMPLES

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    QC_DIR.mkdir(parents=True, exist_ok=True)

    print("========================================", flush=True)
    print("04_add_umi_to_read_name.py", flush=True)
    print(f"THREADS     : {THREADS}", flush=True)
    print(f"TRIMMED_DIR : {TRIMMED_DIR}", flush=True)
    print(f"REST_DIR    : {REST_DIR}", flush=True)
    print(f"OUTPUT_DIR  : {OUTPUT_DIR}", flush=True)
    print(f"QC_DIR      : {QC_DIR}", flush=True)
    print(f"UMI_MIN     : {UMI_MIN}", flush=True)
    print(f"UMI_MAX     : {UMI_MAX}", flush=True)
    print(f"DISTANCE    : {DISTANCE}", flush=True)
    print(f"CHUNK_SIZE  : {CHUNK_SIZE}", flush=True)
    print(f"SAMPLES     : {', '.join(selected_samples)}", flush=True)
    print("========================================", flush=True)

    results = []

    max_workers = min(THREADS, len(selected_samples)) if selected_samples else 1

    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        future_to_sample = {
            executor.submit(
                process_one_sample,
                sample,
                args.overwrite,
                UMI_MIN,
                UMI_MAX,
                DISTANCE,
                CHUNK_SIZE,
            ): sample
            for sample in selected_samples
        }

        for future in as_completed(future_to_sample):
            sample = future_to_sample[future]
            try:
                result = future.result()
                results.append(result)
            except Exception as e:
                print(f"[ERROR] Sample failed: {sample}\n{e}", flush=True)
                raise

    results.sort(key=lambda x: selected_samples.index(x[0]))

    with open(SUMMARY_TSV, "wt", encoding="utf-8") as out:
        out.write(
            "sample\trest_total_lines\trest_kept_lines\ttrimmed_pairs_seen\t"
            "umi_pairs_written\twrite_rate\n"
        )
        for row in results:
            sample, rest_total, rest_kept, trimmed_seen, umi_written, write_rate = row
            out.write(
                f"{sample}\t{rest_total}\t{rest_kept}\t{trimmed_seen}\t"
                f"{umi_written}\t{write_rate:.2f}\n"
            )

    print("========================================", flush=True)
    print("[INFO] All samples finished successfully.", flush=True)
    print(f"[INFO] Summary TSV: {SUMMARY_TSV}", flush=True)
    print("========================================", flush=True)


if __name__ == "__main__":
    main()
