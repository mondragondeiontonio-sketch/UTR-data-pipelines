#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
01_rename_fastq.py


python scripts/01_rename_fastq.py \
  --input_dir rawdata/secondary_screen \
  --output_dir work/01_renamed \
  --jobs 9 \
  --overwrite

功能：
- 兼容以下输入文件格式：
    sample.r1.fq.gz / sample.r2.fq.gz
    sample.r1.fastq.gz / sample.r2.fastq.gz
    sample.r1.fq / sample.r2.fq
    sample.r1.fastq / sample.r2.fastq
- 输出默认统一为：
    sample.r1.fastq.gz
    sample.r2.fastq.gz
- 按 sample 多进程并行
- 每个 sample 内顺序读写，保证 R1/R2 严格同步
"""

import argparse
import gzip
import re
from pathlib import Path
from typing import List, Tuple, Optional
from concurrent.futures import ProcessPoolExecutor, as_completed


SUPPORTED_R1_SUFFIXES = [
    ".r1.fq.gz",
    ".r1.fastq.gz",
    ".r1.fq",
    ".r1.fastq",
]

SUPPORTED_R2_SUFFIXES = [
    ".r2.fq.gz",
    ".r2.fastq.gz",
    ".r2.fq",
    ".r2.fastq",
]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Rename paired FASTQ headers to synchronized numeric IDs."
    )
    parser.add_argument(
        "--input_dir",
        required=True,
        help="Directory containing paired FASTQ files"
    )
    parser.add_argument(
        "--output_dir",
        required=True,
        help="Directory for renamed FASTQ output"
    )
    parser.add_argument(
        "--samples",
        nargs="*",
        default=None,
        help="Optional list of sample names to process. If omitted, auto-detect."
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing output files"
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        help="Number of samples to process in parallel"
    )
    return parser.parse_args()


def strip_r1_suffix(filename: str) -> Optional[str]:
    for suf in SUPPORTED_R1_SUFFIXES:
        if filename.endswith(suf):
            return filename[:-len(suf)]
    return None


def find_paired_files(input_dir: Path, sample: str) -> Tuple[Path, Path]:
    candidates = [
        (".r1.fq.gz", ".r2.fq.gz"),
        (".r1.fastq.gz", ".r2.fastq.gz"),
        (".r1.fq", ".r2.fq"),
        (".r1.fastq", ".r2.fastq"),
    ]

    for r1_suf, r2_suf in candidates:
        r1 = input_dir / f"{sample}{r1_suf}"
        r2 = input_dir / f"{sample}{r2_suf}"
        if r1.exists() and r2.exists():
            return r1, r2

    raise FileNotFoundError(
        f"Cannot find paired FASTQ files for sample '{sample}'. "
        f"Supported suffixes: {SUPPORTED_R1_SUFFIXES}"
    )


def detect_samples(input_dir: Path) -> List[str]:
    samples = set()
    for f in sorted(input_dir.iterdir()):
        if not f.is_file():
            continue
        sample = strip_r1_suffix(f.name)
        if sample is None:
            continue
        try:
            find_paired_files(input_dir, sample)
            samples.add(sample)
        except FileNotFoundError:
            pass
    return sorted(samples)


def open_maybe_gzip(path: Path, mode: str):
    """
    文本模式打开，自动识别 .gz 或普通文本
    mode 应为 'rt' 或 'wt'
    """
    if path.suffix == ".gz":
        return gzip.open(path, mode, encoding="utf-8", newline="")
    return open(path, mode, encoding="utf-8", newline="")


def read_fastq_record(handle) -> Tuple[Optional[str], Optional[str], Optional[str], Optional[str]]:
    header = handle.readline()
    if not header:
        return None, None, None, None

    seq = handle.readline()
    plus = handle.readline()
    qual = handle.readline()

    if not seq or not plus or not qual:
        raise ValueError("Incomplete FASTQ record encountered.")

    return header.rstrip("\n"), seq.rstrip("\n"), plus.rstrip("\n"), qual.rstrip("\n")


def validate_fastq_record(header: str, seq: str, plus: str, qual: str,
                          sample: str, read_label: str, record_id: int):
    if not header.startswith("@"):
        raise ValueError(
            f"[{sample}][{read_label}] Record {record_id}: header does not start with '@': {header}"
        )
    if not plus.startswith("+"):
        raise ValueError(
            f"[{sample}][{read_label}] Record {record_id}: plus line does not start with '+': {plus}"
        )
    if len(seq) != len(qual):
        raise ValueError(
            f"[{sample}][{read_label}] Record {record_id}: sequence length ({len(seq)}) "
            f"!= quality length ({len(qual)})"
        )


def rename_one_sample(sample: str, input_dir: str, output_dir: str, overwrite: bool = False):
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)

    in_r1, in_r2 = find_paired_files(input_dir, sample)

    out_r1 = output_dir / f"{sample}.r1.fastq.gz"
    out_r2 = output_dir / f"{sample}.r2.fastq.gz"

    if (out_r1.exists() or out_r2.exists()) and not overwrite:
        raise FileExistsError(
            f"Output exists for sample {sample}. Use --overwrite to replace.\n"
            f"Existing: {out_r1}, {out_r2}"
        )

    out_r1.parent.mkdir(parents=True, exist_ok=True)

    total = 0
    with open_maybe_gzip(in_r1, "rt") as f1, \
         open_maybe_gzip(in_r2, "rt") as f2, \
         gzip.open(out_r1, "wt", encoding="utf-8", newline="") as o1, \
         gzip.open(out_r2, "wt", encoding="utf-8", newline="") as o2:

        while True:
            r1 = read_fastq_record(f1)
            r2 = read_fastq_record(f2)

            eof1 = r1[0] is None
            eof2 = r2[0] is None

            if eof1 and eof2:
                break
            if eof1 != eof2:
                raise ValueError(
                    f"[{sample}] R1/R2 FASTQ length mismatch: one file ended before the other."
                )

            total += 1

            h1, s1, p1, q1 = r1
            h2, s2, p2, q2 = r2

            validate_fastq_record(h1, s1, p1, q1, sample, "R1", total)
            validate_fastq_record(h2, s2, p2, q2, sample, "R2", total)

            new_header = f"@{total}"
            o1.write(f"{new_header}\n{s1}\n+\n{q1}\n")
            o2.write(f"{new_header}\n{s2}\n+\n{q2}\n")

            if total % 1_000_000 == 0:
                print(f"[{sample}] Processed {total:,} read pairs...", flush=True)

    return (
        f"[{sample}] Done. Total read pairs renamed: {total:,} | "
        f"Input: {in_r1.name}, {in_r2.name}"
    )


def main():
    args = parse_args()
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)

    if not input_dir.exists():
        raise FileNotFoundError(f"Input directory not found: {input_dir}")

    if args.samples is None or len(args.samples) == 0:
        samples = detect_samples(input_dir)
    else:
        samples = args.samples

    if not samples:
        raise RuntimeError(
            f"No valid samples found in {input_dir}. "
            f"Expected one of:\n"
            f"  sample.r1.fq.gz / sample.r2.fq.gz\n"
            f"  sample.r1.fastq.gz / sample.r2.fastq.gz\n"
            f"  sample.r1.fq / sample.r2.fq\n"
            f"  sample.r1.fastq / sample.r2.fastq"
        )

    print("Detected samples:")
    for s in samples:
        try:
            r1, r2 = find_paired_files(input_dir, s)
            print(f"  - {s}  ({r1.name}, {r2.name})")
        except FileNotFoundError:
            print(f"  - {s}  (pair not found)")
    print()

    jobs = max(1, min(args.jobs, len(samples)))
    print(f"Running with {jobs} parallel worker(s).\n", flush=True)

    if jobs == 1:
        for sample in samples:
            msg = rename_one_sample(
                sample=sample,
                input_dir=str(input_dir),
                output_dir=str(output_dir),
                overwrite=args.overwrite
            )
            print(msg, flush=True)
    else:
        with ProcessPoolExecutor(max_workers=jobs) as executor:
            futures = {
                executor.submit(
                    rename_one_sample,
                    sample,
                    str(input_dir),
                    str(output_dir),
                    args.overwrite
                ): sample
                for sample in samples
            }

            for future in as_completed(futures):
                sample = futures[future]
                try:
                    msg = future.result()
                    print(msg, flush=True)
                except Exception as e:
                    print(f"[{sample}] FAILED: {e}", flush=True)
                    raise

    print("\nAll done.", flush=True)


if __name__ == "__main__":
    main()