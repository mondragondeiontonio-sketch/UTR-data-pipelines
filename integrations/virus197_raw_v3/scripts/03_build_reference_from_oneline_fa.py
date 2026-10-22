#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
01_build_reference_from_oneline_fa.py

Purpose
-------
Build a unique reference table and FASTA files from one or more oneline FASTA
library files.

Recommended unique ID
---------------------
unique_variant_id = variant_id + accession + coord_range
Example:
    VTILE_ID_466-00121__NC_035475.1__2401-2597

Why
---
Some raw variant_id values are duplicated across files or entries.
Using accession + coord_range makes the identifier biologically meaningful
and globally unique.

Input
-----
One or more FASTA files, e.g.:
    Vert_selected_virus_genomes_Lib1_final_filter_230208.oneline.fa
    Vert_selected_virus_genomes_Lib2_final_filter_230208.oneline.fa

Output
------
1) TSV:
    ref/library_reference.tsv

2) FASTA for full oligo:
    ref/library_reference.fa

3) FASTA for insert only:
    ref/library_insert_reference.fa

Notes
-----
- This script does NOT handle UMI.
- UMI is attached later to reads, then linked to variant after alignment.
- Default flanks for this library:
    left  = ACTGGCCGCTTCACTG   (16 nt)
    right = AGATCGGAAGAGCGTCG  (17 nt)
"""

import argparse
import csv
from pathlib import Path
from typing import Dict, Iterator, List, Tuple


def parse_args():
    parser = argparse.ArgumentParser(
        description="Build reference TSV/FASTA from oneline FASTA files."
    )
    parser.add_argument(
        "--input_fa",
        nargs="+",
        required=True,
        help="One or more input FASTA files"
    )
    parser.add_argument(
        "--outdir",
        required=True,
        help="Output directory, e.g. ref"
    )
    parser.add_argument(
        "--left_flank",
        default="ACTGGCCGCTTCACTG",
        help="Expected 5' constant flank"
    )
    parser.add_argument(
        "--right_flank",
        default="AGATCGGAAGAGCGTCG",
        help="Expected 3' constant flank"
    )
    parser.add_argument(
        "--allow_missing_flank",
        action="store_true",
        help="Allow missing flank; extract insert in best-effort mode"
    )
    return parser.parse_args()


def read_fasta(path: Path) -> Iterator[Tuple[str, str]]:
    """
    Simple FASTA reader.
    """
    header = None
    seq_chunks: List[str] = []

    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_chunks).upper()
                header = line[1:]
                seq_chunks = []
            else:
                seq_chunks.append(line)

        if header is not None:
            yield header, "".join(seq_chunks).upper()


def parse_header(header: str) -> Dict[str, str]:
    """
    Example:
    VTILE_ID_283-00001|AICHI_VIRUS_1|NC_001918.1|1,197|P|PREPRE_ID_283-00001|PRE_ID_283-00001
    """
    parts = header.split("|")

    return {
        "variant_id": parts[0] if len(parts) > 0 else "",
        "source_name": parts[1] if len(parts) > 1 else "",
        "accession": parts[2] if len(parts) > 2 else "",
        "coord_range": parts[3] if len(parts) > 3 else "",
        "strand": parts[4] if len(parts) > 4 else "",
        "prepre_id": parts[5] if len(parts) > 5 else "",
        "pre_id": parts[6] if len(parts) > 6 else "",
        "original_header": header,
    }


def sanitize_text(text: str) -> str:
    """
    Make a string safer for use in FASTA IDs / row keys.
    """
    if text is None:
        return ""
    text = text.strip()
    text = text.replace(",", "-")
    text = text.replace(" ", "_")
    text = text.replace("/", "_")
    text = text.replace("\\", "_")
    text = text.replace(":", "_")
    text = text.replace(";", "_")
    text = text.replace("|", "_")
    return text


def make_unique_variant_id(meta: Dict[str, str]) -> str:
    """
    Best unique ID:
        variant_id__accession__coord_range
    Example:
        VTILE_ID_466-00121__NC_035475.1__2401-2597
    """
    variant_id = sanitize_text(meta["variant_id"])
    accession = sanitize_text(meta["accession"])
    coord_range = sanitize_text(meta["coord_range"])

    unique_variant_id = f"{variant_id}__{accession}__{coord_range}"
    return unique_variant_id


def extract_insert_seq(
    seq: str,
    left_flank: str,
    right_flank: str,
    allow_missing_flank: bool = False
) -> Tuple[str, bool, bool]:
    """
    Extract insert sequence between constant flanks.

    Returns
    -------
    insert_seq, left_found, right_found
    """
    left_found = seq.startswith(left_flank)
    right_found = seq.endswith(right_flank)

    if left_found and right_found:
        insert_seq = seq[len(left_flank): len(seq) - len(right_flank)]
        return insert_seq, True, True

    if not allow_missing_flank:
        raise ValueError(
            f"Flank mismatch. left_found={left_found}, right_found={right_found}, "
            f"seq_head={seq[:30]}, seq_tail={seq[-30:]}"
        )

    start = len(left_flank) if left_found else 0
    end = len(seq) - len(right_flank) if right_found else len(seq)
    if end < start:
        end = start

    insert_seq = seq[start:end]
    return insert_seq, left_found, right_found


def write_fasta(records: List[Tuple[str, str]], outpath: Path):
    with open(outpath, "w", encoding="utf-8") as f:
        for rid, seq in records:
            f.write(f">{rid}\n{seq}\n")


def main():
    args = parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    tsv_path = outdir / "library_reference.tsv"
    full_fa_path = outdir / "library_reference.fa"
    insert_fa_path = outdir / "library_insert_reference.fa"

    rows = []
    full_fa_records: List[Tuple[str, str]] = []
    insert_fa_records: List[Tuple[str, str]] = []

    seen_unique_ids = set()
    duplicate_unique_ids = []

    n_total = 0
    n_left_ok = 0
    n_right_ok = 0

    for fa in args.input_fa:
        fa_path = Path(fa)
        source_file = fa_path.name

        print(f"[INFO] Reading: {fa_path}", flush=True)

        for header, seq in read_fasta(fa_path):
            n_total += 1

            meta = parse_header(header)
            unique_variant_id = make_unique_variant_id(meta)

            if unique_variant_id in seen_unique_ids:
                duplicate_unique_ids.append(unique_variant_id)
                raise ValueError(
                    f"Duplicate unique_variant_id still found after accession+coord disambiguation: "
                    f"{unique_variant_id}"
                )
            seen_unique_ids.add(unique_variant_id)

            insert_seq, left_found, right_found = extract_insert_seq(
                seq=seq,
                left_flank=args.left_flank,
                right_flank=args.right_flank,
                allow_missing_flank=args.allow_missing_flank
            )

            if left_found:
                n_left_ok += 1
            if right_found:
                n_right_ok += 1

            row = {
                "unique_variant_id": unique_variant_id,
                "variant_id": meta["variant_id"],
                "source_file": source_file,
                "source_name": meta["source_name"],
                "accession": meta["accession"],
                "coord_range": meta["coord_range"],
                "strand": meta["strand"],
                "prepre_id": meta["prepre_id"],
                "pre_id": meta["pre_id"],
                "full_oligo_seq": seq,
                "insert_seq": insert_seq,
                "oligo_length": len(seq),
                "insert_length": len(insert_seq),
                "original_header": meta["original_header"],
            }
            rows.append(row)

            full_fa_records.append((unique_variant_id, seq))
            insert_fa_records.append((unique_variant_id, insert_seq))

    fieldnames = [
        "unique_variant_id",
        "variant_id",
        "source_file",
        "source_name",
        "accession",
        "coord_range",
        "strand",
        "prepre_id",
        "pre_id",
        "full_oligo_seq",
        "insert_seq",
        "oligo_length",
        "insert_length",
        "original_header",
    ]

    with open(tsv_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    write_fasta(full_fa_records, full_fa_path)
    write_fasta(insert_fa_records, insert_fa_path)

    print(f"[INFO] Total variants           : {n_total}", flush=True)
    print(f"[INFO] Left flank matched      : {n_left_ok}/{n_total}", flush=True)
    print(f"[INFO] Right flank matched     : {n_right_ok}/{n_total}", flush=True)
    print(f"[INFO] Reference TSV written   : {tsv_path}", flush=True)
    print(f"[INFO] Full FASTA written      : {full_fa_path}", flush=True)
    print(f"[INFO] Insert FASTA written    : {insert_fa_path}", flush=True)
    print("[INFO] Done.", flush=True)


if __name__ == "__main__":
    main()