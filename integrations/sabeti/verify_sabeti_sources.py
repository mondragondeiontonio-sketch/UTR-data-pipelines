#!/usr/bin/env python3
"""Independent verification of the Sabeti/MPRAu public-source closure.

Checks, without rebuilding the benchmark:
  1. every official FASTA record is 133 nt with one Rbar and one Radp;
  2. all 30,532 official oligo IDs are present;
  3. all 15,266 Ref/Alt insert pairs are one exact allele substitution;
  4. the supplement's 18 log2FC columns match fastUTR_mpra.txt;
  5. the fixed construct parts map to FJ376737 / U55763 as documented.

Run:
  python3 -I scripts/verify_sabeti_sources.py
"""

from __future__ import annotations

import sys
import os
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ["SABETI_WORKSPACE"]).resolve()
SABETI = ROOT / "data" / "Sabeti"
CLOSURE = SABETI / "source_closure"
FASTA = CLOSURE / "MPRAu_repo" / "data" / "GWASrewritepos_CMS_alignment_file.fasta"
SUPPLEMENT = CLOSURE / "media-2.xlsx"
FASTUTR = SABETI / "rawdata_and_cache" / "fastUTR_mpra.txt"
CONSTRUCT = SABETI / "rawdata_and_cache" / "pmirGLO_construct.txt"
CELLS = ("HEK293FT", "HEPG2", "HMEC", "K562", "GM12878", "SKNSH")
RBAR = "CGAGCTCGCTAGCCT"
RADP = "AGATCGGAAGAGCGTCG"


def read_fasta(path: Path):
    header, chunks, records = None, [], []
    for raw in path.open():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks)))
            header, chunks = line[1:], []
        else:
            chunks.append(line.upper())
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def read_genbank(path: Path) -> str:
    chunks, in_origin = [], False
    for line in path.open(errors="ignore"):
        if line.startswith("ORIGIN"):
            in_origin = True
            continue
        if line.startswith("//"):
            break
        if in_origin:
            chunks.append("".join(ch for ch in line if ch.isalpha()))
    return "".join(chunks).upper()


def main() -> int:
    failures = []

    def check(condition: bool, message: str) -> None:
        print(("PASS  " if condition else "FAIL  ") + message)
        if not condition:
            failures.append(message)

    records = read_fasta(FASTA)
    check(len(records) == 44227, f"FASTA records = {len(records)} (expected 44,227)")
    check(all(len(seq) == 133 for _, seq in records), "all FASTA records are 133 nt")
    check(all(seq.count(RBAR) == 1 for _, seq in records), "each record has one Rbar")
    check(all(seq.count(RADP) == 1 for _, seq in records), "each record has one Radp")

    by_token = {}
    for header, seq in records:
        start = seq.index(RBAR) + len(RBAR)
        insert = seq[start:seq.index(RADP, start)]
        for token in header.split("/"):
            old = by_token.setdefault(token, insert)
            if old != insert:
                failures.append(f"conflicting sequences for {token}")
    check(not any("conflicting sequences" in x for x in failures), "no conflicting token sequences")

    oligo = pd.read_excel(SUPPLEMENT, sheet_name="Oligo Variant Info", engine="openpyxl")
    results = pd.read_excel(SUPPLEMENT, sheet_name="Variant MPRA Results", engine="openpyxl")
    check(len(oligo) == 30532, f"oligo rows = {len(oligo)} (expected 30,532)")
    check(len(results) == 15266, f"variant rows = {len(results)} (expected 15,266)")
    check(set(oligo["oligo_id"]) <= set(by_token), "all official oligo IDs present in FASTA")

    oligo = oligo.assign(allele=oligo["tag"].str.lower())
    lookup = {(r.mpra_variant_id, r.allele): r for r in oligo.itertuples(index=False)}
    bad = 0
    for variant_id in results["mpra_variant_id"]:
        ref_row, alt_row = lookup[(variant_id, "ref")], lookup[(variant_id, "alt")]
        ref_seq = by_token[ref_row.oligo_id]
        alt_seq = by_token[alt_row.oligo_id]
        ref, alt = str(ref_row.ref_allele), str(alt_row.alt_allele)
        positions = []
        cursor = 0
        while True:
            pos = ref_seq.find(ref, cursor)
            if pos < 0:
                break
            if ref_seq[:pos] + alt + ref_seq[pos + len(ref):] == alt_seq:
                positions.append(pos)
            cursor = pos + 1
        bad += len(positions) != 1
    check(bad == 0, f"allele-pair failures = {bad} (expected 0)")

    fast = pd.read_csv(FASTUTR, sep="\t")
    merged = fast.merge(results, on="mpra_variant_id", suffixes=("_fast", "_supp"))
    check(len(merged) == 15266, f"fastUTR/supplement matched rows = {len(merged)}")
    worst = 0.0
    for cell in CELLS:
        for tag in ("Skew", "Ref", "Alt"):
            column = f"log2FoldChange_{tag}_{cell}"
            a = merged[column + "_fast"] if column + "_fast" in merged else merged[column]
            b = merged[column + "_supp"] if column + "_supp" in merged else merged[column]
            worst = max(worst, float(np.nanmax(np.abs(a - b))))
    check(worst < 1e-6, f"max |supplement - fastUTR| = {worst:.3e} (expected < 1e-6)")

    parts = {}
    for line in CONSTRUCT.open():
        if line.strip():
            name, sequence = line.rstrip("\n").split("\t")
            parts[name] = sequence.upper()
    backbone = read_genbank(CLOSURE / "FJ376737.gb")
    egfp = read_genbank(CLOSURE / "U55763.gb")
    check(len(backbone) == 7350, f"FJ376737 length = {len(backbone)} (expected 7,350)")
    check(backbone.find(parts["5utr"]) == 5361, "5utr maps to FJ376737 1-based 5362")
    check(parts["3utr.2"][28:] == backbone[:327], "3utr.2[28:] maps to FJ376737 1-327")
    orf_diffs = sum(a != b for a, b in zip(parts["orf"], egfp[612:1332]))
    check(orf_diffs == 10, f"ORF vs U55763 613-1332 differences = {orf_diffs} (expected 10)")

    print()
    if failures:
        print(f"FAILED: {len(failures)} check(s)")
        return 1
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
