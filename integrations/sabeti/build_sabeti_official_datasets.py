#!/usr/bin/env python3
"""Build the six Sabeti/MPRAu benchmark CSVs from official public sources.

Sources
-------
* Griesemer et al., Cell 2021, Supplementary Table 1 (bioRxiv media-2.xlsx):
  sheets ``Variant MPRA Results`` and ``Oligo Variant Info``.
* jxmavs/MPRAu, ``data/GWASrewritepos_CMS_alignment_file.fasta``: the 133-nt
  library sequences used for read alignment.
* ``pmirGLO_construct.txt``: fixed pmirGLO:Delta-luc::gfp reporter context,
  verified against GenBank FJ376737 and Addgene #176640.

Insert definition
-----------------
Each 133-nt library record contains one 5' adapter (Rbar,
``CGAGCTCGCTAGCCT``) and one 3' adapter (Radp, ``AGATCGGAAGAGCGTCG``).
The 3'UTR insert is the sequence strictly between them.  It is at most 101 nt;
for short UTRs the remainder of the 133-nt record is fixed reporter context,
not UTR.  The adapter occurrences are unique in every record, so the boundary
is unambiguous.

Allele validation
-----------------
For every one of the 15,266 variants, the Ref and Alt library sequences differ
by exactly one allele substitution at a unique position.  This position is
stored as ``variant_offset`` (0-based, in transcript orientation).
"""

from __future__ import annotations

import hashlib
import os
import json
import shutil
from collections import Counter
from pathlib import Path

import pandas as pd

ROOT = Path(os.environ["SABETI_WORKSPACE"]).resolve()
SABETI = ROOT / "data" / "Sabeti"
CLOSURE = SABETI / "source_closure"
REPO_FASTA = CLOSURE / "MPRAu_repo" / "data" / "GWASrewritepos_CMS_alignment_file.fasta"
SUPPLEMENT = CLOSURE / "media-2.xlsx"
CONSTRUCT = SABETI / "rawdata_and_cache" / "pmirGLO_construct.txt"
CELLS = ("HEK293FT", "HEPG2", "HMEC", "K562", "GM12878", "SKNSH")
RBAR = "CGAGCTCGCTAGCCT"
RADP = "AGATCGGAAGAGCGTCG"


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    chunks: list[str] = []
    with path.open() as handle:
        for raw in handle:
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


def md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def load_oligo_sequences() -> dict[str, str]:
    """Map every official oligo_id to its adapter-trimmed 3'UTR insert."""
    by_token: dict[str, str] = {}
    for header, sequence in read_fasta(REPO_FASTA):
        assert len(sequence) == 133, (header, len(sequence))
        assert sequence.count(RBAR) == 1, (header, "Rbar count")
        assert sequence.count(RADP) == 1, (header, "Radp count")
        start = sequence.index(RBAR) + len(RBAR)
        end = sequence.index(RADP, start)
        insert = sequence[start:end]
        assert 0 < len(insert) <= 101, (header, len(insert))
        for token in header.split("/"):
            if token in by_token:
                assert by_token[token] == insert, (token, "conflicting sequences")
            by_token[token] = insert
    return by_token


def load_construct() -> dict[str, str]:
    parts: dict[str, str] = {}
    with CONSTRUCT.open() as handle:
        for line in handle:
            if not line.strip():
                continue
            name, sequence = line.rstrip("\n").split("\t")
            parts[name] = sequence.upper()
    required = {"5utr", "orf", "3utr.1", "3utr.2"}
    assert required <= set(parts), required - set(parts)
    # The deposit's 3utr.2 starts at Radp position 2; restore the first A so
    # that the fixed context contains the complete AGATCGGAAGAGCGTCG adapter.
    assert parts["3utr.2"].startswith(RADP[1:])
    parts["3utr.2_full"] = "A" + parts["3utr.2"]
    return parts


def variant_category(variant_id: str) -> str:
    if variant_id.endswith("_2"):
        return "alt_background_2"
    if "_E-E" in variant_id:
        return "end_to_end"
    if variant_id.endswith("_5'_End") or variant_id.endswith("_3'_End"):
        return "utr_end"
    return "primary"


def main() -> None:
    CLOSURE.mkdir(parents=True,exist_ok=True)
    (ROOT / "data" / "3UTR_data_original").mkdir(parents=True,exist_ok=True)
    backup = CLOSURE / "legacy_benchmark_backup"
    backup.mkdir(exist_ok=True)
    for cell in CELLS:
        source = SABETI / f"Sabeti_{cell}_stability.csv"
        target = backup / source.name
        if source.exists() and not target.exists():
            shutil.copy2(source, target)

    sequences = load_oligo_sequences()
    parts = load_construct()

    oligo = pd.read_excel(SUPPLEMENT, sheet_name="Oligo Variant Info", engine="openpyxl")
    results = pd.read_excel(SUPPLEMENT, sheet_name="Variant MPRA Results", engine="openpyxl")

    assert results["mpra_variant_id"].is_unique
    assert len(oligo) == 2 * len(results) == 30532
    assert set(oligo["oligo_id"]) <= set(sequences)
    assert not oligo.duplicated(["mpra_variant_id", "tag"]).any()
    results = results.set_index("mpra_variant_id")

    oligo["allele"] = oligo["tag"].str.lower()
    oligo["insert_sequence"] = oligo["oligo_id"].map(sequences)

    # Pair-wise allele validation and empirical variant offset.
    lookup = {
        (row.mpra_variant_id, row.allele): row
        for row in oligo.itertuples(index=False)
    }
    offsets: dict[str, int] = {}
    pair_types: dict[str, str] = {}
    for variant_id in results.index:
        ref_row = lookup[(variant_id, "ref")]
        alt_row = lookup[(variant_id, "alt")]
        ref_seq, alt_seq = ref_row.insert_sequence, alt_row.insert_sequence
        ref_allele, alt_allele = str(ref_row.ref_allele), str(alt_row.alt_allele)
        positions = []
        cursor = 0
        while True:
            pos = ref_seq.find(ref_allele, cursor)
            if pos < 0:
                break
            if ref_seq[:pos] + alt_allele + ref_seq[pos + len(ref_allele):] == alt_seq:
                positions.append(pos)
            cursor = pos + 1
        if len(positions) != 1:
            raise ValueError(f"{variant_id}: expected one allele position, got {positions}")
        offsets[variant_id] = positions[0]
        pair_types[variant_id] = "SNV" if len(ref_allele) == len(alt_allele) == 1 else "indel"

    # Official per-cell, per-allele measurements.
    metric_columns = {}
    for cell in CELLS:
        for tag in ("Skew", "Ref", "Alt"):
            for metric in ("log2FoldChange", "lfcSE", "pvalue", "padj"):
                column = f"{metric}_{tag}_{cell}"
                assert column in results.columns, column
                metric_columns[column] = results[column]

    rows: list[dict[str, object]] = []
    for row in oligo.itertuples(index=False):
        variant_id = row.mpra_variant_id
        tag = row.tag.capitalize()
        record: dict[str, object] = {
            "variant_id": variant_id,
            "variant_id_base": row.variant_id,
            "allele": row.allele,
            "oligo_id": row.oligo_id,
            "chrom": row.chrom,
            "var_start": int(row.var_start),
            "var_end": int(row.var_end),
            "strand": row.strand,
            "oligo_starts": row.oligo_starts,
            "oligo_ends": row.oligo_ends,
            "ref_allele": row.ref_allele,
            "alt_allele": row.alt_allele,
            "variant_offset": offsets[variant_id],
            "variant_type": pair_types[variant_id],
            "allele_pair_check": "PASS",
            "variant_category": variant_category(variant_id),
            "other_var_in_oligo_window": row.other_var_in_oligo_window,
            "genes": row.genes,
            "gene_symbols": row.gene_symbols,
            "insert_sequence": row.insert_sequence,
            "insert_length": len(row.insert_sequence),
            "reporter_3utr_sequence": (
                parts["3utr.1"] + row.insert_sequence + parts["3utr.2_full"]
            ),
            "reporter_cassette_DNA": (
                parts["5utr"] + parts["orf"] + parts["3utr.1"]
                + row.insert_sequence + parts["3utr.2_full"]
            ),
        }
        for column, values in metric_columns.items():
            record[column] = values.loc[variant_id]
        rows.append(record)

    master = pd.DataFrame(rows)
    master_path = CLOSURE / "Sabeti_MPRAu_official_long.tsv"
    master.to_csv(master_path, sep="\t", index=False)
    print(f"master: {master.shape} -> {master_path}")

    # Common variant set: official Ref and Alt measurements in all six cells.
    required = [f"log2FoldChange_{tag}_{cell}" for cell in CELLS for tag in ("Ref", "Alt")]
    common = master.dropna(subset=required).copy()
    common_variants = common["variant_id"].nunique()
    assert common_variants == 15197, common_variants
    assert len(common) == 30394, len(common)

    # One row per unique insert sequence.  Representative priority:
    # primary background > UTR-end > end-to-end > alternate background.
    priority = {"primary": 0, "utr_end": 1, "end_to_end": 2, "alt_background_2": 3}
    common["_priority"] = common["variant_category"].map(priority)
    common["_tag_priority"] = common["allele"].map({"ref": 0, "alt": 1})
    common = common.sort_values(
        ["_priority", "variant_id", "_tag_priority"], kind="mergesort"
    )
    group_sizes = common.groupby("insert_sequence")["insert_sequence"].transform("size")
    common["sequence_group_size"] = group_sizes
    representative = common.drop_duplicates("insert_sequence", keep="first").copy()
    assert representative["insert_sequence"].is_unique
    assert len(representative) == 30058, len(representative)
    print(f"benchmark rows per cell: {len(representative)}")

    summary = {
        "supplement_md5": md5(SUPPLEMENT),
        "repo_fasta_md5": md5(REPO_FASTA),
        "construct_md5": md5(CONSTRUCT),
        "n_variants_official": int(len(results)),
        "n_variant_allele_rows": int(len(master)),
        "n_variants_common_six_cells": int(common_variants),
        "n_common_allele_rows": int(len(common)),
        "n_unique_inserts": int(len(representative)),
        "duplicate_insert_surplus_rows": int(len(common) - len(representative)),
        "insert_length_min": int(representative["insert_sequence"].str.len().min()),
        "insert_length_max": int(representative["insert_sequence"].str.len().max()),
        "allele_pair_check": dict(Counter(master["allele_pair_check"])),
        "variant_type": dict(Counter(master.drop_duplicates("variant_id")["variant_type"])),
        "variant_category": dict(Counter(master.drop_duplicates("variant_id")["variant_category"])),
        "duplicate_groups": int((common.groupby("insert_sequence").size() > 1).sum()),
        "rows_in_duplicate_groups": int((group_sizes > 1).sum()),
        "max_sequence_group_size": int(group_sizes.max()),
        "cells": {},
    }

    output_columns = [
        "variant_id", "allele", "oligo_id", "chrom", "var_start", "var_end",
        "strand", "ref_allele", "alt_allele", "variant_offset", "insert_sequence",
        "sequence_group_size",
    ]
    for cell in CELLS:
        frame = representative[output_columns].copy()
        # Each row keeps the measurement for its own allele.
        values = representative.apply(
            lambda row, c=cell: row[f"log2FoldChange_{'Ref' if row['allele'] == 'ref' else 'Alt'}_{c}"],
            axis=1,
        )
        frame[f"log2FC_{cell}"] = values
        labels = frame[f"log2FC_{cell}"].astype(float)
        frame[f"zscore_{cell}"] = (labels - labels.mean()) / labels.std(ddof=0)
        path = SABETI / f"Sabeti_{cell}_stability.csv"
        frame.to_csv(path, index=False)
        summary["cells"][cell] = {
            "rows": int(len(frame)),
            "label_mean": float(labels.mean()),
            "label_sd": float(labels.std(ddof=0)),
            "label_min": float(labels.min()),
            "label_max": float(labels.max()),
            "file_md5": md5(path),
        }
        print(f"{cell}: {len(frame)} rows -> {path}")

    # Compact per-variant pair-validation table.
    ref_rows = master[master["allele"] == "ref"].set_index("variant_id")
    alt_rows = master[master["allele"] == "alt"].set_index("variant_id")
    pair_table = pd.DataFrame({
        "variant_id": ref_rows.index,
        "ref_allele": ref_rows["ref_allele"],
        "alt_allele": ref_rows["alt_allele"],
        "variant_type": ref_rows["variant_type"],
        "strand": ref_rows["strand"],
        "chrom": ref_rows["chrom"],
        "var_start": ref_rows["var_start"],
        "var_end": ref_rows["var_end"],
        "variant_offset": ref_rows["variant_offset"],
        "insert_sequence_ref": ref_rows["insert_sequence"],
        "insert_sequence_alt": alt_rows.loc[ref_rows.index, "insert_sequence"],
        "insert_length_ref": ref_rows["insert_length"],
        "insert_length_alt": alt_rows.loc[ref_rows.index, "insert_length"],
        "allele_pair_check": ref_rows["allele_pair_check"],
        "variant_category": ref_rows["variant_category"],
    })
    pair_path = CLOSURE / "pair_validation.tsv"
    pair_table.to_csv(pair_path, sep="\t", index=False)
    print(f"pair validation: {pair_table.shape} -> {pair_path}")

    # Backwards-compatible long table with the column names used by the old
    # fastUTR loader.  The old file was built from ENCODE FASTAs and is
    # replaced here with the official sequences/measurements.
    long_path = SABETI / "stability_fastUTR_mpra_with_3utr_long.tsv"
    if long_path.exists() and not (backup / long_path.name).exists():
        shutil.copy2(long_path, backup / long_path.name)
    long_columns = [
        "variant_id", "allele", "insert_sequence", "reporter_3utr_sequence",
        "reporter_cassette_DNA",
    ]
    long_table = master[long_columns].copy().rename(
        columns={"reporter_cassette_DNA": "full_reporter_transcript"}
    )
    for cell in CELLS:
        long_table[f"log2FoldChange_Skew_{cell}"] = master[f"log2FoldChange_Skew_{cell}"]
    for cell in CELLS:
        long_table[f"log2FoldChange_{cell}"] = master.apply(
            lambda row, c=cell: row[
                f"log2FoldChange_{'Ref' if row['allele'] == 'ref' else 'Alt'}_{c}"
            ],
            axis=1,
        )
    long_table.to_csv(long_path, sep="\t", index=False)
    print(f"legacy-compatible long table: {long_table.shape} -> {long_path}")

    # Lean two-column original-measurement copies.
    original_dir = SABETI.parent / "3UTR_data_original"
    original_backup = backup / "3UTR_data_original"
    original_backup.mkdir(exist_ok=True)
    for cell in CELLS:
        target = original_dir / f"Sabeti_{cell}_stability.csv"
        if target.exists() and not (original_backup / target.name).exists():
            shutil.copy2(target, original_backup / target.name)
        corrected = pd.read_csv(SABETI / f"Sabeti_{cell}_stability.csv")
        corrected[["insert_sequence", f"log2FC_{cell}"]].to_csv(target, index=False)
        print(f"original measurement: {target}")

    summary["long_table_md5"] = md5(long_path)
    summary["pair_validation_md5"] = md5(pair_path)
    (CLOSURE / "build_validation_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    checksum_targets = [
        SUPPLEMENT, REPO_FASTA, CONSTRUCT, master_path, long_path, pair_path,
        *(SABETI / f"Sabeti_{cell}_stability.csv" for cell in CELLS),
        *(original_dir / f"Sabeti_{cell}_stability.csv" for cell in CELLS),
    ]
    with (CLOSURE / "checksums.md5").open("w", encoding="utf-8") as handle:
        for path in checksum_targets:
            handle.write(f"{md5(path)}  {path.relative_to(ROOT)}\n")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
