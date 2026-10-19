#!/usr/bin/env python3
"""MapUTR public-source -> allele sequence -> own UMI -> PASS3 -> per-replicate label.

Complete, portable, deterministic rebuild of the six single-sequence activity tables
(F010A/F011A/F012A x REF/ALT) for Fu et al. 2024, Nat Commun 15:3335
(DOI 10.1038/s41467-024-46795-7; GEO GSE232571/GSE232572; GitHub gxiaolab/MapUTR).

CHAIN
  1. fetch  : public UMI counts (GitHub), author oligo FASTA (GEO), Supplementary Data 1
              (Springer MOESM4). Every file is SHA256-pinned in SOURCE_MANIFEST.csv.
  2. parse  : author 200 nt oligos.  A record is `21 nt 5' constant + 164 nt insert +
              15 nt 3' constant`; the insert is design[21:185] after normalising the
              header's orig/rc orientation.  Headers may concatenate several variant
              keys with ';' (one oligo serving several loci); EVERY key is registered
              against the same oligo sequence.  The C3Sp1 control library is skipped.
  3. pair   : every row of the author Supplementary Data 1 (Sheet 1 = HEK293 gnomAD,
              Sheet 3 = HeLa gnomAD, Sheet 5 = COSMIC HeLa) is joined to its REF and ALT
              oligo records on the six-tuple
              (chrom, position_hg19, gene, strand) + role + allele-base.
              REF and ALT must come from the SAME subpool.
  4. PASS3  : P1 both oligo records exist in one subpool and the 164 nt inserts differ
              by exactly one SNV whose bases agree with the genomic alleles (strand
              aware); P2 RNA and DNA counts exist for both alleles in all three
              biological replicates; P3 every RNA and DNA replicate count is > 0
              (so every per-replicate log-ratio is finite).
  5. label  : label = ( ln(RNA_1/DNA_1) + ln(RNA_2/DNA_2) + ln(RNA_3/DNA_3) ) / 3
              `label_ratio_of_sums` = ln(sum RNA / sum DNA) is retained for audit only.
  6. write  : 3 assays x REF/ALT, unsplit; no fold, no z-score, no training.

The author lnFC is NEVER written into a task table. It is used only by the acceptance
block as an independent check (alt-label minus ref-label vs author lnFC).

Raw inputs are read-only.  Nothing outside --out is written.  Fail-closed: any error
leaves INCOMPLETE_DO_NOT_USE in the output directory.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
import traceback
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

VERSION = "1.0.0"
BUILD_DATE = "2026-10-18"
FLOAT_FMT = "%.17g"
RT = {"float_precision": "round_trip"}

# ---------------------------------------------------------------------------
# public sources
# ---------------------------------------------------------------------------
GITHUB_URL = "https://github.com/gxiaolab/MapUTR.git"
# Commit observed and used on 2026-10-18.  A moved HEAD is a hard failure unless
# --allow-repo-drift is given, because the UMI counts are the measurement layer.
GITHUB_COMMIT = "513aacbc557ffd3618fd2587e3af01f64c8978f6"

GEO_BASE = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/"
            "{acc}/suppl/{acc}_{pool}.fasta.gz")
GEO_POOLS = {
    "GSE232571": ["C1Sp1", "C1Sp2", "C1Sp3",
                  "C2Sp1", "C2Sp2", "C2Sp3", "C2Sp4"],
    "GSE232572": ["C4Sp1", "C4Sp2", "C4Sp3"],
}
CONTROL_POOLS = {"C3Sp1"}          # control library; never a variant target

MOESM4_URL = ("https://static-content.springer.com/esm/"
              "art%3A10.1038%2Fs41467-024-46795-7/MediaObjects/"
              "41467_2024_46795_MOESM4_ESM.xlsx")
MOESM4_NAME = "41467_2024_46795_MOESM4_ESM.xlsx"

# ---------------------------------------------------------------------------
# task definitions (public labels and pools)
# ---------------------------------------------------------------------------
GNOMAD_POOLS = GEO_POOLS["GSE232571"]
COSMIC_POOLS = GEO_POOLS["GSE232572"]
TASKS = {
    "F010": {
        "assayed": "MapUTR_COSMIC_HeLa", "cell_line": "HeLa", "source": "COSMIC",
        "sheet": "Sheet 5", "pools": COSMIC_POOLS,
        "rna_dir": "rare_3utr_COSMIC/HeLa", "dna_dir": "rare_3utr_COSMIC/HeLa",
        "expected_pairs": 11929,
    },
    "F011": {
        "assayed": "MapUTR_gnomAD_HEK293", "cell_line": "HEK293", "source": "gnomAD",
        "sheet": "Sheet 1", "pools": GNOMAD_POOLS,
        "rna_dir": "rare_3utr_gnomAD/HEK293", "dna_dir": "rare_3utr_gnomAD/HEK293",
        "expected_pairs": 14470,
    },
    "F012": {
        "assayed": "MapUTR_gnomAD_HeLa", "cell_line": "HeLa", "source": "gnomAD",
        "sheet": "Sheet 3", "pools": GNOMAD_POOLS,
        "rna_dir": "rare_3utr_gnomAD/HeLa", "dna_dir": "rare_3utr_gnomAD/HEK293",
        "expected_pairs": 14474,
    },
}
REPS = ("1", "2", "3")
N_REPS = len(REPS)
INSERT_START = 21
INSERT_LEN = 164
OLIGO_LEN = 200
LABEL_TYPE = "3UTR_mRNA_abundance"
LABEL_SCALE = "ln_RNA_over_DNA_per_replicate_mean"
LABEL_DEFINITION = ("mean over the three biological replicates of "
                    "ln(RNA_rep / DNA_rep)")
ASSAY_FAMILY = "MapUTR_3UTR"
ASSAY_TYPE = "MapUTR_reporter_24h_RNA_DNA_abundance"
PASS3_RULE = "P1_REF_ALT_OLIGOS+P2_3REPS_PRESENT+P3_ALL_REPS_POSITIVE"
CANDIDATE_ROLE = "CANDIDATE_VIEW_NOT_FORMAL_LABEL"

COMPLEMENT = str.maketrans("ACGT", "TGCA")
DNA_RE = re.compile(r"^[ACGT]+$")


def revcomp(s: str) -> str:
    return s.translate(COMPLEMENT)[::-1]


# ---------------------------------------------------------------------------
# generic helpers
# ---------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_text(s: str) -> str:
    return hashlib.sha256(s.encode()).hexdigest()


def write_csv_gz(df: pd.DataFrame, path: Path) -> None:
    assert str(path).endswith(".gz"), f"gzip content must be named .gz: {path}"
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = df.to_csv(index=False, float_format=FLOAT_FMT).encode()
    with open(path, "wb") as fh:
        with gzip.GzipFile(fileobj=fh, mode="wb", mtime=0) as gz:
            gz.write(raw)


def write_json(obj, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2,
                               sort_keys=False, default=str) + "\n")


def write_text(text: str, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def rel_or_abs(path: Path, root: Path) -> str:
    """Relative path when the file lives under root, otherwise an absolute path."""
    try:
        return str(Path(path).resolve().relative_to(Path(root).resolve()))
    except ValueError:
        return str(Path(path).resolve())


def log(*args) -> None:
    print(*args, file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------
# fetch
# ---------------------------------------------------------------------------
def http_download(url: str, dest: Path, retries: int = 4) -> str:
    """Download url -> dest with retries.  Returns CACHED / DOWNLOADED."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        log(f"  cached: {dest.name}")
        return "CACHED"
    tmp = dest.with_suffix(dest.suffix + ".part")
    last = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                url, headers={"User-Agent": "MapUTR-public-rebuild/1.0"})
            with urllib.request.urlopen(req, timeout=180) as src, open(tmp, "wb") as out:
                while True:
                    buf = src.read(1 << 20)
                    if not buf:
                        break
                    out.write(buf)
            if tmp.stat().st_size <= 0:
                raise ValueError("empty download")
            tmp.replace(dest)
            log(f"  downloaded: {dest.name} ({dest.stat().st_size:,} bytes)")
            return "DOWNLOADED"
        except Exception as exc:                      # noqa: BLE001 - retry all
            last = exc
            tmp.unlink(missing_ok=True)
            if attempt < retries:
                delay = 2 ** attempt
                log(f"  retry {attempt}/{retries} in {delay}s: {url} ({exc})")
                time.sleep(delay)
    raise RuntimeError(f"download failed after {retries} attempts: {url} ({last})")


def ensure_git_repo(sources: Path, allow_drift: bool) -> dict:
    """Check out the PINNED commit, not the current tip.

    A fetch-by-SHA (allowed by GitHub) keeps the build reproducible even after the
    repository advances.  Only if that fails do we fall back to a shallow clone, which
    is then rejected unless it happens to land on the pin or --allow-repo-drift is set.
    """
    repo = sources / "MapUTR"
    if not (repo / ".git").exists():
        if repo.exists() and any(repo.iterdir()):
            raise FileExistsError(f"non-empty non-git directory: {repo}")
        repo.parent.mkdir(parents=True, exist_ok=True)
        repo.mkdir(parents=True, exist_ok=True)
        subprocess.run(["git", "-C", str(repo), "init", "-q"], check=True)
        subprocess.run(["git", "-C", str(repo), "remote", "add", "origin", GITHUB_URL],
                       check=True)
        try:
            subprocess.run(["git", "-C", str(repo), "fetch", "--depth", "1",
                            "origin", GITHUB_COMMIT],
                           check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            subprocess.run(["git", "-C", str(repo), "checkout", "-q", "FETCH_HEAD"],
                           check=True)
        except subprocess.CalledProcessError:
            shutil.rmtree(repo)
            subprocess.run(["git", "clone", "--depth", "1", GITHUB_URL, str(repo)],
                           check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    head = subprocess.check_output(
        ["git", "-C", str(repo), "rev-parse", "HEAD"], text=True).strip()
    umi = repo / "data" / "UMI_counts"
    if not umi.is_dir():
        raise FileNotFoundError(f"UMI_counts not found in {repo}")
    if head != GITHUB_COMMIT and not allow_drift:
        raise RuntimeError(
            f"GitHub HEAD is {head}, expected {GITHUB_COMMIT}. The UMI layer must be "
            f"pinned; re-run with --allow-repo-drift only after auditing the diff.")
    return {"url": GITHUB_URL, "commit": head, "umi_root": str(umi),
            "commit_matches_pin": head == GITHUB_COMMIT}


def fetch_sources(sources: Path, allow_drift: bool, manifest_rows: list) -> dict:
    sources.mkdir(parents=True, exist_ok=True)
    repo_info = ensure_git_repo(sources, allow_drift)

    fasta_dir = sources / "geo"
    for acc, pools in GEO_POOLS.items():
        for pool in pools:
            url = GEO_BASE.format(acc=acc, pool=pool)
            dest = fasta_dir / f"{acc}_{pool}.fasta.gz"
            status = http_download(url, dest)
            manifest_rows.append({
                "dataset": "MapUTR", "accession": acc, "role": f"oligo_FASTA:{pool}",
                "url": url, "path": rel_or_abs(dest, sources),
                "bytes": dest.stat().st_size, "sha256": sha256_file(dest),
                "download_status": status,
            })

    supp = sources / "supplementary" / MOESM4_NAME
    status = http_download(MOESM4_URL, supp)
    manifest_rows.append({
        "dataset": "MapUTR", "accession": "MOESM4", "role": "Supplementary_Data_1",
        "url": MOESM4_URL, "path": rel_or_abs(supp, sources),
        "bytes": supp.stat().st_size, "sha256": sha256_file(supp),
        "download_status": status,
    })
    return repo_info


# ---------------------------------------------------------------------------
# author FASTA
# ---------------------------------------------------------------------------
FA_HEADER_RE = re.compile(
    r"^(?P<subpool>[^|]+)\|(?P<source>[^|]+)\|(?P<chrom>[^|]+):(?P<pos>\d+)\|"
    r"(?P<gene>[^|]+)\|(?P<strand>[+-])\|(?P<role>reference|alternate)\|"
    r"(?P<allele>[ACGT]+)\|(?P<orient>orig|rc)$")


def iter_fasta(path: Path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as f:
        header, buf = None, []
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(buf).upper()
                header, buf = line[1:].strip(), []
            else:
                if header is None:
                    raise ValueError(f"malformed FASTA: {path}")
                buf.append(line)
        if header is not None:
            yield header, "".join(buf).upper()


def load_author_inserts(fasta_paths: list[Path]):
    """Return (index, stats).

    index[(chrom,pos,gene,strand,role,allele)][pool] = set(164 nt insert)
    A key with more than one distinct insert in the same pool is ambiguous and fails.
    """
    index = defaultdict(lambda: defaultdict(set))
    stats = Counter()
    ambiguous = []
    for path in fasta_paths:
        pool = path.name.split("_", 1)[1].replace(".fasta.gz", "")
        if pool in CONTROL_POOLS:
            stats["control_pool_files_skipped"] += 1
            continue
        for header, seq in iter_fasta(path):
            stats["fasta_records"] += 1
            parts = header.split(";")
            parsed = []
            bad = 0
            for part in parts:
                m = FA_HEADER_RE.match(part.strip())
                if m:
                    parsed.append(m.groupdict())
                else:
                    bad += 1
            if not parsed:
                stats["records_without_variant_header"] += 1
                continue
            if bad:
                stats["header_parts_unparsed"] += bad
            orients = {p["orient"] for p in parsed}
            if len(orients) != 1:
                raise ValueError(f"merged header has mixed orientations: {header[:160]}")
            if len(seq) != OLIGO_LEN:
                stats["records_wrong_oligo_length"] += 1
                continue
            if not DNA_RE.match(seq):
                stats["records_non_ACGT"] += 1
                continue
            design = seq if orients.pop() == "orig" else revcomp(seq)
            insert = design[INSERT_START:INSERT_START + INSERT_LEN]
            if len(insert) != INSERT_LEN:
                stats["records_wrong_insert_length"] += 1
                continue
            for p in parsed:
                key = (p["chrom"], int(p["pos"]), p["gene"], p["strand"],
                       p["role"], p["allele"])
                index[key][pool].add(insert)
                stats["variant_keys_registered"] += 1
    for key, pools in index.items():
        for pool, inserts in pools.items():
            if len(inserts) != 1:
                ambiguous.append((key, pool, len(inserts)))
    if ambiguous:
        raise ValueError(
            f"{len(ambiguous)} ambiguous FASTA keys (same key, different inserts): "
            f"{ambiguous[:5]}")
    stats["distinct_variant_keys"] = len(index)
    return index, stats


# ---------------------------------------------------------------------------
# author Supplementary Data 1
# ---------------------------------------------------------------------------
SHEET_COLUMNS = ["chromosome", "position_hg19", "ref_allele", "alt_allele",
                 "gene", "strand", "lnFC", "pval", "FDR", "group"]


def load_author_sheet(xlsx: Path, sheet: str) -> pd.DataFrame:
    raw = pd.read_excel(xlsx, sheet_name=sheet, header=3)
    if list(raw.columns) != ["chromosome", "position (hg19, 1-based)", "ref", "alt",
                             "gene", "gene_strand", "lnFC", "pval", "FDR", "group"]:
        raise ValueError(f"{sheet}: unexpected columns: {list(raw.columns)}")
    df = raw.copy()
    df.columns = SHEET_COLUMNS
    df["chromosome"] = df["chromosome"].astype(str).str.strip()
    df["position_hg19"] = pd.to_numeric(df["position_hg19"], errors="raise").astype(int)
    for c in ("ref_allele", "alt_allele", "gene", "strand", "group"):
        df[c] = df[c].astype(str).str.strip()
    df["lnFC"] = pd.to_numeric(df["lnFC"], errors="raise")
    df = df.reset_index(drop=True)
    df["source_sheet"] = sheet
    df["source_sheet_row"] = df.index + 5          # header is Excel row 4
    six = ["chromosome", "position_hg19", "gene", "strand", "ref_allele", "alt_allele"]
    if df.duplicated(six).any():
        raise ValueError(f"{sheet}: duplicate six-tuples in the author sheet")
    if not df["ref_allele"].map(lambda s: bool(DNA_RE.match(s))).all():
        raise ValueError(f"{sheet}: non-ACGT ref allele")
    if not df["alt_allele"].map(lambda s: bool(DNA_RE.match(s))).all():
        raise ValueError(f"{sheet}: non-ACGT alt allele")
    return df


# ---------------------------------------------------------------------------
# own UMI counts
# ---------------------------------------------------------------------------
UMI_KEY_RE = re.compile(
    r"^(?P<subpool>[^|]+)\|(?P<source>[^|]+)\|(?P<chrom>[^|]+):(?P<pos>\d+)\|"
    r"(?P<gene>[^|]+)\|(?P<strand>[+-])\|(?P<atype>reference|alternate)\|"
    r"(?P<base>[ACGTN]+)\|(?P<orient>[^|]*)$")


def load_umi_dir(umi_root: Path, rel_dir: str):
    """Load all D/R files in one directory.

    counts[(pool,chrom,pos,gene,strand,atype,base)][sample] = count
    Headers may pack several variant keys with ';'; the same count is registered
    under every key (one oligo serving several loci is the author's design).
    The key includes the allele BASE; without it different ALT oligos collide.
    """
    base = umi_root / rel_dir
    files = sorted(base.glob("*.txt"))
    if not files:
        raise FileNotFoundError(f"no UMI files under {base}")
    counts = defaultdict(dict)
    merged = 0
    for fp in files:
        m = re.match(r"^(?P<pool>.+?)(?P<kind>[DR])(?P<rep>[123])$", fp.stem)
        if not m:
            raise ValueError(f"unexpected UMI filename: {fp.name}")
        pool, kind, rep = m["pool"], m["kind"], m["rep"]
        sample = f"{kind}{rep}"
        with open(fp) as f:
            for line in f:
                fld = line.rstrip("\n").split("\t")
                if len(fld) != 2 or fld[0] == "gene":
                    continue
                try:
                    c = int(float(fld[1]))
                except ValueError:
                    continue
                parts = fld[0].split(";")
                if len(parts) > 1:
                    merged += 1
                for part in parts:
                    km = UMI_KEY_RE.match(part.strip())
                    if not km:
                        raise ValueError(f"bad UMI key in {fp.name}: {part!r}")
                    key = (pool, km["chrom"], int(km["pos"]), km["gene"],
                           km["strand"], km["atype"], km["base"])
                    if sample in counts[key] and counts[key][sample] != c:
                        raise ValueError(
                            f"conflicting counts for {key} {sample}: "
                            f"{counts[key][sample]} vs {c}")
                    counts[key][sample] = c
    return counts, files, merged


# ---------------------------------------------------------------------------
# PASS3 + labels
# ---------------------------------------------------------------------------
def pass3_counts(rna, dna, pool, chrom, pos, gene, strand, atype, allele):
    """Return (ok, reason, counts).  counts is None unless ok."""
    key = (pool, chrom, pos, gene, strand, atype, allele)
    cr = rna.get(key)
    cd = dna.get(key)
    if not cr:
        return False, "P2_no_RNA_key", None
    if not cd:
        return False, "P2_no_DNA_key", None
    rr, dd = {}, {}
    for rep in REPS:
        if f"R{rep}" not in cr:
            return False, f"P2_missing_RNA_rep{rep}", None
        if f"D{rep}" not in cd:
            return False, f"P2_missing_DNA_rep{rep}", None
        rr[rep], dd[rep] = cr[f"R{rep}"], cd[f"D{rep}"]
        if rr[rep] <= 0:
            return False, f"P3_nonpositive_RNA_rep{rep}", None
        if dd[rep] <= 0:
            return False, f"P3_nonpositive_DNA_rep{rep}", None
    return True, "PASS3", {"rna": rr, "dna": dd}


def replicate_labels(rr, dd):
    """Deterministic per-replicate labels and their mean (no numpy reductions)."""
    lr = [math.log(rr[rep] / dd[rep]) for rep in REPS]
    label = (lr[0] + lr[1] + lr[2]) / 3.0
    mean = label
    var = ((lr[0] - mean) ** 2 + (lr[1] - mean) ** 2 + (lr[2] - mean) ** 2) / 2.0
    sd = math.sqrt(var)
    return lr, label, sd, sd / math.sqrt(N_REPS), max(lr) - min(lr)


# ---------------------------------------------------------------------------
# pair construction
# ---------------------------------------------------------------------------
def classify_missing(ref_pools, alt_pools, task_pools):
    if not ref_pools and not alt_pools:
        return "P1_no_REF_or_ALT_oligo"
    if not ref_pools:
        return "P1_no_REF_oligo"
    if not alt_pools:
        return "P1_no_ALT_oligo"
    if not (set(ref_pools) & set(alt_pools)):
        return "P1_REF_ALT_in_different_subpools"
    if not (set(ref_pools) & set(alt_pools) & set(task_pools)):
        return "P1_pair_not_in_task_pools"
    return "P1_unknown"


def build_task_pairs(code, cfg, sheet_df, insert_index, rna, dna):
    rows, rejects = [], []
    for rec in sheet_df.itertuples(index=False):
        chrom, pos = rec.chromosome, int(rec.position_hg19)
        gene, strand = rec.gene, rec.strand
        ref, alt = rec.ref_allele, rec.alt_allele
        six = (chrom, pos, gene, strand, ref, alt)
        ref_key = (chrom, pos, gene, strand, "reference", ref)
        alt_key = (chrom, pos, gene, strand, "alternate", alt)
        ref_pools = set(insert_index.get(ref_key, {}))
        alt_pools = set(insert_index.get(alt_key, {}))
        candidate_pools = sorted(ref_pools & alt_pools & set(cfg["pools"]))
        if not candidate_pools:
            rejects.append({
                "task_id": f"{code}A", "source_sheet": rec.source_sheet,
                "source_sheet_row": int(rec.source_sheet_row),
                "chromosome": chrom, "position_hg19": pos, "gene": gene,
                "strand": strand, "ref_allele": ref, "alt_allele": alt,
                "reason": classify_missing(ref_pools, alt_pools, cfg["pools"]),
                "candidate_pools": ";".join(candidate_pools),
            })
            continue

        chosen = None
        failures = {}
        for pool in candidate_pools:
            ok_r, why_r, c_r = pass3_counts(rna, dna, pool, chrom, pos, gene,
                                            strand, "reference", ref)
            ok_a, why_a, c_a = pass3_counts(rna, dna, pool, chrom, pos, gene,
                                            strand, "alternate", alt)
            if ok_r and ok_a:
                chosen = (pool, c_r, c_a)
                break
            failures[pool] = why_r if not ok_r else why_a
        if chosen is None:
            # deterministic: report the lexicographically first pool's reason
            pool0 = candidate_pools[0]
            rejects.append({
                "task_id": f"{code}A", "source_sheet": rec.source_sheet,
                "source_sheet_row": int(rec.source_sheet_row),
                "chromosome": chrom, "position_hg19": pos, "gene": gene,
                "strand": strand, "ref_allele": ref, "alt_allele": alt,
                "reason": failures[pool0], "candidate_pools": ";".join(candidate_pools),
            })
            continue

        pool, c_ref, c_alt = chosen
        ref_ins = next(iter(insert_index[ref_key][pool]))
        alt_ins = next(iter(insert_index[alt_key][pool]))
        diffs = [i for i, (a, b) in enumerate(zip(ref_ins, alt_ins)) if a != b]
        if len(diffs) != 1:
            rejects.append({
                "task_id": f"{code}A", "source_sheet": rec.source_sheet,
                "source_sheet_row": int(rec.source_sheet_row),
                "chromosome": chrom, "position_hg19": pos, "gene": gene,
                "strand": strand, "ref_allele": ref, "alt_allele": alt,
                "reason": f"P1_REF_ALT_not_single_SNV(n={len(diffs)})",
                "candidate_pools": ";".join(candidate_pools),
            })
            continue
        vi = diffs[0]
        exp_ref = ref if strand == "+" else revcomp(ref)
        exp_alt = alt if strand == "+" else revcomp(alt)
        if ref_ins[vi] != exp_ref or alt_ins[vi] != exp_alt:
            rejects.append({
                "task_id": f"{code}A", "source_sheet": rec.source_sheet,
                "source_sheet_row": int(rec.source_sheet_row),
                "chromosome": chrom, "position_hg19": pos, "gene": gene,
                "strand": strand, "ref_allele": ref, "alt_allele": alt,
                "reason": ("P1_insert_allele_mismatch:"
                           f"ref={ref_ins[vi]}/{exp_ref},alt={alt_ins[vi]}/{exp_alt}"),
                "candidate_pools": ";".join(candidate_pools),
            })
            continue

        rows.append({
            "source_sheet": rec.source_sheet,
            "source_sheet_row": int(rec.source_sheet_row),
            "chromosome": chrom, "position_hg19": pos, "gene": gene,
            "strand": strand, "ref_allele": ref, "alt_allele": alt,
            "subpool": pool, "n_candidate_pools": len(candidate_pools),
            "candidate_pools": ";".join(candidate_pools),
            "insert_ref_sequence": ref_ins, "insert_alt_sequence": alt_ins,
            "variant_index_0based": vi,
            "author_lnFC": float(rec.lnFC),
            "ref_counts": c_ref, "alt_counts": c_alt,
        })
    return rows, rejects


# ---------------------------------------------------------------------------
# table assembly
# ---------------------------------------------------------------------------
def make_allele_table(code, cfg, pairs):
    recs = []
    for p in pairs:
        for allele in ("REF", "ALT"):
            atype = "reference" if allele == "REF" else "alternate"
            counts = p["ref_counts"] if allele == "REF" else p["alt_counts"]
            seq = p["insert_ref_sequence"] if allele == "REF" else p["insert_alt_sequence"]
            lr, label, sd, se, spread = replicate_labels(counts["rna"], counts["dna"])
            rna_tot = sum(counts["rna"][r] for r in REPS)
            dna_tot = sum(counts["dna"][r] for r in REPS)
            recs.append({
                "task_id": f"{code}A",
                "pair_id": f"{code}:{p['source_sheet_row']}",
                "sample_id": f"{code}:{p['source_sheet_row']}:{allele}",
                "assay_family": ASSAY_FAMILY,
                "assay_type": ASSAY_TYPE,
                "cell_line": cfg["cell_line"],
                "variant_source": cfg["source"],
                "allele": allele,
                "sequence": seq,
                "sequence_sha256": sha256_text(seq),
                "pair_sha256": sha256_text(p["insert_ref_sequence"] + "|" +
                                           p["insert_alt_sequence"]),
                "label": label,
                "label_type": LABEL_TYPE,
                "label_scale": LABEL_SCALE,
                "label_definition": LABEL_DEFINITION,
                "label_ratio_of_sums": math.log(rna_tot / dna_tot),
                "label_rep1": lr[0], "label_rep2": lr[1], "label_rep3": lr[2],
                "label_sd_reps": sd, "label_se_reps": se,
                "label_rep_spread": spread, "n_reps_used": N_REPS,
                "rna_rep1": counts["rna"]["1"], "rna_rep2": counts["rna"]["2"],
                "rna_rep3": counts["rna"]["3"],
                "dna_rep1": counts["dna"]["1"], "dna_rep2": counts["dna"]["2"],
                "dna_rep3": counts["dna"]["3"],
                "rna_total": rna_tot, "dna_total": dna_tot,
                "total_counts_rna_dna": rna_tot + dna_tot,
                "chromosome": p["chromosome"], "position_hg19": p["position_hg19"],
                "gene": p["gene"], "strand": p["strand"],
                "subpool": p["subpool"],
                "n_candidate_pools": p["n_candidate_pools"],
                "candidate_pools": p["candidate_pools"],
                "ref_allele": p["ref_allele"], "alt_allele": p["alt_allele"],
                "variant_index_0based": p["variant_index_0based"],
                "source_sheet": p["source_sheet"],
                "source_sheet_row": p["source_sheet_row"],
                "rowset": "PASS3",
                "pass3_rule": PASS3_RULE,
                "sequence_source": "author_oligo_FASTA_insert_21_185_design_orientation",
            })
    df = pd.DataFrame(recs)

    # invariants
    if df["sample_id"].duplicated().any():
        raise ValueError(f"{code}: duplicate sample_id")
    if not (df["sequence"].str.len() == INSERT_LEN).all():
        raise ValueError(f"{code}: non-164 nt sequence")
    if not df["sequence"].map(lambda s: bool(DNA_RE.match(s))).all():
        raise ValueError(f"{code}: non-ACGT sequence")
    if len(df) != 2 * len(pairs):
        raise ValueError(f"{code}: allele table does not have 2 rows per pair")
    if not (df["rna_total"] > 0).all() or not (df["dna_total"] > 0).all():
        raise ValueError(f"{code}: non-positive totals")
    # label is exactly the mean of the three stored replicate labels
    recomputed = (df["label_rep1"] + df["label_rep2"] + df["label_rep3"]) / 3.0
    if not np.array_equal(df["label"].to_numpy(float).view("uint64"),
                          recomputed.to_numpy(float).view("uint64")):
        raise ValueError(f"{code}: label != mean(label_rep1..3)")

    # duplicate-sequence bookkeeping (identical inserts measured in two subpools)
    grp = df.groupby("sequence")["label"].agg(["size", "min", "max"])
    dup = grp[grp["size"] > 1]
    df["sequence_conflict_group"] = df["sequence"].map(
        {s: i + 1 for i, s in enumerate(dup.index)}).fillna(0).astype(int)
    df["sequence_conflict_n"] = df["sequence"].map(grp["size"]).astype(int)
    df["sequence_conflict_spread"] = (df["sequence"].map(grp["max"] - grp["min"])
                                     .fillna(0.0))

    # candidate view: per-subpool median centering (NOT a formal label)
    offsets = df.groupby("subpool")["label"].median()
    df["label_subpool_centered"] = df["label"] - df["subpool"].map(offsets)
    df["label_subpool_centered_role"] = CANDIDATE_ROLE

    col_order = [
        "sample_id", "task_id", "assay_family", "assay_type", "pair_id", "allele",
        "sequence", "sequence_sha256", "label", "label_type", "label_scale",
        "label_definition", "label_ratio_of_sums",
        "label_rep1", "label_rep2", "label_rep3", "label_sd_reps", "label_se_reps",
        "label_rep_spread", "n_reps_used",
        "rna_rep1", "rna_rep2", "rna_rep3", "dna_rep1", "dna_rep2", "dna_rep3",
        "rna_total", "dna_total", "total_counts_rna_dna",
        "chromosome", "position_hg19", "gene", "strand", "subpool",
        "n_candidate_pools", "candidate_pools",
        "ref_allele", "alt_allele", "variant_index_0based",
        "cell_line", "variant_source", "source_sheet", "source_sheet_row",
        "rowset", "pass3_rule", "sequence_source", "pair_sha256",
        "sequence_conflict_group", "sequence_conflict_n", "sequence_conflict_spread",
        "label_subpool_centered", "label_subpool_centered_role",
    ]
    df = (df[col_order]
          .sort_values(["source_sheet_row", "allele"], kind="mergesort")
          .reset_index(drop=True))
    return df, dup, offsets


# ---------------------------------------------------------------------------
# acceptance
# ---------------------------------------------------------------------------
def acceptance_block(code, df, pairs):
    piv = df.pivot_table(index="source_sheet_row", columns="allele",
                         values="label", aggfunc="first")
    psum = df.pivot_table(index="source_sheet_row", columns="allele",
                          values="label_ratio_of_sums", aggfunc="first")
    author = {p["source_sheet_row"]: p["author_lnFC"] for p in pairs}
    out = []
    for srow in piv.index:
        est = float(piv.loc[srow, "ALT"] - piv.loc[srow, "REF"])
        est_sum = float(psum.loc[srow, "ALT"] - psum.loc[srow, "REF"])
        au = author[int(srow)]
        out.append({"task_id": f"{code}A", "source_sheet_row": int(srow),
                    "est_lnFC_mean_reps": est, "est_lnFC_ratio_of_sums": est_sum,
                    "author_lnFC": au, "delta_mean_reps": est - au,
                    "delta_ratio_of_sums": est_sum - au})
    acc = pd.DataFrame(out)

    def stats(delta, est):
        d = delta.to_numpy()
        return {
            "n": int(len(acc)),
            "pearson": float(np.corrcoef(est, acc["author_lnFC"])[0, 1]),
            "spearman": float(pd.Series(est).corr(
                pd.Series(acc["author_lnFC"]), method="spearman")),
            "median_bias": float(np.median(d)),
            "median_abs_delta": float(np.median(np.abs(d))),
            "sd": float(d.std(ddof=1)),
            "q05": float(np.percentile(d, 5)), "q25": float(np.percentile(d, 25)),
            "q75": float(np.percentile(d, 75)), "q95": float(np.percentile(d, 95)),
            "max_abs_delta": float(np.abs(d).max()),
            "slope": float(np.polyfit(acc["author_lnFC"], est, 1)[0]),
            "frac_gt_0.10": float(np.mean(np.abs(d) > 0.10)),
        }

    return acc, {
        "mean_replicates": stats(acc["delta_mean_reps"], acc["est_lnFC_mean_reps"]),
        "ratio_of_sums": stats(acc["delta_ratio_of_sums"],
                               acc["est_lnFC_ratio_of_sums"]),
    }


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def execute(args):
    out = Path(args.out)
    if out.exists() and any(out.iterdir()):
        raise FileExistsError(f"refusing to write into non-empty {out}")
    out.mkdir(parents=True, exist_ok=True)

    sources = Path(args.sources)
    umi_root = Path(args.umi_root) if args.umi_root else sources / "MapUTR" / "data" / "UMI_counts"
    fasta_dir = Path(args.fasta_dir) if args.fasta_dir else sources / "geo"
    xlsx = Path(args.xlsx) if args.xlsx else sources / "supplementary" / MOESM4_NAME

    manifest_rows = []
    if args.stage in ("fetch", "all"):
        repo_info = fetch_sources(sources, args.allow_repo_drift, manifest_rows)
    else:
        repo = sources / "MapUTR"
        head = "UNKNOWN"
        if (repo / ".git").exists():
            head = subprocess.check_output(
                ["git", "-C", str(repo), "rev-parse", "HEAD"], text=True).strip()
        repo_info = {"url": GITHUB_URL, "commit": head,
                     "umi_root": str(umi_root), "commit_matches_pin": head == GITHUB_COMMIT}
        # hash the local inputs even in build-only mode
        for fp in sorted(fasta_dir.glob("*.fasta.gz")):
            manifest_rows.append({
                "dataset": "MapUTR", "accession": fp.name.split("_")[0],
                "role": "oligo_FASTA:" + fp.name.split("_")[1].replace(".fasta.gz", ""),
                "url": "LOCAL", "path": rel_or_abs(fp, sources),
                "bytes": fp.stat().st_size, "sha256": sha256_file(fp),
                "download_status": "LOCAL",
            })
        manifest_rows.append({
            "dataset": "MapUTR", "accession": "MOESM4", "role": "Supplementary_Data_1",
            "url": "LOCAL", "path": rel_or_abs(xlsx, sources),
            "bytes": xlsx.stat().st_size, "sha256": sha256_file(xlsx),
            "download_status": "LOCAL",
        })

    if args.stage == "fetch":
        write_csv_gz(pd.DataFrame(manifest_rows), out / "SOURCE_MANIFEST.csv.gz")
        write_json({"stage": "fetch", "sources": str(sources), "repo": repo_info,
                    "n_files": len(manifest_rows)},
                   out / "FETCH_REPORT.json")
        return

    # ---- build ----
    fasta_paths = []
    for acc, pools in GEO_POOLS.items():
        for pool in pools:
            fp = fasta_dir / f"{acc}_{pool}.fasta.gz"
            if not fp.is_file():
                raise FileNotFoundError(f"missing author FASTA: {fp}")
            fasta_paths.append(fp)
    if not xlsx.is_file():
        raise FileNotFoundError(f"missing Supplementary Data 1: {xlsx}")

    log("[1/6] parsing author oligo FASTA (both orientations, all ';' keys)")
    insert_index, fa_stats = load_author_inserts(fasta_paths)

    log("[2/6] loading author Supplementary Data 1")
    sheets = {code: load_author_sheet(xlsx, cfg["sheet"])
              for code, cfg in TASKS.items()}
    for code, df in sheets.items():
        log(f"      {code} {TASKS[code]['sheet']}: {len(df)} author rows")

    log("[3/6] loading own UMI counts")
    umi_cache = {}

    def get_umi(rel):
        if rel not in umi_cache:
            umi_cache[rel] = load_umi_dir(umi_root, rel)
        return umi_cache[rel]

    tables, dups, centering_offsets, pairs_by_task, rejects_by_task = {}, {}, {}, {}, {}
    acceptance = {}
    acc_frames = []
    for code, cfg in TASKS.items():
        rna, rna_files, nmerge_r = get_umi(cfg["rna_dir"])
        if cfg["dna_dir"] == cfg["rna_dir"]:
            dna, dna_files, nmerge_d = rna, rna_files, nmerge_r
        else:
            dna, dna_files, nmerge_d = get_umi(cfg["dna_dir"])
        log(f"[4/6] {code}: pairing + PASS3")
        pairs, rejects = build_task_pairs(code, cfg, sheets[code], insert_index,
                                          rna, dna)
        if args.enforce_anchors and len(pairs) != cfg["expected_pairs"]:
            raise ValueError(
                f"{code}: expected {cfg['expected_pairs']} PASS3 pairs, got {len(pairs)}. "
                f"Rejections: {Counter(r['reason'] for r in rejects).most_common(8)}")
        pairs_by_task[code] = pairs
        rejects_by_task[code] = rejects
        df, dup, offsets = make_allele_table(code, cfg, pairs)
        centering_offsets[code] = offsets
        tables[code] = df
        dups[code] = dup

        acc, acc_stats = acceptance_block(code, df, pairs)
        acc_frames.append(acc)
        acceptance[f"{code}A"] = acc_stats

        tdir = out / "3UTR" / "MapUTR" / f"{code}A_{cfg['assayed']}"
        write_csv_gz(df, tdir / "seq_activity_unsplit.csv.gz")
        write_csv_gz(df[df.allele == "REF"].reset_index(drop=True),
                     tdir / "ref_only_unsplit.csv.gz")
        write_csv_gz(df[df.allele == "ALT"].reset_index(drop=True),
                     tdir / "alt_only_unsplit.csv.gz")
        write_csv_gz(df[["sample_id", "task_id", "pair_id", "allele", "subpool",
                         "sequence", "label", "label_subpool_centered",
                         "label_subpool_centered_role"]],
                     tdir / "candidate_subpool_centered_unsplit.csv.gz")
        write_json({
            "task_id": f"{code}A", "assay_family": ASSAY_FAMILY,
            "assay_type": ASSAY_TYPE, "cell_line": cfg["cell_line"],
            "variant_source": cfg["source"],
            "task_kind": "single_sequence_activity_regression",
            "model_api": "f(sequence) -> label",
            "label": "mean_r ln(RNA_r / DNA_r), r = 3 biological replicates",
            "label_type": LABEL_TYPE, "label_scale": LABEL_SCALE,
            "label_definition": LABEL_DEFINITION,
            "label_is_absolute_half_life": False,
            "label_semantics": "normalized mRNA abundance in a 24h 3'UTR reporter assay",
            "n_pairs": len(pairs), "n_allele_records": int(len(df)),
            "n_ref": int((df.allele == "REF").sum()),
            "n_alt": int((df.allele == "ALT").sum()),
            "sequence_length": INSERT_LEN,
            "replicates": list(REPS),
            "pass3_rule": PASS3_RULE,
            "pass3_definition": {
                "P1": "REF and ALT oligo records exist in one subpool; the 164 nt inserts "
                      "differ by exactly one SNV whose bases agree with the genomic "
                      "alleles (strand aware)",
                "P2": "RNA and DNA counts exist for both alleles in all three replicates",
                "P3": "every RNA and DNA replicate count is > 0",
            },
            "rna_umi_dir": cfg["rna_dir"], "dna_umi_dir": cfg["dna_dir"],
            "dna_cross_mapped_from": (None if cfg["dna_dir"] == cfg["rna_dir"]
                                      else cfg["dna_dir"]),
            "subsets": {"ref_only": "ref_only_unsplit.csv.gz (SUBSET of this assay)",
                        "alt_only": "alt_only_unsplit.csv.gz (SUBSET of this assay)"},
            "subset_weighting_rule": "subsets must NOT be counted as separate assays",
            "candidate_views": {"candidate_subpool_centered_unsplit.csv.gz": {
                "role": CANDIDATE_ROLE,
                "definition": "label - median(label within subpool)",
                "reverse": "label = centered + subpool median offset"}},
            "formal_label_column": "label",
            "paired_task_reference": f"{code} (paired REF/ALT lnFC, untouched)",
            "split": "NOT_STARTED", "split_key": ["pair_id", "subpool"],
            "pair_must_not_split": True, "zscore": "NONE", "training": "NONE",
        }, tdir / "task_spec.json")

        log(f"      {code}: {len(pairs)} pairs, {len(df)} allele records, "
            f"{len(rejects)} rejected "
            f"{dict(Counter(r['reason'] for r in rejects).most_common(4))}")

    write_csv_gz(pd.concat(acc_frames, ignore_index=True),
                 out / "ACCEPTANCE" / "acceptance_per_pair_unsplit.csv.gz")
    write_csv_gz(pd.concat([o.rename("subpool_median_label").reset_index()
                            .assign(task_id=f"{c}A") for c, o in centering_offsets.items()],
                           ignore_index=True),
                 out / "ACCEPTANCE" / "subpool_centering_offsets.csv.gz")

    # rejection audit
    rejects_all = [r for rs in rejects_by_task.values() for r in rs]
    write_csv_gz(pd.DataFrame(rejects_all), out / "PASS3_REJECTIONS.csv.gz")

    # PASS3 manifest (one row per pair)
    manifest = []
    for code, pairs in pairs_by_task.items():
        for p in pairs:
            manifest.append({
                "task_id": f"{code}A", "source_sheet_row": p["source_sheet_row"],
                "chromosome": p["chromosome"], "position_hg19": p["position_hg19"],
                "gene": p["gene"], "strand": p["strand"],
                "ref_allele": p["ref_allele"], "alt_allele": p["alt_allele"],
                "subpool": p["subpool"],
                "n_candidate_pools": p["n_candidate_pools"],
                "variant_index_0based": p["variant_index_0based"],
                "pass3_rule": PASS3_RULE,
            })
    write_csv_gz(pd.DataFrame(manifest), out / "PASS3_MANIFEST.csv.gz")

    # sequence conflicts
    conf_rows = []
    for code, dup in dups.items():
        df = tables[code]
        for seq, sub in df[df.sequence.isin(dup.index)].groupby("sequence"):
            for r in sub.itertuples():
                conf_rows.append({
                    "task_id": f"{code}A", "sequence_sha256": r.sequence_sha256,
                    "sequence": seq, "sample_id": r.sample_id, "allele": r.allele,
                    "subpool": r.subpool, "gene": r.gene, "strand": r.strand,
                    "chromosome": r.chromosome, "position_hg19": r.position_hg19,
                    "label": r.label,
                    "group_spread": float(sub["label"].max() - sub["label"].min()),
                })
    write_csv_gz(pd.DataFrame(conf_rows, columns=[
        "task_id", "sequence_sha256", "sequence", "sample_id", "allele", "subpool",
        "gene", "strand", "chromosome", "position_hg19", "label", "group_spread"]),
        out / "ACCEPTANCE" / "sequence_conflicts_unsplit.csv.gz")

    # registry draft
    reg = []
    for code, cfg in TASKS.items():
        df = tables[code]
        reg.append({
            "task_id": f"{code}A", "assay_family": ASSAY_FAMILY,
            "assay_subfamily": cfg["assayed"],
            "track": "single_sequence_activity", "model_api": "f(sequence) -> label",
            "label_type": LABEL_TYPE, "n_samples": len(df),
            "n_ref": int((df.allele == "REF").sum()),
            "n_alt": int((df.allele == "ALT").sum()),
            "n_pairs": len(pairs_by_task[code]),
            "subsets": "ref_only+alt_only (same assay)",
            "candidate_views": "subpool_centered (not formal label)",
            "split": "NOT_STARTED", "zscore": "NONE", "training": "NONE",
            "paired_sibling_task": code,
            "note": "single-sequence task; must not share a leaderboard with the "
                    "paired-variant track or with Castillo",
        })
    write_csv_gz(pd.DataFrame(reg), out / "BENCHMARK_TASKS_UNSPLIT.csv.gz")

    # legacy compatibility (optional)
    compat = None
    if args.legacy_pairs_dir:
        compat = legacy_compat(Path(args.legacy_pairs_dir), pairs_by_task, tables, out,
                               write_tables=args.write_legacy_compat)

    # source manifest
    write_csv_gz(pd.DataFrame(manifest_rows), out / "SOURCE_MANIFEST.csv.gz")

    report = {
        "build": "MapUTR single-sequence activity from public sources",
        "version": VERSION, "date": BUILD_DATE,
        "citation": {
            "authors": "Fu T et al.", "year": 2024,
            "journal": "Nature Communications", "volume": "15", "pages": "3335",
            "doi": "10.1038/s41467-024-46795-7", "pmid": 38637555,
            "geo": ["GSE232571", "GSE232572"],
            "github": GITHUB_URL,
        },
        "sources": repo_info,
        "source_manifest": manifest_rows,
        "fasta_stats": dict(fa_stats),
        "pass3_rule": PASS3_RULE,
        "label_definition": LABEL_DEFINITION,
        "tasks": {
            f"{c}A": {
                "n_pairs": len(pairs_by_task[c]),
                "n_allele_records": int(len(tables[c])),
                "n_ref": int((tables[c].allele == "REF").sum()),
                "n_alt": int((tables[c].allele == "ALT").sum()),
                "n_rejected": len(rejects_by_task[c]),
                "rejection_reasons": dict(Counter(
                    r["reason"] for r in rejects_by_task[c])),
                "cell_line": TASKS[c]["cell_line"],
                "dna_cross_mapped": TASKS[c]["dna_dir"] != TASKS[c]["rna_dir"],
                "n_duplicate_sequence_groups": int(len(dups[c])),
                "n_duplicate_sequence_records": int(
                    tables[c]["sequence"].duplicated(keep=False).sum()),
                "n_conflicting_sequence_groups": int(
                    (dups[c]["max"] - dups[c]["min"] > 1e-9).sum()),
                "n_pairs_from_multiple_candidate_pools": int(
                    sum(p["n_candidate_pools"] > 1 for p in pairs_by_task[c])),
            } for c in TASKS
        },
        "acceptance": acceptance,
        "legacy_compat": compat,
        "flags": {
            "split": "NOT_STARTED", "zscore": "NONE", "model_training": "NONE",
            "raw_data_modified": False, "upstream_files_modified": False,
            "author_lnFC_written_into_any_task_table": False,
            "canonical_benchmark_registry_modified": False,
            "paired_tasks_unchanged": True,
        },
    }
    write_json(report, out / "BUILD_REPORT.json")
    write_json({k: v["mean_replicates"] for k, v in acceptance.items()},
               out / "ACCEPTANCE" / "acceptance_summary_mean_reps.json")
    write_json({k: v["ratio_of_sums"] for k, v in acceptance.items()},
               out / "ACCEPTANCE" / "acceptance_summary_ratio_of_sums.json")

    # checksums last, so every output (including the report) is covered
    lines = [f"# SOURCE_SHA256SUMS -- MapUTR public-source pipeline v{VERSION}",
             f"# generated {BUILD_DATE}", "", "## public inputs"]
    for r in manifest_rows:
        lines.append(f"{r['sha256']}  {r['path']}")
    lines += ["", "## outputs"]
    for f in sorted(out.rglob("*")):
        if f.is_file() and f.name != "SOURCE_SHA256SUMS.txt":
            lines.append(f"{sha256_file(f)}  {f.relative_to(out)}")
    write_text("\n".join(lines) + "\n", out / "SOURCE_SHA256SUMS.txt")

    return report


def legacy_compat(legacy_dir: Path, pairs_by_task, tables, out: Path,
                  write_tables: bool) -> dict:
    """Compare the public build with the frozen 36348 pair set.

    The legacy set is a STRICT SUBSET of the public build.  A missing legacy row is a
    hard error: it would mean the public reconstruction lost a previously used pair.
    """
    cols = ["chromosome", "position_hg19", "gene", "strand", "ref_allele", "alt_allele"]
    result = {}
    for code in TASKS:
        fp = legacy_dir / f"{code}_maputr_unsplit.csv.gz"
        if not fp.is_file():
            raise FileNotFoundError(f"legacy pair table missing: {fp}")
        old = pd.read_csv(fp, usecols=cols)
        old_set = {tuple(x) for x in old[cols].itertuples(index=False, name=None)}
        pub = tables[code]
        pub_set = {tuple(x) for x in pub[cols].drop_duplicates()
                   .itertuples(index=False, name=None)}
        missing = old_set - pub_set
        if missing:
            raise ValueError(
                f"{code}: {len(missing)} legacy pairs absent from the public build; "
                f"e.g. {sorted(missing)[:3]}")
        pub = pub.copy()
        pub["in_legacy_36348"] = [tuple(x) in old_set for x in
                                  pub[cols].itertuples(index=False, name=None)]
        result[f"{code}A"] = {
            "n_legacy_pairs": len(old_set),
            "n_public_pairs": len(pub_set),
            "n_overlap": len(old_set & pub_set),
            "n_public_only": len(pub_set - old_set),
            "n_legacy_missing": len(missing),
            "public_is_strict_superset": not missing and len(pub_set) > len(old_set),
        }
        write_csv_gz(pub[["sample_id", "task_id", "pair_id", "allele",
                          "source_sheet_row", "in_legacy_36348"]],
                     out / "COMPAT" / f"{code}A_legacy_flag.csv.gz")
        if write_tables:
            sub = pub[pub["in_legacy_36348"]].drop(columns=["in_legacy_36348"])
            tdir = out / "COMPAT_LEGACY_36348" / "3UTR" / "MapUTR" / \
                f"{code}A_{TASKS[code]['assayed']}"
            write_csv_gz(sub, tdir / "seq_activity_unsplit.csv.gz")
            write_csv_gz(sub[sub.allele == "REF"].reset_index(drop=True),
                         tdir / "ref_only_unsplit.csv.gz")
            write_csv_gz(sub[sub.allele == "ALT"].reset_index(drop=True),
                         tdir / "alt_only_unsplit.csv.gz")
    write_json(result, out / "COMPAT" / "legacy_overlap_summary.json")
    return result


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Portable public-source MapUTR single-sequence activity build")
    ap.add_argument("--stage", choices=["fetch", "build", "all"], default="all")
    ap.add_argument("--sources", required=True,
                    help="source root (created by fetch; read in build)")
    ap.add_argument("--out", required=True, help="new empty output directory")
    ap.add_argument("--umi-root", default=None)
    ap.add_argument("--fasta-dir", default=None)
    ap.add_argument("--xlsx", default=None)
    ap.add_argument("--legacy-pairs-dir", default=None,
                    help="optional dir with F010/F011/F012_maputr_unsplit.csv.gz "
                         "for a strict-superset audit")
    ap.add_argument("--write-legacy-compat", action="store_true",
                    help="also write COMPAT_LEGACY_36348/ tables")
    ap.add_argument("--allow-repo-drift", action="store_true")
    ap.add_argument("--allow-count-drift", action="store_true",
                    help="do not fail on unexpected PASS3 pair counts")
    ap.add_argument("--no-enforce-anchors", action="store_true",
                    help="alias for --allow-count-drift")
    a = ap.parse_args(argv)
    a.enforce_anchors = not (a.allow_count_drift or a.no_enforce_anchors)

    out = Path(a.out)
    try:
        report = execute(a)
        if report is not None:
            print(json.dumps({
                "status": "OK",
                "version": VERSION,
                "out": str(out),
                "tasks": {k: {"n_pairs": v["n_pairs"],
                              "n_allele_records": v["n_allele_records"]}
                          for k, v in report["tasks"].items()},
                "total_pairs": sum(v["n_pairs"] for v in report["tasks"].values()),
                "total_allele_records": sum(v["n_allele_records"]
                                            for v in report["tasks"].values()),
            }, indent=2))
    except Exception:
        try:
            out.mkdir(parents=True, exist_ok=True)
            write_text("BUILD FAILED -- DO NOT USE ANYTHING IN THIS DIRECTORY\n\n"
                       + traceback.format_exc(), out / "INCOMPLETE_DO_NOT_USE")
        finally:
            raise


if __name__ == "__main__":
    main()
