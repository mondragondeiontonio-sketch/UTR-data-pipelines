#!/usr/bin/env python3
"""Independent verifier for the public-source MapUTR build.

Re-derives the WHOLE result from the public sources with its own parser (no import of
the build script): FASTA insert reconstruction (all ';' keys, orig/rc), own-UMI counts,
PASS3 selection, and the per-replicate-mean label.  Then it compares row by row against
the published tables, bit for bit, and verifies the checksum manifest.

Usage:
  python -I verify_public_build.py --out OUT --sources SOURCES [--legacy-pairs-dir DIR]

Exit 0 only if every check passes.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

RT = {"float_precision": "round_trip"}
REPS = ("1", "2", "3")
N_REPS = 3
INSERT_START, INSERT_LEN, OLIGO_LEN = 21, 164, 200
FAILS = []

GEO_POOLS = {"C1Sp1", "C1Sp2", "C1Sp3", "C2Sp1", "C2Sp2", "C2Sp3", "C2Sp4",
             "C4Sp1", "C4Sp2", "C4Sp3"}
TASKS = {
    "F010": {"assayed": "MapUTR_COSMIC_HeLa", "sheet": "Sheet 5",
             "rna": "rare_3utr_COSMIC/HeLa", "dna": "rare_3utr_COSMIC/HeLa",
             "pools": {"C4Sp1", "C4Sp2", "C4Sp3"}, "n_pairs": 11929},
    "F011": {"assayed": "MapUTR_gnomAD_HEK293", "sheet": "Sheet 1",
             "rna": "rare_3utr_gnomAD/HEK293", "dna": "rare_3utr_gnomAD/HEK293",
             "pools": {"C1Sp1", "C1Sp2", "C1Sp3", "C2Sp1", "C2Sp2", "C2Sp3", "C2Sp4"},
             "n_pairs": 14470},
    "F012": {"assayed": "MapUTR_gnomAD_HeLa", "sheet": "Sheet 3",
             "rna": "rare_3utr_gnomAD/HeLa", "dna": "rare_3utr_gnomAD/HEK293",
             "pools": {"C1Sp1", "C1Sp2", "C1Sp3", "C2Sp1", "C2Sp2", "C2Sp3", "C2Sp4"},
             "n_pairs": 14474},
}
COLS = ["sample_id", "task_id", "pair_id", "allele", "sequence", "label",
        "label_rep1", "label_rep2", "label_rep3", "label_ratio_of_sums",
        "rna_rep1", "rna_rep2", "rna_rep3", "dna_rep1", "dna_rep2", "dna_rep3",
        "chromosome", "position_hg19", "gene", "strand", "subpool",
        "ref_allele", "alt_allele", "source_sheet_row"]


def check(ok, msg, detail=""):
    print(f"  {'PASS' if ok else 'FAIL'}  {msg}" + (f"   [{detail}]" if detail else ""))
    if not ok:
        FAILS.append(msg)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


# ---------------------------------------------------------------------------
# independent parsers
# ---------------------------------------------------------------------------
def read_fasta_inserts(fasta_dir: Path):
    """key -> pool -> insert.  Written independently of the builder."""
    pat = re.compile(r"^(?P<pool>[^|]+)\|(?P<src>[^|]+)\|(?P<chrom>[^|]+):(?P<pos>\d+)"
                     r"\|(?P<gene>[^|]+)\|(?P<strand>[+-])\|(?P<role>reference|alternate)"
                     r"\|(?P<base>[ACGT]+)\|(?P<orient>orig|rc)$")
    out = defaultdict(lambda: defaultdict(set))
    seen = Counter()
    for fp in sorted(fasta_dir.glob("*.fasta.gz")):
        pool = fp.name.split("_", 1)[1][:-len(".fasta.gz")]
        if pool not in GEO_POOLS:
            seen["control_files_skipped"] += 1
            continue
        with gzip.open(fp, "rt") as fh:
            hdr, seq = None, []
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if line[0] == ">":
                    if hdr is not None:
                        _register(out, pat, pool, hdr, "".join(seq), seen)
                    hdr, seq = line[1:], []
                else:
                    seq.append(line)
            if hdr is not None:
                _register(out, pat, pool, hdr, "".join(seq), seen)
    return out, seen


def _register(out, pat, pool, header, seq, seen):
    seen["records"] += 1
    seq = seq.upper()
    parts = header.split(";")
    parsed = [pat.match(p) for p in parts]
    parsed = [m for m in parsed if m]
    if not parsed:
        seen["records_no_variant_key"] += 1
        return
    if len(seq) != OLIGO_LEN:
        seen["wrong_length"] += 1
        return
    if parsed[0]["orient"] == "rc":
        design = revcomp(seq)
    elif parsed[0]["orient"] == "orig":
        design = seq
    else:
        raise ValueError("bad orientation")
    ins = design[INSERT_START:INSERT_START + INSERT_LEN]
    for m in parsed:
        k = (m["chrom"], int(m["pos"]), m["gene"], m["strand"], m["role"], m["base"])
        out[k][pool].add(ins)
    seen["keys"] += len(parsed)
    seen["multi_key_records"] += len(parsed) > 1


def read_umi(umi_root: Path, rel: str):
    pat = re.compile(r"^(?P<pool>[^|]+)\|(?P<src>[^|]+)\|(?P<chrom>[^|]+):(?P<pos>\d+)"
                     r"\|(?P<gene>[^|]+)\|(?P<strand>[+-])"
                     r"\|(?P<role>reference|alternate)\|(?P<base>[ACGTN]+)\|[^|]*$")
    counts = defaultdict(dict)
    for fp in sorted((umi_root / rel).glob("*.txt")):
        m = re.match(r"^(.+?)([DR])([123])$", fp.stem)
        pool, kind, rep = m.group(1), m.group(2), m.group(3)
        with open(fp) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) != 2 or f[0] == "gene":
                    continue
                try:
                    c = int(float(f[1]))
                except ValueError:
                    continue
                for p in f[0].split(";"):
                    km = pat.match(p)
                    if not km:
                        raise ValueError(f"unparsed UMI key: {p!r} in {fp.name}")
                    counts[(pool, km["chrom"], int(km["pos"]), km["gene"],
                            km["strand"], km["role"], km["base"])][f"{kind}{rep}"] = c
    return counts


def read_sheet(xlsx: Path, sheet: str):
    df = pd.read_excel(xlsx, sheet_name=sheet, header=3)
    df.columns = ["chromosome", "position_hg19", "ref_allele", "alt_allele", "gene",
                  "strand", "author_lnFC", "pval", "FDR", "group"]
    df["chromosome"] = df["chromosome"].astype(str).str.strip()
    df["position_hg19"] = df["position_hg19"].astype(int)
    for c in ("ref_allele", "alt_allele", "gene", "strand", "group"):
        df[c] = df[c].astype(str).str.strip()
    df["author_lnFC"] = pd.to_numeric(df["author_lnFC"])
    df["source_sheet_row"] = np.arange(len(df)) + 5
    return df


def derive_expected(code, cfg, sheet, inserts, rna, dna):
    """Independent PASS3 derivation: returns dict sample_id -> record."""
    exp = {}
    reasons = Counter()
    for r in sheet.itertuples(index=False):
        six = (r.chromosome, int(r.position_hg19), r.gene, r.strand)
        rk = six + ("reference", r.ref_allele)
        ak = six + ("alternate", r.alt_allele)
        pools = sorted((set(inserts.get(rk, {})) & set(inserts.get(ak, {})))
                       & cfg["pools"])
        if not pools:
            reasons["P1_no_pairable_oligo"] += 1
            continue
        picked = None
        for pool in pools:
            vals = {}
            ok = True
            for allele, role, base in (("REF", "reference", r.ref_allele),
                                       ("ALT", "alternate", r.alt_allele)):
                k = (pool, r.chromosome, int(r.position_hg19), r.gene, r.strand,
                     role, base)
                cr, cd = rna.get(k, {}), dna.get(k, {})
                if any(f"R{x}" not in cr for x in REPS) or \
                   any(f"D{x}" not in cd for x in REPS):
                    reasons["P2_missing_counts"] += 1
                    ok = False
                    break
                rr = [cr[f"R{x}"] for x in REPS]
                dd = [cd[f"D{x}"] for x in REPS]
                if min(rr) <= 0 or min(dd) <= 0:
                    reasons["P3_nonpositive"] += 1
                    ok = False
                    break
                vals[allele] = (rr, dd)
            if ok:
                picked = (pool, vals)
                break
        if picked is None:
            continue
        pool, vals = picked
        ref_ins = next(iter(inserts[rk][pool]))
        alt_ins = next(iter(inserts[ak][pool]))
        d = [i for i in range(INSERT_LEN) if ref_ins[i] != alt_ins[i]]
        if len(d) != 1:
            reasons["P1_not_single_snv"] += 1
            continue
        vi = d[0]
        er = r.ref_allele if r.strand == "+" else revcomp(r.ref_allele)
        ea = r.alt_allele if r.strand == "+" else revcomp(r.alt_allele)
        if (ref_ins[vi], alt_ins[vi]) != (er, ea):
            reasons["P1_allele_mismatch"] += 1
            continue
        for allele, seq in (("REF", ref_ins), ("ALT", alt_ins)):
            rr, dd = vals[allele]
            lr = [math.log(rr[i] / dd[i]) for i in range(N_REPS)]
            label = (lr[0] + lr[1] + lr[2]) / 3.0
            exp[(int(r.source_sheet_row), allele)] = {
                "task_id": f"{code}A", "pair_id": f"{code}:{r.source_sheet_row}",
                "sample_id": f"{code}:{r.source_sheet_row}:{allele}",
                "allele": allele, "sequence": seq, "label": label,
                "label_rep1": lr[0], "label_rep2": lr[1], "label_rep3": lr[2],
                "label_ratio_of_sums": math.log(sum(rr) / sum(dd)),
                "rna_rep1": rr[0], "rna_rep2": rr[1], "rna_rep3": rr[2],
                "dna_rep1": dd[0], "dna_rep2": dd[1], "dna_rep3": dd[2],
                "chromosome": r.chromosome, "position_hg19": int(r.position_hg19),
                "gene": r.gene, "strand": r.strand, "subpool": pool,
                "ref_allele": r.ref_allele, "alt_allele": r.alt_allele,
                "source_sheet_row": int(r.source_sheet_row),
            }
    return exp, reasons


def bits(x):
    return np.asarray(x, dtype="float64").view("uint64")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--sources", required=True)
    ap.add_argument("--legacy-pairs-dir", default=None)
    a = ap.parse_args()
    out = Path(a.out)
    sources = Path(a.sources)
    umi_root = sources / "MapUTR" / "data" / "UMI_counts"
    fasta_dir = sources / "geo"
    xlsx = sources / "supplementary" / "41467_2024_46795_MOESM4_ESM.xlsx"

    print("[0] fail-closed sentinel & tree")
    check(not (out / "INCOMPLETE_DO_NOT_USE").exists(),
          "no INCOMPLETE_DO_NOT_USE in output")
    want = ["BUILD_REPORT.json", "SOURCE_SHA256SUMS.txt", "SOURCE_MANIFEST.csv.gz",
            "BENCHMARK_TASKS_UNSPLIT.csv.gz", "PASS3_MANIFEST.csv.gz",
            "PASS3_REJECTIONS.csv.gz",
            "ACCEPTANCE/acceptance_per_pair_unsplit.csv.gz",
            "ACCEPTANCE/acceptance_summary_mean_reps.json",
            "ACCEPTANCE/acceptance_summary_ratio_of_sums.json",
            "ACCEPTANCE/subpool_centering_offsets.csv.gz",
            "ACCEPTANCE/sequence_conflicts_unsplit.csv.gz"]
    for code, cfg in TASKS.items():
        for f in ("seq_activity_unsplit.csv.gz", "ref_only_unsplit.csv.gz",
                  "alt_only_unsplit.csv.gz", "candidate_subpool_centered_unsplit.csv.gz",
                  "task_spec.json"):
            want.append(f"3UTR/MapUTR/{code}A_{cfg['assayed']}/{f}")
    for w in want:
        check((out / w).is_file(), f"present: {w}")

    bad_magic = []
    for g in sorted(out.rglob("*")):
        if g.is_file():
            with open(g, "rb") as fh:
                is_gz = fh.read(2) == b"\x1f\x8b"
            if is_gz != g.name.endswith(".gz"):
                bad_magic.append(str(g.relative_to(out)))
    check(not bad_magic, "gzip magic agrees with .gz suffix", str(bad_magic[:3]))

    print("\n[1] independent re-derivation from public sources")
    inserts, fa_stats = read_fasta_inserts(fasta_dir)
    print(f"       FASTA: {dict(fa_stats)}")
    umis = {}
    for code, cfg in TASKS.items():
        if cfg["rna"] not in umis:
            umis[cfg["rna"]] = read_umi(umi_root, cfg["rna"])
        if cfg["dna"] not in umis:
            umis[cfg["dna"]] = read_umi(umi_root, cfg["dna"])
    expected, derive_stats = {}, {}
    for code, cfg in TASKS.items():
        sheet = read_sheet(xlsx, cfg["sheet"])
        exp, reasons = derive_expected(code, cfg, sheet, inserts,
                                       umis[cfg["rna"]], umis[cfg["dna"]])
        expected[code] = exp
        derive_stats[code] = (len(sheet), Counter(v["allele"] for v in exp.values()),
                              reasons)
        print(f"       {code}: sheet_rows={len(sheet)} PASS3_pairs={len(exp)//2} "
              f"reasons={dict(reasons)}")

    tables = {}
    print("\n[2] tables vs independent derivation")
    for code, cfg in TASKS.items():
        tdir = out / "3UTR" / "MapUTR" / f"{code}A_{cfg['assayed']}"
        d = pd.read_csv(tdir / "seq_activity_unsplit.csv.gz", **RT)
        tables[code] = d
        exp = expected[code]
        check(len(d) == cfg["n_pairs"] * 2,
              f"{code}A allele records == {cfg['n_pairs'] * 2}", f"got {len(d)}")
        check(len(exp) == cfg["n_pairs"] * 2,
              f"{code}A INDEPENDENT PASS3 yields {cfg['n_pairs'] * 2} records",
              f"got {len(exp)}")
        got_ids = set(zip(d.source_sheet_row.astype(int), d.allele))
        check(got_ids == set(exp),
              f"{code}A sample set identical to independent PASS3",
              f"only_build={len(got_ids - set(exp))} only_verify={len(set(exp) - got_ids)}")
        check(int((d.allele == "REF").sum()) == cfg["n_pairs"]
              and int((d.allele == "ALT").sum()) == cfg["n_pairs"],
              f"{code}A REF/ALT balanced",
              f"{int((d.allele=='REF').sum())}/{int((d.allele=='ALT').sum())}")
        check(bool((d.sequence.str.len() == 164).all()), f"{code}A all inserts 164 nt")
        check(bool(d.sequence.map(lambda s: set(s) <= set("ACGT")).all()),
              f"{code}A ACGT only")
        check(int(d.sample_id.nunique()) == len(d), f"{code}A sample_id unique")
        check(bool((d.groupby("pair_id").allele.nunique() == 2).all()),
              f"{code}A every pair carries REF and ALT")

        # row-level bit-exact comparison against the independent derivation
        mism = Counter()
        for r in d.itertuples(index=False):
            e = exp.get((int(r.source_sheet_row), r.allele))
            if e is None:
                mism["absent"] += 1
                continue
            if r.sequence != e["sequence"]:
                mism["sequence"] += 1
            if r.subpool != e["subpool"]:
                mism["subpool"] += 1
            if not np.array_equal(bits([r.label]), bits([e["label"]])):
                mism["label"] += 1
            for i, rep in enumerate(REPS, start=1):
                if getattr(r, f"label_rep{i}") != e[f"label_rep{i}"]:
                    mism[f"label_rep{i}"] += 1
                if getattr(r, f"rna_rep{i}") != e[f"rna_rep{i}"]:
                    mism[f"rna_rep{i}"] += 1
                if getattr(r, f"dna_rep{i}") != e[f"dna_rep{i}"]:
                    mism[f"dna_rep{i}"] += 1
            if not np.array_equal(bits([r.label_ratio_of_sums]),
                                  bits([e["label_ratio_of_sums"]])):
                mism["label_ratio_of_sums"] += 1
        check(not mism, f"{code}A every field bit-identical to independent re-derivation",
              f"{dict(mism)}")

        # exact identity: label == (lr1+lr2+lr3)/3
        recomputed = (d.label_rep1 + d.label_rep2 + d.label_rep3) / 3.0
        check(np.array_equal(bits(d.label), bits(recomputed)),
              f"{code}A label == (rep1+rep2+rep3)/3 bit-exact")
        # per-replicate labels really are ln(RNA/DNA) from stored counts
        for i, rep in enumerate(REPS, start=1):
            want = np.log(getattr(d, f"rna_rep{i}") / getattr(d, f"dna_rep{i}"))
            check(np.array_equal(bits(getattr(d, f"label_rep{i}")), bits(want)),
                  f"{code}A label_rep{rep} == ln(rna_rep{rep}/dna_rep{rep}) bit-exact")
        check(bool((d.rna_total == d.rna_rep1 + d.rna_rep2 + d.rna_rep3).all())
              and bool((d.dna_total == d.dna_rep1 + d.dna_rep2 + d.dna_rep3).all()),
              f"{code}A totals == replicate sums")
        check(bool((d[["rna_rep1", "rna_rep2", "rna_rep3",
                       "dna_rep1", "dna_rep2", "dna_rep3"]] > 0).all().all()),
              f"{code}A PASS3 P3: every replicate count > 0")
        check(bool(np.isfinite(d.label).all()), f"{code}A all labels finite")

        ref = pd.read_csv(tdir / "ref_only_unsplit.csv.gz", **RT)
        alt = pd.read_csv(tdir / "alt_only_unsplit.csv.gz", **RT)
        check(len(ref) + len(alt) == len(d), f"{code}A subsets partition the task")
        check(set(ref.sample_id) == set(d[d.allele == "REF"].sample_id)
              and set(alt.sample_id) == set(d[d.allele == "ALT"].sample_id),
              f"{code}A subsets are exactly the REF/ALT rows")

        spec = json.loads((tdir / "task_spec.json").read_text())
        check(spec["split"] == "NOT_STARTED" and spec["zscore"] == "NONE"
              and spec["training"] == "NONE", f"{code}A spec split/zscore/training")
        check(spec["formal_label_column"] == "label", f"{code}A formal label column")
        check(spec["label_type"] == "3UTR_mRNA_abundance", f"{code}A label_type")
        check(spec["label_is_absolute_half_life"] is False,
              f"{code}A not an absolute half-life")
        check(spec["pair_must_not_split"] is True, f"{code}A pair-not-split recorded")
        check(spec["split_key"] == ["pair_id", "subpool"],
              f"{code}A split key pre-registered")

    print("\n[3] acceptance vs author lnFC")
    rep = json.loads((out / "BUILD_REPORT.json").read_text())
    acc = pd.read_csv(out / "ACCEPTANCE" / "acceptance_per_pair_unsplit.csv.gz", **RT)
    for code, cfg in TASKS.items():
        d = tables[code]
        piv = d.pivot_table(index="source_sheet_row", columns="allele",
                            values="label", aggfunc="first")
        est = piv["ALT"] - piv["REF"]
        sheet = read_sheet(xlsx, cfg["sheet"]).set_index("source_sheet_row")
        j = pd.concat([est.rename("est"), sheet["author_lnFC"]], axis=1).dropna()
        delta = (j.est - j.author_lnFC).to_numpy()
        r = float(np.corrcoef(j.est, j.author_lnFC)[0, 1])
        s = rep["acceptance"][f"{code}A"]["mean_replicates"]
        check(len(j) == cfg["n_pairs"], f"{code}A acceptance covers all pairs",
              f"{len(j)}")
        check(abs(r - s["pearson"]) < 1e-9, f"{code}A pearson matches report", f"{r:.6f}")
        check(abs(float(np.median(delta)) - s["median_bias"]) < 1e-12,
              f"{code}A median bias matches report", f"{np.median(delta):+.6f}")
        check(r > 0.95, f"{code}A r > 0.95", f"r={r:.5f}")
        check(abs(s["median_bias"]) < 0.01, f"{code}A |median bias| < 0.01")
        check(abs(s["slope"] - 1) < 0.05, f"{code}A slope within 5% of 1",
              f"{s['slope']:.4f}")
        # the author lnFC must never enter a task table
        check("author_lnFC" not in d.columns, f"{code}A no author lnFC column")
        print(f"       -> n={len(j)} r={r:.5f} bias={np.median(delta):+.5f} "
              f"sd={np.std(delta, ddof=1):.4f} slope={s['slope']:.4f}")

    print("\n[4] leakage / contract")
    cols = set()
    for g in (out / "3UTR").rglob("*.csv.gz"):
        cols |= {c.lower() for c in pd.read_csv(g, nrows=0).columns}
    check(not (cols & {"fold", "split", "train", "test", "val", "zscore"}),
          "no fold/split/train/test/val/zscore column in task tables")
    check(not any("lnfc" in c for c in cols), "no lnFC column in task tables")
    check("label" in cols and "label_subpool_centered" in cols,
          "formal label and marked candidate column present")
    flags = rep["flags"]
    check(flags["author_lnFC_written_into_any_task_table"] is False,
          "report: author lnFC not in task tables")
    check(flags["raw_data_modified"] is False, "report: raw data not modified")
    check(flags["canonical_benchmark_registry_modified"] is False,
          "report: canonical registry untouched")
    check(flags["paired_tasks_unchanged"] is True, "report: paired tasks unchanged")
    check(rep["label_definition"].startswith("mean over the three biological"),
          "report label definition is the per-replicate mean")
    check(rep["pass3_rule"] == "P1_REF_ALT_OLIGOS+P2_3REPS_PRESENT+P3_ALL_REPS_POSITIVE",
          "report PASS3 rule explicit")

    off = pd.read_csv(out / "ACCEPTANCE" / "subpool_centering_offsets.csv.gz", **RT)
    cands = {}
    for code, cfg in TASKS.items():
        tdir = out / "3UTR" / "MapUTR" / f"{code}A_{cfg['assayed']}"
        d = tables[code]
        c = pd.read_csv(tdir / "candidate_subpool_centered_unsplit.csv.gz", **RT)
        cands[code] = c
        check(len(c) == len(d), f"{code}A candidate view same rows")
        check(set(c.label_subpool_centered_role) == {"CANDIDATE_VIEW_NOT_FORMAL_LABEL"},
              f"{code}A candidate role string")
        o = off[off.task_id == f"{code}A"].set_index("subpool")["subpool_median_label"]
        cm = c.set_index("sample_id").loc[d.sample_id]
        err = (d.set_index("sample_id").label - cm.label_subpool_centered
               - d.set_index("sample_id").subpool.map(o)).abs().max()
        check(float(err) < 1e-9, f"{code}A centered view exactly reversible",
              f"max|err|={float(err):.2e}")

    print("\n[5] PASS3 rejection audit")
    rej = pd.read_csv(out / "PASS3_REJECTIONS.csv.gz", **RT)
    for code, cfg in TASKS.items():
        sheet_n = len(read_sheet(xlsx, cfg["sheet"]))
        n_acc = cfg["n_pairs"]
        n_rej = int((rej.task_id == f"{code}A").sum()) if len(rej) else 0
        print(f"       {code}: sheet={sheet_n} pairs={n_acc} rejected={n_rej} "
              f"sum={n_acc + n_rej}")
        # accounting: every sheet row is either a pair or a rejection
        check(n_acc + n_rej == sheet_n,
              f"{code}A every author sheet row is a pair or a documented rejection")

    print("\n[6] sequence conflicts")
    conf = pd.read_csv(out / "ACCEPTANCE" / "sequence_conflicts_unsplit.csv.gz", **RT)
    for code in TASKS:
        d = tables[code]
        dupmask = d.sequence.duplicated(keep=False)
        check(int(dupmask.sum()) == int((conf.task_id == f"{code}A").sum())
              if len(conf) else int(dupmask.sum()) == 0,
              f"{code}A every duplicate-sequence record listed",
              f"{int(dupmask.sum())} vs {int((conf.task_id == f'{code}A').sum()) if len(conf) else 0}")

    print("\n[7] checksum manifest")
    sums = out / "SOURCE_SHA256SUMS.txt"
    check(sums.is_file(), "SOURCE_SHA256SUMS.txt present")
    if sums.is_file():
        listed = {}
        section = None
        for line in sums.read_text().splitlines():
            if line.startswith("## "):
                section = line[3:].strip()
                continue
            if not line or line.startswith("#"):
                continue
            parts = line.split(None, 1)
            if len(parts) == 2:
                listed[(section, parts[1])] = parts[0]
        out_files = {str(p.relative_to(out)) for p in out.rglob("*")
                     if p.is_file()
                     and p.name not in {"SOURCE_SHA256SUMS.txt", "VERIFY.log"}}
        out_listed = {k[1] for k in listed if k[0] == "outputs"}
        check(out_listed == out_files, "checksum manifest lists exactly the output tree",
              f"missing={sorted(out_files - out_listed)[:3]} extra={sorted(out_listed - out_files)[:3]}")
        bad = []
        for (sec, rel), h in listed.items():
            p = Path(rel)
            if not p.is_absolute():
                p = (out if sec == "outputs" else sources) / rel
            if not p.is_file():
                bad.append(f"missing:{rel}")
            elif sha256(p) != h:
                bad.append(f"hash:{rel}")
        check(not bad, "every listed hash matches the file on disk", str(bad[:3]))

    print("\n[8] optional legacy subset audit")
    if a.legacy_pairs_dir:
        ldir = Path(a.legacy_pairs_dir)
        six = ["chromosome", "position_hg19", "gene", "strand",
               "ref_allele", "alt_allele"]
        for code in TASKS:
            fp = ldir / f"{code}_maputr_unsplit.csv.gz"
            old = pd.read_csv(fp, usecols=six).drop_duplicates()
            d = tables[code]
            pub = d[six].drop_duplicates()
            m = pd.merge(old, pub, on=six, how="left", indicator=True)
            missing = int((m._merge == "left_only").sum())
            check(missing == 0, f"{code}A legacy set fully contained in public build",
                  f"missing={missing}")
            print(f"       {code}: legacy={len(old)} public={len(pub)} "
                  f"public_only={len(pub) - len(old)}")

    print("\n" + "=" * 70)
    if FAILS:
        print(f"FAILED ({len(FAILS)} checks):")
        for m in FAILS:
            print("  -", m)
        raise SystemExit(1)
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
