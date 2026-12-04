#!/usr/bin/env python3
"""
sample_accessions.py — draw a verifiable sample from the BOLD data package.

A record is verifiable against INSDC only if BOLD gives an accession for it.
This script builds that frame, classifies each record's provenance state, and
draws two independent samples in a single streaming pass:

  UNIFORM     random across the whole frame, for a database-wide estimate
  STRATIFIED  per (class, state) cell, for the per-class estimates the
              analysis is actually about

Both use reservoir sampling, so memory is bounded by the sample size and the
file is read once.

    python3 sample_accessions.py BOLD_Public.30-Jun-2026.parquet \
        --uniform 4000 --per-cell 300 --out sample.csv

Provenance states (identical to bidirectional.py, deliberately):
  imported   inst declares INSDC origin
  deposited  native to BOLD, carries an accession
  exclusive  native, no accession -- NOT SAMPLED, nothing to verify
"""

from __future__ import annotations

import argparse
import csv
import random
import re
import sys
from collections import Counter, defaultdict

COLUMNS = [
    "processid", "sampleid", "class", "order", "family", "species",
    "identification", "inst", "insdc_acs", "marker_code", "nuc",
    "nuc_basecount", "sequence_upload_date", "processid_minted_date",
    "museumid", "collection_code",
]

ACS_SPLIT = re.compile(r"[,;| ]+")
ACS_PRIMARY = re.compile(r"^[A-Z]{1,6}[0-9]{5,8}(\.[0-9]+)?$")
ACS_REFSEQ = re.compile(r"^[A-Z]{2}_[0-9]+(\.[0-9]+)?$")


def imported(inst: str | None) -> bool:
    """The conservative criterion. Must stay identical to bidirectional.py."""
    low = (inst or "").lower()
    return "mined from" in low or "genbank" in low


def classify_accession(raw: str | None) -> tuple[str, str, int]:
    """Return (accession, category, how_many_were_listed).

    BOLD's insdc_acs field is not a clean accession. Five things live in it,
    and conflating them loses the most interesting ones:

      primary      an ordinary INSDC accession
      suppressed   an accession with "-SUPPRESSED" appended: BOLD is recording
                   that NCBI has withdrawn the record it points to
      refseq       a RefSeq accession (NC_, NR_, XR_ ...). RefSeq is NCBI's
                   curated derivative, not a primary INSDC submission, so these
                   sit one step further from the original material
      pending      a placeholder such as "Pending (#9989)": a submission that
                   was never completed, so the link does not exist
      unparseable  anything else

    The accession returned for a suppressed entry is the bare accession, so it
    can still be queried -- finding out what NCBI now says about it is the
    whole point.
    """
    raw = (raw or "").strip()
    if not raw:
        return "", "none", 0
    upper = raw.upper()
    parts = [p for p in ACS_SPLIT.split(upper) if p]
    if "PENDING" in upper:
        return "", "pending", len(parts)
    if "SUPPRESSED" in upper:
        bare = upper.split("-SUPPRESSED")[0].strip()
        if ACS_PRIMARY.match(bare) or ACS_REFSEQ.match(bare):
            return bare, "suppressed", len(parts)
        return "", "suppressed", len(parts)
    for p in parts:
        if ACS_PRIMARY.match(p):
            return p, "primary", len(parts)
    for p in parts:
        if ACS_REFSEQ.match(p):
            return p, "refseq", len(parts)
    return "", "unparseable", len(parts)


class Reservoir:
    """Fixed-size uniform sample over a stream of unknown length."""

    def __init__(self, k: int, rng: random.Random):
        self.k = k
        self.rng = rng
        self.seen = 0
        self.items: list = []

    def offer(self, item) -> None:
        self.seen += 1
        if len(self.items) < self.k:
            self.items.append(item)
        else:
            j = self.rng.randrange(self.seen)
            if j < self.k:
                self.items[j] = item


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("parquet")
    ap.add_argument("--uniform", type=int, default=4000,
                    help="size of the database-wide random sample (default 4000)")
    ap.add_argument("--per-cell", type=int, default=300,
                    help="records per (class, state) cell (default 300)")
    ap.add_argument("--min-class-records", type=int, default=1000,
                    help="skip classes smaller than this (default 1000)")
    ap.add_argument("--coi-only", action="store_true",
                    help="restrict to COI markers")
    ap.add_argument("--seed", type=int, default=20261202)
    ap.add_argument("--out", default="sample.csv")
    args = ap.parse_args()

    try:
        import pyarrow.parquet as pq
    except ImportError:
        print("pyarrow is required:  pip install pyarrow", file=sys.stderr)
        return 1

    # Separate streams: if the two arms shared one generator, the uniform draw
    # would depend on how many cells happened to be full, which makes it
    # irreproducible under a different --per-cell.
    rng = random.Random(args.seed)
    rng_strat = random.Random(args.seed ^ 0x5F5F)
    pf = pq.ParquetFile(args.parquet)

    # Pass 1 is free: we need class sizes before we know which cells qualify,
    # but the class column alone is tiny.
    class_size: Counter = Counter()
    for i in range(pf.metadata.num_row_groups):
        t = pf.read_row_group(i, columns=["class"])
        class_size.update(c for c in t.column("class").to_pylist() if c)
    eligible = {c for c, n in class_size.items() if n >= args.min_class_records}
    print(f"{len(class_size)} classes, {len(eligible)} with >= "
          f"{args.min_class_records} records", file=sys.stderr)

    uniform = Reservoir(args.uniform, rng)
    cells: dict[tuple[str, str, str], Reservoir] = defaultdict(
        lambda: Reservoir(args.per_cell, rng_strat))
    tally: Counter = Counter()

    for i in range(pf.metadata.num_row_groups):
        t = pf.read_row_group(i, columns=COLUMNS)
        col = {k: t.column(k).to_pylist() for k in COLUMNS}
        for j in range(t.num_rows):
            if args.coi_only and "COI" not in (col["marker_code"][j] or ""):
                continue
            acs, acs_cat, n_listed = classify_accession(col["insdc_acs"][j])
            imp = imported(col["inst"][j])
            if acs_cat == "none":
                tally["imported_no_accession" if imp else "exclusive"] += 1
                continue
            state = "imported" if imp else "deposited"
            tally[state] += 1
            tally[f"acs:{acs_cat}"] += 1
            if not acs:
                continue
            cls = col["class"][j] or ""
            row = {k: col[k][j] for k in COLUMNS}
            row["accession"] = acs
            row["acs_category"] = acs_cat
            row["n_accessions_listed"] = n_listed
            row["state"] = state
            uniform.offer(row)
            if cls in eligible:
                cells[(cls, state, acs_cat)].offer(row)
        if (i + 1) % 60 == 0:
            print(f"  ... {i + 1}/{pf.metadata.num_row_groups} row groups",
                  file=sys.stderr)

    chosen: dict[tuple[str, str], dict] = {}
    in_uniform: set[tuple[str, str]] = set()
    in_strat: set[tuple[str, str]] = set()
    for r in uniform.items:
        key = (r["processid"], r["accession"])
        chosen.setdefault(key, dict(r))
        in_uniform.add(key)
    for _cell, res in cells.items():
        for r in res.items:
            key = (r["processid"], r["accession"])
            chosen.setdefault(key, dict(r))
            in_strat.add(key)
    for key, row in chosen.items():
        u, t = key in in_uniform, key in in_strat
        row["sample"] = "both" if (u and t) else ("uniform" if u else "stratified")
    n_uni = len(in_uniform)
    if n_uni > args.uniform:
        print(f"  WARNING: {n_uni} uniform members for --uniform "
              f"{args.uniform}", file=sys.stderr)

    fields = ["sample", "state", "acs_category", "accession",
              "n_accessions_listed"] + COLUMNS
    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in chosen.values():
            w.writerow(r)

    frame = tally["imported"] + tally["deposited"]
    print(file=sys.stderr)
    print("FRAME", file=sys.stderr)
    for k in ("imported", "deposited", "imported_no_accession", "exclusive"):
        print(f"  {k:<24}{tally[k]:>12,}", file=sys.stderr)
    print("  accession categories", file=sys.stderr)
    for k in sorted(k for k in tally if k.startswith("acs:")):
        print(f"    {k[4:]:<22}{tally[k]:>12,}", file=sys.stderr)
    print(f"  {'verifiable total':<24}{frame:>12,}", file=sys.stderr)
    print(file=sys.stderr)
    print(f"wrote {len(chosen):,} rows to {args.out} "
          f"({len(cells)} cells sampled; {len(in_uniform):,} in the uniform "
          f"arm, {len(in_strat):,} in the stratified arm)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
