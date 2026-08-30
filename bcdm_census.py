#!/usr/bin/env python3
"""
bcdm_census.py — recompute the provenance census from a BOLD data package.

WHY LOCAL RATHER THAN THE API
    The summary endpoint returns marginal distributions only (records per
    institution, records per marker) and never their cross-tabulation, so the
    imported share among COI records could only be bounded, not measured. It
    also rate-limits aggressively and its content changes weekly.

    A Historical Data Package is a quarterly snapshot with a stable DOI. Working
    from it gives exact joint statistics, no rate limit, and a reviewer who can
    reproduce every number from a citable file.

USAGE
    python bcdm_census.py --package BOLD_Public.30-Jun-2026.tsv --out bcdm_census.csv
    python bcdm_census.py --package data.tsv.gz --ranks class,order,phylum

    The file is streamed, never loaded into memory: it is several GB.

OUTPUT
    One row per taxon, with exact counts overall and restricted to COI, plus
    native-contribution concentration and the first/last import dates.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import sys
from collections import Counter, defaultdict

csv.field_size_limit(10 ** 9)          # BCDM rows carry full sequences

RANKS = ["kingdom", "phylum", "class", "order"]


def is_mined(inst: str, processid: str) -> bool:
    """BOLD labels records ingested from INSDC in the institution field and
    mints them a GB-prefixed processid. The institution string is the primary
    criterion; the prefix alone accounts for a small residue and is tracked
    separately so the detection can be audited."""
    low = (inst or "").lower()
    return ("mined from" in low or "genbank" in low
            or (processid or "").upper().startswith("GB"))


def mined_rule(inst: str, processid: str) -> str:
    low = (inst or "").lower()
    by_inst = "mined from" in low or "genbank" in low
    by_prefix = (processid or "").upper().startswith("GB")
    return ("both" if by_inst and by_prefix
            else "inst" if by_inst else "gb_prefix" if by_prefix else "")


def opener(path: str):
    return (gzip.open(path, "rt", encoding="utf-8", errors="replace")
            if path.endswith(".gz")
            else open(path, "r", encoding="utf-8", errors="replace"))


NEEDED = ["inst", "processid", "marker_code", "processid_minted_date"]


def iter_records(path: str, ranks: list[str], batch: int = 200_000):
    """Yield dict-like rows from either a Parquet dataset or a TSV.

    Parquet is columnar, so only the handful of columns this census needs are
    read; the sequence column, which holds nearly all the bytes, is never
    touched. That is the difference between minutes and an hour on a package
    of this size.
    """
    wanted = NEEDED + ranks

    if path.endswith((".parquet", ".pq", ".zst", ".zstd")) or os.path.isdir(path):
        try:
            import pyarrow.dataset as ds
        except ImportError:
            sys.exit("Parquet input needs pyarrow: pip install pyarrow")
        dataset = ds.dataset(path, format="parquet")
        available = set(dataset.schema.names)
        missing = [c for c in wanted if c not in available]
        if missing:
            sys.exit(f"Columns absent from the package: {missing}\n"
                     f"Available: {sorted(available)}")
        for rb in dataset.to_batches(columns=wanted, batch_size=batch):
            cols = {c: rb.column(c).to_pylist() for c in wanted}
            for i in range(rb.num_rows):
                yield {c: cols[c][i] for c in wanted}
        return

    with opener(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        missing = [c for c in wanted if c not in (reader.fieldnames or [])]
        if missing:
            sys.exit(f"Columns absent from the package: {missing}\n"
                     f"Available: {reader.fieldnames}")
        yield from reader


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--package", required=True, help="BCDM TSV (optionally .gz)")
    p.add_argument("--out", default="bcdm_census.csv")
    p.add_argument("--ranks", default="phylum,class,order")
    p.add_argument("--min-records", type=int, default=100)
    p.add_argument("--progress", type=int, default=1_000_000)
    args = p.parse_args()

    ranks = [r.strip() for r in args.ranks.split(",") if r.strip() in RANKS]

    # taxon -> counters
    total: Counter[tuple[str, str]] = Counter()
    mined: Counter[tuple[str, str]] = Counter()
    coi_total: Counter[tuple[str, str]] = Counter()
    coi_mined: Counter[tuple[str, str]] = Counter()
    rule_prefix: Counter[tuple[str, str]] = Counter()
    native_inst: dict[tuple[str, str], Counter] = defaultdict(Counter)
    first_seen: dict[tuple[str, str], str] = {}
    last_seen: dict[tuple[str, str], str] = {}

    n = 0
    for row in iter_records(args.package, ranks):
        n += 1
        if args.progress and n % args.progress == 0:
            print(f"  {n:,} records", file=sys.stderr, flush=True)

        inst = row.get("inst") or ""
        pid = row.get("processid") or ""
        m = is_mined(inst, pid)
        rule = mined_rule(inst, pid)
        is_coi = "COI" in (row.get("marker_code") or "").upper()
        minted = row.get("processid_minted_date") or ""
        if not isinstance(minted, str):
            minted = str(minted)

        for rank in ranks:
            name = (row.get(rank) or "")
            name = name.strip() if isinstance(name, str) else str(name)
            if not name:
                continue
            key = (rank, name)
            total[key] += 1
            if m:
                mined[key] += 1
                if rule == "gb_prefix":
                    rule_prefix[key] += 1
                if minted:
                    if key not in first_seen or minted < first_seen[key]:
                        first_seen[key] = minted
                    if key not in last_seen or minted > last_seen[key]:
                        last_seen[key] = minted
            else:
                native_inst[key][inst] += 1
            if is_coi:
                coi_total[key] += 1
                if m:
                    coi_mined[key] += 1

    print(f"  {n:,} records read", file=sys.stderr)

    rows = []
    for key, tot in total.items():
        if tot < args.min_records:
            continue
        rank, name = key
        nat = native_inst[key]
        top = max(nat.items(), key=lambda kv: kv[1]) if nat else ("", 0)
        n_nat = sum(nat.values())
        ct = coi_total[key]
        rows.append({
            "rank": rank,
            "taxon": name,
            "total_records": tot,
            "mined_records": mined[key],
            "mined_pct": round(100 * mined[key] / tot, 2),
            # Exact, not bounded: the API could not cross institution by marker.
            "coi_records": ct,
            "coi_mined_records": coi_mined[key],
            "coi_mined_pct": round(100 * coi_mined[key] / ct, 2) if ct else "",
            "coi_pct_of_records": round(100 * ct / tot, 2),
            "native_records": n_nat,
            "n_contributing_institutions": len(nat),
            "top_native_institution": top[0][:80],
            "top_native_share_of_total": round(100 * top[1] / tot, 2),
            "mined_by_gb_prefix_only": rule_prefix[key],
            "mined_by_gb_prefix_only_pct": (round(100 * rule_prefix[key] / mined[key], 2)
                                            if mined[key] else ""),
            "first_import": first_seen.get(key, ""),
            "last_import": last_seen.get(key, ""),
        })

    rows.sort(key=lambda r: -r["total_records"])
    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print(f"\n{len(rows)} taxa with >= {args.min_records} records -> {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
