#!/usr/bin/env python3
"""
bidirectional.py — measure the flow BETWEEN BOLD and INSDC in both directions.

THE POINT
    Counting imports alone tells half the story. BOLD ingests INSDC records
    (visible in the institution field), and BOLD-native records are deposited
    into INSDC (visible as an accession on a record BOLD did not import). A
    reference library assembled from both repositories therefore double-counts
    in two distinct ways, and the two rates are independent of each other.

    For each taxon this reports:
      imported   native=false                      -> INSDC content inside BOLD
      deposited  native=true  AND insdc_acs set    -> BOLD content inside INSDC
      exclusive  native=true  AND no accession     -> genuinely only in BOLD

    The last figure is the one that matters operationally: it is how much of a
    taxon's barcode coverage a user actually gains by querying BOLD in addition
    to INSDC.

CRITERION
    A record counts as imported only when its institution field declares the
    origin. The GB processid prefix is NOT used: auditing the full snapshot
    showed that cell to be heterogeneous — genuine undeclared imports carrying
    GI-number sampleids, mixed with legitimate project codes beginning with GB.
    The conservative criterion also reproduces the figure published in the data
    package summary, which the permissive one exceeds.

USAGE
    python bidirectional.py --package BOLD_Public.30-Jun-2026.parquet \
        --out bidirectional.csv
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter, defaultdict

RANKS = ["kingdom", "phylum", "class", "order"]
COLUMNS = ["inst", "insdc_acs", "marker_code"]


def imported(inst: str) -> bool:
    low = (inst or "").lower()
    return "mined from" in low or "genbank" in low


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--package", required=True)
    p.add_argument("--out", default="bidirectional.csv")
    p.add_argument("--ranks", default="phylum,class,order")
    p.add_argument("--min-records", type=int, default=1000)
    p.add_argument("--coi-only", action="store_true",
                   help="restrict to COI markers, for comparability with "
                        "published COI-based figures")
    p.add_argument("--batch", type=int, default=200_000)
    args = p.parse_args()

    ranks = [r.strip() for r in args.ranks.split(",") if r.strip() in RANKS]

    try:
        import pyarrow.dataset as ds
    except ImportError:
        sys.exit("Needs pyarrow: pip install pyarrow")

    dataset = ds.dataset(args.package, format="parquet")
    cols = COLUMNS + ranks
    missing = [c for c in cols if c not in set(dataset.schema.names)]
    if missing:
        sys.exit(f"Columns absent: {missing}")

    total: Counter = Counter()
    imp: Counter = Counter()
    dep: Counter = Counter()
    exc: Counter = Counter()
    native_inst: dict = defaultdict(Counter)

    n = 0
    for rb in dataset.to_batches(columns=cols, batch_size=args.batch):
        data = {c: rb.column(c).to_pylist() for c in cols}
        for i in range(rb.num_rows):
            n += 1
            if args.coi_only and "COI" not in (data["marker_code"][i] or "").upper():
                continue
            inst = data["inst"][i] or ""
            acs = data["insdc_acs"][i] or ""
            is_imp = imported(inst)

            for rank in ranks:
                name = (data[rank][i] or "")
                name = name.strip() if isinstance(name, str) else str(name)
                if not name:
                    continue
                key = (rank, name)
                total[key] += 1
                if is_imp:
                    imp[key] += 1
                else:
                    native_inst[key][inst] += 1
                    if acs:
                        dep[key] += 1
                    else:
                        exc[key] += 1
        if n % 4_000_000 < args.batch:
            print(f"  {n:,} records", file=sys.stderr, flush=True)

    print(f"  {n:,} records read\n", file=sys.stderr)

    rows = []
    for key, tot in total.items():
        if tot < args.min_records:
            continue
        rank, name = key
        nat = native_inst[key]
        top = max(nat.items(), key=lambda kv: kv[1]) if nat else ("", 0)
        rows.append({
            "rank": rank, "taxon": name, "total_records": tot,
            "imported": imp[key],
            "imported_pct": round(100 * imp[key] / tot, 2),
            "deposited": dep[key],
            "deposited_pct": round(100 * dep[key] / tot, 2),
            "exclusive_to_bold": exc[key],
            "exclusive_pct": round(100 * exc[key] / tot, 2),
            # Share of records that exist in BOTH repositories under either
            # direction of transfer: the double-counting exposure.
            "shared_with_insdc_pct": round(100 * (imp[key] + dep[key]) / tot, 2),
            "top_native_institution": top[0][:70],
            "top_native_share_of_total": round(100 * top[1] / tot, 2),
        })

    rows.sort(key=lambda r: -r["total_records"])
    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    cl = [r for r in rows if r["rank"] == "class"]
    if cl:
        t = sum(r["total_records"] for r in cl)
        print(f"  {len(cl)} classes | imported {100*sum(r['imported'] for r in cl)/t:.1f}%"
              f" | deposited {100*sum(r['deposited'] for r in cl)/t:.1f}%"
              f" | exclusive {100*sum(r['exclusive_to_bold'] for r in cl)/t:.1f}%")
    print(f"  Written to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
