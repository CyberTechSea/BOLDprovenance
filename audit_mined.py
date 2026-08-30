#!/usr/bin/env python3
"""
audit_mined.py — adjudicate the two criteria used to flag imported records.

THE QUESTION
    A BOLD record is flagged as imported from INSDC when either
        (a) its institution field declares the origin ("Mined from GenBank"), or
        (b) its processid carries a GB prefix.
    On the full snapshot, criterion (b) alone accounts for 11.85% of all flagged
    records, above the 10% threshold fixed before the analysis. Either (b)
    catches legitimate project codes and inflates the count, or it catches real
    imports that the institution field fails to declare.

HOW IT IS SETTLED
    A record imported from INSDC should carry an accession. BOLD stores it in
    insdc_acs, and for mined records the sampleid is usually the accession too.
    So for each of the four cells (both criteria / institution only / prefix
    only / neither) this reports how many records carry an INSDC accession, and
    samples their identifiers for inspection.

    If prefix-only records overwhelmingly carry accessions, they are genuine
    imports and criterion (b) is sound. If they do not, (b) must be dropped.

USAGE
    python audit_mined.py --package BOLD_Public.30-Jun-2026.parquet
    python audit_mined.py --package ... --examples 25 --out audit.json
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import Counter

# INSDC accession shapes: 1 letter + 5 digits, 2 letters + 6, 2 letters + 8,
# or the newer 4-letter WGS style. Version suffix optional.
ACCESSION = re.compile(r"^(?:[A-Z]\d{5}|[A-Z]{2}\d{6}|[A-Z]{2}\d{8}|[A-Z]{4}\d{8,})(?:\.\d+)?$")

COLUMNS = ["processid", "sampleid", "inst", "insdc_acs", "marker_code"]


def by_inst(inst: str) -> bool:
    low = (inst or "").lower()
    return "mined from" in low or "genbank" in low


def by_prefix(pid: str) -> bool:
    return (pid or "").upper().startswith("GB")


def cell(inst_flag: bool, prefix_flag: bool) -> str:
    if inst_flag and prefix_flag:
        return "both"
    if inst_flag:
        return "inst_only"
    if prefix_flag:
        return "prefix_only"
    return "neither"


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--package", required=True)
    p.add_argument("--examples", type=int, default=15)
    p.add_argument("--out", default="audit_mined.json")
    p.add_argument("--batch", type=int, default=200_000)
    args = p.parse_args()

    try:
        import pyarrow.dataset as ds
    except ImportError:
        sys.exit("Needs pyarrow: pip install pyarrow")

    dataset = ds.dataset(args.package, format="parquet")
    available = set(dataset.schema.names)
    cols = [c for c in COLUMNS if c in available]
    if "processid" not in cols or "inst" not in cols:
        sys.exit(f"Required columns missing. Available: {sorted(available)}")
    has_acs = "insdc_acs" in cols
    if not has_acs:
        print("WARNING: insdc_acs absent; falling back to sampleid shape only",
              file=sys.stderr)

    counts: Counter[str] = Counter()
    with_acs: Counter[str] = Counter()
    sampleid_looks_accession: Counter[str] = Counter()
    prefixes: Counter[str] = Counter()
    inst_of_prefix_only: Counter[str] = Counter()
    examples: dict[str, list] = {k: [] for k in
                                 ("both", "inst_only", "prefix_only", "neither")}

    n = 0
    for rb in dataset.to_batches(columns=cols, batch_size=args.batch):
        data = {c: rb.column(c).to_pylist() for c in cols}
        for i in range(rb.num_rows):
            n += 1
            pid = data["processid"][i] or ""
            inst = data["inst"][i] or ""
            sid = (data.get("sampleid", [None] * rb.num_rows)[i] or "")
            acs = (data.get("insdc_acs", [None] * rb.num_rows)[i] or "") if has_acs else ""

            k = cell(by_inst(inst), by_prefix(pid))
            counts[k] += 1
            if acs:
                with_acs[k] += 1
            if ACCESSION.match(str(sid).upper()):
                sampleid_looks_accession[k] += 1

            if k == "prefix_only":
                # Which GB* families are these, and who claims to hold them?
                prefixes[str(pid)[:6].upper()] += 1
                inst_of_prefix_only[inst[:60] or "(empty)"] += 1

            if len(examples[k]) < args.examples:
                examples[k].append({"processid": pid, "sampleid": sid,
                                    "inst": inst[:60], "insdc_acs": acs})

        if n % 2_000_000 < args.batch:
            print(f"  {n:,} records", file=sys.stderr, flush=True)

    print(f"  {n:,} records read\n", file=sys.stderr)

    print("=" * 74)
    print("  CROSS-TABULATION OF THE TWO CRITERIA")
    print("=" * 74)
    print(f"  {'cell':<14}{'records':>12}{'with insdc_acs':>17}{'sampleid=accession':>21}")
    for k in ("both", "inst_only", "prefix_only", "neither"):
        c = counts[k]
        if not c:
            continue
        print(f"  {k:<14}{c:>12,}{with_acs[k]:>12,} {100*with_acs[k]/c:>4.0f}%"
              f"{sampleid_looks_accession[k]:>14,} {100*sampleid_looks_accession[k]/c:>4.0f}%")

    total_flagged = counts["both"] + counts["inst_only"] + counts["prefix_only"]
    if total_flagged:
        print(f"\n  prefix-only share of all flagged records: "
              f"{100*counts['prefix_only']/total_flagged:.2f}%")

    print("\n  GB prefix families among prefix-only records:")
    for k, v in prefixes.most_common(10):
        print(f"      {k:<10}{v:>12,}")
    print("\n  Institutions claiming prefix-only records:")
    for k, v in inst_of_prefix_only.most_common(8):
        print(f"      {v:>10,}  {k}")

    print("\n  VERDICT")
    po = counts["prefix_only"]
    if po:
        rate = 100 * max(with_acs["prefix_only"], sampleid_looks_accession["prefix_only"]) / po
        if rate >= 90:
            print(f"      {rate:.0f}% of prefix-only records carry an INSDC accession:")
            print("      they are genuine imports the institution field does not declare.")
        elif rate <= 50:
            print(f"      only {rate:.0f}% carry an accession: the GB prefix is catching")
            print("      legitimate project codes. Drop criterion (b).")
        else:
            print(f"      {rate:.0f}% carry an accession — mixed. Inspect the examples below")
            print("      before deciding; do not assume either way.")

    print("\n  EXAMPLES (prefix_only)")
    for e in examples["prefix_only"][:args.examples]:
        print(f"      {e['processid']:<18} sampleid={str(e['sampleid'])[:20]:<22}"
              f" acs={str(e['insdc_acs'])[:14]:<16} {e['inst'][:34]}")

    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump({"counts": dict(counts), "with_insdc_acs": dict(with_acs),
                   "sampleid_looks_accession": dict(sampleid_looks_accession),
                   "gb_prefix_families": dict(prefixes.most_common(30)),
                   "inst_of_prefix_only": dict(inst_of_prefix_only.most_common(30)),
                   "examples": examples}, fh, indent=2, ensure_ascii=False)
    print(f"\n  Written to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
