#!/usr/bin/env python3
"""
report_insdc.py — turn verified.jsonl into the numbers.

Separate from the querying on purpose: the network pass is slow and should be
run once, while the analysis will be rerun many times. Nothing here touches the
network, so it can be rerun freely and the figures are reproducible from the
checkpoint file alone.

    python3 report_insdc.py verified.jsonl
    python3 report_insdc.py verified.jsonl --by-class --min-n 30

Every proportion carries a 95% Wilson interval, because these are samples and
a per-class cell of 300 is not a census. Reporting a bare percentage from a
sample of 300 invites exactly the objection this whole exercise exists to
answer.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from collections import Counter, defaultdict


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float, float]:
    """Point estimate and 95% interval for a proportion. Returns percentages."""
    if n == 0:
        return (0.0, 0.0, 0.0)
    p = k / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (100 * p, 100 * max(0.0, centre - half), 100 * min(1.0, centre + half))


def pct(k: int, n: int) -> str:
    if n == 0:
        return "       -"
    p, lo, hi = wilson(k, n)
    return f"{p:6.2f}% [{lo:.1f}-{hi:.1f}]"


def load(path: str) -> list[dict]:
    recs = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line:
                try:
                    recs.append(json.loads(line))
                except json.JSONDecodeError:
                    continue
    return recs


def section(title: str) -> None:
    print()
    print("=" * 72)
    print(f"  {title}")
    print("=" * 72)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("verified", default="verified.jsonl", nargs="?")
    ap.add_argument("--by-class", action="store_true")
    ap.add_argument("--min-n", type=int, default=30,
                    help="suppress per-class cells smaller than this")
    ap.add_argument("--sample", choices=["uniform", "stratified", "both", "all"],
                    default="all", help="which draw to report on")
    args = ap.parse_args()

    recs = load(args.verified)
    if args.sample != "all":
        want = {args.sample, "both"}
        recs = [r for r in recs if r.get("sample") in want]
    if not recs:
        print("no records", file=sys.stderr)
        return 1

    print(f"{len(recs):,} verified records from {args.verified}")

    # ---- 1. does the record exist -----------------------------------------
    section("1. DOES THE ACCESSION RESOLVE AT INSDC?")
    print("  The census inferred overlap from BOLD's metadata. This is the")
    print("  fraction of that claimed overlap that INSDC confirms.")
    print()
    print(f"  {'acs category':<16}{'state':<12}{'n':>8}  {'resolves':>22}")
    cells = defaultdict(lambda: [0, 0])
    for r in recs:
        c = cells[(r.get("acs_category", "?"), r.get("state", "?"))]
        c[1] += 1
        if r.get("insdc_found"):
            c[0] += 1
    for (cat, st), (k, n) in sorted(cells.items()):
        print(f"  {cat:<16}{st:<12}{n:>8,}  {pct(k, n)}")

    # ---- 2. do they say the same thing ------------------------------------
    found = [r for r in recs if r.get("insdc_found")]
    section("2. DO THE TWO ARCHIVES AGREE ON THE IDENTIFICATION?")
    print("  Concordance between archives is only corroboration if they agree.")
    print()
    om = Counter(r.get("organism_match") for r in found)
    tot = sum(om.values())
    for k in ("exact", "genus_only", "mismatch", "unknown"):
        print(f"  {k:<16}{om[k]:>8,}  {pct(om[k], tot)}")
    mism = [r for r in found if r.get("organism_match") == "mismatch"]
    if mism:
        print()
        print("  examples of disagreement (BOLD -> INSDC):")
        for r in mism[:8]:
            print(f"    {r['accession']:<12} {str(r.get('bold_species'))[:30]:<30}"
                  f" -> {str(r.get('organism'))[:30]}")

    # ---- 3. is one of them older ------------------------------------------
    section("3. HAS THE INSDC RECORD MOVED ON?")
    print("  BOLD stores a versionless accession, so it cannot itself say which")
    print("  revision it holds. These are the revisions INSDC has issued.")
    print()
    vers = Counter(r.get("version") for r in found if r.get("version") is not None)
    nv = sum(vers.values())
    revised = sum(v for k, v in vers.items() if isinstance(k, int) and k > 1)
    for k in sorted(x for x in vers if isinstance(x, int)):
        label = f"version .{k}"
        print(f"  {label:<16}{vers[k]:>8,}  {pct(vers[k], nv)}")
    print(f"  {'-' * 16}")
    print(f"  {'revised (>.1)':<16}{revised:>8,}  {pct(revised, nv)}")

    deltas = [r["days_bold_to_insdc_update"] for r in found
              if isinstance(r.get("days_bold_to_insdc_update"), int)]
    if deltas:
        deltas.sort()
        after = sum(1 for d in deltas if d > 0)
        print()
        print(f"  INSDC updated after BOLD's upload: {after:,} of {len(deltas):,}"
              f"  {pct(after, len(deltas))}")
        print(f"  median gap {deltas[len(deltas) // 2]:,} days; "
              f"90th percentile {deltas[int(0.9 * (len(deltas) - 1))]:,} days")

    # ---- 4. are the sequences the same ------------------------------------
    withseq = [r for r in found if r.get("seq_relation")]
    if withseq:
        section("4. ARE THE SEQUENCES THE SAME?")
        print("  'bold_is_substring' is expected and benign: INSDC often holds a")
        print("  longer record containing the barcode. 'differ' is not benign.")
        print()
        sr = Counter(r["seq_relation"] for r in withseq)
        n = len(withseq)
        known = ("identical", "bold_is_substring", "insdc_is_substring",
                 "partial_overlap", "differ", "unknown")
        for k in known:
            if sr[k]:
                print(f"  {k:<20}{sr[k]:>8,}  {pct(sr[k], n)}")
        for k in sorted(set(sr) - set(known)):
            print(f"  {str(k):<20}{sr[k]:>8,}  {pct(sr[k], n)}   <-- unexpected")
        orient = Counter(r.get("orientation") for r in withseq
                         if r.get("orientation"))
        if orient:
            print()
            print("  matched in orientation:")
            for k, v in orient.most_common():
                print(f"    {k:<18}{v:>8,}  {pct(v, n)}")
            if not any(r.get("orientation") is not None for r in withseq):
                print("    (no orientation recorded: pre-fix output)")
        diff = [r for r in withseq if r["seq_relation"] == "differ"]
        if diff:
            print()
            print("  examples of differing sequence (accession, BOLD bp, INSDC bp):")
            for r in diff[:8]:
                print(f"    {r['accession']:<12} {r.get('bold_len')!s:>6} "
                      f"{r.get('insdc_len')!s:>6}   {str(r.get('bold_species'))[:34]}")

    # ---- 5. per class ------------------------------------------------------
    if args.by_class:
        section("5. BY TAXONOMIC CLASS")
        print("  The analysis is about taxon dependence, so the aggregate above")
        print("  is the least interesting table in this report.")
        print()
        per = defaultdict(lambda: Counter())
        for r in recs:
            c = per[r.get("class") or "?"]
            c["n"] += 1
            if r.get("insdc_found"):
                c["found"] += 1
                if r.get("organism_match") == "exact":
                    c["exact"] += 1
                elif r.get("organism_match") == "mismatch":
                    c["mismatch"] += 1
                if isinstance(r.get("version"), int) and r["version"] > 1:
                    c["revised"] += 1
        print(f"  {'class':<22}{'n':>6}{'resolves':>10}{'exact id':>10}"
              f"{'mismatch':>10}{'revised':>10}")
        rows = [(cls, c) for cls, c in per.items() if c["n"] >= args.min_n]
        for cls, c in sorted(rows, key=lambda x: -x[1]["n"]):
            f = c["found"]
            print(f"  {cls[:21]:<22}{c['n']:>6}"
                  f"{100 * c['found'] / c['n']:>9.1f}%"
                  f"{(100 * c['exact'] / f if f else 0):>9.1f}%"
                  f"{(100 * c['mismatch'] / f if f else 0):>9.1f}%"
                  f"{(100 * c['revised'] / f if f else 0):>9.1f}%")
        hidden = len(per) - len(rows)
        if hidden:
            print(f"  ({hidden} classes with fewer than {args.min_n} records omitted)")

    print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
