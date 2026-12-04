#!/usr/bin/env python3
"""
recheck_sequences.py — re-evaluate the sequence comparison after the
orientation fix.

The first run classified sequences with a comparator that did not test the
reverse complement. A barcode held in the opposite strand orientation is the
same sequence, so that comparator reported some of them as "differ" when they
are not. Identical and substring verdicts are unaffected -- the fixed
comparator tests the forward orientation first and reaches the same answer --
so only the records it called "differ" need looking at again.

    python3 recheck_sequences.py verified.jsonl sample.csv --out verified2.jsonl

Re-fetches only that subset, reclassifies it with the corrected comparator, and
writes a complete file with everything else carried over unchanged. It also
keeps the first 80 bases of each side for any record that still differs, so the
remainder can be examined without going back to the network a third time.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time

from verify_insdc import Entrez, compare_sequence, revcomp  # noqa: F401


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("verified")
    ap.add_argument("sample")
    ap.add_argument("--out", default="verified2.jsonl")
    ap.add_argument("--batch", type=int, default=200)
    ap.add_argument("--api-key-file", default="../api_NCBI_Key.txt")
    ap.add_argument("--email", default=None)
    args = ap.parse_args()

    import os
    import re
    api_key = None
    if os.path.exists(args.api_key_file):
        m = re.search(r"[0-9a-f]{20,}", open(args.api_key_file, encoding="utf-8").read())
        if m:
            api_key = m.group(0)
    print(f"API key: {'loaded' if api_key else 'not found'}", file=sys.stderr)

    with open(args.sample, newline="", encoding="utf-8") as fh:
        bold_seq = {r["accession"]: r.get("nuc", "")
                    for r in csv.DictReader(fh) if r.get("accession")}

    recs = [json.loads(l) for l in open(args.verified, encoding="utf-8") if l.strip()]
    todo = [r for r in recs if r.get("seq_relation") == "differ"]
    print(f"{len(recs):,} records, {len(todo):,} to re-check", file=sys.stderr)
    if not todo:
        return 0

    ez = Entrez(api_key, args.email)
    fixed: dict[str, dict] = {}
    t0 = time.time()
    for start in range(0, len(todo), args.batch):
        chunk = todo[start:start + args.batch]
        accs = [r["accession"] for r in chunk]
        seqs = ez.efetch_fasta(accs)
        for r in chunk:
            a = r["accession"]
            insdc = seqs.get(a, "")
            res = compare_sequence(bold_seq.get(a, ""), insdc)
            if res["seq_relation"] == "differ":
                res["bold_head"] = (bold_seq.get(a, "") or "")[:80].upper()
                res["insdc_head"] = (insdc or "")[:80].upper()
            fixed[a] = res
        print(f"  {start + len(chunk):>6,}/{len(todo):,}", file=sys.stderr)

    changed = 0
    with open(args.out, "w", encoding="utf-8") as out:
        for r in recs:
            a = r.get("accession")
            if a in fixed:
                if fixed[a]["seq_relation"] != r.get("seq_relation"):
                    changed += 1
                r.update(fixed[a])
            out.write(json.dumps(r, ensure_ascii=False) + "\n")

    print(f"\nreclassified {changed:,} of {len(todo):,} in {time.time() - t0:.0f}s",
          file=sys.stderr)
    print(f"wrote {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
