#!/usr/bin/env python3
"""Extract BOLD's own taxonomic lineage for the sampled accessions.

The verification compares an INSDC organism string against BOLD's
identification. Doing that honestly needs BOLD's whole ladder, not the three
or four ranks a first pass happened to carry: the public data package records
phylum, class, order, family, subfamily, tribe, genus, species and
subspecies, plus identification_rank and the NCBI taxid. An INSDC label at
subfamily or tribe has something to match against only if those columns are
present, so this script reads them from the data package for every sampled
record and writes the table the simulation joins on.

    python3 build_lineage.py sample.csv BOLD_Public.parquet -o lineage.csv

Reads the parquet one row group at a time and keeps only the sampled process
identifiers, so memory stays flat whatever the size of the package.
"""

from __future__ import annotations

import argparse
import csv
import sys

LADDER = ("phylum", "class", "order", "family", "subfamily", "tribe",
          "genus", "species", "subspecies")
EXTRA = ("processid", "specimenid", "record_id", "marker_code",
         "identification_rank", "taxid")
OUT = ("accession", "state", "acs_category", "processid", "specimenid",
       "marker_code", "identification_rank", "taxid") + LADDER


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sample", help="sample.csv from sample_accessions.py")
    ap.add_argument("parquet", help="BOLD public data package, parquet")
    ap.add_argument("-o", "--out", default="lineage.csv")
    args = ap.parse_args()

    import pyarrow.parquet as pq

    with open(args.sample, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    # One sampled record can appear under two markers; the taxonomy is a
    # property of the record, so key on processid and marker together.
    wanted = {(r["processid"], r.get("marker_code") or "") for r in rows}
    by_pid = {r["processid"] for r in rows}
    print(f"{len(rows):,} sampled rows, {len(by_pid):,} process identifiers",
          file=sys.stderr)

    cols = list(LADDER) + list(EXTRA)
    found: dict[tuple, dict] = {}
    pf = pq.ParquetFile(args.parquet)
    for i in range(pf.num_row_groups):
        tbl = pf.read_row_group(i, columns=cols)
        d = tbl.to_pydict()
        for j, pid in enumerate(d["processid"]):
            if pid not in by_pid:
                continue
            key = (pid, d["marker_code"][j] or "")
            if key in wanted and key not in found:
                found[key] = {c: d[c][j] for c in cols}
        if (i + 1) % 20 == 0:
            print(f"  row group {i + 1}/{pf.num_row_groups}, "
                  f"{len(found):,} matched", file=sys.stderr)

    missing = 0
    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=OUT)
        w.writeheader()
        for r in rows:
            key = (r["processid"], r.get("marker_code") or "")
            src = found.get(key) or found.get((r["processid"], "")) or {}
            if not src:
                missing += 1
            out = {"accession": r["accession"], "state": r["state"],
                   "acs_category": r["acs_category"]}
            for c in OUT[3:]:
                v = src.get(c)
                out[c] = "" if v is None else str(v).strip()
            w.writerow(out)
    print(f"wrote {args.out}; {missing:,} sampled rows had no match in the "
          f"data package", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
