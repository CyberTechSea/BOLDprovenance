#!/usr/bin/env python3
"""Fetch NCBI's taxonomic lineage for the taxids seen in the verified sample.

Matching an INSDC label against BOLD's ladder alone is not a lowest common
ancestor: where the label does not appear in BOLD's lineage the record is
merely unplaceable, when in fact the two names may share a family, an order or
a class. Both lineages are needed to compute the ancestor, and the INSDC side
is already identified by the taxid that esummary returned for every verified
accession. This fetches that lineage once per distinct taxid and caches it.

    python3 ncbi_lineage.py verified.jsonl -o ncbi_lineage.csv

Re-running skips taxids already in the output file, so an interrupted run
resumes where it stopped. The NCBI API key, if present in api_NCBI_Key.txt
beside the data, raises the rate limit from 3 to 10 requests a second; it is
read from the file and never written to the output or printed.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

RANKS = ("superkingdom", "kingdom", "phylum", "class", "order", "family",
         "subfamily", "tribe", "genus", "species")
OUT = ("taxid", "aka", "scientific_name", "rank") + RANKS
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def extract_key(raw: str) -> str:
    """The key out of whatever else the file holds.

    The file is a note to oneself as much as a credential: it can carry a
    comment line, an e-mail address or a shell assignment beside the key.
    Sending the whole file as api_key earns an HTTP 400 from NCBI, so the key
    is picked out the same way verify_insdc.py picks it out -- the first long
    run of hexadecimal characters.
    """
    m = re.search(r"[0-9a-f]{20,}", raw)
    return m.group(0) if m else ""


def read_key(path: str | None) -> str:
    for p in (path, "api_NCBI_Key.txt", "../api_NCBI_Key.txt",
              "../../api_NCBI_Key.txt"):
        if p and os.path.exists(p):
            with open(p, encoding="utf-8") as fh:
                k = extract_key(fh.read())
            if k:
                return k
    return ""


def parse(xml_text: str) -> list[dict]:
    """One row per Taxon element, with its ranked ancestors flattened."""
    out = []
    root = ET.fromstring(xml_text)
    for tx in root.findall("Taxon"):
        row = {r: "" for r in RANKS}
        row["taxid"] = (tx.findtext("TaxId") or "").strip()
        row["scientific_name"] = (tx.findtext("ScientificName") or "").strip()
        row["rank"] = (tx.findtext("Rank") or "").strip()
        # A taxid that NCBI has merged into another is answered with the
        # surviving record, which carries the surviving TaxId. Asking for the
        # old identifier and looking the answer up by it then finds nothing,
        # and the record falls back to a weaker rule without saying so. The
        # merged identifiers are listed in AkaTaxIds, so they are kept and the
        # lookup is built on them too.
        aka = [(a.text or "").strip() for a in tx.findall("./AkaTaxIds/TaxId")]
        row["aka"] = " ".join(a for a in aka if a)
        for anc in tx.findall("./LineageEx/Taxon"):
            r = (anc.findtext("Rank") or "").strip()
            if r in row:
                row[r] = (anc.findtext("ScientificName") or "").strip()
        # The taxon itself sits at its own rank, which LineageEx omits.
        if row["rank"] in row:
            row[row["rank"]] = row["scientific_name"]
        out.append(row)
    return out


def fetch(ids: list[str], key: str, tries: int = 4) -> list[dict]:
    data = urllib.parse.urlencode(
        {"db": "taxonomy", "id": ",".join(ids), "retmode": "xml",
         **({"api_key": key} if key else {})}).encode()
    last = None
    for attempt in range(tries):
        try:
            req = urllib.request.Request(EUTILS, data=data)
            with urllib.request.urlopen(req, timeout=90) as r:
                return parse(r.read().decode("utf-8", "replace"))
        except urllib.error.HTTPError as exc:
            body = ""
            try:
                body = exc.read().decode("utf-8", "replace")[:300]
            except Exception:                          # noqa: BLE001
                pass
            # 400 means the request itself is wrong -- a malformed key, a bad
            # identifier -- and repeating it changes nothing.
            if exc.code == 400:
                raise RuntimeError(
                    f"NCBI rejected the request (HTTP 400). It says: "
                    f"{body.strip() or 'nothing'}") from None
            last = exc
            time.sleep(2 ** attempt)
        except Exception as exc:                       # noqa: BLE001
            last = exc
            time.sleep(2 ** attempt)
    raise RuntimeError(f"taxonomy fetch failed after {tries} tries: {last}")


def taxids_from(path: str) -> list[str]:
    seen = []
    known = set()
    if path.endswith(".jsonl"):
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                if not line.strip():
                    continue
                t = str(json.loads(line).get("taxid") or "").strip()
                if t and t not in known:
                    known.add(t); seen.append(t)
    else:
        with open(path, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                t = str(r.get("taxid") or "").strip()
                if t and t not in known:
                    known.add(t); seen.append(t)
    return seen


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("source", help="verified.jsonl or lineage.csv")
    ap.add_argument("-o", "--out", default="ncbi_lineage.csv")
    ap.add_argument("--batch", type=int, default=200)
    ap.add_argument("--key-file")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    if args.selftest:
        return selftest()

    key = read_key(args.key_file)
    pause = 0.11 if key else 0.34
    done = set()
    if os.path.exists(args.out):
        with open(args.out, newline="", encoding="utf-8") as fh:
            done = {r["taxid"] for r in csv.DictReader(fh)}
    todo = [t for t in taxids_from(args.source) if t not in done]
    print(f"{len(done):,} taxids already cached, {len(todo):,} to fetch"
          f"{' (with API key)' if key else ''}", file=sys.stderr)

    # An output written before the aka column existed is rewritten with the
    # full header, so that appending to it stays aligned.
    if os.path.exists(args.out):
        with open(args.out, newline="", encoding="utf-8") as fh:
            rd = csv.DictReader(fh)
            if rd.fieldnames and list(rd.fieldnames) != list(OUT):
                old_rows = list(rd)
                with open(args.out, "w", newline="", encoding="utf-8") as out:
                    w = csv.DictWriter(out, fieldnames=OUT)
                    w.writeheader()
                    for r in old_rows:
                        w.writerow({k: r.get(k, "") for k in OUT})
                print(f"rewrote {args.out} with the aka column", file=sys.stderr)

    new = not os.path.exists(args.out)
    with open(args.out, "a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=OUT)
        if new:
            w.writeheader()
        for i in range(0, len(todo), args.batch):
            chunk = todo[i:i + args.batch]
            for row in fetch(chunk, key):
                w.writerow({k: row.get(k, "") for k in OUT})
            fh.flush()
            print(f"  {min(i + args.batch, len(todo)):,}/{len(todo):,}",
                  file=sys.stderr)
            time.sleep(pause)
    # Some identifiers never appear under their own number: NCBI has merged
    # them, answers with the surviving record, and does not say in the reply
    # which request it was answering. Batched, that mapping is lost -- the
    # surviving record arrives once for several requests. Asked one at a time
    # it is unambiguous, so the stragglers are resolved singly and filed under
    # the identifier that was asked for, with the surviving number in aka.
    with open(args.out, newline="", encoding="utf-8") as fh:
        have = {str(r["taxid"]).strip() for r in csv.DictReader(fh)}
    stragglers = [t for t in taxids_from(args.source) if t not in have]
    if stragglers:
        print(f"{len(stragglers):,} identifiers answered under another number; "
              f"resolving them singly", file=sys.stderr)
        with open(args.out, "a", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=OUT)
            for t in stragglers:
                rows = fetch([t], key)
                time.sleep(pause)
                if not rows:
                    print(f"  {t}: no record at all", file=sys.stderr)
                    continue
                row = dict(rows[0])
                survivor = row["taxid"]
                if survivor != t:
                    # Filed under the identifier that was asked for; aka holds
                    # the other numbers for the same taxon, its own excluded.
                    others = [survivor] + str(row.get("aka") or "").split()
                    row["aka"] = " ".join(dict.fromkeys(
                        x for x in others if x and x != t))
                    row["taxid"] = t
                w.writerow({k: row.get(k, "") for k in OUT})

    # Re-asking for a merged identifier returns the surviving record a second
    # time, so the file is reduced to one row per taxid before it is left.
    with open(args.out, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    seen, uniq = set(), []
    for r in rows:
        t = str(r.get("taxid") or "").strip()
        if t in seen:
            continue
        seen.add(t); uniq.append(r)
    if len(uniq) != len(rows):
        with open(args.out, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=OUT)
            w.writeheader()
            for r in uniq:
                w.writerow({k: r.get(k, "") for k in OUT})
        print(f"dropped {len(rows) - len(uniq):,} duplicate rows",
              file=sys.stderr)
    print(f"wrote {args.out}: {len(uniq):,} lineages", file=sys.stderr)
    return 0


def selftest() -> int:
    xml = """<TaxaSet><Taxon>
      <TaxId>7227</TaxId><ScientificName>Drosophila melanogaster</ScientificName>
      <Rank>species</Rank>
      <LineageEx>
        <Taxon><TaxId>33208</TaxId><ScientificName>Metazoa</ScientificName><Rank>kingdom</Rank></Taxon>
        <Taxon><TaxId>6656</TaxId><ScientificName>Arthropoda</ScientificName><Rank>phylum</Rank></Taxon>
        <Taxon><TaxId>50557</TaxId><ScientificName>Insecta</ScientificName><Rank>class</Rank></Taxon>
        <Taxon><TaxId>7147</TaxId><ScientificName>Diptera</ScientificName><Rank>order</Rank></Taxon>
        <Taxon><TaxId>7214</TaxId><ScientificName>Drosophilidae</ScientificName><Rank>family</Rank></Taxon>
        <Taxon><TaxId>7215</TaxId><ScientificName>Drosophila</ScientificName><Rank>genus</Rank></Taxon>
        <Taxon><TaxId>99999</TaxId><ScientificName>NoRank</ScientificName><Rank>no rank</Rank></Taxon>
      </LineageEx></Taxon></TaxaSet>"""
    rows = parse(xml)
    ok = True
    def check(label, got, want):
        nonlocal ok
        good = got == want
        ok &= good
        print(f"  {'ok  ' if good else 'FAIL'} {label}"
              + ("" if good else f"  got {got!r}, want {want!r}"))
    check("one taxon", len(rows), 1)
    r = rows[0]
    check("class", r["class"], "Insecta")
    check("family", r["family"], "Drosophilidae")
    check("genus", r["genus"], "Drosophila")
    check("the taxon fills its own rank", r["species"], "Drosophila melanogaster")
    check("unranked ancestors dropped", r.get("no rank"), None)
    check("empty rank stays empty", r["tribe"], "")
    merged = """<TaxaSet><Taxon><TaxId>111</TaxId>
      <ScientificName>Current name</ScientificName><Rank>species</Rank>
      <AkaTaxIds><TaxId>222</TaxId><TaxId>333</TaxId></AkaTaxIds>
      <LineageEx><Taxon><TaxId>9</TaxId><ScientificName>Fam</ScientificName>
      <Rank>family</Rank></Taxon></LineageEx></Taxon></TaxaSet>"""
    check("merged identifiers are kept", parse(merged)[0]["aka"], "222 333")
    # The key file is not always just the key.
    key = "a1b2c3d4e5f6a7b8c9d0e1f2a3b4c5d6e7f8"
    check("key taken out of a file with a comment",
          extract_key("# chiave NCBI\n" + key + "\n\nmail eutils_api_key="
                      + key + "\n"), key)
    check("no key is no key", extract_key("nessuna chiave qui\n"), "")
    print("\nSELFTEST " + ("PASSED" if ok else "FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
