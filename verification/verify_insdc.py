#!/usr/bin/env python3
"""
verify_insdc.py — check BOLD's INSDC accessions against INSDC itself.

The census that preceded this inferred overlap from BOLD's own metadata. A
reviewer objected, correctly, that this measures what BOLD says about its
relationship with INSDC rather than the relationship. This script goes and
looks.

For every sampled accession it asks NCBI three questions:

  1. Does the record exist?        An accession BOLD publishes that resolves to
                                   nothing is a claimed overlap that is not one.
  2. Does it say the same thing?   INSDC's organism against BOLD's species. Two
                                   archives that disagree about what a specimen
                                   is are not corroborating each other.
  3. Is one of them older?         INSDC's version number and update date
                                   against BOLD's upload date, and the two
                                   sequences against each other. BOLD stores a
                                   versionless accession, so it cannot itself
                                   say which revision it copied.

    python3 verify_insdc.py sample.csv --out verified.jsonl

Resumable: accessions already in --out are skipped, so an interrupted run is
continued by repeating the same command.

    python3 verify_insdc.py --selftest     # parser checks, no network

Network etiquette: NCBI permits 3 requests/second anonymously and 10 with an
API key. The key is read from --api-key-file (default api_NCBI_Key.txt in the
parent directory) if present, and is never written to the output or the log.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
BATCH = 200
TOOL = "BOLDprovenance"


# --------------------------------------------------------------------------
# parsing — kept free of network calls so --selftest can exercise all of it
# --------------------------------------------------------------------------

def parse_esummary(payload: dict, requested: list[str]) -> dict[str, dict]:
    """Map each requested accession to its esummary record, or to absence.

    esummary keys its result by UID, not by accession, so the mapping back is
    via `caption` (the accession without version). Anything not matched was not
    resolvable: for our purposes that is the interesting outcome, not an error.
    """
    out: dict[str, dict] = {a: {"insdc_found": False} for a in requested}
    result = (payload or {}).get("result") or {}
    for uid in result.get("uids", []):
        rec = result.get(uid) or {}
        caption = (rec.get("caption") or "").upper()
        accver = (rec.get("accessionversion") or "")
        key = caption if caption in out else accver.split(".")[0].upper()
        if key not in out:
            continue
        version = 0
        if "." in accver:
            try:
                version = int(accver.rsplit(".", 1)[1])
            except ValueError:
                version = 0
        out[key] = {
            "insdc_found": True,
            "uid": uid,
            "accessionversion": accver,
            "version": version,
            "organism": rec.get("organism") or "",
            "taxid": rec.get("taxid"),
            "title": rec.get("title") or "",
            "slen": rec.get("slen"),
            "updatedate": rec.get("updatedate") or "",
            "createdate": rec.get("createdate") or "",
            "status": rec.get("status") or "",
            "replacedby": rec.get("replacedby") or "",
        }
    return out


def parse_fasta(text: str) -> dict[str, str]:
    """Accession (no version, upper) -> sequence, from concatenated FASTA."""
    seqs: dict[str, str] = {}
    key = None
    buf: list[str] = []
    for line in (text or "").splitlines():
        if line.startswith(">"):
            if key:
                seqs[key] = "".join(buf)
            header = line[1:].strip()
            token = header.split()[0] if header else ""
            # headers look like  MG717313.1 Genus species ...
            token = token.split("|")[-1] if "|" in token else token
            key = token.split(".")[0].upper()
            buf = []
        elif key:
            buf.append(line.strip())
    if key:
        seqs[key] = "".join(buf)
    return seqs


def compare_organism(bold_species: str, insdc_organism: str) -> str:
    b = (bold_species or "").strip()
    i = (insdc_organism or "").strip()
    if not b or not i:
        return "unknown"
    if b.lower() == i.lower():
        return "exact"
    bg = b.split()[0].lower() if b.split() else ""
    ig = i.split()[0].lower() if i.split() else ""
    if bg and bg == ig:
        return "genus_only"
    return "mismatch"


COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def compare_sequence(bold_seq: str, insdc_seq: str) -> dict:
    """Relate BOLD's stored sequence to the INSDC one.

    Orientation matters and is easy to get wrong. A barcode held in the
    opposite strand orientation is the same sequence, and calling it "differ"
    would inflate the disagreement rate with an artefact of strand convention.
    Every test is therefore run against the reverse complement as well, and the
    relation records which orientation matched.
    """
    b = re.sub(r"[^ACGTN]", "", (bold_seq or "").upper())
    i = re.sub(r"[^ACGTN]", "", (insdc_seq or "").upper())
    out = {"bold_len": len(b), "insdc_len": len(i), "len_delta": len(i) - len(b)}
    if not b or not i:
        return dict(out, seq_relation="unknown", orientation="")

    for orient, probe in (("forward", b), ("revcomp", revcomp(b))):
        if probe == i:
            return dict(out, seq_relation="identical", orientation=orient)
        if probe in i:
            return dict(out, seq_relation="bold_is_substring", orientation=orient)
        if i in probe:
            return dict(out, seq_relation="insdc_is_substring", orientation=orient)

    # Neither orientation contains the other. Distinguish a near match (a few
    # trimmed or edited bases) from two unrelated sequences, by asking whether
    # a long interior window of one occurs in the other.
    for orient, probe in (("forward", b), ("revcomp", revcomp(b))):
        window = min(120, len(probe) // 2)
        if window >= 40:
            mid = (len(probe) - window) // 2
            if probe[mid:mid + window] in i:
                return dict(out, seq_relation="partial_overlap",
                            orientation=orient)
    return dict(out, seq_relation="differ", orientation="")


def days_between(iso_a: str, iso_b: str):
    """Whole days from a to b. NCBI dates come as YYYY/MM/DD, BOLD as YYYY-MM-DD."""
    import datetime

    def parse(s):
        s = (s or "").strip().replace("/", "-")
        for fmt in ("%Y-%m-%d", "%Y-%m"):
            try:
                return datetime.datetime.strptime(s, fmt).date()
            except ValueError:
                continue
        return None

    a, b = parse(iso_a), parse(iso_b)
    if not a or not b:
        return None
    return (b - a).days


# --------------------------------------------------------------------------
# network
# --------------------------------------------------------------------------

class Entrez:
    def __init__(self, api_key: str | None, email: str | None, verbose=True):
        self.api_key = api_key
        self.email = email
        self.min_interval = 0.11 if api_key else 0.34
        self.last = 0.0
        self.verbose = verbose

    def _throttle(self):
        wait = self.min_interval - (time.time() - self.last)
        if wait > 0:
            time.sleep(wait)
        self.last = time.time()

    def post(self, endpoint: str, params: dict, tries=5) -> str:
        params = dict(params, tool=TOOL)
        if self.api_key:
            params["api_key"] = self.api_key
        if self.email:
            params["email"] = self.email
        data = urllib.parse.urlencode(params).encode()
        url = f"{EUTILS}/{endpoint}"
        delay = 2.0
        for attempt in range(1, tries + 1):
            self._throttle()
            try:
                req = urllib.request.Request(url, data=data,
                                             headers={"User-Agent": TOOL})
                with urllib.request.urlopen(req, timeout=120) as r:
                    return r.read().decode("utf-8", "replace")
            except urllib.error.HTTPError as e:
                if e.code in (429, 500, 502, 503, 504) and attempt < tries:
                    if self.verbose:
                        print(f"    HTTP {e.code}, retry in {delay:.0f}s",
                              file=sys.stderr)
                    time.sleep(delay)
                    delay *= 2
                    continue
                raise
            except (urllib.error.URLError, TimeoutError) as e:
                if attempt < tries:
                    if self.verbose:
                        print(f"    {e}, retry in {delay:.0f}s", file=sys.stderr)
                    time.sleep(delay)
                    delay *= 2
                    continue
                raise
        raise RuntimeError("unreachable")

    def esummary(self, accessions: list[str]) -> dict[str, dict]:
        txt = self.post("esummary.fcgi", {"db": "nuccore",
                                          "id": ",".join(accessions),
                                          "retmode": "json"})
        try:
            payload = json.loads(txt)
        except json.JSONDecodeError:
            payload = {}
        return parse_esummary(payload, accessions)

    def efetch_fasta(self, accessions: list[str]) -> dict[str, str]:
        txt = self.post("efetch.fcgi", {"db": "nuccore",
                                        "id": ",".join(accessions),
                                        "rettype": "fasta", "retmode": "text"})
        return parse_fasta(txt)


# --------------------------------------------------------------------------

def load_done(path: str) -> set[str]:
    done = set()
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                try:
                    done.add(json.loads(line)["accession"])
                except Exception:
                    continue
    return done


def selftest() -> int:
    ok = True

    def check(name, got, want):
        nonlocal ok
        if got != want:
            ok = False
            print(f"  FAIL {name}\n    got  {got}\n    want {want}")
        else:
            print(f"  ok   {name}")

    payload = {"result": {"uids": ["1234"], "1234": {
        "caption": "MG717313", "accessionversion": "MG717313.2",
        "organism": "Apis mellifera", "taxid": 7460, "slen": 658,
        "updatedate": "2019/04/01", "createdate": "2018/01/05",
        "title": "Apis mellifera COI"}}}
    got = parse_esummary(payload, ["MG717313", "ZZ999999"])
    check("esummary found", got["MG717313"]["organism"], "Apis mellifera")
    check("esummary version", got["MG717313"]["version"], 2)
    check("esummary absent", got["ZZ999999"]["insdc_found"], False)

    fa = ">MG717313.2 Apis mellifera COI\nACGTACGT\nACGT\n>AB000001.1 x\nTTTT\n"
    seqs = parse_fasta(fa)
    check("fasta 1", seqs.get("MG717313"), "ACGTACGTACGT")
    check("fasta 2", seqs.get("AB000001"), "TTTT")

    check("organism exact", compare_organism("Apis mellifera", "Apis mellifera"), "exact")
    check("organism genus", compare_organism("Apis mellifera", "Apis cerana"), "genus_only")
    check("organism mismatch", compare_organism("Apis mellifera", "Bombus terrestris"), "mismatch")
    check("organism unknown", compare_organism("", "Apis mellifera"), "unknown")

    check("seq identical", compare_sequence("ACGT", "ACGT")["seq_relation"], "identical")
    check("seq substring", compare_sequence("ACGT", "TTACGTTT")["seq_relation"], "bold_is_substring")
    check("seq differ", compare_sequence("ACGT", "TTTT")["seq_relation"], "differ")
    check("seq delta", compare_sequence("ACGT", "TTACGTTT")["len_delta"], 4)
    check("revcomp of ACGTTG", revcomp("ACGTTG"), "CAACGT")
    check("seq revcomp identical",
          compare_sequence("ACGTTG", "CAACGT")["seq_relation"], "identical")
    check("seq revcomp orientation",
          compare_sequence("ACGTTG", "CAACGT")["orientation"], "revcomp")
    check("seq revcomp substring",
          compare_sequence("ACGTTG", "TTTCAACGTAAA")["seq_relation"],
          "bold_is_substring")
    _long = "".join("ACGT"[(i * 7 + 3) % 4] for i in range(300))
    check("seq partial overlap",
          compare_sequence("GGGGGGGGGG" + _long,
                           _long[:260] + "TTTTTTTTTT")["seq_relation"],
          "partial_overlap")
    check("seq unrelated",
          compare_sequence("A" * 200, "C" * 200)["seq_relation"], "differ")

    check("days", days_between("2018-01-05", "2019/04/01"), 451)
    check("days bad", days_between("", "2019/04/01"), None)

    print("\nSELFTEST", "PASSED" if ok else "FAILED")
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sample", nargs="?", help="CSV from sample_accessions.py")
    ap.add_argument("--out", default="verified.jsonl")
    ap.add_argument("--limit", type=int, default=0,
                    help="stop after N accessions (smoke test)")
    ap.add_argument("--batch", type=int, default=BATCH)
    ap.add_argument("--no-sequences", action="store_true",
                    help="skip efetch; existence and metadata only (much faster)")
    ap.add_argument("--api-key-file", default="../api_NCBI_Key.txt")
    ap.add_argument("--email", default=None,
                    help="contact address NCBI asks callers to supply")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    if args.selftest:
        return selftest()
    if not args.sample:
        ap.error("the sample CSV is required (or use --selftest)")

    api_key = None
    if args.api_key_file and os.path.exists(args.api_key_file):
        raw = open(args.api_key_file, encoding="utf-8").read()
        m = re.search(r"[0-9a-f]{20,}", raw)
        if m:
            api_key = m.group(0)
    print(f"API key: {'loaded' if api_key else 'not found, using 3 req/s'}",
          file=sys.stderr)

    with open(args.sample, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh) if r.get("accession")]
    done = load_done(args.out)
    todo = [r for r in rows if r["accession"] not in done]
    if args.limit:
        todo = todo[:args.limit]
    print(f"{len(rows):,} sampled, {len(done):,} already done, "
          f"{len(todo):,} to query", file=sys.stderr)
    if not todo:
        return 0

    ez = Entrez(api_key, args.email)
    t0 = time.time()
    written = 0
    with open(args.out, "a", encoding="utf-8") as out:
        for start in range(0, len(todo), args.batch):
            chunk = todo[start:start + args.batch]
            accs = [r["accession"] for r in chunk]
            summ = ez.esummary(accs)
            seqs = {}
            if not args.no_sequences:
                present = [a for a in accs if summ.get(a, {}).get("insdc_found")]
                if present:
                    seqs = ez.efetch_fasta(present)

            for r in chunk:
                a = r["accession"]
                s = summ.get(a, {"insdc_found": False})
                rec = {
                    "accession": a,
                    "processid": r.get("processid"),
                    "class": r.get("class"),
                    "state": r.get("state"),
                    "acs_category": r.get("acs_category"),
                    "sample": r.get("sample"),
                    "bold_species": r.get("species"),
                    "bold_marker": r.get("marker_code"),
                    "bold_upload_date": r.get("sequence_upload_date"),
                    "bold_basecount": r.get("nuc_basecount"),
                }
                rec.update(s)
                if s.get("insdc_found"):
                    rec["organism_match"] = compare_organism(
                        r.get("species"), s.get("organism"))
                    rec["days_bold_to_insdc_update"] = days_between(
                        r.get("sequence_upload_date"), s.get("updatedate"))
                    if a in seqs:
                        rec.update(compare_sequence(r.get("nuc"), seqs[a]))
                out.write(json.dumps(rec, ensure_ascii=False) + "\n")
                written += 1
            out.flush()

            pct = 100 * (start + len(chunk)) / len(todo)
            rate = (start + len(chunk)) / max(time.time() - t0, 1e-9)
            print(f"  {start + len(chunk):>7,}/{len(todo):,}  {pct:5.1f}%  "
                  f"{rate:6.1f} acc/s", file=sys.stderr)

    print(f"\nwrote {written:,} records to {args.out} "
          f"in {time.time() - t0:.0f}s", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
