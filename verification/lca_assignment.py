#!/usr/bin/env python3
"""
lca_assignment.py — what a pooled BOLD + INSDC reference library returns.

Metabarcoding pipelines resolve a query by the lowest common ancestor of its
reference hits (Huson et al. 2007, Genome Research 17, 377-386). Where a pooled
library holds one specimen twice under two labels, both entries are hits for the
same query, and the assignment falls to the lowest rank at which the two labels
agree. This measures how often that costs a rank, and how much.

    python3 lca_assignment.py verified2.jsonl lineage.csv frame_counts.json \
        --out-class lca_by_class.csv

Inputs
  verified2.jsonl    output of verify_insdc.py, after recheck_sequences.py
  lineage.csv        accession, state, acs_category, class, order, family,
                     genus, species, marker_code -- from the sample
  frame_counts.json  stratum sizes in the full data package, "class|state|cat"

Eligibility is deliberately narrow. The mechanism needs both entries to be
retrieved by one query, which happens only if they carry the same sequence, so
records whose sequences differ are excluded; and the loss is only defined where
BOLD identifies the specimen to species. Where INSDC's terminal taxon cannot be
placed in BOLD's lineage, no lowest common ancestor can be established: those
are reported separately as unplaced, not counted as degradations.

    python3 lca_assignment.py --selftest     # parser checks, no data needed
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from collections import Counter, defaultdict

# Sequence relations under which one query retrieves both entries. 'differ' and
# 'unknown' are excluded: there the mechanism does not apply.
SEQ_MATCH = {"identical", "bold_is_substring", "insdc_is_substring",
             "partial_overlap"}

PROVISIONAL = re.compile(
    r"\b(sp\.|spp\.|cf\.|aff\.|BOLD:|uncultured|unidentified|environmental sample)",
    re.I)

# BOLD's own ladder, coarse to fine. The public data package carries every one
# of these columns, so an INSDC label at any of them can be checked against
# BOLD's identification rather than guessed at from the shape of the word.
LADDER = ("phylum", "class", "order", "family", "subfamily", "tribe",
          "genus", "species")

# What the pooled assignment can come back as, finest first. Every eligible
# record falls in exactly one of these, so the shares sum to 100%.
BINS = ("species", "genus", "tribe", "subfamily", "family", "order", "class",
        "phylum", "unplaced")

# Suffixes are the fallback for a name BOLD's ladder does not contain, not the
# first resort. '-ida' and '-ae' are deliberately absent: they also end
# ordinary genus names (Candida), and taking them as higher ranks
# misclassified several hundred genus-level labels in testing.
SUFFIX_RANK = [("oidea", "above_class"), ("aceae", "family"), ("idae", "family"),
               ("inae", "subfamily"), ("ini", "tribe"), ("ales", "order")]


def terminal_name(organism: str | None) -> tuple[str, bool]:
    """The taxon an INSDC organism string resolves to, and whether it is
    provisional ('Anthomyiinae sp. BIOUG02139-G05' -> 'Anthomyiinae', True)."""
    s = (organism or "").strip()
    if not s:
        return "", True
    m = PROVISIONAL.search(s)
    if not m:
        return s, False
    return s[:m.start()].strip(), True


def lineage_of(row: dict) -> dict[str, str]:
    """BOLD's identification as a rank -> name map, empty ranks dropped.

    A species field holding a placeholder ('Brevicornu sp. BOLD-2016') is not
    a species name: it is dropped from the ladder, and its leading word, which
    is the genus, is kept instead.
    """
    out = {}
    for r in LADDER:
        v = (row.get(r) or "").strip()
        if v:
            out[r] = v
    sub = (row.get("subspecies") or "").strip()
    if sub and "species" not in out:
        out["species"] = sub
    sp = out.get("species", "")
    if sp and PROVISIONAL.search(sp):
        del out["species"]
        if "genus" not in out:
            out["genus"] = sp.split()[0]
    if "genus" not in out and out.get("species"):
        out["genus"] = out["species"].split()[0]
    return out


def rank_of(name: str, row: dict) -> str:
    """Rank of a taxon name, against BOLD's own ladder first.

    The ladder is searched from the finest rank upward, so a name that BOLD
    records at two ranks resolves to the finer one. Only where BOLD's
    identification does not contain the name at all does the suffix fallback
    apply, and the last resort for a single capitalised word is genus, which
    is what the binomial system makes it.
    """
    if not name:
        return "none"
    n = name.strip().lower()
    lin = lineage_of(row)
    for r in reversed(LADDER):
        v = lin.get(r, "").lower()
        if v and n == v:
            return r
    if " " in n:
        return "species"
    for suf, rank in SUFFIX_RANK:
        if n.endswith(suf):
            return rank
    return "genus"


def bold_genus(row: dict) -> str:
    return lineage_of(row).get("genus", "")


def bold_rank(row: dict) -> str:
    """How far BOLD identified the record.

    The data package states this in identification_rank, so it is read rather
    than inferred. A subspecies identification is finer than species and
    counts as species here. Where the field is absent -- an older extract --
    the rank falls back to the finest populated column.
    """
    ir = (row.get("identification_rank") or "").strip().lower()
    if ir:
        if ir in ("species", "subspecies"):
            sp = (row.get("species") or "").strip()
            return "species" if sp and not PROVISIONAL.search(sp) else "none"
        return ir
    lin = lineage_of(row)
    for r in reversed(LADDER):
        if lin.get(r):
            return r
    return "none"


def ncbi_ladder(nrow: dict | None) -> dict[str, str]:
    """NCBI's lineage for one taxid, restricted to the ranks BOLD also uses."""
    if not nrow:
        return {}
    return {r: (nrow.get(r) or "").strip() for r in LADDER
            if (nrow.get(r) or "").strip()}


def same_species(a: str, b: str) -> bool:
    """Whether two species names denote the same species.

    The two archives write the rank differently. BOLD sometimes carries a
    trinomial in its species field ('Acer cappadocicum subsp. cappadocicum')
    where NCBI normalises the species rank to the binomial and keeps the
    infraspecific name below it. Compared literally those two disagree, and a
    record on which the archives in fact agree exactly would be counted as a
    degradation. The comparison is therefore made on the binomial.
    """
    def binomial(x: str) -> str:
        parts = x.strip().lower().replace("_", " ").split()
        return " ".join(parts[:2])
    return bool(a) and bool(b) and binomial(a) == binomial(b)


def lca_from_lineages(row: dict, nrow: dict | None) -> tuple[str, str]:
    """The true lowest common ancestor of BOLD's and NCBI's lineages.

    Walked from the finest rank upward: the first rank at which both archives
    name the same taxon is the deepest assignment a query matching both
    entries can return. Returns ("", "") when the two lineages share no rank,
    which is the only honest reading of a record that cannot be placed.
    """
    b = lineage_of(row)
    n = ncbi_ladder(nrow)
    if not n:
        return "", ""
    for r in reversed(LADDER):
        bv, nv = b.get(r, ""), n.get(r, "")
        if not bv or not nv:
            continue
        same = same_species(bv, nv) if r == "species" else bv.lower() == nv.lower()
        if same:
            return ("no_loss" if r == "species" else "loss"), r
    return "", ""


def lca_outcome(organism: str | None, row: dict,
                nrow: dict | None = None) -> tuple[str, str]:
    """(kind, rank) where kind is no_loss, loss or cannot_place.

    With NCBI's lineage for the INSDC taxid in hand the ancestor is computed
    from the two lineages, which is what the rule actually says. Without it --
    an older run, or a taxid NCBI no longer serves -- the organism string is
    matched against BOLD's ladder instead, which can place a label only where
    BOLD already carries that exact name.
    """
    if nrow is not None:
        kind, rank = lca_from_lineages(row, nrow)
        if kind:
            return kind, rank
        return "cannot_place", ""
    name, prov = terminal_name(organism)
    irank = rank_of(name, row)
    bsp = (row.get("species") or "").strip()
    bgen = bold_genus(row)

    if irank == "species" and not prov:
        if name.strip().lower() == bsp.lower():
            return "no_loss", "species"
        if name.split()[0].lower() == bgen.lower():
            return "loss", "genus"
        return "cannot_place", ""
    if irank in LADDER and irank != "species":
        v = lineage_of(row).get(irank, "").lower()
        if v and name.strip().lower() == v:
            return "loss", irank
        return "cannot_place", ""
    return "cannot_place", ""


class Weighted:
    """Design-based ratio estimation over strata of known size."""

    def __init__(self, frame: dict[tuple, int]):
        self.frame = frame
        self.n = Counter()                       # sampled per stratum
        self.den = defaultdict(Counter)
        self.num = defaultdict(Counter)

    def seen(self, key):
        self.n[key] += 1

    def add(self, key, metric, hit):
        self.den[key][metric] += 1
        if hit:
            self.num[key][metric] += 1

    def estimate(self, metric) -> tuple[float, float, int, int]:
        tot_d = tot_n = var = 0.0
        k_raw = n_raw = 0
        for key, N in self.frame.items():
            d = self.den[key][metric]
            if not d or not self.n[key]:
                continue
            k = self.num[key][metric]
            k_raw += int(k); n_raw += int(d)
            p = k / d
            n_sub = N * (d / self.n[key])
            tot_d += n_sub
            tot_n += n_sub * p
            if d > 1:
                var += (n_sub ** 2) * p * (1 - p) / (d - 1)
        if not tot_d:
            return (0.0, 0.0, 0, 0)
        return (100 * tot_n / tot_d, 100 * math.sqrt(var) / tot_d, k_raw, n_raw)


def ci_logit(p: float, se: float, n: int) -> tuple[float, float]:
    """A 95% interval for a proportion that cannot leave [0, 100].

    p and se are percentages. A symmetric p +/- 1.96 se interval is fine near
    the middle of the range and wrong near its ends: for a class at 1.4% it
    puts the lower limit below zero. The interval is therefore built on the
    logit scale and transformed back. With no events, or with every record an
    event, the logit is undefined and the rule of three is used instead on the
    raw count, which is the conservative choice.
    """
    import math
    if n <= 0:
        return (0.0, 0.0)
    q = p / 100.0
    s = se / 100.0
    if q <= 0:
        return (0.0, 100.0 * min(1.0, 3.0 / n))
    if q >= 1:
        return (100.0 * max(0.0, 1.0 - 3.0 / n), 100.0)
    g = math.log(q / (1 - q))
    half = 1.96 * s / (q * (1 - q))
    lo, hi = g - half, g + half
    return (100.0 / (1 + math.exp(-lo)), 100.0 / (1 + math.exp(-hi)))


def line(label, est):
    p, se, k, n = est
    print(f"  {label:<24}{p:7.2f}%  +/-{1.96 * se:5.2f}   "
          f"[{max(0, p - 1.96 * se):6.2f} - {min(100, p + 1.96 * se):6.2f}]"
          f"   (raw {k:,}/{n:,})")


def selftest() -> int:
    ok = True

    def check(name, got, want):
        nonlocal ok
        if got != want:
            ok = False
            print(f"  FAIL {name}\n    got  {got}\n    want {want}")
        else:
            print(f"  ok   {name}")

    ins = {"class": "Insecta", "order": "Lepidoptera", "family": "Tortricidae",
           "genus": "", "species": "Clepsis virescana"}
    check("bold rank species", bold_rank(ins), "species")
    check("bold genus from species", bold_genus(ins), "Clepsis")
    check("order placeholder -> loss to order",
          lca_outcome("Lepidoptera sp. BOLD:AAH5137", ins), ("loss", "order"))
    check("same name -> no loss",
          lca_outcome("Clepsis virescana", ins), ("no_loss", "species"))
    check("same genus -> loss to genus",
          lca_outcome("Clepsis consimilana", ins), ("loss", "genus"))
    check("foreign genus -> cannot place",
          lca_outcome("Chanodichthys dabryi", ins), ("cannot_place", ""))
    check("family placeholder -> loss to family",
          lca_outcome("Tortricidae sp. X", ins), ("loss", "family"))

    # The case the name-only route cannot settle: the two archives disagree
    # about the subfamily, but share the family, so the ancestor is the family.
    bold_adia = {"phylum": "Arthropoda", "class": "Insecta", "order": "Diptera",
                 "family": "Anthomyiidae", "subfamily": "Acridomyiinae",
                 "genus": "Adia", "species": "Adia cinerella",
                 "identification_rank": "species"}
    ncbi_anth = {"phylum": "Arthropoda", "class": "Insecta", "order": "Diptera",
                 "family": "Anthomyiidae", "subfamily": "Anthomyiinae"}
    check("lineage LCA finds the shared family",
          lca_from_lineages(bold_adia, ncbi_anth), ("loss", "family"))
    check("name route alone cannot place it",
          lca_outcome("Anthomyiinae sp. BIOUG02139-G05", bold_adia),
          ("cannot_place", ""))
    check("lineage route places it",
          lca_outcome("Anthomyiinae sp. BIOUG02139-G05", bold_adia, ncbi_anth),
          ("loss", "family"))
    check("same species is no loss",
          lca_from_lineages(bold_adia, {"family": "Anthomyiidae",
                                        "genus": "Adia",
                                        "species": "Adia cinerella"}),
          ("no_loss", "species"))
    check("nothing shared is not placeable",
          lca_from_lineages(bold_adia, {"phylum": "Chordata"}), ("", ""))
    # BOLD writes the trinomial, NCBI normalises the species rank; the two
    # archives agree, and counting that as a degradation would be an artefact.
    bold_acer = {"genus": "Acer", "family": "Sapindaceae",
                 "species": "Acer cappadocicum subsp. cappadocicum",
                 "identification_rank": "species"}
    check("trinomial against binomial is the same species",
          lca_from_lineages(bold_acer, {"family": "Sapindaceae",
                                        "genus": "Acer",
                                        "species": "Acer cappadocicum"}),
          ("no_loss", "species"))
    check("a different species is still a different species",
          lca_from_lineages(bold_acer, {"family": "Sapindaceae",
                                        "genus": "Acer",
                                        "species": "Acer platanoides"}),
          ("loss", "genus"))

    fam = {"class": "Insecta", "order": "Diptera", "family": "Mycetophilidae",
           "genus": "", "species": "Brevicornu sp. BOLD-2016"}
    check("provisional BOLD species is not species", bold_rank(fam), "genus")
    check("genus fallback", rank_of("Brevicornu", fam), "genus")
    check("suffix subfamily", rank_of("Cryptinae", fam), "subfamily")
    check("Candida is a genus, not an order", rank_of("Candida", fam), "genus")

    w = Weighted({("A", "s", "p"): 1000, ("B", "s", "p"): 9000})
    for _ in range(100):
        w.seen(("A", "s", "p")); w.add(("A", "s", "p"), "m", True)
    for i in range(100):
        w.seen(("B", "s", "p")); w.add(("B", "s", "p"), "m", i < 10)
    p, se, k, n = w.estimate("m")
    # 1000 records all hits + 9000 records 10% hits = 1900/10000 = 19%
    check("weighting corrects oversampling", round(p, 2), 19.0)
    check("raw rate would have been 55%", round(100 * k / n, 1), 55.0)

    print("\nSELFTEST", "PASSED" if ok else "FAILED")
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("verified", nargs="?")
    ap.add_argument("lineage", nargs="?")
    ap.add_argument("frame", nargs="?")
    ap.add_argument("--ncbi", help="ncbi_lineage.csv from ncbi_lineage.py; "
                                   "without it the match falls back to BOLD's "
                                   "ladder alone")
    ap.add_argument("--out-class", default="lca_by_class.csv")
    ap.add_argument("--out-summary", default="lca_summary.json")
    ap.add_argument("--min-class", type=int, default=100)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    if args.selftest:
        return selftest()
    if not (args.verified and args.lineage and args.frame):
        ap.error("verified.jsonl, lineage.csv and frame_counts.json are required")

    with open(args.lineage, newline="", encoding="utf-8") as fh:
        lin = {r["accession"]: r for r in csv.DictReader(fh)}
    ncbi: dict[str, dict] = {}
    if args.ncbi:
        with open(args.ncbi, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        for r in rows:
            ncbi[str(r["taxid"]).strip()] = r
            # NCBI answers a merged identifier with the surviving record, so
            # the identifier the verification holds may not be the one the
            # lineage is filed under. Both are keys.
            for a in str(r.get("aka") or "").split():
                ncbi.setdefault(a.strip(), r)
        print(f"NCBI lineages: {len(rows):,} records, {len(ncbi):,} identifiers "
              f"(merged identifiers included)")
    recs = [json.loads(l) for l in open(args.verified, encoding="utf-8") if l.strip()]
    frame = {tuple(k.split("|")): v for k, v in
             json.load(open(args.frame, encoding="utf-8")).items()}

    all_w = Weighted(frame)
    noflag = Weighted(frame)
    # Pipelines that rank by bit score fall back to a lowest common ancestor
    # only on ties. Two copies carrying the SAME sequence tie exactly: same bit
    # score, same percent identity, same alignment length. Where BOLD's barcode
    # merely sits inside a longer INSDC record, alignment length differs and the
    # tie is not exact, so that subset is estimated apart.
    strict = Weighted(frame)
    per = defaultdict(Counter)
    # Sampling fractions differ by stratum, so a raw within-class proportion is
    # only valid where sampling happens to be self-weighting inside that class.
    # Each class therefore gets its own design-based estimator over the strata
    # that belong to it.
    per_w: dict[str, Weighted] = {}
    kinds = Counter()
    routes = Counter()
    no_lineage = 0
    eligible = 0

    for r in recs:
        key = (r.get("class") or "", r.get("state") or "",
               r.get("acs_category") or "")
        if key in frame:
            all_w.seen(key)
            if r.get("acs_category") != "suppressed":
                noflag.seen(key)
            if r.get("seq_relation") == "identical":
                strict.seen(key)

        row = lin.get(r.get("accession"))
        if not row or not r.get("insdc_found"):
            continue
        if r.get("seq_relation") not in SEQ_MATCH:
            continue
        if bold_rank(row) != "species":
            continue

        eligible += 1
        nrow = ncbi.get(str(r.get("taxid") or "").strip()) if ncbi else None
        if ncbi and nrow is None:
            no_lineage += 1
        kind, rank = lca_outcome(r.get("organism"), row, nrow)
        kinds[kind] += 1
        if ncbi:
            name_kind, name_rank = lca_outcome(r.get("organism"), row)
            routes[(name_kind, kind)] += 1

        cls = r.get("class") or "?"
        per[cls]["n"] += 1
        if kind == "loss":
            per[cls]["loss"] += 1
            per[cls]["to_" + rank] += 1
        if key in frame:
            if cls not in per_w:
                per_w[cls] = Weighted({k: v for k, v in frame.items()
                                       if k[0] == cls})
            per_w[cls].seen(key)
            per_w[cls].add(key, "degraded", kind == "loss")

        if key not in frame:
            continue
        label = "species" if kind == "no_loss" else (rank if kind == "loss"
                                                     else "unplaced")
        for lab in BINS:
            all_w.add(key, lab, label == lab)
        all_w.add(key, "degraded", kind == "loss")
        if r.get("acs_category") != "suppressed":
            noflag.add(key, "degraded", kind == "loss")
        if r.get("seq_relation") == "identical":
            strict.add(key, "degraded", kind == "loss")

    print(f"{len(recs):,} verified records; {eligible:,} eligible "
          f"(sequences match, BOLD identifies to species)")
    print(f"  {dict(kinds)}")
    if ncbi:
        print(f"  {no_lineage:,} eligible records had no NCBI lineage for their "
              f"taxid and fell back to the name match")
    if routes:
        print("  name match -> lineage LCA, where the two routes differ:")
        for (a, b), n in sorted(routes.items(), key=lambda x: -x[1]):
            if a != b:
                print(f"    {a:12} -> {b:12} {n:6,}")
    print()
    print("WHAT A POOLED LIBRARY RETURNS  (design-based, reweighted to the frame)")
    for lab in BINS:
        est = all_w.estimate(lab)
        if est[2] or lab in ("species", "genus", "unplaced"):
            line(lab, est)
    print()
    line("DEGRADED below species", all_w.estimate("degraded"))
    line("  excluding flagged", noflag.estimate("degraded"))
    line("  identical sequences", strict.estimate("degraded"))

    def wpct(c):
        """(estimate, lower, upper) as percentages, on a bounded interval."""
        if c in per_w:
            p, se, k, n = per_w[c].estimate("degraded")
            lo, hi = ci_logit(p, se, n)
            return p, lo, hi
        raw = 100 * per[c]["loss"] / per[c]["n"]
        return raw, raw, raw

    rows = [(c, v["n"], v["loss"]) + wpct(c)
            for c, v in per.items() if v["n"] >= args.min_class]
    rows.sort(key=lambda x: -x[3])
    med = sorted(r[3] for r in rows)[len(rows) // 2] if rows else 0
    print()
    print(f"BY CLASS ({len(rows)} classes with >= {args.min_class} eligible): "
          f"median {med:.1f}%, range {rows[-1][3]:.1f}% - {rows[0][3]:.1f}%")

    with open(args.out_class, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["class", "n_eligible", "n_degraded", "pct_degraded",
                    "pct_weighted", "ci_low", "ci_high"] +
                   ["to_" + b for b in BINS if b not in ("species", "unplaced")])
        for c, v in sorted(per.items(), key=lambda x: -x[1]["n"]):
            if v["n"] < args.min_class:
                continue
            p, lo, hi = wpct(c)
            w.writerow([c, v["n"], v["loss"], round(100 * v["loss"] / v["n"], 2),
                        round(p, 2), round(lo, 2), round(hi, 2)] +
                       [v["to_" + b] for b in BINS
                        if b not in ("species", "unplaced")])
    # The figure is drawn from this file, not from a second pass over the data,
    # so the numbers in the figure are the numbers printed above.
    summary = {"n_verified": len(recs), "n_eligible": eligible,
               "kinds": dict(kinds), "n_classes": len(rows),
               "median_pct": med}
    for lab in BINS + ("degraded",):
        p, se, k, n = all_w.estimate(lab)
        summary[lab] = {"pct": p, "se": se, "raw_k": k, "raw_n": n}
    p, se, k, n = noflag.estimate("degraded")
    summary["degraded_excluding_flagged"] = {"pct": p, "se": se,
                                             "raw_k": k, "raw_n": n}
    p, se, k, n = strict.estimate("degraded")
    summary["degraded_identical_sequences"] = {"pct": p, "se": se,
                                               "raw_k": k, "raw_n": n}
    with open(args.out_summary, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)
    print(f"wrote {args.out_class} and {args.out_summary}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
