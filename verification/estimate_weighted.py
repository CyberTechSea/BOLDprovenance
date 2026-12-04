#!/usr/bin/env python3
"""
estimate_weighted.py — design-based estimates from the stratified sample.

The sample deliberately over-represents the small strata, so a raw percentage
over the pooled file is not a population estimate: it is an artefact of the
design. Suppressed records are 2.5% of the frame and 8.8% of the sample, and
they behave completely differently from the rest, so pooling them unweighted
inflates every disagreement figure.

This reweights each stratum (class x provenance state x accession category) by
its known size in the full data package, which `frame_counts.json` holds, and
reports design-based standard errors.

    python3 estimate_weighted.py verified2.jsonl frame_counts.json

Proportions restricted to a subpopulation -- identification agreement is only
defined where BOLD carries a species name -- are ratio estimates, with the
subpopulation size itself estimated from the sample within each stratum.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from collections import defaultdict

SP = re.compile(r"\b(sp\.|cf\.|aff\.|BOLD:)", re.I)


def mismatch_kind(bold: str, insdc: str) -> str:
    """Three quite different things hide inside a species-name mismatch."""
    if SP.search(insdc or ""):
        return "resolution_loss"
    b, i = (bold or "").split(), (insdc or "").split()
    if len(b) >= 2 and len(i) >= 2 and b[1].lower() == i[1].lower() \
            and b[0].lower() != i[0].lower():
        return "genus_reassignment"
    return "genuine_disagreement"


class Strata:
    """Accumulate per-stratum numerators and denominators."""

    def __init__(self, frame: dict[tuple, int]):
        self.frame = frame
        self.n = defaultdict(int)          # sampled in stratum
        self.num = defaultdict(lambda: defaultdict(float))
        self.den = defaultdict(lambda: defaultdict(float))

    def add(self, key, metric, hit: bool, eligible: bool = True):
        if eligible:
            self.den[key][metric] += 1
            if hit:
                self.num[key][metric] += 1

    def estimate(self, metric) -> tuple[float, float, int, int]:
        """Ratio estimate across strata. Returns (pct, se_pct, k, n)."""
        total_den = 0.0
        total_num = 0.0
        var = 0.0
        k_raw = n_raw = 0
        for key, N in self.frame.items():
            n_h = self.den.get(key, {}).get(metric, 0)
            if not n_h:
                continue
            k_h = self.num[key][metric]
            k_raw += int(k_h)
            n_raw += int(n_h)
            p_h = k_h / n_h
            # estimated population of the subgroup in this stratum
            share = n_h / max(self.n[key], 1)
            N_sub = N * share
            total_den += N_sub
            total_num += N_sub * p_h
            if n_h > 1:
                var += (N_sub ** 2) * p_h * (1 - p_h) / (n_h - 1)
        if total_den == 0:
            return (0.0, 0.0, 0, 0)
        p = total_num / total_den
        se = math.sqrt(var) / total_den if var > 0 else 0.0
        return (100 * p, 100 * se, k_raw, n_raw)


def line(label: str, est) -> None:
    p, se, k, n = est
    lo, hi = max(0.0, p - 1.96 * se), min(100.0, p + 1.96 * se)
    print(f"  {label:<26}{p:7.2f}%  +/-{1.96 * se:5.2f}  "
          f"[{lo:5.2f}-{hi:5.2f}]   (raw {k:,}/{n:,})")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("verified")
    ap.add_argument("frame", default="frame_counts.json", nargs="?")
    args = ap.parse_args()

    raw = json.load(open(args.frame, encoding="utf-8"))
    frame = {tuple(k.split("|")): v for k, v in raw.items()}
    recs = [json.loads(l) for l in open(args.verified, encoding="utf-8") if l.strip()]

    S = Strata(frame)
    for r in recs:
        key = (r.get("class") or "", r.get("state") or "",
               r.get("acs_category") or "")
        if key not in frame:
            continue
        S.n[key] += 1

        S.add(key, "resolves", bool(r.get("insdc_found")))
        if not r.get("insdc_found"):
            continue

        om = r.get("organism_match")
        comparable = om in ("exact", "genus_only", "mismatch")
        S.add(key, "exact", om == "exact", comparable)
        S.add(key, "genus_only", om == "genus_only", comparable)
        S.add(key, "mismatch", om == "mismatch", comparable)
        if comparable:
            kind = mismatch_kind(r.get("bold_species"), r.get("organism")) \
                if om == "mismatch" else None
            for k in ("resolution_loss", "genus_reassignment",
                      "genuine_disagreement"):
                S.add(key, k, kind == k, True)

        v = r.get("version")
        S.add(key, "revised", isinstance(v, int) and v > 1, v is not None)

        rel = r.get("seq_relation")
        if rel and rel != "unknown":
            for k in ("identical", "bold_is_substring", "insdc_is_substring",
                      "partial_overlap", "differ"):
                S.add(key, k, rel == k, True)

    covered = sum(frame[k] for k in S.n if k in frame)
    print(f"{len(recs):,} verified records across {len(S.n):,} strata")
    print(f"representing {covered:,} of {sum(frame.values()):,} records in the frame "
          f"({100 * covered / sum(frame.values()):.1f}%)")
    print()
    print("  Design-based estimates for the whole verifiable frame.")
    print("  '+/-' is 1.96 standard errors; 'raw' is the unweighted sample count.")

    print()
    print("DOES THE ACCESSION RESOLVE AT INSDC?")
    line("resolves", S.estimate("resolves"))

    print()
    print("IDENTIFICATION, where BOLD carries a species name")
    for k, lbl in (("exact", "identical name"),
                   ("genus_only", "same genus, diff. species"),
                   ("mismatch", "different genus")):
        line(lbl, S.estimate(k))

    print()
    print("  what the mismatches are")
    for k, lbl in (("resolution_loss", "INSDC less resolved"),
                   ("genus_reassignment", "genus reassigned"),
                   ("genuine_disagreement", "genuine conflict")):
        line(lbl, S.estimate(k))

    print()
    print("HAS THE INSDC RECORD BEEN REVISED?")
    line("revised (> .1)", S.estimate("revised"))

    print()
    print("SEQUENCE")
    for k in ("identical", "bold_is_substring", "insdc_is_substring",
              "partial_overlap", "differ"):
        line(k, S.estimate(k))

    print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
