#!/usr/bin/env python3
"""
figure_lca.py — draw the figure from lca_assignment.py's outputs.

    python3 figure_lca.py ../data/lca_summary.json ../data/lca_by_class.csv \
        --out ../docs/fig_lca.png

Reads the summary rather than recomputing, so the figure cannot disagree with
the numbers the analysis printed. Plain matplotlib, no other dependency.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("summary", nargs="?", default="../data/lca_summary.json")
    ap.add_argument("by_class", nargs="?", default="../data/lca_by_class.csv")
    ap.add_argument("--out", default="../docs/fig_lca.png")
    ap.add_argument("--min-n", type=int, default=150)
    ap.add_argument("--top", type=int, default=16)
    args = ap.parse_args()

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
    except ImportError:
        print("matplotlib is required:  pip install matplotlib", file=sys.stderr)
        return 1

    S = json.load(open(args.summary, encoding="utf-8"))
    with open(args.by_class, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh)
                if int(r["n_eligible"]) >= args.min_n]
    rows.sort(key=lambda r: -int(r["n_eligible"]))
    rows = rows[:args.top]
    rows.sort(key=lambda r: float(r["pct_weighted"]))

    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9,
                         "axes.titlesize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.dpi": 400, "savefig.bbox": "tight",
                         "pdf.fonttype": 42, "ps.fonttype": 42})

    GREY, RAMP, UNPL = "#B9BDC4", ["#9DC3E6", "#5B9BD5", "#2E6DA4"], "#E8D9B8"
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(7.2, 3.2),
        gridspec_kw={"width_ratios": [1, 1.25], "wspace": 0.42})

    # A bin whose estimate rounds to 0.0% draws as an empty row, which reads as
    # missing data rather than as a rare outcome, so it is named in the legend
    # instead of drawn. Nothing is dropped from the analysis: the bins below
    # the threshold are in lca_summary.json and in the degraded total.
    keys = [k for k in ("species", "genus", "tribe", "subfamily", "family",
                        "order", "class", "phylum", "unplaced")
            if k in S and (S[k]["pct"] >= 0.1 or k in ("species", "genus"))]
    dropped = [k for k in ("tribe", "subfamily", "family", "order", "class",
                           "phylum", "unplaced")
               if k in S and S[k]["raw_k"] and k not in keys]
    if dropped:
        print("not drawn in panel a (below 0.1%): "
              + ", ".join(f"{k} {S[k]['pct']:.2f}%" for k in dropped))
    labels = ["species\n(unchanged)" if k == "species" else k for k in keys]
    vals = [S[k]["pct"] for k in keys]
    errs = [1.96 * S[k]["se"] for k in keys]
    # The degradation bins run from the finest rank to the coarsest, and the
    # ramp darkens with the size of the drop; species and unplaced sit outside
    # that order and keep their own colours.
    deg = [k for k in keys if k not in ("species", "unplaced")]
    shades = ([RAMP[len(RAMP) * i // max(1, len(deg))] for i in range(len(deg))]
              if deg else [])
    cols = []
    it = iter(shades)
    for k in keys:
        cols.append(GREY if k == "species" else
                    UNPL if k == "unplaced" else next(it))
    y = np.arange(len(keys))[::-1]
    ax1.barh(y, vals, color=cols, edgecolor="white", height=0.72)
    ax1.errorbar(vals, y, xerr=errs, fmt="none", ecolor="#44474C",
                 elinewidth=0.9, capsize=2)
    ax1.set_yticks(y); ax1.set_yticklabels(labels)
    ax1.set_xlabel("Share of records (%)")
    ax1.set_title(f"{S['degraded']['pct']:.0f}% of records come back\n"
                  "below species level", loc="left")
    ax1.set_xlim(0, 88)
    for yy, v in zip(y, vals):
        ax1.text(v + 2.2, yy, f"{v:.1f}", va="center", ha="left",
                 fontsize=8, color="#44474C")

    yb = np.arange(len(rows))
    # Design-weighted within each class: sampling fractions differ by stratum,
    # so a raw within-class proportion would be biased by the over-sampled
    # strata. The bars and bands are the same kind of estimate as panel a.
    pcts = [float(r["pct_weighted"]) for r in rows]
    # Intervals are asymmetric by construction: they are built on the logit
    # scale so that a class near zero does not get a negative lower limit.
    lo = [p - float(r["ci_low"]) for p, r in zip(pcts, rows)]
    hi = [float(r["ci_high"]) - p for p, r in zip(pcts, rows)]
    cis = hi
    ax2.barh(yb, pcts, color=RAMP[1], height=0.68, edgecolor="white")
    ax2.errorbar(pcts, yb, xerr=[lo, hi], fmt="none", ecolor="#44474C",
                 elinewidth=0.9, capsize=2)
    ax2.set_yticks(yb); ax2.set_yticklabels([r["class"] for r in rows])
    ax2.set_xlabel("Records degraded below species (%)")
    fold = max(pcts) / min(pcts) if min(pcts) else 0
    ax2.set_title(f"The affected share runs from {min(pcts):.1f}%\n"
                  f"to {max(pcts):.1f}% among these classes", loc="left")
    ax2.set_xlim(0, (max(p + c for p, c in zip(pcts, cis))) * 1.28)
    for yy, p, c in zip(yb, pcts, cis):
        ax2.text(p + c + 0.5, yy, f"{p:.1f}", va="center", ha="left",
                 fontsize=7, color="#44474C")

    for ax, letter, dx in ((ax1, "a", -0.18), (ax2, "b", -0.30)):
        ax.text(dx, 1.02, letter, transform=ax.transAxes, fontweight="bold",
                fontsize=10, va="bottom", ha="left")
    fig.text(0.01, -0.03,
             f"n = {S['n_eligible']:,} overlapping records with matching "
             f"sequences, from {S['n_classes']} classes; "
             "estimates reweighted to the full data package.",
             fontsize=7, color="#44474C")

    fig.savefig(args.out)
    plt.close(fig)
    print(f"wrote {args.out}  ({fold:.1f}-fold range across "
          f"{len(rows)} classes shown)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
