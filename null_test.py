#!/usr/bin/env python3
"""
null_test.py — does the shared denominator manufacture the association?

THE THREAT
    The predictor is  top_native / total  and the response is  imported / total.
    Both divide by the same quantity. Two ratios sharing a denominator are
    correlated even when their numerators are independent — a spurious
    correlation of the kind Pearson described in 1897. If that alone explains
    our result, the finding is an artefact and must be withdrawn.

WHAT IS TESTED
    1. NULL SIMULATION. Keep each taxon's total record count, and redraw its
       composition at random from the pooled distribution of the whole database.
       Any association surviving this is manufactured by the ratio structure,
       because the redrawn data contain no real biology. Repeat and compare the
       observed statistic against that null distribution.

    2. DENOMINATOR-FREE FORMULATION. Re-express both quantities without the
       shared denominator: predictor = top_native / native (concentration
       WITHIN native production), response = imported / native (imports per
       native record). Neither divides by the total. If the association holds,
       it does not depend on the shared term at all.

    3. PERMUTATION. Shuffle the predictor across taxa, preserving both marginal
       distributions and the ratio structure, and destroying only the pairing.

USAGE
    python null_test.py --census bcdm_census.csv --iterations 10000
"""

from __future__ import annotations

import argparse
import sys

import numpy as np

try:
    import pandas as pd
    from scipy import stats
except ImportError:
    sys.exit("Needs pandas and scipy: pip install pandas scipy")


def spearman(x, y) -> float:
    return stats.spearmanr(x, y).statistic


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--census", default="bcdm_census.csv")
    p.add_argument("--rank", default="class")
    p.add_argument("--min-records", type=int, default=1000)
    p.add_argument("--iterations", type=int, default=10000)
    p.add_argument("--seed", type=int, default=20260829)
    args = p.parse_args()

    d = pd.read_csv(args.census)
    d = d[(d["rank"] == args.rank) & (d.total_records >= args.min_records)].copy()

    # Conservative criterion: institution field only, GB prefix excluded.
    d["imported"] = d.mined_records - d.mined_by_gb_prefix_only
    d["native"] = d.total_records - d.imported
    d["top_native"] = (d.top_native_share_of_total / 100 * d.total_records).round()
    d = d[(d.native > 0) & (d.top_native > 0)]

    d["pred_shared"] = 100 * d.top_native / d.total_records      # shares denominator
    d["resp_shared"] = 100 * d.imported / d.total_records        # shares denominator
    d["pred_free"] = 100 * d.top_native / d.native               # no shared term
    d["resp_free"] = 100 * d.imported / d.native                 # no shared term

    obs = spearman(d.pred_shared, d.resp_shared)
    print(f"Taxa analysed: {len(d)} at rank '{args.rank}'\n")
    print("=" * 66)
    print("  OBSERVED")
    print("=" * 66)
    print(f"  shared-denominator form   rho = {obs:+.3f}")

    # --- Test 2: denominator-free -------------------------------------------
    free = spearman(d.pred_free, d.resp_free)
    pf = stats.spearmanr(d.pred_free, d.resp_free).pvalue
    print(f"  denominator-free form     rho = {free:+.3f}   p = {pf:.2e}")
    print("    predictor = top_native/native, response = imported/native")
    print("    Neither divides by the total, so the shared term cannot act here.")

    rng = np.random.default_rng(args.seed)

    # --- Test 1: null simulation --------------------------------------------
    # Pool the whole database into three proportions, then redraw each taxon's
    # composition multinomially at its own size. Structure preserved, biology
    # destroyed.
    pooled = np.array([d.imported.sum(), d.top_native.sum(),
                       (d.native - d.top_native).sum()], dtype=float)
    pooled /= pooled.sum()
    sizes = d.total_records.to_numpy()

    null = np.empty(args.iterations)
    for i in range(args.iterations):
        counts = np.array([rng.multinomial(int(n), pooled) for n in sizes])
        imp, top, _ = counts[:, 0], counts[:, 1], counts[:, 2]
        null[i] = spearman(100 * top / sizes, 100 * imp / sizes)

    lo, hi = np.percentile(null, [2.5, 97.5])
    p_null = (np.sum(null <= obs) + 1) / (args.iterations + 1)
    print("\n" + "=" * 66)
    print("  TEST 1 — NULL SIMULATION (composition redrawn at random)")
    print("=" * 66)
    print(f"  null rho: mean {null.mean():+.3f}, 95% range [{lo:+.3f}, {hi:+.3f}]")
    print(f"  observed {obs:+.3f}   one-sided p = {p_null:.5f}")
    if abs(null.mean()) > 0.15:
        print("  NOTE: the null is not centred on zero — the ratio structure does")
        print("        induce some association by itself. Compare against this,")
        print("        never against zero.")

    # --- Test 3: permutation -------------------------------------------------
    perm = np.empty(args.iterations)
    pred = d.pred_shared.to_numpy()
    resp = d.resp_shared.to_numpy()
    for i in range(args.iterations):
        perm[i] = spearman(rng.permutation(pred), resp)
    p_perm = (np.sum(perm <= obs) + 1) / (args.iterations + 1)
    print("\n" + "=" * 66)
    print("  TEST 3 — PERMUTATION (pairing destroyed, marginals kept)")
    print("=" * 66)
    print(f"  null rho: mean {perm.mean():+.3f}, 95% range "
          f"[{np.percentile(perm,2.5):+.3f}, {np.percentile(perm,97.5):+.3f}]")
    print(f"  observed {obs:+.3f}   one-sided p = {p_perm:.5f}")

    print("\n" + "=" * 66)
    print("  VERDICT")
    print("=" * 66)
    survives_null = obs < lo
    survives_free = pf < 0.05 and free < 0
    if survives_null and survives_free:
        print("  The association survives both the null simulation and the")
        print("  denominator-free reformulation. The shared denominator does not")
        print("  explain it.")
    elif survives_free and not survives_null:
        print("  Mixed: it survives the denominator-free form but not the null")
        print("  simulation. Report the denominator-free result as primary.")
    elif survives_null and not survives_free:
        print("  Mixed: it survives the null but weakens without the shared")
        print("  denominator. Treat the effect size as inflated.")
    else:
        print("  The association does NOT survive. It is compatible with the")
        print("  spurious correlation of ratios. The finding must be withdrawn")
        print("  in this form.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
