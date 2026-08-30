#!/usr/bin/env python3
"""
figure1.py — Figure 1 for the Comment: BOLD-INSDC overlap by taxonomic class.

Two panels:
  (a) every class ranked by shared fraction, with the 50% line and the median,
      annotated at the extremes and at classes a reader will recognise;
  (b) the same data as record counts, showing why the database-wide total is
      misleading: Insecta dominates the mass and sits at the low extreme.

Panel (b) is the argument of the Comment made visually — the aggregate says
74% exclusive, the median class says 21%.
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

SRC = "data/bidirectional.csv"
OUT = "docs/figure1_overlap.png"
OUT_PDF = "docs/figure1_overlap.pdf"

INK = "#1a1a1a"
MUTED = "#6b7280"
BAR = "#8aa8b5"
HILITE = "#0f5c6b"
WARN = "#c47f28"

# Classes a reader of this journal will recognise or care about.
LABEL = ["Insecta", "Collembola", "Arachnida", "Polychaeta", "Asteroidea",
         "Magnoliopsida", "Aves", "Teleostei", "Malacostraca", "Anthozoa",
         "Echinoidea", "Gastropoda", "Bivalvia", "Mammalia"]

d = pd.read_csv(SRC)
cl = d[(d["rank"] == "class") & (d.total_records >= 1000)].copy()
cl = cl.sort_values("shared_with_insdc_pct").reset_index(drop=True)
median = cl.shared_with_insdc_pct.median()
n_above = int((cl.shared_with_insdc_pct > 50).sum())

fig, (ax, ax2) = plt.subplots(
    2, 1, figsize=(7.2, 8.0), gridspec_kw={"height_ratios": [2.5, 1], "hspace": 0.32})

# ---------------------------------------------------------------- panel (a)
x = np.arange(len(cl))
colors = [HILITE if t in LABEL else BAR for t in cl.taxon]
ax.bar(x, cl.shared_with_insdc_pct, color=colors, width=0.85, linewidth=0)

ax.axhline(50, color=WARN, lw=1.2, ls="--", zorder=3)
ax.axhline(median, color=INK, lw=1.0, ls=":", zorder=3)
ax.text(len(cl) - 1, 51.5, "50%", color=WARN, fontsize=8,
        ha="right", va="bottom")
ax.text(len(cl) - 1, median - 4.5, f"median {median:.0f}%", color=INK,
        fontsize=8, ha="right", va="top")

# Rotated labels are tall and narrow, so adjacent classes collide in x.
# Spread the label positions apart with a minimum separation and connect each
# to its bar with a leader line.
picked = [(cl[cl.taxon == t].index[0], t, cl[cl.taxon == t].shared_with_insdc_pct.values[0])
          for t in LABEL if not cl[cl.taxon == t].empty]
picked.sort()
MIN_SEP = 2.6
pos = [float(i) for i, _, _ in picked]
for k in range(1, len(pos)):
    if pos[k] - pos[k - 1] < MIN_SEP:
        pos[k] = pos[k - 1] + MIN_SEP
shift = max(0.0, pos[-1] - (len(cl) - 1))
pos = [p - shift for p in pos]

LABEL_Y = 97
for (i, t, v), px in zip(picked, pos):
    ax.plot([i, px], [v + 1.2, LABEL_Y - 1.5], color=MUTED, lw=0.5, zorder=2)
    ax.annotate(t, xy=(px, LABEL_Y), rotation=90, fontsize=7.2,
                color=INK, ha="center", va="bottom")

ax.set_ylim(0, 132)
ax.set_xlim(-1, len(cl))
ax.set_ylabel("Records also present in INSDC (%)", fontsize=9.5, color=INK)
ax.set_xlabel(f"Taxonomic classes, ranked  (n = {len(cl)}, each ≥1,000 records)",
              fontsize=9.5, color=INK)
ax.set_xticks([])
ax.tick_params(axis="y", labelsize=8.5, colors=MUTED)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(MUTED)
ax.set_title(f"a   {n_above} of {len(cl)} classes share more than half their records",
             fontsize=10, color=INK, loc="left", pad=10, fontweight="bold")

# ---------------------------------------------------------------- panel (b)
big = cl.nlargest(8, "total_records").sort_values("total_records")
y = np.arange(len(big))
ax2.barh(y, big.total_records / 1e6, color=BAR, height=0.68, linewidth=0,
         label="exclusive to BOLD")
ax2.barh(y, big.total_records / 1e6 * big.shared_with_insdc_pct / 100,
         color=HILITE, height=0.68, linewidth=0, label="also in INSDC")
ax2.legend(fontsize=7.8, frameon=False, loc="lower right",
           bbox_to_anchor=(1.0, 0.08), handlelength=1.2)

for i, (_, r) in enumerate(big.iterrows()):
    ax2.text(r.total_records / 1e6 + 0.35, i, f"{r.shared_with_insdc_pct:.0f}% shared",
             va="center", fontsize=7.6, color=MUTED)

ax2.set_yticks(y)
ax2.set_yticklabels(big.taxon, fontsize=8.2, color=INK)
ax2.set_xlabel("Records (millions)", fontsize=9.5, color=INK)
ax2.set_xlim(0, 24)
ax2.tick_params(axis="x", labelsize=8.5, colors=MUTED)
for s in ("top", "right"):
    ax2.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax2.spines[s].set_color(MUTED)
ax2.set_title("b   Why the database-wide total misleads: Insecta is 80% of the "
              "records and the least shared",
              fontsize=10, color=INK, loc="left", pad=10, fontweight="bold")

fig.text(0.008, 0.008,
         "Shared = imported from INSDC, or native to BOLD and deposited in INSDC. "
         "BOLD Public Data Package, 30 Jun 2026.",
         fontsize=7.2, color=MUTED)

fig.savefig(OUT, dpi=300, bbox_inches="tight", facecolor="white")
fig.savefig(OUT_PDF, bbox_inches="tight", facecolor="white")
print(f"median {median:.1f}%  |  {n_above}/{len(cl)} above 50%")
print("written:", OUT, "and", OUT_PDF)
