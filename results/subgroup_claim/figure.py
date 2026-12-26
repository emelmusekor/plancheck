"""Figure for the subgroup example, drawn from summary.csv and, for the scenario added later, ../subgroup_added/summary.csv.
python figure.py out.png"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
rows = [r for r in csv.DictReader(open(os.path.join(here, "summary.csv"), encoding="utf-8")) if r["set"] == "main"]
rows += [{**r, "scenario": "harm"} for r in csv.DictReader(open(os.path.join(here, "..", "subgroup_added", "summary.csv"), encoding="utf-8")) if r["dH"] == "-0.2"]
INK, MUTED, GRID = "#1f1f1f", "#5f5f5f", "#e4e4e4"
LINES = [("only the low group", "claim true", "#257de0", "o", "-"),
         ("smaller effect in the high group", "false: smaller effect in the high group", "#f47230", "s", "-"),
         ("harm", "false: harm in the high group", "#8a4fd0", "D", (0, (5, 2))),
         ("no effect", "false: no effect", "#00b894", "^", "-")]
plt.rcParams.update({"font.family": "Arial", "font.size": 9, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED})
fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.6), sharey=True)
for ax, rule, title in zip(axes, "AB", ("Plan A: not significant = no effect", "Plan B: 95% interval inside ±0.20")):
    ax.axhline(.80, color=MUTED, lw=.8, ls=(0, (4, 3))); ax.axhline(.05, color=MUTED, lw=.8, ls=(0, (4, 3)))
    for s, label, color, mk, ls in LINES:
        d = sorted((4 * int(r["n"]), float(r["target_rate"])) for r in rows if r["plan"] == rule and r["scenario"] == s)
        ax.plot(*zip(*d), color=color, marker=mk, ms=6, lw=2, ls=ls, mec="white", mew=.8, label=label.replace("\n", " "), clip_on=False, zorder=3)
    ax.set_xscale("log", base=2); ax.set_xticks([256, 512, 1024, 2048, 4096]); ax.set_xticklabels(["256", "512", "1,024", "2,048", "4,096"])
    ax.set_ylim(0, 1); ax.set_yticks([0, .2, .4, .6, .8, 1]); ax.set_xlabel("Total sample size"); ax.set_title(title, fontsize=9.5, loc="left", color=INK)
    ax.grid(axis="y", color=GRID, lw=.6); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
axes[0].set_ylabel("Share ending in\n“helps only the low group”")
axes[0].text(256, .815, "at least .80", fontsize=7.5, color=MUTED, va="bottom")
axes[1].text(256, .065, "at most .05", fontsize=7.5, color=MUTED, va="bottom")
fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=2, frameon=False, fontsize=8.5)
fig.tight_layout(rect=(0, .13, 1, 1))
fig.savefig(sys.argv[1], dpi=300)
