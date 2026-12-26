"""Collects the runs with a harmful effect in the high group and compares every rate with its exact value; writes summary.csv."""
import csv
import glob
import os

from scipy.stats import binomtest

here = os.path.dirname(os.path.abspath(__file__))
rows = [r for p in glob.glob(os.path.join(here, "harm_n*.csv")) for r in csv.DictReader(open(p, encoding="utf-8"))]
rows.sort(key=lambda r: (r["plan"], int(r["n"]), -float(r["dH"])))
for r in rows:
    r["binomial_p"] = round(binomtest(int(r["target_count"]), int(r["R"]), min(max(float(r["exact"]), 0), 1)).pvalue, 6)
with open(os.path.join(here, "summary.csv"), "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)
print(len(rows), "rates; p < .05:", sum(r["binomial_p"] < .05 for r in rows), "; p < .0005:", sum(r["binomial_p"] < .0005 for r in rows))
for r in rows:
    if r["dH"] == "-0.2":
        print(r["plan"], 4 * int(r["n"]), r["target_rate"], round(float(r["exact"]), 4), [f"{k[8:30]}: {v}" for k, v in r.items() if k.startswith("ending")])
