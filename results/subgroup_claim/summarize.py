"""Collects the ten output files, applies the check of section 7 of the protocol, and writes summary.csv.
The column single_step_product was added after the results were seen: it multiplies the separate rates of the three tests."""
import csv
import glob
import os

from scipy.stats import binomtest

here = os.path.dirname(os.path.abspath(__file__))
rows = []
for kind in ("main", "sweep"):
    for path in glob.glob(os.path.join(here, f"subgroup_{kind}_n*.csv")):
        for r in csv.DictReader(open(path, encoding="utf-8")):
            p = min(max(float(r["exact"]), 0.0), 1.0)
            r = {"set": kind, **r, "binomial_p": binomtest(int(r["target_count"]), int(r["R"]), p).pvalue}
            r["single_step_product"] = (float(r["rej_interaction"]) * float(r["rej_low"]) * (1 - float(r["rej_high"]))) if r["plan"] == "A" else ""
            rows.append(r)
rows.sort(key=lambda r: (r["set"], r["plan"], int(r["n"])))
with open(os.path.join(here, "summary.csv"), "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)
main = [r["binomial_p"] for r in rows if r["set"] == "main"]
print(f"check of the code: {len(main)} rates, p < .05: {sum(p < .05 for p in main)} (at most 6), p < .0005: {sum(p < .0005 for p in main)} (none allowed)")
print("beyond .05:", [(r["plan"], r["n"], r["scenario"], r["target_rate"], round(float(r["exact"]), 4), round(r["binomial_p"], 4)) for r in rows if r["set"] == "main" and r["binomial_p"] < .05])
if __name__ == "__main__":
    print("\nplan A, chain against the product of the single rates")
    for r in rows:
        if r["plan"] == "A" and r["scenario"] in ("only the low group", "smaller effect in the high group"):
            print(f"  n {r['n']:>4s} {r['scenario']:33s} chain {float(r['target_rate']):.3f}  product {r['single_step_product']:.3f}  (interaction {float(r['rej_interaction']):.3f}, low {float(r['rej_low']):.3f}, high {float(r['rej_high']):.3f})")
    print("\nsecond set, target rate A / B")
    d = {(r["plan"], r["n"], r["dH"]): float(r["target_rate"]) for r in rows if r["set"] == "sweep"}
    for dh in ("0.05", "0.1", "0.15", "0.2", "0.25", "0.3", "0.4", "0.5"):
        print("  dH", dh.ljust(4), "  ".join(f"n{n}: {d['A', n, dh]:.3f}/{d['B', n, dh]:.3f}" for n in ("128", "256", "512", "1024")))
