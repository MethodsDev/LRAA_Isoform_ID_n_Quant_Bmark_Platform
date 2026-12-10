#!/usr/bin/env python3
"""Cap evidence at the strict ISM TSSs of each library, with or without a read pile-up (paper Results, internal promoters).
capped / uncapped: ev_cap among sites with >= 5 informative reads; not_judged: fewer. Each TSS (primary L) counted once per library.
usage: cap_class_counts.py candidates.tsv > out/strict_ISM_cap_class.tsv"""
import sys
import pandas as pd
b = ["primary_L", "ev_pile", "ev_cap", "ev_cap_measurable", "ev_atlas"]
d = pd.read_csv(sys.argv[1], sep="\t", low_memory=False, usecols=["dataset", "class", "chrom", "strand", "peak", "n_site"] + b)
for c in b:
    d[c] = d[c].astype(str).eq("True")
d = d[d.primary_L & (d["class"] == "strict_ISM")].sort_values(["ev_pile", "ev_cap", "n_site"], ascending=False).drop_duplicates(["dataset", "chrom", "strand", "peak"])
d["cap_class"] = ["capped" if c else "uncapped" if m else "not_judged" for c, m in zip(d.ev_cap, d.ev_cap_measurable)]
t = d.groupby(["dataset", "cap_class"]).agg(n=("peak", "size"), at_atlas_peak=("ev_atlas", "sum")).reset_index()
t["total"] = t.groupby("dataset").n.transform("sum")
t["pct"] = 100 * t.n / t.total
t.to_csv(sys.stdout, sep="\t", index=False)
