"""Write toy.tsv: a synthetic benchmark in which the eligibility rule hides a reversal.

    python make_toy.py            # writes toy.tsv next to this script

Model A is better among eligible negatives, model B among excluded ones, and the
excluded region holds about 80% of the negatives (W = 0.8113). Genes are the
resampling unit. examples/toy_report.md came from

    negscope compare toy.tsv --label y --score-a score_a --score-b score_b --eligible eligible
        --tier tier --cluster gene --bootstrap 500 --seed 7 --ap --name-a "model A" --name-b "model B"
        --out toy_report
The file also carries a tier column for the eligible negatives.
"""
import os

import numpy as np

rng = np.random.default_rng(1)
rows = []
for g in range(200):
    gene = f"G{g:03d}"
    for _ in range(rng.integers(5, 15)):
        rows.append((gene, 1, "", rng.normal(1.0, 1), rng.normal(0.9, 1), ""))
    for _ in range(rng.integers(2, 6)):        # eligible negatives
        tier = "deep" if g % 2 else "shallow"
        rows.append((gene, 0, "1", rng.normal(0.0, 1), rng.normal(0.25, 1), tier))
    for _ in range(rng.integers(8, 24)):       # excluded negatives
        rows.append((gene, 0, "0", rng.normal(0.6, 1), rng.normal(0.2, 1), ""))
path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "toy.tsv")
with open(path, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("gene\ty\teligible\tscore_a\tscore_b\ttier\n")
    for gene, y, e, a, b, t in rows:
        fh.write(f"{gene}\t{y}\t{e}\t{a:.4f}\t{b:.4f}\t{t}\n")
print(f"wrote {path} ({len(rows)} rows)")
