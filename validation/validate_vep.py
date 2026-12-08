"""Variant effects: Table 4, Supplementary Table 1 and the variant rows of
Supplementary Table 5, reproduced through the negscope command line.

    python -I validate_vep.py VEP_ROOT AP_VEP_TSV OUT_DIR

VEP_ROOT is identification_vep (work/target.parquet, work/s04_results.tsv and
work/s04_stdout.txt); AP_VEP_TSV is ap_posthoc/results/ap_vep.tsv. OUT_DIR
receives the input table (vep_input.tsv.gz), one report per comparison
(reports/), every compared number (vep_check.tsv) and a summary (vep_check.txt).
Needs pandas and pyarrow to read the archived table; negscope itself reads the
TSV written here.

Orienting the scores (higher = more likely pathogenic, by the sign of each
score's Spearman correlation with REVEL on the target rows) comes before the
tool, as it came before s04_regional_auroc.py; the signs are checked against
s04's log. Each pair and rule then runs as

    negscope compare vep_input.tsv.gz --label y --score-a A --score-b B
        --eligible eligible_R --tier tier_R --cluster gene
        --bootstrap 1000 --seed 20261201+100i+j [--ap]

with i the pair's position in s04's list and j the rule's. s04 drew genes from
every gene of the target table, so the input holds all 211,108 rows and each
comparison leaves out the rows that either predictor does not score.
"""
import os
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # python -I leaves it out
from common import Checks, run_cli  # noqa: E402  (also puts ../src on the import path)
from negscope.core import as_float  # noqa: E402
from negscope.table import read_columns  # noqa: E402

SEED, B = 20261201, 1000
NAMES = {  # column of target.parquet -> column of the input table
    "pg_BayesDel (addAF)": "bayesdel_addaf", "pg_BayesDel (noAF)": "bayesdel_noaf",
    "am": "alphamissense", "ESM1b_comb": "esm1b_combined", "revel": "revel",
    "pg_ClinPred": "clinpred", "pg_ESM1b": "esm1b", "pg_MetaRNN": "metarnn", "pg_EVE": "eve"}
PAIRS = [("pg_BayesDel (addAF)", "pg_BayesDel (noAF)"), ("am", "ESM1b_comb"), ("am", "revel"),
         ("pg_ClinPred", "pg_ESM1b"), ("pg_MetaRNN", "pg_EVE"), ("pg_ESM1b", "pg_EVE")]
N_CONFIRMATORY = 3  # Table 4 and Supplementary Table 5; the other three pairs are Supplementary Table 1
RULES = ("R1", "R2", "R3")
TOL = 1e-12
POINT = {"W_S": "W", "A_O": "AUROC_A_O", "B_O": "AUROC_B_O", "D_O": "D_O",
         "A_U": "AUROC_A_U", "B_U": "AUROC_B_U", "D_U": "D_U",
         "A_target": "AUROC_A_target", "B_target": "AUROC_B_target", "D_target": "D_target",
         "h": "h", "c": "c", "c_star": "c_star"}
INTERVALS = ("W_S", "D_O", "D_U", "D_target", "h", "c", "c_star")
AP_POINT = ("AP_A_O", "AP_B_O", "AP_A_U", "AP_B_U", "AP_A_target", "AP_B_target")
AP_INTERVALS = ("dAP_O", "dAP_U", "dAP_target", "G_AP")


def build_input(root, path, chk):
    work = os.path.join(root, "work")
    t = pd.read_parquet(os.path.join(work, "target.parquet"))
    t["ESM1b_comb"] = t["pg_ESM1b"].fillna(t["esm1b"])
    orient = {"am": 1.0, "revel": 1.0}
    log = open(os.path.join(work, "s04_stdout.txt"), encoding="utf-8").read()
    for c in NAMES:
        if c in orient:
            continue
        m = t[c].notna() & t.revel.notna()
        rho = t.loc[m, c].rank().corr(t.loc[m, "revel"].rank())
        orient[c] = 1.0 if rho > 0 else -1.0
        rec = re.search(r"orientation " + re.escape(c) + r"\s+Spearman with REVEL ([+-][0-9.]+) .*-> ([+-]1)", log)
        chk.same("orientation", c, f"{rho:+.3f} -> {orient[c]:+.0f}",
                 f"{rec.group(1)} -> {rec.group(2)}" if rec else "missing from s04_stdout.txt")
    neg = t.y.to_numpy() == 0
    k, stars, mendelian = t.k.to_numpy(), t.stars.to_numpy(), t.mendelian.to_numpy(bool)
    excluded = {"R1": k <= 3, "R2": stars == 1, "R3": (k == 5) | ~mendelian}
    tiers = {"R1": np.char.add("k", k.astype(str)),                                   # k4, k5 in O
             "R2": np.where(stars == 2, "2star", "3+star"),                           # stars >= 2 in O
             "R3": np.char.add("k", k.astype(str))}                                   # k0-k4 in O
    out = pd.DataFrame({"gene": t.gene.to_numpy(), "y": t.y.to_numpy(int)})
    for c, name in NAMES.items():
        out[name] = orient[c] * t[c].to_numpy(float)
    for r in RULES:
        o = neg & ~excluded[r]
        out[f"eligible_{r}"] = np.where(neg, np.where(o, "1", "0"), "")   # empty for positives
        out[f"tier_{r}"] = np.where(o, tiers[r], "")
    out.to_csv(path, sep="\t", index=False, na_rep="", compression="gzip")
    # The text table must hold the scores exactly.
    back, n = read_columns(path, list(NAMES.values()))
    chk.same("input table", "rows", n, len(t))
    for name in NAMES.values():
        chk.same("input table", f"{name} read back exactly",
                 bool(np.array_equal(as_float(back[name], name), out[name].to_numpy(float), equal_nan=True)), True)
    return len(t)


def main(root, ap_path, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    chk = Checks("VEP (Table 4, Supplementary Tables 1 and 5)")
    table = os.path.join(out_dir, "vep_input.tsv.gz")
    build_input(root, table, chk)
    rec = pd.read_csv(os.path.join(root, "work", "s04_results.tsv"), sep="\t")
    ap = pd.read_csv(ap_path, sep="\t")
    for i, (a, b) in enumerate(PAIRS):
        for j, rule in enumerate(RULES):
            args = [table, "--label", "y", "--score-a", NAMES[a], "--score-b", NAMES[b],
                    "--eligible", f"eligible_{rule}", "--tier", f"tier_{rule}", "--cluster", "gene",
                    "--bootstrap", str(B), "--seed", str(SEED + 100 * i + j)]
            if i < N_CONFIRMATORY:
                args.append("--ap")
            rep = run_cli(args, os.path.join(out_dir, "reports", f"vep_{NAMES[a]}_vs_{NAMES[b]}_{rule}"))
            g = rep["groups"][0]
            case = f"{a} vs {b} {rule}"
            row = rec[(rec.A == a) & (rec.B == b) & (rec.rule == rule)]
            if len(row) != 1:
                chk.same(case, "recorded row", "found", "missing")
                continue
            row = row.iloc[0]
            den = g["denominators"]
            for key in ("n_pos", "n_O", "n_U"):
                chk.same(case, key, den[key], int(row[key]))
            chk.same(case, "genes", den["units_in_comparison"], int(row.genes))
            chk.same(case, "tiers_in_O", ",".join(x["tier"] for x in g["tiers"]), row.tiers_in_O)
            chk.same(case, "redraws (s04 never redraws)", g["bootstrap"]["redraws"], 0)
            for key, mine in POINT.items():
                chk.number(case, key, g["point"][mine], row[key], TOL)
            for key in INTERVALS:
                lo, hi = g["ci95"][POINT[key]]
                chk.number(case, key + "_lo", lo, row[key + "_lo"], TOL)
                chk.number(case, key + "_hi", hi, row[key + "_hi"], TOL)
            chk.same(case, "outcome", g["outcome"], row.outcome)
            if i < N_CONFIRMATORY:
                r = ap[(ap.model_A == a) & (ap.model_B == b) & (ap.rule == rule)]
                if len(r) != 1:
                    chk.same(case, "recorded AP row", "found", "missing")
                    continue
                r = r.iloc[0]
                chk.number(case, "AP share", g["ap_share"], r.share, TOL)
                for key in AP_POINT:
                    chk.number(case, key, g["point"][key], r[key], TOL)
                for key in AP_INTERVALS:
                    chk.number(case, key, g["point"][key], r[key], TOL)
                    lo, hi = g["ci95"][key]
                    chk.number(case, key + "_lo", lo, r[key + "_lo"], TOL)
                    chk.number(case, key + "_hi", hi, r[key + "_hi"], TOL)
            print(f"{case}: done", flush=True)
    chk.write(os.path.join(out_dir, "vep_check.tsv"))
    text = chk.report()
    with open(os.path.join(out_dir, "vep_check.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text + "\n")
    print(text)
    return 0 if not chk.failures() else 1


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:]))
