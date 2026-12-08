"""Protein interactions: Extended Data Table 4 and the interaction rows of
Supplementary Table 5, reproduced through the negscope command line.

    python -I validate_ppi.py PPI_RESULTS_DIR AP_PPI_TSV OUT_DIR

PPI_RESULTS_DIR is identification/real_model_ppi/results: target/ (the sampled
pairs and target_summary.json), scores_with_tt/ (the three models' scores) and
analysis_tt_4613624.json (the recorded analysis). AP_PPI_TSV is
ap_posthoc/results/ap_ppi.tsv. OUT_DIR receives the input table
(ppi_input.tsv), one report per comparison (reports/), every compared number
(ppi_check.tsv) and a summary (ppi_check.txt). Needs only numpy.

The input holds the 30,000 sampled pairs: 10,000 positives and 10,000
negatives from each region. Half of the sampled negatives are excluded but
92.04% of the target's are, so W comes from the target's counts:

    negscope compare ppi_input.tsv --label y --score-a SECOND --score-b FIRST
        --eligible eligible --endpoints protein_a protein_b
        --target-counts 2733253 31613886 --bootstrap 2000 --seed 20261118 --ap-share 0.5

The recorded analysis names each comparison first_vs_second with
Delta = AUROC(second) - AUROC(first); the second model is negscope's model A.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # python -I leaves it out
from common import Checks, run_cli  # noqa: E402  (also puts ../src on the import path)

SEED, B, SHARE = 20261118, 2000, 0.5
LABELS = ("positives", "O", "U")
MODELS = {"tuna": "TUnA-R", "dscript": "D-SCRIPT", "tt": "Topsy-Turvy"}
PAIRS = (("tuna", "dscript"), ("tuna", "tt"), ("dscript", "tt"))  # (first, second)
TOL = 1e-12
# recorded key -> negscope key; the recorded A is the first model, negscope's A the second
POINT = {"AUROC_A_O": "AUROC_B_O", "AUROC_A_U": "AUROC_B_U", "AUROC_B_O": "AUROC_A_O",
         "AUROC_B_U": "AUROC_A_U", "AUROC_A_target": "AUROC_B_target", "AUROC_B_target": "AUROC_A_target",
         "Delta_O": "D_O", "Delta_U": "D_U", "Delta_target": "D_target", "G": "regional_term",
         "ratio_target_over_O": "ratio"}
READING = {"reversal": "reversal", "amplification or shrinkage": "ratio",
           "no statement about the order": "no statement about the order"}
AP_POINT = {"AP_A_O": "AP_B_O", "AP_B_O": "AP_A_O", "AP_A_U": "AP_B_U", "AP_B_U": "AP_A_U",
            "AP_A_target": "AP_B_target", "AP_B_target": "AP_A_target"}
AP_INTERVALS = ("dAP_O", "dAP_U", "dAP_target", "G_AP")


def read_pairs(path):
    with open(path, encoding="utf-8") as fh:
        assert fh.readline().rstrip("\n") == "protein_a\tprotein_b"
        return [tuple(line.rstrip("\n").split("\t")) for line in fh if line.strip()]


def read_scores(path):
    out = {}
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        k = head.index("prob")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out[(f[0], f[1])] = float(f[k])
    return out


def build_input(res_dir, path):
    pairs = {lab: read_pairs(os.path.join(res_dir, "target", f"pairs_{lab}.tsv")) for lab in LABELS}
    scores = {m: {} for m in MODELS}
    for m in MODELS:
        for lab in LABELS:
            s = read_scores(os.path.join(res_dir, "scores_with_tt", f"scores_{m}_{lab}.tsv"))
            scores[m][lab] = [s[p] for p in pairs[lab]]
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(["protein_a", "protein_b", "y", "eligible"] + list(MODELS)) + "\n")
        for lab, y, elig in (("positives", "1", ""), ("O", "0", "1"), ("U", "0", "0")):
            for i, (a, b) in enumerate(pairs[lab]):
                vals = [repr(scores[m][lab][i]) for m in MODELS]
                fh.write("\t".join([a, b, y, elig] + vals) + "\n")
    return {lab: len(v) for lab, v in pairs.items()}


def main(res_dir, ap_path, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    chk = Checks("PPI (Extended Data Table 4, Supplementary Table 5)")
    table = os.path.join(out_dir, "ppi_input.tsv")
    n = build_input(res_dir, table)
    target = json.load(open(os.path.join(res_dir, "target", "target_summary.json"), encoding="utf-8"))["target"]
    rec = json.load(open(os.path.join(res_dir, "analysis_tt_4613624.json"), encoding="utf-8"))
    ap_rows = {}
    with open(ap_path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(head, line.rstrip("\n").split("\t")))
            ap_rows[(r["model_A"], r["model_B"])] = r
    for first, second in PAIRS:
        args = [table, "--label", "y", "--score-a", second, "--score-b", first, "--eligible", "eligible",
                "--endpoints", "protein_a", "protein_b",
                "--target-counts", str(target["O_T"]), str(target["U_T"]),
                "--bootstrap", str(B), "--seed", str(SEED), "--ap-share", str(SHARE),
                "--name-a", MODELS[second], "--name-b", MODELS[first]]
        rep = run_cli(args, os.path.join(out_dir, "reports", f"ppi_{second}_minus_{first}"))
        g = rep["groups"][0]
        case = f"{MODELS[second]} - {MODELS[first]}"
        r = rec["comparisons"][f"{first}_vs_{second}"]
        den = g["denominators"]
        chk.number(case, "W (target counts)", g["point"]["W"], target["W_T"], 0.0)
        chk.number(case, "W (recorded analysis)", g["point"]["W"], rec["W"], 0.0)
        for key, lab in (("n_pos", "positives"), ("n_O", "O"), ("n_U", "U")):
            chk.same(case, key, den[key], rec["pairs"][lab])
            chk.same(case, key + " (input)", den[key], n[lab])
        chk.same(case, "proteins", den["units_in_comparison"], rec["proteins"])
        chk.same(case, "replicates", g["bootstrap"]["replicates"], rec["B"])
        chk.same(case, "redraws", g["bootstrap"]["redraws"], rec["redraws"])
        for key, mine in POINT.items():
            chk.number(case, key, g["point"][mine], r["point"][key], TOL)
            lo, hi = g["ci95"][mine]
            chk.number(case, key + "_lo", lo, r["ci95"][key][0], TOL)
            chk.number(case, key + "_hi", hi, r["ci95"][key][1], TOL)
        chk.same(case, "reading", g["reading"], READING[r["reading"]])
        a = ap_rows.get((MODELS[first], MODELS[second]))
        if a is None:
            chk.same(case, "recorded AP row", "found", "missing")
            continue
        chk.number(case, "AP share", g["ap_share"], float(a["share"]), 0.0)
        for key, mine in AP_POINT.items():
            chk.number(case, key, g["point"][mine], float(a[key]), TOL)
        for key in AP_INTERVALS:
            chk.number(case, key, g["point"][key], float(a[key]), TOL)
            lo, hi = g["ci95"][key]
            chk.number(case, key + "_lo", lo, float(a[key + "_lo"]), TOL)
            chk.number(case, key + "_hi", hi, float(a[key + "_hi"]), TOL)
        print(f"{case}: done", flush=True)
    chk.write(os.path.join(out_dir, "ppi_check.tsv"))
    text = chk.report()
    with open(os.path.join(out_dir, "ppi_check.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text + "\n")
    print(text)
    return 0 if not chk.failures() else 1


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:]))
