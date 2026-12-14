"""Command line: negscope compare FILE ... | negscope selftest"""
import argparse
import os
import sys

from . import __version__
from .analysis import compare
from .core import InputError
from .table import read_columns

EPILOG = """\
Example (a benchmark's eligible negatives plus a scored sample of excluded ones):

  negscope compare scores.tsv --label y --score-a model_a --score-b model_b \\
      --eligible eligible --cluster gene --out report

Delta = AUROC(A) - AUROC(B). Without scored excluded negatives, give the target's
negative counts (--target-counts ELIGIBLE EXCLUDED) to obtain the identification
interval and c*. Reports are written to PREFIX.md, PREFIX.tsv and PREFIX.json.
"""


def say(text, stream=None):
    """Write text and a newline; fall back to UTF-8 bytes on consoles that cannot encode it."""
    stream = sys.stdout if stream is None else stream
    try:
        stream.write(text + "\n")
    except UnicodeEncodeError:
        stream.flush()
        stream.buffer.write((text + "\n").encode("utf-8"))
        stream.buffer.flush()


def parser():
    p = argparse.ArgumentParser(prog="negscope", description="Which model comparisons does a negative-"
                                "eligibility rule leave open? Pooled AUROC with fixed positives.",
                                formatter_class=argparse.RawDescriptionHelpFormatter, epilog=EPILOG)
    p.add_argument("--version", action="version", version=f"negscope {__version__}")
    sub = p.add_subparsers(dest="command", required=True)
    c = sub.add_parser("compare", help="compare two models' scores on one table",
                       formatter_class=argparse.RawDescriptionHelpFormatter, epilog=EPILOG)
    c.add_argument("table", help="CSV or TSV (optionally .gz); Parquet if pandas is installed")
    g = c.add_argument_group("columns")
    g.add_argument("--label", required=True, help="1 for positives, 0 for negatives; other rows are left out")
    g.add_argument("--score-a", required=True, help="scores of model A (higher = more likely positive)")
    g.add_argument("--score-b", required=True, help="scores of model B")
    g.add_argument("--eligible", required=True,
                   help="for negatives: 1/true/O if the rule keeps it, 0/false/U if it excludes it")
    g.add_argument("--weight", help="non-negative row weights, e.g. inverse inclusion probabilities")
    g.add_argument("--tier", help="tier of each eligible negative, for the within-O scale h")
    g.add_argument("--by", help="compare each group (e.g. a split) on its own and add their means")
    t = c.add_argument_group("excluded share W (default: from the scored rows)")
    t.add_argument("--target-counts", nargs=2, type=float, metavar=("ELIGIBLE", "EXCLUDED"),
                   help="the target's numbers of eligible and excluded negatives; W is held fixed")
    t.add_argument("--target-w", type=float, help="the target's excluded share, if only the share is known")
    r = c.add_argument_group("intervals")
    u = r.add_mutually_exclusive_group()
    u.add_argument("--cluster", help="resampling unit of each row (e.g. gene or protein)")
    u.add_argument("--endpoints", nargs=2, metavar=("COL1", "COL2"),
                   help="two entity columns; each entity gets a Poisson(1) weight, a row their product")
    r.add_argument("--bootstrap", type=int, help="replicates (default 2000 when units are given; 0 = none)")
    r.add_argument("--seed", type=int, default=1, help="random seed (default 1)")
    a = c.add_argument_group("average precision")
    a.add_argument("--ap", action="store_true", help="add AP at the positive share of the scored rows")
    a.add_argument("--ap-share", type=float, help="add AP at this positive share")
    a.add_argument("--max-fpr", type=float, action="append", help="raw partial ROC area up to this FPR (repeatable)")
    a.add_argument("--trim", action="append", metavar="CAP", help="AUROC deletion cap, e.g. 0.05 or 0.01,0.05 for O,U (repeatable)")
    o = c.add_argument_group("output")
    o.add_argument("--name-a", help="display name of model A (default: its column)")
    o.add_argument("--name-b", help="display name of model B")
    o.add_argument("--sep", help="field separator (default: from the file extension)")
    o.add_argument("--out", metavar="PREFIX", help="write PREFIX.md, PREFIX.tsv and PREFIX.json")
    sub.add_parser("selftest", help="run the built-in checks")
    return p


def main(argv=None):
    args = parser().parse_args(argv)
    if args.command == "selftest":
        from .selftest import run_all
        return run_all()
    try:
        if args.target_counts is not None and args.target_w is not None:
            raise InputError("give --target-counts or --target-w, not both")
        cols = [args.label, args.score_a, args.score_b, args.eligible, args.weight, args.tier,
                args.cluster, args.by] + (list(args.endpoints) if args.endpoints else [])
        data, n = read_columns(args.table, cols, sep=args.sep)
        if n == 0:
            raise InputError(f"{args.table} has no rows")
        units = args.cluster or args.endpoints
        boot = args.bootstrap if args.bootstrap is not None else (2000 if units else 0)
        if boot and not units:
            raise InputError("--bootstrap needs --cluster or --endpoints")
        ap = args.ap_share if args.ap_share is not None else ("rows" if args.ap else None)
        res = compare(data, label=args.label, score_a=args.score_a, score_b=args.score_b,
                      eligible=args.eligible, weight=args.weight, tier=args.tier, cluster=args.cluster,
                      endpoints=tuple(args.endpoints) if args.endpoints else None, by=args.by,
                      target_counts=args.target_counts, target_w=args.target_w, bootstrap=boot,
                      seed=args.seed, ap_share=ap, name_a=args.name_a or args.score_a,
                      name_b=args.name_b or args.score_b, source=os.path.basename(args.table),
                      max_fpr=args.max_fpr, trim=args.trim)
    except (InputError, OSError) as e:
        say(f"negscope: {e}", sys.stderr)
        return 2
    md = res.to_markdown()
    if args.out:
        for ext, text in ((".md", md), (".tsv", res.to_tsv()), (".json", res.to_json())):
            with open(args.out + ext, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(text)
        say(f"wrote {args.out}.md, {args.out}.tsv and {args.out}.json")
    else:
        say(md.rstrip("\n"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
