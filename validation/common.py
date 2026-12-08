"""Helpers shared by the validation scripts.

Each script builds an input table from one domain's archived data, runs the
negscope command line on it once per comparison (in this process, through
negscope.cli.main, exactly as `negscope compare ...` would run), reads the JSON
report and sets every number against the value recorded when the paper's tables
were made.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, os.pardir, "src"))
if SRC not in sys.path:
    sys.path.insert(0, SRC)

from negscope import __version__, cli  # noqa: E402

MINUS = "−"


def run_cli(args, prefix):
    """negscope compare ARGS --out PREFIX; returns the JSON report as a dict."""
    os.makedirs(os.path.dirname(prefix), exist_ok=True)
    code = cli.main(["compare", *args, "--out", prefix])
    if code != 0:
        raise SystemExit(f"negscope compare exited with code {code}: {' '.join(args)}")
    with open(prefix + ".json", encoding="utf-8") as fh:
        return json.load(fh)


def fmt(x, spec):
    """Format as in the paper's tables: U+2212 for minus."""
    return format(x, spec).replace("-", MINUS)


class Checks:
    """Computed values set against recorded ones, one row per number.

    number(): |negscope - recorded| <= tol * scale, with scale 1 (absolute),
    |recorded| (relative, for values recorded with few digits) or the width of the
    recorded interval (for bootstrap intervals drawn from another random stream).
    same(): exact equality (counts, labels, displayed strings).
    """

    def __init__(self, domain):
        self.domain = domain
        self.rows = []

    def number(self, case, quantity, got, want, tol, measure="absolute", scale=1.0):
        got = math.nan if got is None else float(got)
        want = float(want)
        if measure == "relative":
            scale = abs(want) if want != 0 else 1.0
        value = abs(got - want) / scale
        ok = (math.isnan(got) and math.isnan(want)) or value <= tol
        self.rows.append(dict(case=case, quantity=quantity, negscope=repr(got), recorded=repr(want),
                              measure=measure, value=value, tolerance=tol, ok=ok))
        return ok

    def same(self, case, quantity, got, want):
        ok = got == want
        self.rows.append(dict(case=case, quantity=quantity, negscope=str(got), recorded=str(want),
                              measure="equal", value=math.nan, tolerance=math.nan, ok=ok))
        return ok

    def failures(self):
        return [r for r in self.rows if not r["ok"]]

    def by_measure(self):
        out = {}
        for r in self.rows:
            d = out.setdefault(r["measure"], {"checks": 0, "failed": 0, "max": 0.0, "tolerance": 0.0})
            d["checks"] += 1
            if not math.isnan(r["tolerance"]):
                d["tolerance"] = max(d["tolerance"], r["tolerance"])
            d["failed"] += 0 if r["ok"] else 1
            if not math.isnan(r["value"]):
                d["max"] = max(d["max"], r["value"])
        return out

    def write(self, path):
        cols = ["case", "quantity", "negscope", "recorded", "measure", "value", "tolerance", "ok"]
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in self.rows:
                fh.write("\t".join("" if isinstance(r[c], float) and math.isnan(r[c]) else str(r[c])
                                   for c in cols) + "\n")

    def report(self):
        lines = [f"{self.domain}: {len(self.rows)} checks, {len(self.failures())} failed "
                 f"(negscope {__version__})"]
        for m, d in self.by_measure().items():
            if m == "equal":
                lines.append(f"  equal      {d['checks']:5d} checks, {d['failed']} failed")
            else:
                lines.append(f"  {m:10s} {d['checks']:5d} checks, {d['failed']} failed, "
                             f"largest {d['max']:.3g} (tolerance at most {d['tolerance']:g})")
        for r in self.failures()[:40]:
            lines.append(f"  FAILED {r['case']} {r['quantity']}: negscope {r['negscope']} "
                         f"recorded {r['recorded']} ({r['measure']} {r['value']:.3g})")
        return "\n".join(lines)
