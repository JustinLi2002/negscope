"""The Python entry point: compare two models' scores under a negative-eligibility rule."""
import json
import math

import numpy as np

from . import report
from .core import InputError, _is_missing, _text, mean_over_groups, run


def _sorted_groups(values):
    missing = _is_missing(values)
    if missing.any():
        raise InputError("group column: missing values; every row needs a group")
    text = _text(values)
    names = sorted(set(text.tolist()))
    try:
        names = sorted(names, key=float)
    except ValueError:
        pass
    return [(nm, np.flatnonzero(text == nm)) for nm in names]


def compare(table=None, *, label, score_a, score_b, eligible, weight=None, tier=None,
            cluster=None, endpoints=None, by=None, target_counts=None, target_w=None,
            bootstrap=0, seed=1, ap_share=None, name_a=None, name_b=None, source=None,
            max_fpr=None, trim=None):
    """Compare model A with model B; Delta = AUROC(A) - AUROC(B).

    Each column argument is a column name of `table` (any mapping or data frame
    indexed by column name) or an array with one entry per row. `endpoints` is a
    pair of columns. With `by`, every group (for example a split) is compared on
    its own and the result adds means over groups, with intervals from
    replicate-wise means. A single comparison draws its replicates from
    numpy.random.default_rng(seed); the k-th group of several (in sorted order)
    from default_rng([seed, k]).

    ap_share: None for no average precision, "rows" for the positive share of the
    scored rows, or a number in (0, 1).
    max_fpr: a cutoff or list for raw partial areas. trim: common caps such as
    [0.01, 0.05], or region-specific pairs such as [(0.01, 0.03)].
    """
    def col(x, what):
        if x is None:
            return None
        if isinstance(x, str):
            if table is None:
                raise InputError(f"column name {x!r} given without a table")
            x = table[x]
        arr = np.asarray(x)
        if arr.ndim != 1:
            raise InputError(f"{what}: expected one value per row")
        return arr

    cols = {"label": col(label, "label"), "score_a": col(score_a, "score A"), "score_b": col(score_b, "score B"),
            "eligible": col(eligible, "eligibility"), "weight": col(weight, "weight"), "tier": col(tier, "tier"),
            "cluster": col(cluster, "cluster"),
            "endpoints": None if endpoints is None else (col(endpoints[0], "endpoint 1"),
                                                         col(endpoints[1], "endpoint 2"))}
    groups_col = col(by, "group")
    n = len(cols["label"])
    for key, v in list(cols.items()) + [("group", groups_col)]:
        for arr in (() if v is None else v if key == "endpoints" else (v,)):
            if len(arr) != n:
                raise InputError(f"{key} has {len(arr)} entries for {n} labels")
    groups = [(None, np.arange(n))] if by is None else _sorted_groups(groups_col)
    from .sensitivity import parameters
    try:
        windows, caps = parameters(max_fpr, trim)
    except (ValueError, TypeError) as exc:
        raise InputError(str(exc)) from None
    results = []
    for k, (gname, idx) in enumerate(groups):
        sub = {}
        for key, v in cols.items():
            if v is None:
                sub[key] = None
            elif key == "endpoints":
                sub[key] = (v[0][idx], v[1][idx])
            else:
                sub[key] = v[idx]
        try:
            res = run(sub, target_counts=target_counts, target_w=target_w, bootstrap=bootstrap,
                      seed=seed, ap_share=ap_share, group_seed=seed if by is None else [seed, k],
                      windows=windows, caps=caps)
        except InputError as e:
            if gname is None:
                raise
            raise InputError(f"group {gname!r}: {e}") from None
        res["group"] = gname
        results.append(res)
    summary = mean_over_groups(results) if len(results) > 1 else None
    meta = {
        "name_a": name_a or (score_a if isinstance(score_a, str) else "A"),
        "name_b": name_b or (score_b if isinstance(score_b, str) else "B"),
        "columns": {k: (v if isinstance(v, str) or v is None else "<array>")
                    for k, v in dict(label=label, score_a=score_a, score_b=score_b, eligible=eligible,
                                     weight=weight, tier=tier, cluster=cluster, by=by).items()},
        "endpoints": list(endpoints) if endpoints is not None and all(isinstance(e, str) for e in endpoints)
        else ("<arrays>" if endpoints is not None else None),
        "target_counts": None if target_counts is None else [float(x) for x in target_counts],
        "target_w": target_w, "bootstrap": int(bootstrap or 0), "seed": seed,
        "ap_share_option": ap_share, "source": source,
    }
    if windows:
        meta["max_fpr"] = windows
    if caps:
        meta["trim"] = caps
    return Result(results, summary, meta)


def _clean(x):
    if isinstance(x, dict):
        return {k: _clean(v) for k, v in x.items() if not k.startswith("_")}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if isinstance(x, (np.floating, float)):
        return None if math.isnan(x) else float(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


class Result:
    """Results of one call: a list of per-group results and, for several groups, their means."""

    def __init__(self, groups, summary, meta):
        self.groups, self.summary, self.meta = groups, summary, meta

    def __getitem__(self, k):
        """The point value of a quantity for a single comparison, e.g. result['D_O']."""
        if len(self.groups) != 1:
            raise KeyError("several groups: use .groups or .summary")
        return self.groups[0]["point"][k]

    def to_dict(self):
        return _clean({"negscope_version": report.version(), "meta": self.meta,
                       "groups": self.groups, "mean_over_groups": self.summary})

    def to_json(self, **kw):
        return json.dumps(self.to_dict(), indent=1, **kw)

    def to_markdown(self):
        return report.markdown(self)

    def to_tsv(self):
        return report.tsv(self)
