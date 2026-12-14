"""Score-completion bounds and fixed-region, paired negative-deletion sensitivity.

All quantities here condition on the positive reference set. The ranking metrics
use a common target mix. An omitted score pair may be anywhere relative to the
positive scores, independently for each model. Deletions never create positives.
"""
from fractions import Fraction

import numpy as np

from .metrics import ap_at_share, mixture


def raw_pauc(pos, neg, alpha):
    """Area up to alpha (no chance correction). Interpolate linearly inside ties."""
    dx = neg / neg.sum()
    dy = pos / pos.sum()
    left = np.r_[0., np.cumsum(dx)[:-1]]
    below = np.r_[0., np.cumsum(dy)[:-1]]
    used = np.minimum(dx, np.maximum(0., alpha - left))
    fill = np.divide(used, dx, out=np.zeros_like(dx), where=dx > 0)
    return float(used @ (below + .5 * dy * fill))


def _metrics(blocks, w, share, windows):
    p, o = blocks[:2]
    extra = np.r_[0., p, 0.]
    known = (1 - w) * (o / o.sum())
    # Strictly worse and better placements, outside all observed score levels.
    low, high = np.r_[w, known, 0.], np.r_[0., known, w]
    target = mixture(blocks[1:3], [1 - w, w]) if len(blocks) == 3 else None

    def values(metric):
        r = dict(O=metric(p, o), low=metric(extra, low), high=metric(extra, high))
        if target is not None:
            r["target"] = metric(p, target)
        return r

    res = {}
    if share is not None:
        res["AP"] = values(lambda a, b: ap_at_share(a, b, share))
    for alpha in windows:
        res["pAUC@" + str(alpha)] = values(lambda a, b: raw_pauc(a, b, alpha))
    return res


def _paired_z(cmp, th):
    """Align negative contributions by original unit within each block."""
    p = th.sums(cmp.base)[0]
    credit = (np.cumsum(p) - .5 * p) / p.sum()
    return [credit[g] for _, _, g in th.blocks[1:2 + int(cmp.has_u)]]


def _tails(z):
    s = np.sort(z)
    n = len(s)
    denom = np.arange(1, n + 1)
    # [k] keeps n-k smallest or largest contributions, respectively.
    return (np.cumsum(s) / denom)[::-1], (np.cumsum(s[::-1]) / denom)[::-1]


def _deletion(cmp, w, caps):
    """Sharp separate extrema for row deletions, conditional on fixed W.

    Unlike deleting arbitrary fractions of a weighted row, deletion of whole
    unequal-weight units need not reduce to sorting. Disallow this case.
    """
    for start, end in cmp.bounds[1:2 + int(cmp.has_u)]:
        mass = cmp.base[start:end]
        if mass[0] <= 0 or not np.all(mass == mass[0]):
            raise ValueError("trimming requires equal positive row weights within each negative region")
    a, b = _paired_z(cmp, cmp.th_a), _paired_z(cmp, cmp.th_b)
    lo, hi = _tails(a[0] - b[0])
    if cmp.has_u:
        lu, hu = _tails(a[1] - b[1])

    def ranges(i, j):
        l, h = lo[i], hi[i]
        r = {"O": [l, h], "eligible_only": [(1-w)*l - w, (1-w)*h + w]}
        if cmp.has_u:
            r.update(U=[lu[j], hu[j]],
                     target=[(1-w)*l + w*lu[j], (1-w)*h + w*hu[j]],
                     change=[w*(lu[j] - h), w*(hu[j] - l)])
        return r

    rows = []
    for eo, eu in caps:
        # Interpret a decimal cap such as 0.29 as exactly 29/100.
        i = int(Fraction(str(eo)) * cmp.n_O)
        j = int(Fraction(str(eu)) * cmp.n_U)
        rows.append(dict(cap_O=eo, cap_U=eu, k_O=i, k_U=j if cmp.has_u else None,
                         **ranges(i, j)))
    out = {"curve": rows}
    if cmp.has_u:
        # First *common* cap, including cases of unequal region sizes. Integers
        # in floor(e*n) are computed exactly at each attainable breakpoint.
        def first(name):
            def crosses(i, j):
                l, h = ranges(i, j)[name]
                return l <= 1e-12 and h >= -1e-12
            hits = []
            for den in (cmp.n_O, cmp.n_U):
                left, right = 0, den
                while left < right:
                    mid = (left + right) // 2
                    if crosses(mid*cmp.n_O//den, mid*cmp.n_U//den):
                        right = mid
                    else:
                        left = mid + 1
                if left < den:
                    hits.append(Fraction(left, den))
            if not hits:
                return None
            e = min(hits)
            return dict(cap=float(e), k_O=int(e*cmp.n_O), k_U=int(e*cmp.n_U))
        out["first_loss"] = {k: first(k) for k in ("target", "change")}
    return out


def extend(res, cmp, windows=(), caps=()):
    """Augment a single group. Score bounds are plug-in extrema, not bootstrap CIs."""
    p = res["point"]
    w = p["W"]
    if "D_O" in res["ci95"] and cmp.fixed_w is not None:
        l, h = res["ci95"]["D_O"]
        res["fixed_W_projection"] = [(1-w)*l - w, (1-w)*h + w]
    if windows or cmp.ap_share is not None or caps:
        if any(res["denominators"][k] <= 0 for k in ("weight_pos","weight_O")) or (
                cmp.has_u and res["denominators"]["weight_U"] <= 0):
            raise ValueError("sensitivity analysis requires positive total weight in each observed region and class")
        if not np.isfinite(w):
            raise ValueError("a finite target share is required")
    if windows or cmp.ap_share is not None:
        def compute(th):
            return _metrics(th.sums(cmp.base)[:2+int(cmp.has_u)], w, cmp.ap_share, windows)
        ma, mb = compute(cmp.th_a), compute(cmp.th_b)
        bounds = {}
        for key, a in ma.items():
            b = mb[key]
            d = {"A": a, "B": b, "D_O": a["O"] - b["O"],
                 "lower": a["low"] - b["high"], "upper": a["high"] - b["low"]}
            if "target" in a:
                d["D_target"] = a["target"] - b["target"]
            if key != "AP":
                alpha = float(key.split("@")[1])
                d["W_ceiling"] = min(alpha, .5)
            for field in ("lower", "upper"):
                tol = 1e-12 * (1. if key == "AP" else alpha)
                if abs(d[field]) <= tol:
                    d[field] = 0.
            bounds[key] = d
        res["score_bounds"] = bounds
    if caps:
        res["deletion"] = _deletion(cmp, w, caps)


def parameters(max_fpr, trim):
    def listify(x):
        return () if x is None else ([x] if np.isscalar(x) else list(x))
    windows = tuple(dict.fromkeys(float(x) for x in listify(max_fpr)))
    if any(not 0 < x <= 1 for x in windows):
        raise ValueError("each max_fpr must be in (0, 1]")
    caps = []
    for c in listify(trim):
        pair = (c.split(",") if isinstance(c, str) else listify(c))
        pair = tuple(float(x) for x in pair)
        if len(pair) == 1:
            pair *= 2
        if len(pair) != 2 or any(not 0 <= x < 1 for x in pair):
            raise ValueError("trim needs a common fraction or an O,U pair in [0, 1)")
        if pair not in caps:
            caps.append(pair)
    return windows, tuple(caps)
