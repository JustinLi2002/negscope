"""Weighted AUROC and average precision for fixed scores and many weight vectors.

Items are grouped by distinct score, highest score first; tied items form one
threshold. Every quantity is computed from per-threshold sums of positive and
negative weight, so one sort per model serves every bootstrap replicate.

The functions below are copied without change from the post hoc AP check of the
paper (identification_retarget/ap_posthoc/scripts/ap_core.py, SHA-256
e100dc4f7a67a6242fd8c94a21c0e272f604cb23c01e51a469c1c101187fb84e), where they
reproduced the reported AUROC values of all three domains before any AP was
computed. Only this docstring and the module's self-test, which moved to the
test suite, differ.
"""
import numpy as np


class Thresholds:
    """Distinct-score groups for one model, with items stored in contiguous blocks.

    scores: 1-d array over all items; blocks: list of (start, stop) index ranges,
    for example positives, O negatives and U negatives.
    """

    def __init__(self, scores, blocks):
        s = np.asarray(scores, dtype=float)
        if s.ndim != 1 or not len(s) or not np.isfinite(s).all():
            raise ValueError("scores must be a non-empty, finite 1-d array")
        uniq, inv = np.unique(s, return_inverse=True)
        self.n = len(uniq)
        group = (self.n - 1) - inv  # 0 = highest score
        self.blocks = [(a, b, group[a:b]) for a, b in blocks]

    def sums(self, w):
        """Per-threshold weight sums of each block; w is aligned with the scores."""
        return [np.bincount(g, weights=w[a:b], minlength=self.n) for a, b, g in self.blocks]


def auroc(pw, nw):
    """AUROC from per-threshold positive and negative weights; ties earn half credit."""
    P, N = pw.sum(), nw.sum()
    if P <= 0 or N <= 0:
        return np.nan
    above = np.cumsum(pw) - pw  # positive weight strictly above each threshold
    return float(np.dot(nw, above + 0.5 * pw) / (P * N))


def average_precision(pw, nw):
    """Non-interpolated average precision, as scikit-learn's average_precision_score."""
    P = pw.sum()
    if P <= 0:
        return np.nan
    tp, fp = np.cumsum(pw), np.cumsum(nw)
    precision = np.divide(tp, tp + fp, out=np.zeros_like(tp), where=pw > 0)
    return float(np.dot(pw, precision) / P)


def at_share(pw, nw, share):
    """Negative weights rescaled so that positives carry `share` of the total weight.

    Returns None when either class has no weight (the population is empty).
    """
    P, N = pw.sum(), nw.sum()
    if P <= 0 or N <= 0:
        return None
    return nw * (P * (1.0 - share) / share / N)


def ap_at_share(pw, nw, share):
    v = at_share(pw, nw, share)
    return np.nan if v is None else average_precision(pw, v)


def mixture(parts, fractions):
    """Negative weights mixing regions at fixed fractions of the negative weight.

    Each region is first normalized to total weight 1. Returns None if a region with
    a positive fraction is empty.
    """
    out = None
    for nw, f in zip(parts, fractions):
        if f == 0:
            continue
        N = nw.sum()
        if N <= 0:
            return None
        term = nw * (f / N)
        out = term if out is None else out + term
    return out


def percentile_ci(x):
    x = np.asarray(x, dtype=float)
    if np.isnan(x).all():
        return [np.nan, np.nan]
    lo, hi = np.nanpercentile(x, [2.5, 97.5])
    return [float(lo), float(hi)]


def excludes_zero(ci):
    return bool(ci[0] > 0 or ci[1] < 0)
