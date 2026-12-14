"""One two-model comparison under a negative-eligibility rule.

Notation follows the paper. Negatives are eligible (region O) or excluded
(region U) under the rule; positives are fixed. With Delta = AUROC(A) - AUROC(B),

    Delta_target = (1 - W) Delta_O + W Delta_U          (1)

where W is the target's excluded share of negative mass. AUROC is linear in the
negative mixture, so (1) is an identity. When U has no scores, the target
difference is only known to lie in the identification interval

    [(1 - W) Delta_O - W, (1 - W) Delta_O + W]          (3)

and the sign of Delta_O persists whenever c = |Delta_U - Delta_O| is below
c* = |Delta_O| / W. For 0 <= W < 1, (3) excludes zero, and one model leads on
the target whatever U holds, only if |Delta_O| > W / (1 - W); at equality an
endpoint is zero and a tie is allowed. h is the largest deviation of a within-O
tier's Delta from Delta_O: a reference scale chosen by the analyst, not a bound
on c.

A Comparison holds the rows of one comparison, ordered as positives | O | U with
O sorted by tier, and computes every quantity from one weight vector. The point
estimate uses the base weights; bootstrap replicates multiply them by cluster
counts or by products of endpoint weights.
"""
import numpy as np

from .metrics import Thresholds, ap_at_share, auroc, excludes_zero, mixture, percentile_ci

MISSING = {"", "na", "nan", "none", "null", "n/a", "<na>"}
TRUE = {"1", "1.0", "true", "t", "yes", "y", "o", "eligible"}
FALSE = {"0", "0.0", "false", "f", "no", "n", "u", "excluded"}
POSITIVE = {"1", "1.0", "true", "t", "yes", "y", "pos", "positive"}
NEGATIVE = {"0", "0.0", "false", "f", "no", "n", "neg", "negative"}


class InputError(ValueError):
    """The input cannot define the comparison; the message says why."""


# An endpoint of (3) this close to zero is rounding error. The endpoint is exactly
# zero when |Delta_O| = W / (1 - W), where a tie is allowed but no strict ordering.
ZERO_TOL = 1e-12


def identification_interval(d_o, W, counts=None):
    """Interval (3) for Delta_target, with the excluded-region difference free in [-1, 1].

    With target counts (n_O, n_U) the endpoints are (n_O Delta_O -/+ n_U) / (n_O + n_U),
    which avoids rounding 1 - W. Whichever way W was given, an endpoint within
    ZERO_TOL of zero is set to zero, so the boundary reads as a tie allowed, never as
    a lead. One model leads on every target the model allows only if lo > 0 or hi < 0.
    """
    if counts is not None:
        n_o, n_u = counts
        lo, hi = (n_o * d_o - n_u) / (n_o + n_u), (n_o * d_o + n_u) / (n_o + n_u)
    else:
        lo, hi = (1 - W) * d_o - W, (1 - W) * d_o + W
    return (0.0 if abs(lo) <= ZERO_TOL else lo), (0.0 if abs(hi) <= ZERO_TOL else hi)


def _missing_value(v):
    if v is None:
        return True
    if isinstance(v, str):
        return v.strip().lower() in MISSING
    if isinstance(v, (float, np.floating)):
        return bool(np.isnan(v))
    if isinstance(v, (bool, int, bytes, np.integer, np.bool_)):
        return False
    try:
        return bool(v != v)
    except TypeError:  # pandas.NA cannot be compared
        return True


def _is_missing(values):
    arr = np.asarray(values)
    if arr.dtype.kind in "biu":
        return np.zeros(len(arr), dtype=bool)
    if arr.dtype.kind == "f":
        return np.isnan(arr)
    return np.array([_missing_value(v) for v in arr], dtype=bool)


def _text(values):
    return np.array(["" if _missing_value(v) else str(v).strip() for v in values], dtype=object)


def as_float(values, what):
    """Floats, with missing entries as NaN. Text that is not a number is an error."""
    arr = np.asarray(values)
    if arr.dtype.kind in "biuf":
        return arr.astype(float)
    try:
        return np.asarray(arr, dtype=float)
    except (TypeError, ValueError):
        pass
    out = np.empty(len(arr))
    for i, v in enumerate(arr):
        if _missing_value(v):
            out[i] = np.nan
            continue
        try:
            out[i] = float(v)
        except (TypeError, ValueError):
            raise InputError(f"{what}: {v!r} (row {i + 1}) is not a number") from None
    return out


def as_label(values):
    """1 for positives, 0 for negatives, -1 for anything else (left out and counted)."""
    arr = np.asarray(values)
    if arr.dtype.kind == "b":
        return arr.astype(np.int8)
    if arr.dtype.kind in "iuf":
        f = arr.astype(float)
        return np.where(f == 1, 1, np.where(f == 0, 0, -1)).astype(np.int8)
    t = [str(v).strip().lower() if v is not None else "" for v in arr]
    return np.array([1 if v in POSITIVE else 0 if v in NEGATIVE else -1 for v in t], dtype=np.int8)


def as_eligible(values):
    """True for eligible (O), False for excluded (U); a mask of missing entries."""
    arr = np.asarray(values)
    if arr.dtype.kind == "b":
        return arr.astype(bool), np.zeros(len(arr), dtype=bool)
    if arr.dtype.kind in "iuf":
        f = arr.astype(float)
        missing = np.isnan(f)
        bad = ~missing & (f != 0) & (f != 1)
        if bad.any():
            raise InputError(f"eligibility: {f[bad][0]!r} is not 0 or 1")
        return f == 1, missing
    out, missing = np.zeros(len(arr), dtype=bool), np.zeros(len(arr), dtype=bool)
    for i, v in enumerate(arr):
        if _missing_value(v):
            missing[i] = True
            continue
        t = str(v).strip().lower()
        if t in TRUE:
            out[i] = True
        elif t in FALSE:
            pass
        else:
            raise InputError(f"eligibility: {v!r} (row {i + 1}) is not one of "
                             "1/0, true/false, yes/no, O/U, eligible/excluded")
    return out, missing


def outcome_rule(d_o, d_t, ci_o, ci_t, c):
    """The paper's prespecified four-way label (Methods, variant-effect comparisons).

    reversal if Delta_target has the opposite sign to Delta_O with an interval
    excluding zero; shrinkage if |Delta_target| is at most half of |Delta_O|;
    amplification if Delta_target has the same sign, |Delta_target| exceeds
    |Delta_O| and c exceeds the bootstrap half-width of Delta_O; stable otherwise.
    """
    if np.sign(d_t) != np.sign(d_o) and excludes_zero(ci_t):
        return "reversal"
    if abs(d_t) <= 0.5 * abs(d_o):
        return "shrinkage"
    if np.sign(d_t) == np.sign(d_o) and abs(d_t) > abs(d_o) and c > (ci_o[1] - ci_o[0]) / 2:
        return "amplification"
    return "stable"


def ratio_reading(d_o, d_t, ci_o, ci_t):
    """The reading rule of the paper's interaction test (Methods, released predictors).

    A reversal requires Delta_O and Delta_target of opposite signs with both
    intervals excluding zero; otherwise, if Delta_O's interval excludes zero, the
    ratio Delta_target / Delta_O is reported; otherwise no statement is made.
    """
    if np.sign(d_o) != np.sign(d_t) and excludes_zero(ci_o) and excludes_zero(ci_t):
        return "reversal"
    if excludes_zero(ci_o):
        return "ratio"
    return "no statement about the order"


class Comparison:
    """The rows of one comparison and every quantity computed from a weight vector.

    label, score_a, score_b, eligible: one entry per input row. Rows whose label
    is not 1/0, or that lack a score from either model, are left out and counted;
    every negative that is kept needs an eligibility value.
    weight: optional non-negative weights per row (for example inverse inclusion
    probabilities). Without target_counts or target_w, W is the weighted excluded
    share of the kept negatives.
    target_counts: (eligible, excluded) negative counts of the target; W is then
    held fixed at excluded / (eligible + excluded), also in every replicate.
    target_w: the target's excluded share, when only the share is known.
    tier: optional tier of each eligible negative, for h. Missing tiers are allowed.
    cluster: optional resampling unit of each row. Clusters are drawn from all
    rows of the input, including rows left out of this comparison, so comparisons
    built from one table with one seed share their replicates.
    endpoints: optional pair of arrays naming each row's two entities (for example
    the proteins of a pair). Each entity gets a Poisson(1) weight per replicate and a
    row the product of its entities' weights.
    """

    def __init__(self, label, score_a, score_b, eligible, weight=None, tier=None,
                 cluster=None, endpoints=None, target_counts=None, target_w=None):
        n = len(label)
        for arr, what in ((score_a, "score A"), (score_b, "score B"), (eligible, "eligibility")):
            if len(arr) != n:
                raise InputError(f"{what} has {len(arr)} entries for {n} labels")
        y = as_label(label)
        sa, sb = as_float(score_a, "score A"), as_float(score_b, "score B")
        for s, what in ((sa, "score A"), (sb, "score B")):
            if np.isinf(s).any():
                raise InputError(f"{what}: infinite values; scores must be finite or missing")
        miss_a, miss_b = np.isnan(sa), np.isnan(sb)
        keep = (y >= 0) & ~miss_a & ~miss_b
        elig, elig_missing = as_eligible(eligible)
        neg = keep & (y == 0)
        if (neg & elig_missing).any():
            i = int(np.flatnonzero(neg & elig_missing)[0])
            raise InputError(f"eligibility missing for a scored negative (row {i + 1}); "
                             "every negative needs one")
        pos, o, u = keep & (y == 1), neg & elig, neg & ~elig
        if not pos.any():
            raise InputError("no positives with scores from both models")
        if not o.any():
            raise InputError("no eligible negatives with scores from both models")

        base = np.ones(n) if weight is None else as_float(weight, "weight")
        if weight is not None:
            bad = keep & ~(np.isfinite(base) & (base >= 0))
            if bad.any():
                raise InputError(f"weight: missing, negative or infinite for a kept row "
                                 f"(row {int(np.flatnonzero(bad)[0]) + 1})")

        # positives | O sorted by tier (untiered last) | U
        o_idx = np.flatnonzero(o)
        self.tiers = []
        if tier is not None:
            if len(tier) != n:
                raise InputError(f"tier has {len(tier)} entries for {n} labels")
            t_missing = _is_missing(tier)
            t_text = _text(tier)
            tiered = o_idx[~t_missing[o_idx]]
            names = sorted(set(t_text[tiered]))
            parts = [tiered[t_text[tiered] == nm] for nm in names]
            parts.append(o_idx[t_missing[o_idx]])
            o_idx = np.concatenate(parts)
            self.tiers = [(nm, len(p)) for nm, p in zip(names, parts[:-1])]
            self.n_untiered = int(len(parts[-1]))
        order = np.concatenate([np.flatnonzero(pos), o_idx, np.flatnonzero(u)])
        self.order = order
        P, nO, nU = int(pos.sum()), int(o.sum()), int(u.sum())
        self.n_pos, self.n_O, self.n_U = P, nO, nU
        self.has_u = nU > 0
        blocks = [(0, P), (P, P + nO)] + ([(P + nO, P + nO + nU)] if self.has_u else [])
        self.tier_blocks = []
        a = P
        for nm, m in self.tiers:
            self.tier_blocks.append(len(blocks))
            blocks.append((a, a + m))
            a += m
        self.block_pos, self.block_O = 0, 1
        self.block_U = 2 if self.has_u else None
        self.th_a = Thresholds(sa[order], blocks)
        self.th_b = Thresholds(sb[order], blocks)
        self.base = base[order]
        self.bounds = blocks

        # W
        if target_counts is not None and target_w is not None:
            raise InputError("give target counts or a target W, not both")
        self.target_counts = None
        if target_counts is not None:
            n_elig, n_excl = (float(x) for x in target_counts)
            if not np.isfinite(n_elig + n_excl) or n_elig < 0 or n_excl < 0 or n_elig + n_excl <= 0:
                raise InputError("target counts must be non-negative and not both zero")
            if n_elig == 0:
                raise InputError("the target has no eligible negatives (W = 1): Delta_O is undefined")
            self.target_counts = (n_elig, n_excl)
            self.fixed_w = n_excl / (n_elig + n_excl)
            self.w_source = "target counts"
        elif target_w is not None:
            w = float(target_w)
            if not 0 <= w < 1:
                raise InputError("target W must be in [0, 1)")
            self.fixed_w = w
            self.w_source = "given target share"
        else:
            self.fixed_w = None
            self.w_source = "weighted rows" if weight is not None else "rows"

        # resampling units, from every input row
        self.scheme = None
        if cluster is not None and endpoints is not None:
            raise InputError("give clusters or endpoints, not both")
        if cluster is not None:
            if len(cluster) != n:
                raise InputError(f"cluster has {len(cluster)} entries for {n} labels")
            if _is_missing(cluster).any():
                raise InputError("cluster: missing values; every row needs a cluster")
            uniq, inv = np.unique(np.asarray(cluster), return_inverse=True)
            self.scheme, self.G = "cluster", len(uniq)
            self.cidx = inv[order]
            self.n_units_used = int(len(np.unique(self.cidx)))
        elif endpoints is not None:
            e1, e2 = (np.asarray(e) for e in endpoints)
            if len(e1) != n or len(e2) != n:
                raise InputError("each endpoint column needs one entry per row")
            if _is_missing(e1).any() or _is_missing(e2).any():
                raise InputError("endpoints: missing values; every row needs both entities")
            uniq = np.unique(np.concatenate([e1, e2]))
            index = {v: i for i, v in enumerate(uniq.tolist())}
            self.scheme, self.G = "endpoints", len(uniq)
            self.e1 = np.array([index[v] for v in e1.tolist()], dtype=np.int64)[order]
            self.e2 = np.array([index[v] for v in e2.tolist()], dtype=np.int64)[order]
            self.n_units_used = int(len(np.unique(np.concatenate([self.e1, self.e2]))))

        neg_w = self.base[P:]
        self.denominators = {
            "rows_in_input": n,
            "rows_used": int(len(order)),
            "other_label": int((y < 0).sum()),
            "missing_score_A_only": int(((y >= 0) & miss_a & ~miss_b).sum()),
            "missing_score_B_only": int(((y >= 0) & miss_b & ~miss_a).sum()),
            "missing_both_scores": int(((y >= 0) & miss_a & miss_b).sum()),
            "n_pos": P, "n_O": nO, "n_U": nU,
            "weight_pos": float(self.base[:P].sum()),
            "weight_O": float(self.base[P:P + nO].sum()),
            "weight_U": float(self.base[P + nO:].sum()),
            "W_rows": nU / (nO + nU),
            "W_weighted_rows": float(self.base[P + nO:].sum() / neg_w.sum()) if neg_w.sum() > 0 else np.nan,
            "target_eligible": None if self.target_counts is None else self.target_counts[0],
            "target_excluded": None if self.target_counts is None else self.target_counts[1],
            "W_used_source": self.w_source,
        }
        if self.scheme:
            self.denominators.update(resampling_units=self.scheme, units_in_input=self.G,
                                     units_in_comparison=self.n_units_used)
        # Delta_O as sampled, for the second term of (2) when target weights are given
        self.unit_D_O = None
        if weight is not None:
            ones = np.ones(len(order))
            sa_, sb_ = self.th_a.sums(ones), self.th_b.sums(ones)
            self.unit_D_O = auroc(sa_[0], sa_[1]) - auroc(sb_[0], sb_[1])
        self.ap_share = None

    def positive_share(self):
        """The positive share of the comparison's scored rows (the default share for AP)."""
        return self.n_pos / (self.n_pos + self.n_O + self.n_U)

    def stats(self, w):
        sa, sb = self.th_a.sums(w), self.th_b.sums(w)
        pa, oa, pb, ob = sa[0], sa[1], sb[0], sb[1]
        so = oa.sum()
        if self.has_u:
            ua, ub = sa[2], sb[2]
            su = ua.sum()
        else:
            su = 0.0
        if self.fixed_w is not None:
            W = self.fixed_w
        else:
            W = su / (so + su) if so + su > 0 else np.nan
        r = {"W": W}
        a_o, b_o = auroc(pa, oa), auroc(pb, ob)
        d_o = a_o - b_o
        r.update(AUROC_A_O=a_o, AUROC_B_O=b_o, D_O=d_o)
        r["id_lo"], r["id_hi"] = identification_interval(d_o, W, self.target_counts)
        r["c_star"] = abs(d_o) / W if W > 0 else np.nan
        if self.has_u:
            a_u, b_u = auroc(pa, ua), auroc(pb, ub)
            d_u = a_u - b_u
            d_t = (1 - W) * d_o + W * d_u
            r.update(AUROC_A_U=a_u, AUROC_B_U=b_u, D_U=d_u,
                     AUROC_A_target=(1 - W) * a_o + W * a_u, AUROC_B_target=(1 - W) * b_o + W * b_u,
                     D_target=d_t, regional_term=d_t - d_o, c=abs(d_u - d_o),
                     ratio=d_t / d_o if d_o != 0 else np.nan)
        if self.tier_blocks:
            hs = [abs(auroc(pa, sa[k]) - auroc(pb, sb[k]) - d_o) for k in self.tier_blocks if sa[k].sum() > 0]
            r["h"] = max(hs) if hs else np.nan
        if self.ap_share is not None:
            s = self.ap_share
            r["AP_A_O"], r["AP_B_O"] = ap_at_share(pa, oa, s), ap_at_share(pb, ob, s)
            r["dAP_O"] = r["AP_A_O"] - r["AP_B_O"]
            if self.has_u:
                r["AP_A_U"], r["AP_B_U"] = ap_at_share(pa, ua, s), ap_at_share(pb, ub, s)
                r["dAP_U"] = r["AP_A_U"] - r["AP_B_U"]
                ta, tb = mixture([oa, ua], [1 - W, W]), mixture([ob, ub], [1 - W, W])
                r["AP_A_target"] = np.nan if ta is None else ap_at_share(pa, ta, s)
                r["AP_B_target"] = np.nan if tb is None else ap_at_share(pb, tb, s)
                r["dAP_target"] = r["AP_A_target"] - r["AP_B_target"]
                r["G_AP"] = r["dAP_target"] - r["dAP_O"]
        return r

    def point(self):
        return self.stats(self.base)

    def _multiplier(self, rng):
        if self.scheme == "cluster":
            cnt = np.bincount(rng.integers(0, self.G, self.G), minlength=self.G).astype(float)
            return cnt[self.cidx]
        om = rng.poisson(1.0, self.G).astype(float)
        return om[self.e1] * om[self.e2]

    def replicates(self, n_rep, rng, max_redraws=None):
        """Replicate statistics as a dict of arrays, and the number of redraws.

        A replicate in which the positives, O or a measured U receive no weight is
        drawn again and counted; tiers that receive no weight drop out of h.
        """
        if self.scheme is None:
            raise InputError("bootstrap intervals need clusters or endpoints")
        max_redraws = 100 * n_rep if max_redraws is None else max_redraws
        must = [self.bounds[self.block_pos], self.bounds[self.block_O]]
        if self.has_u:
            must.append(self.bounds[self.block_U])
        rows, redraws = [], 0
        while len(rows) < n_rep:
            w = self.base * self._multiplier(rng)
            if min(w[a:b].sum() for a, b in must) == 0:
                redraws += 1
                if redraws > max_redraws:
                    raise InputError(f"more than {max_redraws} redraws: too few resampling units")
                continue
            rows.append(self.stats(w))
        keys = rows[0].keys()
        return {k: np.array([r[k] for r in rows], dtype=float) for k in keys}, redraws


def summarize(point, reps):
    """Point values, 95% percentile intervals and derived labels for one comparison."""
    ci = {k: percentile_ci(v) for k, v in reps.items()} if reps is not None else {}
    out = {"point": point, "ci95": ci}
    if "D_target" in point:
        out["sign_persists"] = bool(np.sign(point["D_target"]) == np.sign(point["D_O"]) != 0)
    if reps is not None and "D_target" in point:
        out["outcome"] = outcome_rule(point["D_O"], point["D_target"], ci["D_O"], ci["D_target"], point["c"])
        out["reading"] = ratio_reading(point["D_O"], point["D_target"], ci["D_O"], ci["D_target"])
    return out


def run(cols, *, target_counts=None, target_w=None, bootstrap=0, seed=1, ap_share=None,
        rng=None, group_seed=None, windows=(), caps=()):
    """One comparison from a dict of columns; returns a result dict.

    cols: label, score_a, score_b, eligible and optionally weight, tier, cluster,
    endpoints (a pair). ap_share: None (no AP), "rows" (the positive share of the
    scored rows) or a number in (0, 1).
    """
    cmp_ = Comparison(cols["label"], cols["score_a"], cols["score_b"], cols["eligible"],
                      weight=cols.get("weight"), tier=cols.get("tier"), cluster=cols.get("cluster"),
                      endpoints=cols.get("endpoints"), target_counts=target_counts, target_w=target_w)
    if ap_share is not None:
        share = cmp_.positive_share() if ap_share == "rows" else float(ap_share)
        if not 0 < share < 1:
            raise InputError("the AP positive share must be strictly between 0 and 1")
        cmp_.ap_share = share
    point = cmp_.point()
    reps, redraws = None, None
    if bootstrap:
        if rng is None:
            rng = np.random.default_rng(seed if group_seed is None else group_seed)
        reps, redraws = cmp_.replicates(int(bootstrap), rng)
    res = summarize(point, reps)
    den = dict(cmp_.denominators)
    den["W_used"] = point["W"]
    res["denominators"] = den
    res["tiers"] = [{"tier": nm, "n_O": m} for nm, m in cmp_.tiers]
    if cmp_.tiers:
        res["n_O_untiered"] = cmp_.n_untiered
    res["ap_share"] = cmp_.ap_share
    res["unit_D_O"] = cmp_.unit_D_O
    if reps is not None:
        res["bootstrap"] = {"replicates": int(bootstrap), "redraws": int(redraws),
                            "scheme": cmp_.scheme}
    res["_reps"] = reps
    from .sensitivity import extend
    try:
        extend(res, cmp_, windows, caps)
    except ValueError as exc:
        raise InputError(str(exc)) from None
    return res


def mean_over_groups(results):
    """Means of point values over groups, with intervals from replicate-wise means.

    Replicate b of every group enters replicate b of the mean, as in the paper's
    split means. Keys present in every group are averaged.
    """
    keys = [k for k in results[0]["point"] if all(k in r["point"] for r in results)]
    point = {k: float(np.mean([r["point"][k] for r in results])) for k in keys}
    out = {"point": point, "ci95": {}}
    if all(r.get("_reps") is not None for r in results):
        n = {len(next(iter(r["_reps"].values()))) for r in results}
        if len(n) == 1:
            for k in keys:
                m = np.mean(np.vstack([r["_reps"][k] for r in results]), axis=0)
                out["ci95"][k] = percentile_ci(m)
    signs = [np.sign(r["point"]["D_target"]) == np.sign(r["point"]["D_O"]) != 0
             for r in results if "D_target" in r["point"]]
    if signs:
        out["sign_persists"] = f"{int(sum(signs))}/{len(signs)}"
    return out
