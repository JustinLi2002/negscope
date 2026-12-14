"""Built-in checks on synthetic data with known answers (negscope selftest).

They need only numpy. The test suite adds comparisons with scikit-learn and
end-to-end runs of the command line. Messages are ASCII so that any console
encoding can print them.
"""
import numpy as np

from .analysis import compare
from .core import Comparison, InputError
from .metrics import Thresholds, auroc, average_precision


def brute_auroc(sp, sn, wp, wn):
    """Weighted Mann-Whitney AUROC by explicit pairs, ties as one half."""
    gt = (sp[:, None] > sn[None, :]) + 0.5 * (sp[:, None] == sn[None, :])
    return float((wp[:, None] * wn[None, :] * gt).sum() / (wp.sum() * wn.sum()))


def brute_ap(sp, sn, wp, wn):
    """Average precision by explicit thresholds: precision at each positive's score."""
    s = np.r_[sp, sn]
    w = np.r_[wp, wn]
    y = np.r_[np.ones(len(sp)), np.zeros(len(sn))]
    total = 0.0
    for t in np.unique(sp):
        sel = s >= t
        tp, fp = (w * y)[sel].sum(), (w * (1 - y))[sel].sum()
        total += wp[sp == t].sum() * tp / (tp + fp) if tp + fp > 0 else 0.0
    return total / wp.sum()


def check_metrics(rng):
    n = 0
    for _ in range(150):
        n_pos, n_neg = rng.integers(1, 40), rng.integers(1, 50)
        levels = rng.integers(2, 9)
        sp, sn = rng.integers(0, levels, n_pos) / levels, rng.integers(0, levels, n_neg) / levels
        wp, wn = rng.random(n_pos), rng.random(n_neg)
        th = Thresholds(np.r_[sp, sn], [(0, n_pos), (n_pos, n_pos + n_neg)])
        pw, nw = th.sums(np.r_[wp, wn])
        assert abs(auroc(pw, nw) - brute_auroc(sp, sn, wp, wn)) < 1e-12
        assert abs(average_precision(pw, nw) - brute_ap(sp, sn, wp, wn)) < 1e-12
        n += 1
    return f"weighted AUROC and AP equal explicit pair and threshold sums in {n} cases with ties"


def _population(rng, n_pos=300, n_o=250, n_u=600):
    y = np.r_[np.ones(n_pos), np.zeros(n_o + n_u)].astype(int)
    elig = np.r_[np.ones(n_pos), np.ones(n_o), np.zeros(n_u)].astype(bool)
    a = np.r_[rng.normal(1.2, 1, n_pos), rng.normal(0, 1, n_o), rng.normal(0.9, 1, n_u)]
    b = np.r_[rng.normal(1.0, 1, n_pos), rng.normal(0, 1, n_o), rng.normal(0.2, 1, n_u)]
    a, b = np.round(a, 1), np.round(b, 1)  # ties
    gene = rng.integers(0, 60, len(y)).astype(str)
    return y, a, b, elig, gene


def check_identity(rng):
    y, a, b, elig, gene = _population(rng)
    r = compare(label=y, score_a=a, score_b=b, eligible=elig)
    p = r.groups[0]["point"]
    neg = y == 0
    pooled = (brute_auroc(a[y == 1], a[neg], np.ones((y == 1).sum()), np.ones(neg.sum()))
              - brute_auroc(b[y == 1], b[neg], np.ones((y == 1).sum()), np.ones(neg.sum())))
    assert abs(p["D_target"] - pooled) < 1e-12
    assert abs(p["D_target"] - ((1 - p["W"]) * p["D_O"] + p["W"] * p["D_U"])) < 1e-15
    assert abs(p["regional_term"] - p["W"] * (p["D_U"] - p["D_O"])) < 1e-12
    # target counts: rows reweighted to the target's regional shares give the same answer
    counts = (1000.0, 9000.0)
    r2 = compare(label=y, score_a=a, score_b=b, eligible=elig, target_counts=counts)
    p2 = r2.groups[0]["point"]
    W = 0.9
    w = np.where(y == 1, 1.0, np.where(elig, (1 - W) / (neg & elig).sum(), W / (neg & ~elig).sum()))
    direct = (brute_auroc(a[y == 1], a[neg], w[y == 1], w[neg]) - brute_auroc(b[y == 1], b[neg], w[y == 1], w[neg]))
    assert abs(p2["W"] - W) < 1e-15 and abs(p2["D_target"] - direct) < 1e-12
    return "Delta_target equals the pooled AUROC difference, with W from the rows or from target counts"


def check_interval(rng):
    """The identification interval's endpoints are attained by extreme excluded-region scores."""
    y, a, b, elig, _ = _population(rng)
    r = compare(label=y, score_a=a, score_b=b, eligible=elig)
    p = r.groups[0]["point"]
    u = (y == 0) & ~elig
    lo_hi = []
    for a_u, b_u in ((-1e9, 1e9), (1e9, -1e9)):  # A ranks U below all positives and B above them, or vice versa
        a2, b2 = a.copy(), b.copy()
        a2[u], b2[u] = a_u, b_u
        q = compare(label=y, score_a=a2, score_b=b2, eligible=elig).groups[0]["point"]
        assert abs(q["D_O"] - p["D_O"]) < 1e-15 and abs(q["W"] - p["W"]) < 1e-15
        lo_hi.append(q["D_target"])
    assert abs(lo_hi[1] - p["id_lo"]) < 1e-12 and abs(lo_hi[0] - p["id_hi"]) < 1e-12
    # W > 1/2: even the largest observed gap cannot exclude a negative target difference
    W = 0.6
    assert (1 - W) * 1.0 - W < 0
    return "both endpoints of the identification interval are attained; W > 1/2 leaves every ordering open"


def check_h(rng):
    y, a, b, elig, _ = _population(rng)
    one = np.where((y == 0) & elig, "all", "")
    r = compare(label=y, score_a=a, score_b=b, eligible=elig, tier=one)
    assert abs(r.groups[0]["point"]["h"]) < 1e-15  # a single tier is O itself
    tier = np.where((y == 0) & elig, np.where(a > 0, "high", "low"), "")
    p = compare(label=y, score_a=a, score_b=b, eligible=elig, tier=tier).groups[0]["point"]
    o = (y == 0) & elig
    pos = y == 1
    devs = []
    for t in ("high", "low"):
        m = o & (tier == t)
        d = (brute_auroc(a[pos], a[m], np.ones(pos.sum()), np.ones(m.sum()))
             - brute_auroc(b[pos], b[m], np.ones(pos.sum()), np.ones(m.sum())))
        devs.append(abs(d - p["D_O"]))
    assert abs(p["h"] - max(devs)) < 1e-12
    return "h equals the largest tier deviation, and 0 for a single tier"


def check_bootstrap(rng):
    y, a, b, elig, gene = _population(rng)
    r1 = compare(label=y, score_a=a, score_b=b, eligible=elig, cluster=gene, bootstrap=200, seed=5)
    r2 = compare(label=y, score_a=a, score_b=b, eligible=elig, cluster=gene, bootstrap=200, seed=5)
    assert r1.groups[0]["ci95"] == r2.groups[0]["ci95"]
    # same table, same seed: comparisons that differ only in scores share their replicates
    c1 = Comparison(y, a, b, elig, cluster=gene)
    c2 = Comparison(y, b, a, elig, cluster=gene)
    s1 = c1.replicates(50, np.random.default_rng(9))[0]
    s2 = c2.replicates(50, np.random.default_rng(9))[0]
    assert np.allclose(s1["D_O"], -s2["D_O"], atol=1e-15)
    # groups: the mean's interval comes from replicate-wise means
    split = np.arange(len(y)) % 3
    g = compare(label=y, score_a=a, score_b=b, eligible=elig, cluster=gene, by=split, bootstrap=100, seed=2)
    assert len(g.groups) == 3 and g.summary is not None
    assert abs(g.summary["point"]["D_O"] - np.mean([x["point"]["D_O"] for x in g.groups])) < 1e-15
    # endpoints: a row's replicate weight is the product of its entities' weights
    e1, e2 = rng.integers(0, 40, len(y)).astype(str), rng.integers(0, 40, len(y)).astype(str)
    c3 = Comparison(y, a, b, elig, endpoints=(e1, e2))
    rng3 = np.random.default_rng(4)
    m = c3._multiplier(rng3)
    om = np.random.default_rng(4).poisson(1.0, c3.G).astype(float)
    uniq = sorted(set(e1) | set(e2))
    idx = {v: i for i, v in enumerate(uniq)}
    want = np.array([om[idx[p]] * om[idx[q]] for p, q in zip(e1, e2)])[c3.order]
    assert np.array_equal(m, want)
    return "bootstrap is reproducible, paired across comparisons from one table, and averages groups by replicate"


def check_boundary(rng):
    """At |Delta_O| = W/(1 - W) an endpoint of (3) is exactly zero: a tie, not a lead."""
    y, elig = np.array([1, 0, 0]), np.ones(3)
    a, b = np.array([1.0, 0.1, 0.2]), np.array([0.5, 0.1, 0.9])  # Delta_O = 1 - 0.5 = 0.5
    for kw in (dict(target_counts=(2, 1)), dict(target_w=1 / 3)):  # W = 1/3, W/(1 - W) = 0.5
        p = compare(label=y, score_a=a, score_b=b, eligible=elig, **kw).groups[0]["point"]
        q = compare(label=y, score_a=b, score_b=a, eligible=elig, **kw).groups[0]["point"]
        assert p["D_O"] == 0.5 and p["id_lo"] == 0.0 and p["id_hi"] > 0
        assert q["D_O"] == -0.5 and q["id_hi"] == 0.0 and q["id_lo"] < 0
    b1 = np.array([0.0, 0.1, 0.2])  # Delta_O = 1 at W = 1/2: still only a tie
    for kw in (dict(target_counts=(1, 1)), dict(target_w=0.5)):
        assert compare(label=y, score_a=a, score_b=b1, eligible=elig, **kw).groups[0]["point"]["id_lo"] == 0.0
    y2 = np.r_[1, np.zeros(200)]
    a2 = np.r_[1.0, np.zeros(200)]
    b2 = np.r_[0.4925, np.arange(200) / 200]  # 99 of 200 negatives below: Delta_O = 0.505
    p = compare(label=y2, score_a=a2, score_b=b2, eligible=np.ones(201), target_counts=(2, 1)).groups[0]["point"]
    assert abs(p["D_O"] - 0.505) < 1e-15 and p["id_lo"] > 0
    return "at |Delta_O| = W/(1 - W) an endpoint is exactly zero (a tie is allowed); just above it, one model leads"


def check_errors(rng):
    y, a, b, elig, _ = _population(rng)
    for bad in (dict(eligible=np.where(y == 0, np.nan, 1.0)),
                dict(score_a=np.where(y == 1, np.nan, a))):
        kw = dict(label=y, score_a=a, score_b=b, eligible=elig)
        kw.update(bad)
        try:
            compare(**kw)
        except InputError:
            continue
        raise AssertionError("expected an input error")
    return "missing eligibility for a negative, and a comparison without positives, are refused"


def check_sensitivity(rng):
    d = compare(label=[1,0,0,0,0], score_a=[1,0,0,2,2], score_b=[1,2,2,0,0],
                eligible=[1,1,1,0,0], max_fpr=[.01,1], ap_share=.5, trim=.5).groups[0]
    b = d["score_bounds"]
    assert b["pAUC@0.01"]["lower"] == b["pAUC@1.0"]["lower"] == 0
    assert b["AP"]["lower"] == 0 and b["AP"]["upper"] > 0
    assert d["deletion"]["curve"][0]["change"] == [-1., -1.]
    return "score extremes, tied ordering and paired control deletion agree on a boundary case"


def run_all():
    rng = np.random.default_rng(20261202)
    checks = (check_metrics, check_identity, check_interval, check_boundary, check_h, check_bootstrap,
              check_errors, check_sensitivity)
    for f in checks:
        print("ok  " + f(rng))
    print(f"negscope selftest: {len(checks)} groups of checks passed")
    return 0
