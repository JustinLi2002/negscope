"""The metric functions against scikit-learn (moved here from ap_core.py's self-test)."""
import numpy as np
import pytest

from negscope.metrics import (Thresholds, ap_at_share, at_share, auroc, average_precision, excludes_zero,
                              mixture, percentile_ci)

sk = pytest.importorskip("sklearn.metrics")


def test_random_weighted_cases_with_ties():
    rng = np.random.default_rng(7)
    checked = 0
    for _ in range(200):
        n_pos, n_neg = rng.integers(1, 60), rng.integers(1, 80)
        # Coarse scores make many ties, including ties across the two classes.
        levels = rng.integers(2, 12)
        sp = rng.integers(0, levels, n_pos) / levels + (rng.random() < .5) * rng.normal(0, .3, n_pos)
        sn = rng.integers(0, levels, n_neg) / levels
        wp, wn = rng.random(n_pos) * (rng.random(n_pos) < .9), rng.random(n_neg) * (rng.random(n_neg) < .9)
        if wp.sum() == 0 or wn.sum() == 0:
            continue
        s = np.concatenate([sp, sn])
        th = Thresholds(s, [(0, n_pos), (n_pos, n_pos + n_neg)])
        pw, nw = th.sums(np.concatenate([wp, wn]))
        y = np.r_[np.ones(n_pos), np.zeros(n_neg)]
        w = np.r_[wp, wn]
        assert average_precision(pw, nw) == pytest.approx(sk.average_precision_score(y, s, sample_weight=w),
                                                          rel=0, abs=1e-12)
        assert auroc(pw, nw) == pytest.approx(sk.roc_auc_score(y, s, sample_weight=w), rel=0, abs=1e-12)
        # A fixed share equals scikit-learn with the rescaled negative weights.
        share = rng.uniform(.05, .95)
        k = wp.sum() * (1 - share) / share / wn.sum()
        assert ap_at_share(pw, nw, share) == pytest.approx(
            sk.average_precision_score(y, s, sample_weight=np.r_[wp, wn * k]), rel=0, abs=1e-12)
        # AP does not change when every weight is multiplied by one constant.
        assert average_precision(3.7 * pw, 3.7 * nw) == pytest.approx(average_precision(pw, nw), rel=0, abs=1e-12)
        checked += 1
    assert checked > 150


def test_integer_weights_equal_duplicated_items():
    sp, sn = np.array([.9, .4, .4, .2]), np.array([.8, .4, .1])
    th = Thresholds(np.r_[sp, sn], [(0, 4), (4, 7)])
    pw, nw = th.sums(np.array([1., 3, 0, 2, 2, 1, 1]))
    y_dup = np.r_[np.ones(6), np.zeros(4)]
    s_dup = np.r_[.9, .4, .4, .4, .2, .2, .8, .8, .4, .1]
    assert average_precision(pw, nw) == pytest.approx(sk.average_precision_score(y_dup, s_dup), abs=1e-12)
    assert auroc(pw, nw) == pytest.approx(sk.roc_auc_score(y_dup, s_dup), abs=1e-12)


def test_auroc_linear_in_the_mixture_ap_not():
    rng = np.random.default_rng(11)
    sp, so, su = rng.normal(1, 1, 300), rng.normal(0, 1, 400), rng.normal(.6, 1.4, 500)
    th = Thresholds(np.r_[sp, so, su], [(0, 300), (300, 700), (700, 1200)])
    pw, no, nu = th.sums(np.ones(1200))
    f = .9
    mix = mixture([no, nu], [1 - f, f])
    assert auroc(pw, mix) == pytest.approx((1 - f) * auroc(pw, no) + f * auroc(pw, nu), abs=1e-12)
    ap_mix = ap_at_share(pw, mix, .5)
    ap_lin = (1 - f) * ap_at_share(pw, no, .5) + f * ap_at_share(pw, nu, .5)
    assert abs(ap_mix - ap_lin) > 1e-3
    v = at_share(pw, mix, .3)  # the positive share after rescaling is the stated one
    assert pw.sum() / (pw.sum() + v.sum()) == pytest.approx(.3, abs=1e-12)


def test_empty_population_gives_nan():
    th = Thresholds(np.array([.3, .2, .1]), [(0, 1), (1, 3)])
    pw, nw = th.sums(np.ones(3))
    assert np.isnan(ap_at_share(pw, np.zeros_like(pw), .5))
    assert np.isnan(auroc(pw, np.zeros_like(pw)))
    assert mixture([nw, np.zeros_like(nw)], [.5, .5]) is None


def test_thresholds_reject_bad_scores():
    for bad in ([], [0.1, np.nan], [np.inf, 0.2]):
        with pytest.raises(ValueError):
            Thresholds(np.array(bad, dtype=float), [(0, len(bad))])


def test_interval_helpers():
    assert percentile_ci([np.nan, np.nan])[0] != percentile_ci([np.nan, np.nan])[0]  # both NaN
    lo, hi = percentile_ci(np.arange(1001.0))
    assert lo == pytest.approx(25.0) and hi == pytest.approx(975.0)
    assert excludes_zero([0.1, 0.2]) and excludes_zero([-0.2, -0.1]) and not excludes_zero([-0.1, 0.1])
