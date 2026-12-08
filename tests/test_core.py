"""Comparisons on synthetic data: identities, inputs, resampling and labels."""
import numpy as np
import pytest

from negscope import Comparison, InputError, compare
from negscope import selftest
from negscope.core import outcome_rule, ratio_reading
from negscope.metrics import percentile_ci


def population(seed=0, n_pos=200, n_o=150, n_u=400, n_genes=50):
    rng = np.random.default_rng(seed)
    y = np.r_[np.ones(n_pos), np.zeros(n_o + n_u)].astype(int)
    elig = np.r_[np.ones(n_pos), np.ones(n_o), np.zeros(n_u)].astype(int)
    a = np.round(np.r_[rng.normal(1.2, 1, n_pos), rng.normal(0, 1, n_o), rng.normal(0.9, 1, n_u)], 1)
    b = np.round(np.r_[rng.normal(1.0, 1, n_pos), rng.normal(0, 1, n_o), rng.normal(0.2, 1, n_u)], 1)
    gene = np.array([f"g{i}" for i in rng.integers(0, n_genes, len(y))])
    return dict(label=y, score_a=a, score_b=b, eligible=elig, cluster=gene)


@pytest.mark.parametrize("check", [selftest.check_metrics, selftest.check_identity, selftest.check_interval,
                                   selftest.check_boundary, selftest.check_h, selftest.check_bootstrap,
                                   selftest.check_errors])
def test_selftest_checks(check):
    assert check(np.random.default_rng(20261202))


def test_target_counts_hold_w_fixed_in_every_replicate():
    d = population()
    c = Comparison(d["label"], d["score_a"], d["score_b"], d["eligible"], cluster=d["cluster"],
                   target_counts=(10, 90))
    reps, redraws = c.replicates(40, np.random.default_rng(1))
    assert np.all(reps["W"] == 0.9) and redraws == 0
    assert c.denominators["W_rows"] == pytest.approx(400 / 550)


def test_integer_weights_equal_duplicated_rows():
    d = population(seed=3)
    w = np.random.default_rng(4).integers(0, 4, len(d["label"])).astype(float)
    w[:3] = 1  # keep some positives
    weighted = compare(label=d["label"], score_a=d["score_a"], score_b=d["score_b"], eligible=d["eligible"],
                       weight=w, ap_share=0.3).groups[0]
    idx = np.repeat(np.arange(len(w)), w.astype(int))
    dup = compare(label=d["label"][idx], score_a=d["score_a"][idx], score_b=d["score_b"][idx],
                  eligible=d["eligible"][idx], ap_share=0.3).groups[0]
    for k in ("W", "D_O", "D_U", "D_target", "c", "c_star", "dAP_O", "dAP_target", "G_AP"):
        assert weighted["point"][k] == pytest.approx(dup["point"][k], abs=1e-12)
    assert weighted["denominators"]["W_used_source"] == "weighted rows"


def test_unit_weights_leave_delta_o_unchanged():
    d = population()
    r = compare(label=d["label"], score_a=d["score_a"], score_b=d["score_b"], eligible=d["eligible"],
                weight=np.ones(len(d["label"]))).groups[0]
    assert r["unit_D_O"] == pytest.approx(r["point"]["D_O"], abs=1e-15)


def test_without_scored_excluded_negatives():
    d = population()
    keep = d["eligible"] == 1  # positives and O only
    r = compare(label=d["label"][keep], score_a=d["score_a"][keep], score_b=d["score_b"][keep],
                eligible=d["eligible"][keep], cluster=d["cluster"][keep], target_counts=(1000, 3000),
                bootstrap=50, seed=2).groups[0]
    p = r["point"]
    assert p["W"] == 0.75 and "D_target" not in p and "outcome" not in r
    assert p["id_lo"] == pytest.approx(0.25 * p["D_O"] - 0.75) and p["id_hi"] == pytest.approx(0.25 * p["D_O"] + 0.75)
    assert p["c_star"] == pytest.approx(abs(p["D_O"]) / 0.75)
    assert len(r["ci95"]["D_O"]) == 2


@pytest.mark.parametrize("w", [0.51, 0.7, 0.95])
def test_more_than_half_excluded_leaves_every_ordering_open(w):
    d = population()
    p = compare(label=d["label"], score_a=d["score_a"], score_b=d["score_b"], eligible=d["eligible"],
                target_w=w).groups[0]["point"]
    assert p["id_lo"] < 0 < p["id_hi"]
    for d_o in np.linspace(-1, 1, 41):  # whatever the eligible-region gap
        assert (1 - w) * d_o - w < 0 < (1 - w) * d_o + w


def tie_data(case):
    """One positive and two eligible negatives: Delta_O = 0.5 ("half") or 1 ("one")."""
    y, elig = np.array([1, 0, 0]), np.ones(3)
    a = np.array([1.0, 0.1, 0.2])
    b = {"half": np.array([0.5, 0.1, 0.9]), "one": np.array([0.0, 0.1, 0.2])}[case]
    return y, a, b, elig


@pytest.mark.parametrize("swap", [False, True])
@pytest.mark.parametrize("w_kw,case", [(dict(target_counts=(2, 1)), "half"), (dict(target_w=1 / 3), "half"),
                                       (dict(target_counts=(1, 1)), "one"), (dict(target_w=0.5), "one")])
def test_boundary_endpoint_is_exactly_zero_and_reads_as_a_tie(w_kw, case, swap):
    # |Delta_O| = W/(1 - W): W = 1/3 with |Delta_O| = 0.5, and W = 1/2 with |Delta_O| = 1
    y, a, b, elig = tie_data(case)
    if swap:
        a, b = b, a
    r = compare(label=y, score_a=a, score_b=b, eligible=elig, **w_kw)
    p = r.groups[0]["point"]
    assert abs(p["D_O"]) == (0.5 if case == "half" else 1.0)
    if swap:
        assert p["id_hi"] == 0.0 and p["id_lo"] < 0
    else:
        assert p["id_lo"] == 0.0 and p["id_hi"] > 0
    md = r.to_markdown()
    assert "It excludes zero" not in md and "leads on the target" not in md
    assert f"{'B' if swap else 'A'} cannot trail on the target, but a tie is allowed" in md
    assert ("is equal to that" if case == "half" else "W = 0.5: even |Δ_O| = 1 would leave a tie possible") in md


@pytest.mark.parametrize("w_kw", [dict(target_counts=(2, 1)), dict(target_w=1 / 3)])
def test_just_above_the_boundary_one_model_leads(w_kw):
    y = np.r_[1, np.zeros(200)]
    a = np.r_[1.0, np.zeros(200)]
    b = np.r_[0.4925, np.arange(200) / 200]  # 99 of 200 negatives below the positive
    r = compare(label=y, score_a=a, score_b=b, eligible=np.ones(201), **w_kw)
    p = r.groups[0]["point"]
    assert p["D_O"] == pytest.approx(0.505, abs=1e-15) and p["id_lo"] == pytest.approx(0.01 / 3)
    md = r.to_markdown()
    assert "It excludes zero: A leads on the target" in md and "is above that" in md


def test_rows_left_out_are_counted():
    d = population()
    y = d["label"].astype(object)
    y[:5] = "unknown"
    a, b = d["score_a"].copy(), d["score_b"].copy()
    a[10:13] = np.nan
    b[13:15] = np.nan
    a[15], b[15] = np.nan, np.nan
    r = compare(label=y, score_a=a, score_b=b, eligible=d["eligible"]).groups[0]
    den = r["denominators"]
    assert (den["other_label"], den["missing_score_A_only"], den["missing_score_B_only"],
            den["missing_both_scores"]) == (5, 3, 2, 1)
    keep = np.ones(len(y), bool)
    keep[:5] = keep[10:16] = False  # rows 5-9 are kept
    clean = compare(label=d["label"][keep], score_a=a[keep], score_b=b[keep], eligible=d["eligible"][keep])
    assert r["point"]["D_target"] == pytest.approx(clean.groups[0]["point"]["D_target"], abs=1e-15)
    assert den["rows_used"] == keep.sum() and den["rows_in_input"] == len(y)


@pytest.mark.parametrize("yes,no", [("1", "0"), ("O", "U"), ("true", "false"), ("eligible", "excluded"),
                                    ("Yes", "No"), (True, False), (1.0, 0.0)])
def test_eligibility_spellings(yes, no):
    d = population()
    ref = compare(**{k: v for k, v in d.items() if k != "cluster"}).groups[0]["point"]
    e = np.array([yes if v else no for v in d["eligible"]], dtype=object)
    got = compare(label=d["label"], score_a=d["score_a"], score_b=d["score_b"], eligible=e).groups[0]["point"]
    assert got["D_target"] == ref["D_target"] and got["W"] == ref["W"]


def test_positives_eligibility_is_ignored():
    d = population()
    e = d["eligible"].astype(object)
    pos = d["label"] == 1
    e[pos] = np.random.default_rng(1).choice(["", "0", "1", "nan"], pos.sum())
    a = compare(**{k: v for k, v in d.items() if k != "cluster"}).groups[0]["point"]
    b = compare(label=d["label"], score_a=d["score_a"], score_b=d["score_b"], eligible=e).groups[0]["point"]
    assert a["D_target"] == b["D_target"]


def bad_inputs():
    d = population()
    n = len(d["label"])
    neg = d["label"] == 0
    inf = d["score_a"].copy()
    inf[0] = np.inf
    wneg = np.ones(n)
    wneg[-1] = -1
    miss = d["cluster"].astype(object)
    miss[0] = ""
    text = d["score_b"].astype(object)
    text[3] = "high"
    return {
        "no eligible negatives": dict(eligible=np.where(neg, 0, 1)),
        "no positives": dict(label=np.zeros(n, int)),
        "missing eligibility": dict(eligible=np.where(neg, np.nan, 1.0)),
        "unknown eligibility": dict(eligible=np.where(neg, "maybe", "1")),
        "eligibility 2": dict(eligible=np.where(neg, 2, 1)),
        "infinite score": dict(score_a=inf),
        "text score": dict(score_b=text),
        "negative weight": dict(weight=wneg),
        "length": dict(score_b=d["score_b"][:-1]),
        "counts and W": dict(target_counts=(1, 1), target_w=0.5),
        "no eligible target negatives": dict(target_counts=(0, 10)),
        "W of 1": dict(target_w=1.0),
        "bootstrap without units": dict(cluster=None, bootstrap=10),
        "missing cluster": dict(cluster=miss, bootstrap=10),
        "clusters and endpoints": dict(endpoints=(d["cluster"], d["cluster"]), bootstrap=10),
        "AP share 1": dict(ap_share=1.0),
    }


@pytest.mark.parametrize("name", list(bad_inputs()))
def test_input_errors(name):
    kw = population()
    kw.update(bad_inputs()[name])
    with pytest.raises(InputError):
        compare(**kw)


def test_clusters_come_from_every_input_row():
    d = population()
    b = d["score_b"].copy()
    b[::7] = np.nan  # left out of this comparison only
    c1 = Comparison(d["label"], d["score_a"], b, d["eligible"], cluster=d["cluster"])
    c2 = Comparison(d["label"], d["score_a"], d["score_a"] + 1, d["eligible"], cluster=d["cluster"])
    assert c1.G == c2.G == len(np.unique(d["cluster"]))
    m1, m2 = np.full(len(b), np.nan), np.full(len(b), np.nan)
    m1[c1.order] = c1._multiplier(np.random.default_rng(3))
    m2[c2.order] = c2._multiplier(np.random.default_rng(3))
    assert np.array_equal(m1[c1.order], m2[c1.order])  # the same draw for every shared row


def test_group_k_draws_from_seed_and_k():
    d = population()
    split = np.arange(len(d["label"])) % 3
    r = compare(**d, by=split, bootstrap=60, seed=9)
    for k, g in enumerate(r.groups):
        m = split == k
        c = Comparison(d["label"][m], d["score_a"][m], d["score_b"][m], d["eligible"][m], cluster=d["cluster"][m])
        reps, _ = c.replicates(60, np.random.default_rng([9, k]))
        assert g["ci95"]["D_O"] == percentile_ci(reps["D_O"])
    mean_reps = np.mean(np.vstack([g["_reps"]["D_target"] for g in r.groups]), axis=0)
    assert r.summary["ci95"]["D_target"] == percentile_ci(mean_reps)
    assert r.summary["point"]["D_O"] == pytest.approx(np.mean([g["point"]["D_O"] for g in r.groups]))


def test_redraws_are_counted_and_bounded():
    # three clusters, each holding one block: most replicates miss a block
    y = np.r_[np.ones(5), np.zeros(10)].astype(int)
    e = np.r_[np.ones(5), np.ones(5), np.zeros(5)].astype(int)
    a, b = np.arange(15.0), np.arange(15.0)[::-1]
    cl = np.repeat(["p", "o", "u"], 5)
    c = Comparison(y, a, b, e, cluster=cl)
    reps, redraws = c.replicates(20, np.random.default_rng(0))
    assert redraws > 0 and np.isfinite(reps["D_target"]).all()
    with pytest.raises(InputError):
        c.replicates(20, np.random.default_rng(0), max_redraws=0)


def test_untiered_eligible_negatives_stay_in_o():
    d = population()
    tier = np.where((d["label"] == 0) & (d["eligible"] == 1), np.where(d["score_a"] > 0, "hi", ""), "")
    r = compare(label=d["label"], score_a=d["score_a"], score_b=d["score_b"], eligible=d["eligible"], tier=tier)
    g = r.groups[0]
    ref = compare(label=d["label"], score_a=d["score_a"], score_b=d["score_b"], eligible=d["eligible"]).groups[0]
    assert [t["tier"] for t in g["tiers"]] == ["hi"] and g["n_O_untiered"] > 0
    assert g["point"]["D_O"] == pytest.approx(ref["point"]["D_O"], abs=1e-15)


def test_ap_share_from_rows():
    d = population()
    r = compare(label=d["label"], score_a=d["score_a"], score_b=d["score_b"], eligible=d["eligible"],
                ap_share="rows").groups[0]
    assert r["ap_share"] == pytest.approx(200 / 750)
    assert r["point"]["G_AP"] == pytest.approx(r["point"]["dAP_target"] - r["point"]["dAP_O"])


def test_outcome_rule():
    assert outcome_rule(0.05, -0.03, [0.03, 0.07], [-0.05, -0.01], 0.08) == "reversal"
    assert outcome_rule(0.05, 0.02, [0.03, 0.07], [0.0, 0.04], 0.03) == "shrinkage"
    assert outcome_rule(0.02, 0.05, [0.01, 0.03], [0.04, 0.06], 0.04) == "amplification"
    assert outcome_rule(0.02, 0.022, [0.0, 0.04], [0.01, 0.03], 0.003) == "stable"
    # opposite signs without an interval excluding zero is no reversal
    assert outcome_rule(0.05, -0.03, [0.03, 0.07], [-0.05, 0.01], 0.08) != "reversal"


def test_ratio_reading():
    assert ratio_reading(0.092, 0.013, [0.065, 0.118], [-0.011, 0.036]) == "ratio"
    assert ratio_reading(0.09, -0.05, [0.06, 0.12], [-0.08, -0.02]) == "reversal"
    assert ratio_reading(0.01, 0.02, [-0.01, 0.03], [0.01, 0.03]) == "no statement about the order"


def test_result_access():
    d = population()
    r = compare(**{k: v for k, v in d.items() if k != "cluster"})
    assert r["D_O"] == r.groups[0]["point"]["D_O"]
    assert "_reps" not in r.to_json()
    split = compare(**{k: v for k, v in d.items() if k != "cluster"}, by=np.arange(len(d["label"])) % 2)
    with pytest.raises(KeyError):
        split["D_O"]
