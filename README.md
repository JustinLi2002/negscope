# negscope

Two models are scored on the same candidates, and the benchmark kept only the negatives that pass an eligibility rule: an annotation-depth threshold, a degree filter, a review-status cutoff. Which conclusions about the comparison does the rule leave open? negscope answers this for AUROC pooled over a fixed set of positives. It takes the scores, the labels, each negative's eligibility and, optionally, the target's negative counts or row weights, tiers and resampling units. It writes a report of the accompanying paper's quantities:

- **Eligible negatives only (region O):** the excluded share W and its source, each model's AUROC on O and their difference Δ<sub>O</sub>, the identification interval for the target difference Δ<sub>target</sub>, and the break-even regional difference c\* = |Δ<sub>O</sub>|/W.
- **A scored sample of excluded negatives too (region U):** the difference Δ<sub>U</sub> on the excluded negatives, the measured regional difference c = |Δ<sub>U</sub> − Δ<sub>O</sub>|, the target difference Δ<sub>target</sub> and its gap from Δ<sub>O</sub>.

Evaluation defined per query (MRR, Hits@k, per-user or per-topic metrics) is outside its scope; for such benchmarks, [ScopeCard](https://github.com/JustinLi2002/scopecard) audits the release against a declared target without model scores.

## Status

Version 0.2.0 (13 December 2026). The original AUROC and AP implementations are unchanged. New sensitivity calculations use the same score thresholds. `validation/` reproduces the paper's tables through the command line.

## Install

```bash
pip install .               # needs numpy only
pip install ".[parquet]"    # also reads Parquet (pandas, pyarrow)
pip install ".[test]"       # pytest and scikit-learn for the tests
```

## Use

```bash
negscope compare scores.tsv --label y --score-a model_a --score-b model_b \
    --eligible eligible --cluster gene --out report
```

This writes `report.md` (the report), `report.tsv` (one row per comparison, full precision) and `report.json` (every value, including the denominators). Without `--out` the report goes to standard output. `negscope selftest` runs the built-in checks. `examples/make_toy.py` writes a synthetic table in which the rule hides a reversal; `examples/toy_report.md` is its report.

From Python:

```python
from negscope import compare
res = compare(frame, label="y", score_a="model_a", score_b="model_b",
              eligible="eligible", cluster="gene", bootstrap=2000, seed=1)
res["D_O"], res["D_target"]
print(res.to_markdown())
```

### Input

One row per candidate (positive or negative), in CSV or TSV, optionally gzipped, or Parquet. Empty cells, `NA`, `NaN`, `None` and `null` count as missing.

| Option | Column | Notes |
|---|---|---|
| `--label` | 1 for positives, 0 for negatives | true/false, yes/no and pos/neg also work; any other value is left out and counted |
| `--score-a`, `--score-b` | each model's score, higher meaning more likely positive | a row without both scores is left out and counted; orientation is not inferred |
| `--eligible` | for negatives: 1, true, yes, O or eligible if the rule keeps it; 0, false, no, U or excluded if it excludes it | required for every scored negative, ignored for positives |
| `--weight` | optional non-negative row weights, e.g. inverse inclusion probabilities | |
| `--tier` | optional tier of each eligible negative | gives h |
| `--by` | optional group, e.g. a split | each group is compared on its own, then averaged |
| `--cluster`, or `--endpoints C1 C2` | the resampling unit, or the two entities of a pair | gives bootstrap intervals |

Δ = AUROC(A) − AUROC(B), with tied scores counted as one half.

### Where W comes from

W is the target's excluded share of negatives, and every reading below depends on it. The report therefore states its source and lists the denominators.

- **`--target-counts ELIGIBLE EXCLUDED`:** W = excluded / (eligible + excluded), held fixed in every bootstrap replicate. Each region's scored rows stand for the region at its target share.
- **`--target-w W`:** the share alone, when the counts are not available.
- **Neither:** W is the excluded share of the scored negatives, weighted by `--weight` if given. This is right only when the scored negatives are a uniform sample of the target's negatives, or are weighted to it.

The paper's protein-interaction target shows why the source matters. Its analysis scored 10,000 negatives from each region, so excluded negatives are 50% of the sample. In the target, with 2,733,253 eligible and 31,613,886 excluded pairs, they are 92.04%. The report lists:

- the rows scored and the rows left out, by reason;
- the rows' own excluded share;
- the target counts, when given;
- the W used.

It warns when the rows' share and the target's differ by 0.05 or more.

### What the report says

1. **The eligible region.** Each model's AUROC on O, and Δ<sub>O</sub>.
2. **What O can settle,** without any excluded scores:
   - **The identification interval** [(1 − W)Δ<sub>O</sub> − W, (1 − W)Δ<sub>O</sub> + W] for Δ<sub>target</sub>. It lets the excluded-region difference take any value and is not a confidence interval. For 0 ≤ W < 1 it excludes zero, so that one model leads on the target whatever the excluded region holds, exactly when |Δ<sub>O</sub>| > W/(1 − W). At equality one endpoint is zero: that model cannot trail, but a tie is allowed, and the report says so. For W ≥ 1/2 the interval always contains zero, and W ≤ 1/2 alone certifies nothing. With target counts the endpoints are computed as (n<sub>O</sub> Δ<sub>O</sub> ∓ n<sub>U</sub>)/(n<sub>O</sub> + n<sub>U</sub>), and an endpoint within 10⁻¹² of zero is set to zero, so rounding error cannot turn a tie into a lead.
   - **c\* = |Δ<sub>O</sub>|/W.** The sign of Δ<sub>O</sub> persists whenever the regional difference c = |Δ<sub>U</sub> − Δ<sub>O</sub>| is below c\*.
   - **h (with `--tier`).** The largest deviation of a tier's Δ from Δ<sub>O</sub>. It is a reference scale set by the chosen tiers, not a bound on the excluded region.
3. **The excluded region, measured** (when excluded negatives are scored):
   - Δ<sub>U</sub> and Δ<sub>target</sub> = (1 − W)Δ<sub>O</sub> + WΔ<sub>U</sub>, which is exact for AUROC;
   - the regional term W(Δ<sub>U</sub> − Δ<sub>O</sub>) = Δ<sub>target</sub> − Δ<sub>O</sub>, together with c and the ratio Δ<sub>target</sub>/Δ<sub>O</sub>;
   - the paper's two prespecified labels: the four-way outcome (reversal, shrinkage, amplification or stable) and the ratio reading;
   - how much label error among the scored negatives would cancel the regional term.
4. **Average precision** (`--ap` or `--ap-share PI`). Non-interpolated AP uses a single threshold for ties and a common positive share in O, U and the target. The AUROC identity, c\* and h remain specific to the full-area calculation here.

## Score completion and deletion sensitivity

Add `--ap-share 0.5 --max-fpr 0.01 --max-fpr 0.05 --trim 0 --trim 0.05 --trim 0.01,0.03` to a comparison. Python equivalents are `ap_share=.5, max_fpr=[.01,.05], trim=[0,.05,(.01,.03)]`. These are per-group analyses. Export all endpoints to JSON or TSV. Paired examples use A minus B throughout.

- Supply target counts or W when the scored negatives do not reflect the target mix. With no U rows and no supplied target, W defaults to zero. Fix the positive share explicitly when comparing different samples.
- `score_bounds` gives the raw partial area from zero to each FPR cutoff with linear ROC interpolation across ties, and AP at the specified share. A cutoff of one recovers full AUROC. These areas are unstandardised. Assign every excluded negative above all positives for A and below all positives for B to minimise the gap. Swap to maximise. This assumes unconstrained excluded scores and a fixed positive set. Endpoints can bound a discrete set with gaps.
- `deletion.curve` removes up to floor(cap × n) whole controls from each region independently. Assign one common cap or two O,U caps in [0,1). Keep W and the positive reference set fixed. For each negative, subtract B's fraction of positives outranking it from A's, counting ties as one half. Trim either tail of the paired contributions. Negative weights must be equal and positive within each region. `eligible_only` allows arbitrary U scores. With scored U, `target` and `change` (target minus O) have separately optimised extrema. The first common cap allowing a tie or opposite sign is reported for each, or null if none suffices. This is a deterministic stress test of scored rows, without relabelling or estimation of the error rate. Signs within 1e−12 of zero are treated as ties.
- With external counts or W and bootstrap intervals, `fixed_W_projection` maps the two endpoints l, u of the eligible AUROC difference interval to [(1−W)l−W, (1−W)u+W]. It inherits the coverage limitations of the eligible interval. There is no adjustment for uncertainty in W. It is separate from the deletion ranges.

With `--weight`, the report also gives Δ<sub>O</sub> with unit weights, as sampled. The difference from the weighted Δ<sub>O</sub> is the second term of the paper's equation (2): the benchmark's weighting inside O.

### Intervals

Intervals are 95% percentiles of a bootstrap over the given units.

- **`--cluster`:** each replicate draws as many units as the input holds, with replacement. A row's weight is its unit's draw count.
- **`--endpoints`:** each entity gets a Poisson(1) weight, and a pair gets the product of its two entities' weights.
- **Units:** they come from every input row, including rows that a comparison leaves out. Comparisons made from one table with one seed therefore share their replicates.
- **Redraws:** a replicate in which the positives, O or a measured U receive no weight is drawn again, and the report counts it.
- **Groups:** with `--by`, the k-th group draws from `numpy.random.default_rng([seed, k])`. The intervals of the means come from replicate-wise means.

The intervals describe variability among the resampled units. They do not cover candidates that were never scored.

## Reproducing the paper's tables

`validation/` rebuilds each domain's input table from the archived data and runs `negscope compare` once per comparison. It then sets every number in the report against the value recorded when the paper's tables were made. Table numbers are those of the paper's Additional file 1. The scripts and their results are described in [validation/README.md](validation/README.md), which also lists the earlier table numbers that the scripts print.

| Domain | Tables | Checks | Agreement |
|---|---|---|---|
| Variant effects | Tables S5, S6 and S7 | 800 | all; largest difference 2.2 × 10⁻¹⁶ |
| Protein interactions | Tables S4 and S7 | 192 | all; every number identical |
| Modification sites | Tables S1(B), S7, S8 and S13 | 1,376 | all point values to the digits recorded, and every displayed value; intervals to Monte Carlo error |

The modification-site intervals were first computed from one random stream running through all tasks and splits. negscope draws each split from its own generator, so those intervals can agree only to Monte Carlo error. Their endpoints differ from the recorded ones by a median of 1.5% of the interval's width (largest 7.7%).

## Limits

- **Pooled AUROC over a fixed set of positives.** The positives are the same rows in O, U and the target. Rules that also change the positives, and per-query metrics, are outside the model.
- **Eligibility is an input.** The tool does not infer the rule.
- **No knowledge of unscored candidates.** The identification interval and c\* say what unscored excluded negatives could do. Only scoring a sample of them gives Δ<sub>U</sub>.
- **h is not a bound.** It depends on the tiers chosen.
- **Label error is a worst-case bound.** It is reported separately from the intervals.

## Tests

```bash
python -m pytest -q tests
```

- `test_metrics.py`: AUROC and AP against scikit-learn on weighted data with ties, at fixed positive shares and in mixtures.
- `test_sensitivity.py`: score extremes, partial area at the feasibility threshold, paired deletions versus exhaustive enumeration, fixed-share projection and all three report formats.
- `test_core.py`: the identity for Δ<sub>target</sub>, the interval endpoints and the boundary |Δ<sub>O</sub>| = W/(1 − W), where a tie is allowed, h, fixed W, weights as duplicated rows, rows left out, the spellings of eligibility, input errors, shared replicates, group seeds and redraws.
- `test_cli.py`: files in and reports out (TSV, gzipped CSV and Parquet give one answer), groups, target counts, endpoints, the report at the boundary and just above it, exit code 2 on input errors, and output on a console that cannot print Unicode.

## Licence

MIT (see `LICENSE`).
