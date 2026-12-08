# negscope: esm1b vs eve

Δ = AUROC(esm1b) − AUROC(eve). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `vep_input.tsv.gz`.

## Denominators

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 25,401 | 18,715 | 2,410 | 0.1141 |

W used: **0.1141** (the excluded share of the scored negatives).
Rows left out: 164,582 without a score from either model (of 211,108 rows).
Intervals: 95% percentiles of 1,000 bootstrap replicates over 15,058 clusters, 2,188 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | esm1b | eve | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.9157 | 0.9068 | +0.0089 (+0.0009, +0.0178) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.1062, +0.1220]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- A strict ordering is identified exactly when |Δ_O| > W/(1 − W) = 0.1288; at equality a tie is allowed. Here |Δ_O| = 0.0089 is below that. W ≤ 0.5 alone certifies nothing.
- Break-even regional difference c* = |Δ_O|/W = 0.0780 (0.0134, 0.1575): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0079 (0.0038, 0.0183), the largest deviation of a tier's Δ from Δ_O over tiers k0 (4,016), k1 (3,128), k2 (4,839), k3 (4,888), k4 (1,844); c*/h = 9.86. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | esm1b | eve | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.9450 | 0.9305 | Δ_U +0.0145 (+0.0048, +0.0248) |
| AUROC on the target | 0.9191 | 0.9095 | Δ_target +0.0095 (+0.0016, +0.0179) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = +0.0006 (−0.0005, +0.0018).
- c = 0.0056 (0.0003, 0.0161) is below c* = 0.0780; Δ_target has the same sign as Δ_O.
- c/h = 0.71: variation within O does not understate the change across regions.
- Δ_target/Δ_O = +1.07 (+0.93, +1.62).
- Outcome under the paper's four-way rule: **stable** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **ratio** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 0.1%.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: bootstrap=1000, seed=20261703
