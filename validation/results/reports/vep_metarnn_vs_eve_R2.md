# negscope: metarnn vs eve

Δ = AUROC(metarnn) − AUROC(eve). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `vep_input.tsv.gz`.

## Denominators

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 25,399 | 13,152 | 7,972 | 0.3774 |

W used: **0.3774** (the excluded share of the scored negatives).
Rows left out: 3 without a score from metarnn; 164,582 without a score from either model (of 211,108 rows).
Intervals: 95% percentiles of 1,000 bootstrap replicates over 15,058 clusters, 2,188 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | metarnn | eve | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.9950 | 0.9151 | +0.0799 (+0.0721, +0.0877) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.3276, +0.4272]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- A strict ordering is identified exactly when |Δ_O| > W/(1 − W) = 0.6061; at equality a tie is allowed. Here |Δ_O| = 0.0799 is below that. W ≤ 0.5 alone certifies nothing.
- Break-even regional difference c* = |Δ_O|/W = 0.2118 (0.1885, 0.2353): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0008 (0.0004, 0.0234), the largest deviation of a tier's Δ from Δ_O over tiers 2star (12,491), 3+star (661); c*/h = 252.75. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | metarnn | eve | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.9668 | 0.9004 | Δ_U +0.0664 (+0.0568, +0.0762) |
| AUROC on the target | 0.9844 | 0.9096 | Δ_target +0.0748 (+0.0670, +0.0831) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0051 (−0.0077, −0.0025).
- c = 0.0136 (0.0065, 0.0204) is below c* = 0.2118; Δ_target has the same sign as Δ_O.
- c/h = 16.18: variation within O understates the change across regions.
- Δ_target/Δ_O = +0.94 (+0.90, +0.97).
- Outcome under the paper's four-way rule: **stable** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **ratio** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 0.3%.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: bootstrap=1000, seed=20261602
