# negscope: clinpred vs esm1b

Δ = AUROC(clinpred) − AUROC(esm1b). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `vep_input.tsv.gz`.

## Denominators

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 25,363 | 13,056 | 7,941 | 0.3782 |

W used: **0.3782** (the excluded share of the scored negatives).
Rows left out: 166 without a score from clinpred; 164,582 without a score from either model (of 211,108 rows).
Intervals: 95% percentiles of 1,000 bootstrap replicates over 15,058 clusters, 2,178 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | clinpred | esm1b | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.9951 | 0.9289 | +0.0662 (+0.0592, +0.0732) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.3371, +0.4193]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- A strict ordering is identified exactly when |Δ_O| > W/(1 − W) = 0.6082; at equality a tie is allowed. Here |Δ_O| = 0.0662 is below that. W ≤ 0.5 alone certifies nothing.
- Break-even regional difference c* = |Δ_O|/W = 0.1749 (0.1537, 0.1979): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0055 (0.0004, 0.0369), the largest deviation of a tier's Δ from Δ_O over tiers 2star (12,396), 3+star (660); c*/h = 31.89. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | clinpred | esm1b | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.9541 | 0.9030 | Δ_U +0.0511 (+0.0435, +0.0589) |
| AUROC on the target | 0.9796 | 0.9191 | Δ_target +0.0605 (+0.0540, +0.0673) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0057 (−0.0079, −0.0036).
- c = 0.0150 (0.0096, 0.0207) is below c* = 0.1749; Δ_target has the same sign as Δ_O.
- c/h = 2.74: variation within O understates the change across regions.
- Δ_target/Δ_O = +0.91 (+0.88, +0.94).
- Outcome under the paper's four-way rule: **stable** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **ratio** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 0.4%.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: bootstrap=1000, seed=20261502
