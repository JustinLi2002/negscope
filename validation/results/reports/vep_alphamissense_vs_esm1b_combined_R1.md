# negscope: alphamissense vs esm1b_combined

Δ = AUROC(alphamissense) − AUROC(esm1b_combined). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `vep_input.tsv.gz`.

## Denominators

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 32,521 | 8,412 | 22,728 | 0.7299 |

W used: **0.7299** (the excluded share of the scored negatives).
Rows left out: 133,475 without a score from esm1b_combined; 13,972 without a score from either model (of 211,108 rows).
Intervals: 95% percentiles of 1,000 bootstrap replicates over 15,058 clusters, 4,345 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | alphamissense | esm1b_combined | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.9739 | 0.9407 | +0.0332 (+0.0290, +0.0377) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.7209, +0.7388]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.730 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0455 (0.0397, 0.0516): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0050 (0.0030, 0.0070), the largest deviation of a tier's Δ from Δ_O over tiers k4 (3,859), k5 (4,553); c*/h = 9.11. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | alphamissense | esm1b_combined | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.9482 | 0.9145 | Δ_U +0.0337 (+0.0285, +0.0396) |
| AUROC on the target | 0.9552 | 0.9216 | Δ_target +0.0335 (+0.0290, +0.0388) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = +0.0004 (−0.0026, +0.0031).
- c = 0.0005 (0.0001, 0.0045) is below c* = 0.0455; Δ_target has the same sign as Δ_O.
- c/h = 0.10: variation within O does not understate the change across regions.
- Δ_target/Δ_O = +1.01 (+0.92, +1.10).
- Outcome under the paper's four-way rule: **stable** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **ratio** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 0.0%.

### Average precision at a fixed positive share (π = 0.5108)

| Negatives | alphamissense | esm1b_combined | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.9763 | 0.9466 | +0.0297 (+0.0257, +0.0343) |
| U | 0.9480 | 0.9159 | +0.0321 (+0.0262, +0.0387) |
| Target | 0.9554 | 0.9239 | +0.0314 (+0.0264, +0.0370) |

G_AP = ΔAP_target − ΔAP_O = +0.0017 (−0.0022, +0.0057).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: bootstrap=1000, seed=20261301, ap_share_option=rows
