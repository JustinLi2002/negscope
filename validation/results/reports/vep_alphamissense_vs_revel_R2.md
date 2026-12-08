# negscope: alphamissense vs revel

Δ = AUROC(alphamissense) − AUROC(revel). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `vep_input.tsv.gz`.

## Denominators

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 59,577 | 40,416 | 95,797 | 0.7033 |

W used: **0.7033** (the excluded share of the scored negatives).
Rows left out: 11,111 without a score from alphamissense; 1,346 without a score from revel; 2,861 without a score from either model (of 211,108 rows).
Intervals: 95% percentiles of 1,000 bootstrap replicates over 15,058 clusters, 14,414 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | alphamissense | revel | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.9628 | 0.9677 | −0.0050 (−0.0083, −0.0016) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.7048, +0.7018]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.703 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0071 (0.0022, 0.0117): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0419 (0.0249, 0.0572), the largest deviation of a tier's Δ from Δ_O over tiers 2star (38,890), 3+star (1,526); c*/h = 0.17. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | alphamissense | revel | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.9650 | 0.9754 | Δ_U −0.0104 (−0.0134, −0.0073) |
| AUROC on the target | 0.9644 | 0.9731 | Δ_target −0.0088 (−0.0117, −0.0057) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0038 (−0.0049, −0.0025).
- c = 0.0054 (0.0036, 0.0070) is below c* = 0.0071; Δ_target has the same sign as Δ_O.
- c/h = 0.13: variation within O does not understate the change across regions.
- Δ_target/Δ_O = +1.76 (+1.35, +3.83).
- Outcome under the paper's four-way rule: **amplification** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **ratio** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 0.1%.

### Average precision at a fixed positive share (π = 0.3043)

| Negatives | alphamissense | revel | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.9314 | 0.9389 | −0.0075 (−0.0147, −0.0006) |
| U | 0.9236 | 0.9495 | −0.0259 (−0.0336, −0.0185) |
| Target | 0.9258 | 0.9462 | −0.0204 (−0.0276, −0.0133) |

G_AP = ΔAP_target − ΔAP_O = −0.0129 (−0.0161, −0.0093).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: bootstrap=1000, seed=20261402, ap_share_option=rows
