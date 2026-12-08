# negscope: bayesdel_addaf vs bayesdel_noaf

Δ = AUROC(bayesdel_addaf) − AUROC(bayesdel_noaf). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `vep_input.tsv.gz`.

## Denominators

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 25,387 | 18,676 | 2,409 | 0.1143 |

W used: **0.1143** (the excluded share of the scored negatives).
Rows left out: 164,636 without a score from either model (of 211,108 rows).
Intervals: 95% percentiles of 1,000 bootstrap replicates over 15,058 clusters, 2,183 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | bayesdel_addaf | bayesdel_noaf | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.9753 | 0.9520 | +0.0234 (+0.0210, +0.0261) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.0936, +0.1349]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- A strict ordering is identified exactly when |Δ_O| > W/(1 − W) = 0.1290; at equality a tie is allowed. Here |Δ_O| = 0.0234 is below that. W ≤ 0.5 alone certifies nothing.
- Break-even regional difference c* = |Δ_O|/W = 0.2044 (0.1766, 0.2359): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0259 (0.0233, 0.0289), the largest deviation of a tier's Δ from Δ_O over tiers k0 (4,005), k1 (3,124), k2 (4,829), k3 (4,876), k4 (1,842); c*/h = 7.88. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | bayesdel_addaf | bayesdel_noaf | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.9923 | 0.9751 | Δ_U +0.0172 (+0.0134, +0.0216) |
| AUROC on the target | 0.9773 | 0.9546 | Δ_target +0.0226 (+0.0203, +0.0253) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0007 (−0.0011, −0.0002).
- c = 0.0062 (0.0019, 0.0098) is below c* = 0.2044; Δ_target has the same sign as Δ_O.
- c/h = 0.24: variation within O does not understate the change across regions.
- Δ_target/Δ_O = +0.97 (+0.95, +0.99).
- Outcome under the paper's four-way rule: **stable** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **ratio** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 0.2%.

### Average precision at a fixed positive share (π = 0.5463)

| Negatives | bayesdel_addaf | bayesdel_noaf | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.9775 | 0.9585 | +0.0190 (+0.0168, +0.0218) |
| U | 0.9911 | 0.9759 | +0.0152 (+0.0102, +0.0219) |
| Target | 0.9790 | 0.9603 | +0.0186 (+0.0163, +0.0213) |

G_AP = ΔAP_target − ΔAP_O = −0.0004 (−0.0010, +0.0003).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: bootstrap=1000, seed=20261203, ap_share_option=rows
