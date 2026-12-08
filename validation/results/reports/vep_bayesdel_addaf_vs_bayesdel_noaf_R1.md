# negscope: bayesdel_addaf vs bayesdel_noaf

Δ = AUROC(bayesdel_addaf) − AUROC(bayesdel_noaf). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `vep_input.tsv.gz`.

## Denominators

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 25,387 | 3,680 | 17,405 | 0.8255 |

W used: **0.8255** (the excluded share of the scored negatives).
Rows left out: 164,636 without a score from either model (of 211,108 rows).
Intervals: 95% percentiles of 1,000 bootstrap replicates over 15,058 clusters, 2,183 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | bayesdel_addaf | bayesdel_noaf | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.9977 | 0.9822 | +0.0155 (+0.0134, +0.0176) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.8228, +0.8282]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.825 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0188 (0.0162, 0.0214): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0049 (0.0037, 0.0061), the largest deviation of a tier's Δ from Δ_O over tiers k4 (1,928), k5 (1,752); c*/h = 3.81. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | bayesdel_addaf | bayesdel_noaf | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.9730 | 0.9488 | Δ_U +0.0242 (+0.0215, +0.0268) |
| AUROC on the target | 0.9773 | 0.9546 | Δ_target +0.0226 (+0.0202, +0.0250) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = +0.0072 (+0.0054, +0.0089).
- c = 0.0087 (0.0066, 0.0109) is below c* = 0.0188; Δ_target has the same sign as Δ_O.
- c/h = 1.76: variation within O understates the change across regions.
- Δ_target/Δ_O = +1.46 (+1.33, +1.62).
- Outcome under the paper's four-way rule: **amplification** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **ratio** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 0.2%.

### Average precision at a fixed positive share (π = 0.5463)

| Negatives | bayesdel_addaf | bayesdel_noaf | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.9974 | 0.9858 | +0.0116 (+0.0099, +0.0133) |
| U | 0.9754 | 0.9553 | +0.0201 (+0.0175, +0.0229) |
| Target | 0.9790 | 0.9603 | +0.0186 (+0.0163, +0.0211) |

G_AP = ΔAP_target − ΔAP_O = +0.0070 (+0.0052, +0.0092).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: bootstrap=1000, seed=20261201, ap_share_option=rows
