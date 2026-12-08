# negscope: ESM2-augmented vs baseline

Δ = AUROC(ESM2-augmented) − AUROC(baseline). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `ptm_phosphorylation_y.tsv.gz`.

## Summary over 3 groups of `split`

| Group | W | Δ_O | c* | h | Δ_U | c | Δ_target | Sign persists |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.251 | +0.0541 | 0.2152 | 0.0521 | −0.0744 | 0.1285 | +0.0218 | yes |
| 1 | 0.228 | +0.0435 | 0.1912 | 0.0548 | −0.0866 | 0.1302 | +0.0139 | yes |
| 2 | 0.226 | +0.0464 | 0.2052 | 0.0396 | −0.1188 | 0.1652 | +0.0090 | yes |
| Mean | 0.235 | +0.0480 | 0.2039 | 0.0488 | −0.0933 | 0.1413 | +0.0149 | 3/3 |

Means over groups, with 95% intervals from replicate-wise means: Δ_O +0.0480 (+0.0392, +0.0570); Δ_U −0.0933 (−0.1126, −0.0753); c 0.1413 (0.1228, 0.1621); c* 0.2039 (0.1623, 0.2551); Δ_target +0.0149 (+0.0067, +0.0239); h 0.0488 (0.0410, 0.0621); ΔAP_O +0.1122 (+0.0903, +0.1331); ΔAP_target +0.0126 (−0.0065, +0.0335); G_AP −0.0996 (−0.1153, −0.0825).

## Group split = 0

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 1,150 | 4,387 | 1,473 | 0.2514 |

W used: **0.2514** (the excluded share of the scored negatives).
Rows left out: none (of 7,010 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 500 clusters, 500 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8365 | 0.7824 | +0.0541 (+0.0364, +0.0714) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.2109, +0.2919]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- A strict ordering is identified exactly when |Δ_O| > W/(1 − W) = 0.3358; at equality a tie is allowed. Here |Δ_O| = 0.0541 is below that. W ≤ 0.5 alone certifies nothing.
- Break-even regional difference c* = |Δ_O|/W = 0.2152 (0.1427, 0.3041): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0521 (0.0369, 0.0725), the largest deviation of a tier's Δ from Δ_O over tiers t1 (1,462), t2 (1,461), t3 (1,464); c*/h = 4.13. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.7437 | 0.8181 | Δ_U −0.0744 (−0.1095, −0.0423) |
| AUROC on the target | 0.8132 | 0.7914 | Δ_target +0.0218 (+0.0050, +0.0389) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0323 (−0.0408, −0.0245).
- c = 0.1285 (0.0969, 0.1622) is below c* = 0.2152; Δ_target has the same sign as Δ_O.
- c/h = 2.47: variation within O understates the change across regions.
- Δ_target/Δ_O = +0.40 (+0.13, +0.58).
- Outcome under the paper's four-way rule: **shrinkage** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **ratio** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 3.2%.

### Average precision at a fixed positive share (π = 0.1641)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.5456 | 0.4256 | +0.1200 (+0.0849, +0.1559) |
| U | 0.3371 | 0.5024 | −0.1653 (−0.2204, −0.1083) |
| Target | 0.4692 | 0.4421 | +0.0271 (−0.0065, +0.0604) |

G_AP = ΔAP_target − ΔAP_O = −0.0929 (−0.1211, −0.0657).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 1

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 1,178 | 4,387 | 1,294 | 0.2278 |

W used: **0.2278** (the excluded share of the scored negatives).
Rows left out: none (of 6,859 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 469 clusters, 469 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8390 | 0.7954 | +0.0435 (+0.0292, +0.0595) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.1942, +0.2614]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- A strict ordering is identified exactly when |Δ_O| > W/(1 − W) = 0.2950; at equality a tie is allowed. Here |Δ_O| = 0.0435 is below that. W ≤ 0.5 alone certifies nothing.
- Break-even regional difference c* = |Δ_O|/W = 0.1912 (0.1191, 0.2910): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0548 (0.0397, 0.0762), the largest deviation of a tier's Δ from Δ_O over tiers t1 (1,451), t2 (1,460), t3 (1,476); c*/h = 3.49. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.7517 | 0.8383 | Δ_U −0.0866 (−0.1232, −0.0561) |
| AUROC on the target | 0.8191 | 0.8052 | Δ_target +0.0139 (+0.0003, +0.0290) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0297 (−0.0376, −0.0222).
- c = 0.1302 (0.0972, 0.1689) is below c* = 0.1912; Δ_target has the same sign as Δ_O.
- c/h = 2.37: variation within O understates the change across regions.
- Δ_target/Δ_O = +0.32 (+0.01, +0.52).
- Outcome under the paper's four-way rule: **shrinkage** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **ratio** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 3.3%.

### Average precision at a fixed positive share (π = 0.1717)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.5594 | 0.4466 | +0.1127 (+0.0763, +0.1504) |
| U | 0.3355 | 0.5324 | −0.1969 (−0.2550, −0.1383) |
| Target | 0.4784 | 0.4632 | +0.0152 (−0.0194, +0.0538) |

G_AP = ΔAP_target − ΔAP_O = −0.0976 (−0.1241, −0.0693).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 2

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 1,145 | 4,604 | 1,346 | 0.2262 |

W used: **0.2262** (the excluded share of the scored negatives).
Rows left out: none (of 7,095 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 493 clusters, 493 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8441 | 0.7977 | +0.0464 (+0.0312, +0.0624) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.1903, +0.2621]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- A strict ordering is identified exactly when |Δ_O| > W/(1 − W) = 0.2924; at equality a tie is allowed. Here |Δ_O| = 0.0464 is below that. W ≤ 0.5 alone certifies nothing.
- Break-even regional difference c* = |Δ_O|/W = 0.2052 (0.1344, 0.2846): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0396 (0.0265, 0.0632), the largest deviation of a tier's Δ from Δ_O over tiers t1 (1,532), t2 (1,535), t3 (1,537); c*/h = 5.18. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.7114 | 0.8303 | Δ_U −0.1188 (−0.1537, −0.0885) |
| AUROC on the target | 0.8141 | 0.8050 | Δ_target +0.0090 (−0.0057, +0.0239) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0374 (−0.0465, −0.0292).
- c = 0.1652 (0.1314, 0.2021) is below c* = 0.2052; Δ_target has the same sign as Δ_O.
- c/h = 4.17: variation within O understates the change across regions.
- Δ_target/Δ_O = +0.19 (−0.18, +0.41).
- Outcome under the paper's four-way rule: **shrinkage** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **ratio** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 4.1%.

### Average precision at a fixed positive share (π = 0.1614)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.5503 | 0.4465 | +0.1038 (+0.0631, +0.1441) |
| U | 0.2938 | 0.5155 | −0.2217 (−0.2672, −0.1732) |
| Target | 0.4556 | 0.4602 | −0.0046 (−0.0384, +0.0312) |

G_AP = ΔAP_target − ΔAP_O = −0.1084 (−0.1352, −0.0816).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: bootstrap=2000, seed=20261004, ap_share_option=rows
