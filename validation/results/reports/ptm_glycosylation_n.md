# negscope: ESM2-augmented vs baseline

Δ = AUROC(ESM2-augmented) − AUROC(baseline). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `ptm_glycosylation_n.tsv.gz`.

## Summary over 3 groups of `split`

| Group | W | Δ_O | c* | h | Δ_U | c | Δ_target | Sign persists |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.941 | +0.0267 | 0.0284 | 0.0107 | −0.0338 | 0.0605 | −0.0302 | no |
| 1 | 0.811 | +0.0085 | 0.0104 | 0.0060 | −0.1186 | 0.1271 | −0.0947 | no |
| 2 | 0.828 | +0.0121 | 0.0146 | 0.0093 | −0.0930 | 0.1051 | −0.0749 | no |
| Mean | 0.860 | +0.0158 | 0.0178 | 0.0087 | −0.0818 | 0.0976 | −0.0666 | 0/3 |

Means over groups, with 95% intervals from replicate-wise means: Δ_O +0.0158 (+0.0092, +0.0229); Δ_U −0.0818 (−0.0979, −0.0658); c 0.0976 (0.0810, 0.1141); c* 0.0178 (0.0109, 0.0252); Δ_target −0.0666 (−0.0766, −0.0555); h 0.0087 (0.0058, 0.0403); ΔAP_O +0.1084 (+0.0707, +0.1415); ΔAP_target −0.1517 (−0.1805, −0.1212); G_AP −0.2601 (−0.2945, −0.2159).

## Group split = 0

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 809 | 243 | 3,845 | 0.9406 |

W used: **0.9406** (the excluded share of the scored negatives).
Rows left out: none (of 4,897 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 313 clusters, 313 of them in this comparison; 1 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.9806 | 0.9539 | +0.0267 (+0.0105, +0.0457) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.9390, +0.9421]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.941 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0284 (0.0115, 0.0475): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0107 (0.0006, 0.0853), the largest deviation of a tier's Δ from Δ_O over tiers t1 (70), t2 (75), t3 (98); c*/h = 2.66. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.9267 | 0.9605 | Δ_U −0.0338 (−0.0499, −0.0203) |
| AUROC on the target | 0.9299 | 0.9601 | Δ_target −0.0302 (−0.0433, −0.0185) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0569 (−0.0766, −0.0366).
- c = 0.0605 (0.0381, 0.0810) is at or above c* = 0.0284; Δ_target has the opposite sign to Δ_O.
- c/h = 5.66: variation within O understates the change across regions.
- Δ_target/Δ_O = −1.13 (−2.88, −0.47).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **reversal** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 1.5%.

### Average precision at a fixed positive share (π = 0.1652)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.9279 | 0.7585 | +0.1695 (+0.0834, +0.2396) |
| U | 0.6466 | 0.7319 | −0.0853 (−0.1418, −0.0298) |
| Target | 0.6582 | 0.7327 | −0.0744 (−0.1262, −0.0232) |

G_AP = ΔAP_target − ΔAP_O = −0.2439 (−0.3205, −0.1450).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 1

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 883 | 787 | 3,386 | 0.8114 |

W used: **0.8114** (the excluded share of the scored negatives).
Rows left out: none (of 5,056 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 305 clusters, 305 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.9844 | 0.9759 | +0.0085 (+0.0012, +0.0168) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.8098, +0.8130]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.811 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0104 (0.0018, 0.0196): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0060 (0.0016, 0.0351), the largest deviation of a tier's Δ from Δ_O over tiers t1 (164), t2 (231), t3 (392); c*/h = 1.75. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.8396 | 0.9583 | Δ_U −0.1186 (−0.1510, −0.0891) |
| AUROC on the target | 0.8669 | 0.9616 | Δ_target −0.0947 (−0.1138, −0.0750) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.1031 (−0.1221, −0.0849).
- c = 0.1271 (0.0992, 0.1575) is at or above c* = 0.0104; Δ_target has the opposite sign to Δ_O.
- c/h = 21.32: variation within O understates the change across regions.
- Δ_target/Δ_O = −11.20 (−54.51, −4.70).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **reversal** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 3.2%.

### Average precision at a fixed positive share (π = 0.1746)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.9358 | 0.8711 | +0.0647 (+0.0248, +0.1107) |
| U | 0.4741 | 0.7402 | −0.2662 (−0.3269, −0.2027) |
| Target | 0.5214 | 0.7615 | −0.2401 (−0.2903, −0.1874) |

G_AP = ΔAP_target − ΔAP_O = −0.3048 (−0.3588, −0.2507).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 2

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 707 | 609 | 2,931 | 0.8280 |

W used: **0.8280** (the excluded share of the scored negatives).
Rows left out: none (of 4,247 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 266 clusters, 266 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.9866 | 0.9745 | +0.0121 (+0.0044, +0.0216) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.8259, +0.8301]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.828 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0146 (0.0052, 0.0254): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0093 (0.0016, 0.0425), the largest deviation of a tier's Δ from Δ_O over tiers t1 (175), t2 (120), t3 (314); c*/h = 1.57. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.8675 | 0.9605 | Δ_U −0.0930 (−0.1290, −0.0620) |
| AUROC on the target | 0.8880 | 0.9629 | Δ_target −0.0749 (−0.0958, −0.0526) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0870 (−0.1056, −0.0669).
- c = 0.1051 (0.0746, 0.1375) is at or above c* = 0.0146; Δ_target has the opposite sign to Δ_O.
- c/h = 11.27: variation within O understates the change across regions.
- Δ_target/Δ_O = −6.18 (−18.59, −2.74).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **reversal** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 2.6%.

### Average precision at a fixed positive share (π = 0.1665)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.9419 | 0.8508 | +0.0911 (+0.0343, +0.1460) |
| U | 0.5694 | 0.7307 | −0.1613 (−0.2232, −0.0966) |
| Target | 0.6078 | 0.7482 | −0.1404 (−0.1928, −0.0859) |

G_AP = ΔAP_target − ΔAP_O = −0.2316 (−0.2850, −0.1637).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: bootstrap=2000, seed=20261004, ap_share_option=rows
