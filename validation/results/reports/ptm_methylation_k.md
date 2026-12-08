# negscope: ESM2-augmented vs baseline

Δ = AUROC(ESM2-augmented) − AUROC(baseline). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `ptm_methylation_k.tsv.gz`.

## Summary over 3 groups of `split`

| Group | W | Δ_O | c* | h | Δ_U | c | Δ_target | Sign persists |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.923 | +0.1089 | 0.1181 | 0.0688 | −0.2979 | 0.4069 | −0.2665 | no |
| 1 | 0.951 | +0.0488 | 0.0513 | 0.1683 | −0.2487 | 0.2974 | −0.2341 | no |
| 2 | 0.951 | +0.0609 | 0.0641 | 0.1469 | −0.2616 | 0.3225 | −0.2456 | no |
| Mean | 0.941 | +0.0729 | 0.0778 | 0.1280 | −0.2694 | 0.3423 | −0.2488 | 0/3 |

Means over groups, with 95% intervals from replicate-wise means: Δ_O +0.0729 (+0.0105, +0.1317); Δ_U −0.2694 (−0.2978, −0.2406); c 0.3423 (0.2722, 0.4062); c* 0.0778 (0.0460, 0.1396); Δ_target −0.2488 (−0.2728, −0.2248); h 0.1280 (0.0867, 0.2684); ΔAP_O +0.1402 (+0.0687, +0.3198); ΔAP_target −0.2207 (−0.2451, −0.1972); G_AP −0.3609 (−0.5413, −0.2912).

## Group split = 0

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 1,644 | 619 | 7,406 | 0.9229 |

W used: **0.9229** (the excluded share of the scored negatives).
Rows left out: none (of 9,669 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 601 clusters, 601 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8872 | 0.7782 | +0.1089 (+0.0616, +0.1610) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.9145, +0.9313]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.923 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.1181 (0.0675, 0.1719): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0688 (0.0322, 0.2660), the largest deviation of a tier's Δ from Δ_O over tiers t1 (194), t2 (137), t3 (288); c*/h = 1.72. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.4316 | 0.7295 | Δ_U −0.2979 (−0.3468, −0.2450) |
| AUROC on the target | 0.4667 | 0.7333 | Δ_target −0.2665 (−0.3051, −0.2236) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.3755 (−0.4292, −0.3200).
- c = 0.4069 (0.3418, 0.4631) is at or above c* = 0.1181; Δ_target has the opposite sign to Δ_O.
- c/h = 5.91: variation within O understates the change across regions.
- Δ_target/Δ_O = −2.45 (−4.55, −1.51).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **reversal** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 10.2%.

### Average precision at a fixed positive share (π = 0.1700)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.6984 | 0.4401 | +0.2583 (+0.1250, +0.4220) |
| U | 0.1501 | 0.3855 | −0.2354 (−0.2737, −0.1992) |
| Target | 0.1591 | 0.3889 | −0.2298 (−0.2674, −0.1948) |

G_AP = ΔAP_target − ΔAP_O = −0.4881 (−0.6496, −0.3559).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 1

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 1,465 | 382 | 7,410 | 0.9510 |

W used: **0.9510** (the excluded share of the scored negatives).
Rows left out: none (of 9,257 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 541 clusters, 541 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8051 | 0.7563 | +0.0488 (−0.1018, +0.1893) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.9486, +0.9534]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.951 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0513 (0.0035, 0.1971): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.1683 (0.0593, 0.4280), the largest deviation of a tier's Δ from Δ_O over tiers t1 (85), t2 (156), t3 (141); c*/h = 0.30. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.4808 | 0.7295 | Δ_U −0.2487 (−0.2966, −0.2002) |
| AUROC on the target | 0.4967 | 0.7308 | Δ_target −0.2341 (−0.2753, −0.1922) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.2829 (−0.4253, −0.1205).
- c = 0.2974 (0.1253, 0.4454) is at or above c* = 0.0513; Δ_target has the opposite sign to Δ_O.
- c/h = 1.77: variation within O understates the change across regions.
- Δ_target/Δ_O = −4.80 (−34.02, +32.92).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **no statement about the order** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 7.4%.

### Average precision at a fixed positive share (π = 0.1583)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.4398 | 0.4471 | −0.0072 (−0.1374, +0.4341) |
| U | 0.1631 | 0.3922 | −0.2291 (−0.2785, −0.1778) |
| Target | 0.1679 | 0.3944 | −0.2264 (−0.2749, −0.1761) |

G_AP = ΔAP_target − ΔAP_O = −0.2192 (−0.6542, −0.0849).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 2

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 1,562 | 399 | 7,678 | 0.9506 |

W used: **0.9506** (the excluded share of the scored negatives).
Rows left out: none (of 9,639 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 570 clusters, 570 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8285 | 0.7676 | +0.0609 (−0.0356, +0.1554) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.9476, +0.9536]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.951 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0641 (0.0058, 0.1613): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.1469 (0.0251, 0.3505), the largest deviation of a tier's Δ from Δ_O over tiers t1 (131), t2 (122), t3 (146); c*/h = 0.44. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.4799 | 0.7415 | Δ_U −0.2616 (−0.3079, −0.2147) |
| AUROC on the target | 0.4971 | 0.7428 | Δ_target −0.2456 (−0.2869, −0.2052) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.3065 (−0.4065, −0.2057).
- c = 0.3225 (0.2136, 0.4208) is at or above c* = 0.0641; Δ_target has the opposite sign to Δ_O.
- c/h = 2.19: variation within O understates the change across regions.
- Δ_target/Δ_O = −4.03 (−27.88, +30.69).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **no statement about the order** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 8.1%.

### Average precision at a fixed positive share (π = 0.1621)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.6378 | 0.4685 | +0.1694 (+0.0622, +0.3953) |
| U | 0.1728 | 0.3813 | −0.2085 (−0.2468, −0.1705) |
| Target | 0.1786 | 0.3846 | −0.2060 (−0.2437, −0.1686) |

G_AP = ΔAP_target − ΔAP_O = −0.3754 (−0.5981, −0.2722).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: bootstrap=2000, seed=20261004, ap_share_option=rows
