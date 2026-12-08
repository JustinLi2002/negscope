# negscope: ESM2-augmented vs baseline

Δ = AUROC(ESM2-augmented) − AUROC(baseline). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `ptm_acetylation_k.tsv.gz`.

## Summary over 3 groups of `split`

| Group | W | Δ_O | c* | h | Δ_U | c | Δ_target | Sign persists |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.823 | +0.0384 | 0.0466 | 0.0412 | −0.1956 | 0.2340 | −0.1542 | no |
| 1 | 0.818 | +0.0200 | 0.0245 | 0.0184 | −0.1993 | 0.2193 | −0.1593 | no |
| 2 | 0.805 | +0.0233 | 0.0290 | 0.0411 | −0.2780 | 0.3014 | −0.2194 | no |
| Mean | 0.815 | +0.0273 | 0.0334 | 0.0336 | −0.2243 | 0.2516 | −0.1776 | 0/3 |

Means over groups, with 95% intervals from replicate-wise means: Δ_O +0.0273 (+0.0128, +0.0413); Δ_U −0.2243 (−0.2460, −0.2023); c 0.2516 (0.2270, 0.2756); c* 0.0334 (0.0190, 0.0502); Δ_target −0.1776 (−0.1937, −0.1613); h 0.0336 (0.0237, 0.0703); ΔAP_O +0.1283 (+0.0930, +0.1657); ΔAP_target −0.1959 (−0.2079, −0.1824); G_AP −0.3242 (−0.3605, −0.2887).

## Group split = 0

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 3,170 | 2,877 | 13,400 | 0.8232 |

W used: **0.8232** (the excluded share of the scored negatives).
Rows left out: none (of 19,447 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 678 clusters, 678 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8777 | 0.8393 | +0.0384 (+0.0209, +0.0552) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.8165, +0.8300]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.823 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0466 (0.0255, 0.0673): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0412 (0.0161, 0.1052), the largest deviation of a tier's Δ from Δ_O over tiers t1 (952), t2 (949), t3 (976); c*/h = 1.13. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.6103 | 0.8059 | Δ_U −0.1956 (−0.2295, −0.1623) |
| AUROC on the target | 0.6576 | 0.8118 | Δ_target −0.1542 (−0.1783, −0.1306) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.1926 (−0.2211, −0.1632).
- c = 0.2340 (0.1944, 0.2725) is at or above c* = 0.0466; Δ_target has the opposite sign to Δ_O.
- c/h = 5.68: variation within O understates the change across regions.
- Δ_target/Δ_O = −4.02 (−7.70, −2.65).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **reversal** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 5.8%.

### Average precision at a fixed positive share (π = 0.1630)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.6581 | 0.5034 | +0.1547 (+0.1001, +0.2107) |
| U | 0.2002 | 0.4190 | −0.2188 (−0.2389, −0.1973) |
| Target | 0.2258 | 0.4316 | −0.2058 (−0.2243, −0.1852) |

G_AP = ΔAP_target − ΔAP_O = −0.3605 (−0.4181, −0.3041).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 1

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 3,283 | 2,971 | 13,316 | 0.8176 |

W used: **0.8176** (the excluded share of the scored negatives).
Rows left out: none (of 19,570 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 650 clusters, 650 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8480 | 0.8279 | +0.0200 (−0.0086, +0.0475) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.8139, +0.8212]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.818 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0245 (0.0019, 0.0575): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0184 (0.0063, 0.0663), the largest deviation of a tier's Δ from Δ_O over tiers t1 (987), t2 (982), t3 (1,002); c*/h = 1.33. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.5685 | 0.7678 | Δ_U −0.1993 (−0.2353, −0.1618) |
| AUROC on the target | 0.6195 | 0.7788 | Δ_target −0.1593 (−0.1867, −0.1304) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.1793 (−0.2124, −0.1454).
- c = 0.2193 (0.1756, 0.2613) is at or above c* = 0.0245; Δ_target has the opposite sign to Δ_O.
- c/h = 11.93: variation within O understates the change across regions.
- Δ_target/Δ_O = −7.95 (−58.74, +45.27).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **no statement about the order** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 5.5%.

### Average precision at a fixed positive share (π = 0.1678)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.6098 | 0.4978 | +0.1120 (+0.0490, +0.1723) |
| U | 0.1939 | 0.3452 | −0.1513 (−0.1741, −0.1271) |
| Target | 0.2188 | 0.3643 | −0.1456 (−0.1679, −0.1215) |

G_AP = ΔAP_target − ΔAP_O = −0.2576 (−0.3180, −0.1925).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 2

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 3,522 | 3,276 | 13,565 | 0.8055 |

W used: **0.8055** (the excluded share of the scored negatives).
Rows left out: none (of 20,363 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 689 clusters, 689 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8619 | 0.8386 | +0.0233 (−0.0047, +0.0511) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.8009, +0.8100]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.805 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0290 (0.0025, 0.0634): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0411 (0.0149, 0.1079), the largest deviation of a tier's Δ from Δ_O over tiers t1 (1,038), t2 (1,111), t3 (1,127); c*/h = 0.70. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.5226 | 0.8006 | Δ_U −0.2780 (−0.3192, −0.2349) |
| AUROC on the target | 0.5886 | 0.8080 | Δ_target −0.2194 (−0.2499, −0.1885) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.2427 (−0.2762, −0.2069).
- c = 0.3014 (0.2528, 0.3452) is at or above c* = 0.0290; Δ_target has the opposite sign to Δ_O.
- c/h = 7.33: variation within O understates the change across regions.
- Δ_target/Δ_O = −9.40 (−69.85, +50.57).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **no statement about the order** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 7.5%.

### Average precision at a fixed positive share (π = 0.1730)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.6382 | 0.5199 | +0.1183 (+0.0473, +0.1959) |
| U | 0.1801 | 0.4280 | −0.2479 (−0.2701, −0.2253) |
| Target | 0.2068 | 0.4431 | −0.2362 (−0.2579, −0.2124) |

G_AP = ΔAP_target − ΔAP_O = −0.3545 (−0.4268, −0.2886).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: bootstrap=2000, seed=20261004, ap_share_option=rows
