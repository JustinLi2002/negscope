# negscope: ESM2-augmented vs baseline

Δ = AUROC(ESM2-augmented) − AUROC(baseline). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `ptm_methylation_r.tsv.gz`.

## Summary over 3 groups of `split`

| Group | W | Δ_O | c* | h | Δ_U | c | Δ_target | Sign persists |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.889 | +0.0792 | 0.0891 | 0.0860 | −0.3021 | 0.3813 | −0.2597 | no |
| 1 | 0.948 | +0.0298 | 0.0314 | 0.1544 | −0.2328 | 0.2626 | −0.2193 | no |
| 2 | 0.927 | +0.0775 | 0.0836 | 0.1111 | −0.2137 | 0.2911 | −0.1924 | no |
| Mean | 0.921 | +0.0622 | 0.0680 | 0.1172 | −0.2495 | 0.3117 | −0.2238 | 0/3 |

Means over groups, with 95% intervals from replicate-wise means: Δ_O +0.0622 (+0.0170, +0.1032); Δ_U −0.2495 (−0.2807, −0.2183); c 0.3117 (0.2560, 0.3623); c* 0.0680 (0.0380, 0.1125); Δ_target −0.2238 (−0.2501, −0.1968); h 0.1172 (0.0719, 0.2278); ΔAP_O +0.2042 (+0.1363, +0.2946); ΔAP_target −0.2252 (−0.2532, −0.1958); G_AP −0.4294 (−0.5174, −0.3575).

## Group split = 0

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 1,037 | 539 | 4,306 | 0.8888 |

W used: **0.8888** (the excluded share of the scored negatives).
Rows left out: none (of 5,882 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 396 clusters, 396 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8960 | 0.8168 | +0.0792 (+0.0215, +0.1274) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.8799, +0.8976]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.889 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0891 (0.0244, 0.1441): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0860 (0.0363, 0.3255), the largest deviation of a tier's Δ from Δ_O over tiers t1 (176), t2 (172), t3 (191); c*/h = 1.04. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.4690 | 0.7711 | Δ_U −0.3021 (−0.3576, −0.2386) |
| AUROC on the target | 0.5165 | 0.7762 | Δ_target −0.2597 (−0.3005, −0.2125) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.3389 (−0.3983, −0.2711).
- c = 0.3813 (0.2955, 0.4527) is at or above c* = 0.0891; Δ_target has the opposite sign to Δ_O.
- c/h = 4.44: variation within O understates the change across regions.
- Δ_target/Δ_O = −3.28 (−10.89, −1.84).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **reversal** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 9.5%.

### Average precision at a fixed positive share (π = 0.1763)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.7101 | 0.4971 | +0.2130 (+0.0982, +0.3274) |
| U | 0.1828 | 0.4340 | −0.2512 (−0.2978, −0.2024) |
| Target | 0.1983 | 0.4399 | −0.2416 (−0.2840, −0.1963) |

G_AP = ΔAP_target − ΔAP_O = −0.4546 (−0.5702, −0.3351).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 1

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 893 | 247 | 4,547 | 0.9485 |

W used: **0.9485** (the excluded share of the scored negatives).
Rows left out: none (of 5,687 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 364 clusters, 364 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8087 | 0.7789 | +0.0298 (−0.0737, +0.1293) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.9469, +0.9500]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.948 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0314 (0.0020, 0.1346): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.1544 (0.0409, 0.3279), the largest deviation of a tier's Δ from Δ_O over tiers t1 (61), t2 (94), t3 (92); c*/h = 0.20. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.5262 | 0.7590 | Δ_U −0.2328 (−0.2835, −0.1830) |
| AUROC on the target | 0.5408 | 0.7600 | Δ_target −0.2193 (−0.2637, −0.1749) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.2490 (−0.3529, −0.1348).
- c = 0.2626 (0.1413, 0.3717) is at or above c* = 0.0314; Δ_target has the opposite sign to Δ_O.
- c/h = 1.70: variation within O understates the change across regions.
- Δ_target/Δ_O = −7.36 (−50.39, +65.63).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **no statement about the order** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 6.6%.

### Average precision at a fixed positive share (π = 0.1570)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.5892 | 0.4183 | +0.1709 (+0.0284, +0.3775) |
| U | 0.1733 | 0.4377 | −0.2644 (−0.3266, −0.1966) |
| Target | 0.1790 | 0.4354 | −0.2564 (−0.3153, −0.1906) |

G_AP = ΔAP_target − ΔAP_O = −0.4273 (−0.6291, −0.2745).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 2

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 962 | 360 | 4,583 | 0.9272 |

W used: **0.9272** (the excluded share of the scored negatives).
Rows left out: none (of 5,905 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 385 clusters, 385 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8806 | 0.8031 | +0.0775 (+0.0081, +0.1277) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.9215, +0.9328]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.927 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0836 (0.0136, 0.1359): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.1111 (0.0158, 0.2476), the largest deviation of a tier's Δ from Δ_O over tiers t1 (79), t2 (146), t3 (135); c*/h = 0.75. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.5508 | 0.7645 | Δ_U −0.2137 (−0.2654, −0.1623) |
| AUROC on the target | 0.5748 | 0.7673 | Δ_target −0.1924 (−0.2374, −0.1471) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.2699 (−0.3228, −0.1940).
- c = 0.2911 (0.2029, 0.3474) is at or above c* = 0.0836; Δ_target has the opposite sign to Δ_O.
- c/h = 2.62: variation within O understates the change across regions.
- Δ_target/Δ_O = −2.48 (−10.39, −1.16).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **reversal** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 7.3%.

### Average precision at a fixed positive share (π = 0.1629)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.7288 | 0.5002 | +0.2286 (+0.1382, +0.3323) |
| U | 0.2039 | 0.3859 | −0.1820 (−0.2281, −0.1389) |
| Target | 0.2145 | 0.3921 | −0.1776 (−0.2237, −0.1332) |

G_AP = ΔAP_target − ΔAP_O = −0.4063 (−0.5024, −0.3253).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: bootstrap=2000, seed=20261004, ap_share_option=rows
