# negscope: ESM2-augmented vs baseline

Δ = AUROC(ESM2-augmented) − AUROC(baseline). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `ptm_sumoylation_k.tsv.gz`.

## Summary over 3 groups of `split`

| Group | W | Δ_O | c* | h | Δ_U | c | Δ_target | Sign persists |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.773 | +0.0329 | 0.0426 | 0.0362 | −0.1081 | 0.1410 | −0.0761 | no |
| 1 | 0.727 | +0.0180 | 0.0248 | 0.0442 | −0.0978 | 0.1158 | −0.0662 | no |
| 2 | 0.804 | +0.0555 | 0.0690 | 0.0336 | −0.0841 | 0.1396 | −0.0568 | no |
| Mean | 0.768 | +0.0355 | 0.0455 | 0.0380 | −0.0967 | 0.1321 | −0.0663 | 0/3 |

Means over groups, with 95% intervals from replicate-wise means: Δ_O +0.0355 (+0.0239, +0.0470); Δ_U −0.0967 (−0.1137, −0.0795); c 0.1321 (0.1114, 0.1513); c* 0.0455 (0.0305, 0.0607); Δ_target −0.0663 (−0.0784, −0.0534); h 0.0380 (0.0247, 0.0584); ΔAP_O +0.1032 (+0.0744, +0.1317); ΔAP_target −0.1109 (−0.1258, −0.0931); G_AP −0.2142 (−0.2448, −0.1813).

## Group split = 0

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 3,742 | 4,122 | 14,026 | 0.7729 |

W used: **0.7729** (the excluded share of the scored negatives).
Rows left out: none (of 21,890 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 629 clusters, 629 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8559 | 0.8230 | +0.0329 (+0.0110, +0.0543) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.7654, +0.7803]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.773 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0426 (0.0142, 0.0709): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0362 (0.0132, 0.0730), the largest deviation of a tier's Δ from Δ_O over tiers t1 (1,365), t2 (1,379), t3 (1,378); c*/h = 1.18. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.6507 | 0.7588 | Δ_U −0.1081 (−0.1416, −0.0735) |
| AUROC on the target | 0.6973 | 0.7734 | Δ_target −0.0761 (−0.1021, −0.0492) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.1090 (−0.1320, −0.0824).
- c = 0.1410 (0.1047, 0.1765) is at or above c* = 0.0426; Δ_target has the opposite sign to Δ_O.
- c/h = 3.89: variation within O understates the change across regions.
- Δ_target/Δ_O = −2.31 (−7.59, −1.04).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **reversal** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 3.5%.

### Average precision at a fixed positive share (π = 0.1709)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.6413 | 0.5200 | +0.1213 (+0.0818, +0.1633) |
| U | 0.2625 | 0.3964 | −0.1339 (−0.1615, −0.1032) |
| Target | 0.3010 | 0.4188 | −0.1178 (−0.1443, −0.0887) |

G_AP = ΔAP_target − ΔAP_O = −0.2391 (−0.2796, −0.1949).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 1

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 4,235 | 6,053 | 16,116 | 0.7270 |

W used: **0.7270** (the excluded share of the scored negatives).
Rows left out: none (of 26,404 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 649 clusters, 649 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8429 | 0.8249 | +0.0180 (+0.0005, +0.0350) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.7220, +0.7319]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.727 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0248 (0.0028, 0.0482): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0442 (0.0192, 0.0688), the largest deviation of a tier's Δ from Δ_O over tiers t1 (2,013), t2 (1,982), t3 (2,058); c*/h = 0.56. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.6651 | 0.7629 | Δ_U −0.0978 (−0.1246, −0.0729) |
| AUROC on the target | 0.7137 | 0.7798 | Δ_target −0.0662 (−0.0840, −0.0495) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0842 (−0.1060, −0.0614).
- c = 0.1158 (0.0827, 0.1499) is at or above c* = 0.0248; Δ_target has the opposite sign to Δ_O.
- c/h = 2.62: variation within O understates the change across regions.
- Δ_target/Δ_O = −3.68 (−21.80, −1.30).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **reversal** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 2.9%.

### Average precision at a fixed positive share (π = 0.1604)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.5575 | 0.5203 | +0.0371 (−0.0129, +0.0913) |
| U | 0.2439 | 0.3800 | −0.1360 (−0.1655, −0.1057) |
| Target | 0.2855 | 0.4096 | −0.1242 (−0.1509, −0.0957) |

G_AP = ΔAP_target − ΔAP_O = −0.1613 (−0.2206, −0.1027).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 2

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 3,636 | 3,660 | 14,996 | 0.8038 |

W used: **0.8038** (the excluded share of the scored negatives).
Rows left out: none (of 22,292 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 604 clusters, 604 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8599 | 0.8045 | +0.0555 (+0.0330, +0.0751) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.7929, +0.8147]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.804 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0690 (0.0397, 0.0949): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0336 (0.0098, 0.0751), the largest deviation of a tier's Δ from Δ_O over tiers t1 (1,203), t2 (1,236), t3 (1,221); c*/h = 2.06. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.6647 | 0.7488 | Δ_U −0.0841 (−0.1111, −0.0554) |
| AUROC on the target | 0.7030 | 0.7598 | Δ_target −0.0568 (−0.0768, −0.0353) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.1122 (−0.1354, −0.0848).
- c = 0.1396 (0.1036, 0.1729) is at or above c* = 0.0690; Δ_target has the opposite sign to Δ_O.
- c/h = 4.16: variation within O understates the change across regions.
- Δ_target/Δ_O = −1.02 (−1.96, −0.56).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **reversal** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 3.5%.

### Average precision at a fixed positive share (π = 0.1631)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.6286 | 0.4773 | +0.1513 (+0.0962, +0.2009) |
| U | 0.2678 | 0.3750 | −0.1073 (−0.1342, −0.0740) |
| Target | 0.3004 | 0.3913 | −0.0909 (−0.1163, −0.0602) |

G_AP = ΔAP_target − ΔAP_O = −0.2421 (−0.2981, −0.1813).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: bootstrap=2000, seed=20261004, ap_share_option=rows
