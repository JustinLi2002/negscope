# negscope: ESM2-augmented vs baseline

Δ = AUROC(ESM2-augmented) − AUROC(baseline). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `ptm_phosphorylation_st.tsv.gz`.

## Summary over 3 groups of `split`

| Group | W | Δ_O | c* | h | Δ_U | c | Δ_target | Sign persists |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.430 | +0.0315 | 0.0732 | 0.0232 | −0.0986 | 0.1301 | −0.0244 | no |
| 1 | 0.467 | +0.0315 | 0.0674 | 0.0248 | −0.1203 | 0.1518 | −0.0394 | no |
| 2 | 0.442 | +0.0307 | 0.0695 | 0.0159 | −0.0746 | 0.1053 | −0.0158 | no |
| Mean | 0.446 | +0.0312 | 0.0701 | 0.0213 | −0.0978 | 0.1291 | −0.0266 | 0/3 |

Means over groups, with 95% intervals from replicate-wise means: Δ_O +0.0312 (+0.0277, +0.0347); Δ_U −0.0978 (−0.1085, −0.0876); c 0.1291 (0.1185, 0.1395); c* 0.0701 (0.0618, 0.0785); Δ_target −0.0266 (−0.0317, −0.0216); h 0.0213 (0.0159, 0.0275); ΔAP_O +0.0704 (+0.0612, +0.0795); ΔAP_target −0.1395 (−0.1525, −0.1261); G_AP −0.2100 (−0.2233, −0.1958).

## Group split = 0

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 18,886 | 51,426 | 38,755 | 0.4297 |

W used: **0.4297** (the excluded share of the scored negatives).
Rows left out: none (of 109,067 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 1,343 clusters, 1,343 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8963 | 0.8648 | +0.0315 (+0.0253, +0.0381) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.4118, +0.4477]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- A strict ordering is identified exactly when |Δ_O| > W/(1 − W) = 0.7536; at equality a tie is allowed. Here |Δ_O| = 0.0315 is below that. W ≤ 0.5 alone certifies nothing.
- Break-even regional difference c* = |Δ_O|/W = 0.0732 (0.0583, 0.0889): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0232 (0.0145, 0.0341), the largest deviation of a tier's Δ from Δ_O over tiers t1 (17,142), t2 (16,950), t3 (17,334); c*/h = 3.15. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.7767 | 0.8753 | Δ_U −0.0986 (−0.1157, −0.0821) |
| AUROC on the target | 0.8449 | 0.8693 | Δ_target −0.0244 (−0.0329, −0.0167) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0559 (−0.0628, −0.0490).
- c = 0.1301 (0.1134, 0.1467) is at or above c* = 0.0732; Δ_target has the opposite sign to Δ_O.
- c/h = 5.60: variation within O understates the change across regions.
- Δ_target/Δ_O = −0.78 (−1.25, −0.47).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **reversal** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 3.3%.

### Average precision at a fixed positive share (π = 0.1732)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.6939 | 0.6256 | +0.0683 (+0.0530, +0.0831) |
| U | 0.3594 | 0.6197 | −0.2603 (−0.2878, −0.2321) |
| Target | 0.4914 | 0.6228 | −0.1314 (−0.1522, −0.1102) |

G_AP = ΔAP_target − ΔAP_O = −0.1997 (−0.2206, −0.1783).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 1

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 17,279 | 46,490 | 40,764 | 0.4672 |

W used: **0.4672** (the excluded share of the scored negatives).
Rows left out: none (of 104,533 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 1,250 clusters, 1,250 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8979 | 0.8664 | +0.0315 (+0.0258, +0.0374) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.4504, +0.4840]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- A strict ordering is identified exactly when |Δ_O| > W/(1 − W) = 0.8768; at equality a tie is allowed. Here |Δ_O| = 0.0315 is below that. W ≤ 0.5 alone certifies nothing.
- Break-even regional difference c* = |Δ_O|/W = 0.0674 (0.0539, 0.0821): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0248 (0.0142, 0.0369), the largest deviation of a tier's Δ from Δ_O over tiers t1 (15,412), t2 (15,569), t3 (15,509); c*/h = 2.72. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.7587 | 0.8789 | Δ_U −0.1203 (−0.1426, −0.0986) |
| AUROC on the target | 0.8328 | 0.8722 | Δ_target −0.0394 (−0.0491, −0.0297) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0709 (−0.0805, −0.0617).
- c = 0.1518 (0.1306, 0.1743) is at or above c* = 0.0674; Δ_target has the opposite sign to Δ_O.
- c/h = 6.12: variation within O understates the change across regions.
- Δ_target/Δ_O = −1.25 (−1.80, −0.85).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **reversal** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 3.8%.

### Average precision at a fixed positive share (π = 0.1653)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.6874 | 0.6136 | +0.0738 (+0.0580, +0.0906) |
| U | 0.3089 | 0.6126 | −0.3037 (−0.3315, −0.2749) |
| Target | 0.4308 | 0.6128 | −0.1820 (−0.2050, −0.1579) |

G_AP = ΔAP_target − ΔAP_O = −0.2558 (−0.2802, −0.2308).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 2

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 18,590 | 50,233 | 39,813 | 0.4421 |

W used: **0.4421** (the excluded share of the scored negatives).
Rows left out: none (of 108,636 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 1,328 clusters, 1,328 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.9024 | 0.8717 | +0.0307 (+0.0249, +0.0365) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.4250, +0.4593]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- A strict ordering is identified exactly when |Δ_O| > W/(1 − W) = 0.7926; at equality a tie is allowed. Here |Δ_O| = 0.0307 is below that. W ≤ 0.5 alone certifies nothing.
- Break-even regional difference c* = |Δ_O|/W = 0.0695 (0.0554, 0.0836): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0159 (0.0076, 0.0267), the largest deviation of a tier's Δ from Δ_O over tiers t1 (16,710), t2 (16,721), t3 (16,802); c*/h = 4.38. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.7975 | 0.8721 | Δ_U −0.0746 (−0.0902, −0.0603) |
| AUROC on the target | 0.8561 | 0.8719 | Δ_target −0.0158 (−0.0235, −0.0085) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0466 (−0.0537, −0.0401).
- c = 0.1053 (0.0902, 0.1216) is at or above c* = 0.0695; Δ_target has the opposite sign to Δ_O.
- c/h = 6.64: variation within O understates the change across regions.
- Δ_target/Δ_O = −0.52 (−0.88, −0.25).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **reversal** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 2.6%.

### Average precision at a fixed positive share (π = 0.1711)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.6997 | 0.6306 | +0.0692 (+0.0536, +0.0850) |
| U | 0.3799 | 0.5893 | −0.2094 (−0.2372, −0.1811) |
| Target | 0.5059 | 0.6111 | −0.1052 (−0.1267, −0.0839) |

G_AP = ΔAP_target − ΔAP_O = −0.1744 (−0.1975, −0.1522).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: bootstrap=2000, seed=20261004, ap_share_option=rows
