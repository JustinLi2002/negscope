# negscope: ESM2-augmented vs baseline

Δ = AUROC(ESM2-augmented) − AUROC(baseline). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `ptm_ubiquitination_k.tsv.gz`.

## Summary over 3 groups of `split`

| Group | W | Δ_O | c* | h | Δ_U | c | Δ_target | Sign persists |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.606 | +0.0465 | 0.0767 | 0.0331 | −0.0559 | 0.1023 | −0.0155 | no |
| 1 | 0.640 | +0.0465 | 0.0727 | 0.0322 | −0.0402 | 0.0867 | −0.0089 | no |
| 2 | 0.599 | +0.0428 | 0.0715 | 0.0297 | −0.0448 | 0.0876 | −0.0097 | no |
| Mean | 0.615 | +0.0453 | 0.0736 | 0.0317 | −0.0470 | 0.0922 | −0.0114 | 0/3 |

Means over groups, with 95% intervals from replicate-wise means: Δ_O +0.0453 (+0.0392, +0.0511); Δ_U −0.0470 (−0.0589, −0.0352); c 0.0922 (0.0788, 0.1056); c* 0.0736 (0.0629, 0.0844); Δ_target −0.0114 (−0.0180, −0.0044); h 0.0317 (0.0197, 0.0447); ΔAP_O +0.1369 (+0.1220, +0.1507); ΔAP_target −0.0310 (−0.0421, −0.0192); G_AP −0.1680 (−0.1819, −0.1515).

## Group split = 0

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 10,636 | 13,918 | 21,381 | 0.6057 |

W used: **0.6057** (the excluded share of the scored negatives).
Rows left out: none (of 45,935 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 1,202 clusters, 1,202 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8668 | 0.8204 | +0.0465 (+0.0339, +0.0580) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.5874, +0.6240]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.606 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0767 (0.0557, 0.0982): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0331 (0.0146, 0.0534), the largest deviation of a tier's Δ from Δ_O over tiers t1 (4,636), t2 (4,557), t3 (4,725); c*/h = 2.31. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.7107 | 0.7666 | Δ_U −0.0559 (−0.0752, −0.0351) |
| AUROC on the target | 0.7722 | 0.7878 | Δ_target −0.0155 (−0.0270, −0.0035) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0620 (−0.0737, −0.0489).
- c = 0.1023 (0.0780, 0.1261) is at or above c* = 0.0767; Δ_target has the opposite sign to Δ_O.
- c/h = 3.09: variation within O understates the change across regions.
- Δ_target/Δ_O = −0.33 (−0.72, −0.06).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **reversal** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 2.6%.

### Average precision at a fixed positive share (π = 0.2315)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.7079 | 0.5727 | +0.1352 (+0.1089, +0.1607) |
| U | 0.3801 | 0.4631 | −0.0830 (−0.1058, −0.0570) |
| Target | 0.4622 | 0.5005 | −0.0383 (−0.0572, −0.0179) |

G_AP = ΔAP_target − ΔAP_O = −0.1735 (−0.1991, −0.1454).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 1

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 10,109 | 13,091 | 23,229 | 0.6396 |

W used: **0.6396** (the excluded share of the scored negatives).
Rows left out: none (of 46,429 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 1,114 clusters, 1,114 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8625 | 0.8159 | +0.0465 (+0.0368, +0.0568) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.6228, +0.6563]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.640 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0727 (0.0562, 0.0908): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0322 (0.0083, 0.0566), the largest deviation of a tier's Δ from Δ_O over tiers t1 (4,332), t2 (4,351), t3 (4,408); c*/h = 2.26. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.7140 | 0.7542 | Δ_U −0.0402 (−0.0620, −0.0197) |
| AUROC on the target | 0.7675 | 0.7764 | Δ_target −0.0089 (−0.0203, +0.0032) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0555 (−0.0688, −0.0418).
- c = 0.0867 (0.0628, 0.1118) is at or above c* = 0.0727; Δ_target has the opposite sign to Δ_O.
- c/h = 2.69: variation within O understates the change across regions.
- Δ_target/Δ_O = −0.19 (−0.48, +0.07).
- Outcome under the paper's four-way rule: **shrinkage** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **ratio** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 2.2%.

### Average precision at a fixed positive share (π = 0.2177)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.6907 | 0.5460 | +0.1446 (+0.1183, +0.1718) |
| U | 0.3726 | 0.4380 | −0.0655 (−0.0885, −0.0412) |
| Target | 0.4441 | 0.4715 | −0.0273 (−0.0456, −0.0074) |

G_AP = ΔAP_target − ΔAP_O = −0.1720 (−0.1982, −0.1449).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

## Group split = 2

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 10,739 | 14,067 | 21,022 | 0.5991 |

W used: **0.5991** (the excluded share of the scored negatives).
Rows left out: none (of 45,828 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 1,162 clusters, 1,162 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | ESM2-augmented | baseline | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8653 | 0.8225 | +0.0428 (+0.0330, +0.0514) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.5819, +0.6163]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.599 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0715 (0.0547, 0.0869): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0297 (0.0133, 0.0509), the largest deviation of a tier's Δ from Δ_O over tiers t1 (4,648), t2 (4,667), t3 (4,752); c*/h = 2.41. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | ESM2-augmented | baseline | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.7252 | 0.7701 | Δ_U −0.0448 (−0.0659, −0.0242) |
| AUROC on the target | 0.7814 | 0.7911 | Δ_target −0.0097 (−0.0209, +0.0021) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0525 (−0.0635, −0.0411).
- c = 0.0876 (0.0652, 0.1101) is at or above c* = 0.0715; Δ_target has the opposite sign to Δ_O.
- c/h = 2.95: variation within O understates the change across regions.
- Δ_target/Δ_O = −0.23 (−0.58, +0.05).
- Outcome under the paper's four-way rule: **shrinkage** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **ratio** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 2.2%.

### Average precision at a fixed positive share (π = 0.2343)

| Negatives | ESM2-augmented | baseline | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.7052 | 0.5742 | +0.1310 (+0.1068, +0.1522) |
| U | 0.3969 | 0.4690 | −0.0721 (−0.0981, −0.0452) |
| Target | 0.4785 | 0.5059 | −0.0273 (−0.0485, −0.0062) |

G_AP = ΔAP_target − ΔAP_O = −0.1583 (−0.1824, −0.1318).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: bootstrap=2000, seed=20261004, ap_share_option=rows
