# negscope: Topsy-Turvy vs TUnA-R

Δ = AUROC(Topsy-Turvy) − AUROC(TUnA-R). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `ppi_input.tsv`.

## Denominators

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 10,000 | 10,000 | 10,000 | 0.5000 |
| Target | | 2,733,253 | 31,613,886 | 0.9204 |

W used: **0.9204** (from the target counts, held fixed in every replicate).
The scored rows' own excluded share (0.5000) differs from the target's (0.9204). Each region's rows are weighted to the region's target share; the rows' share would misstate the target.
Rows left out: none (of 30,000 rows).
Intervals: 95% percentiles of 2,000 bootstrap replicates over 8,228 entities (a row's weight is the product of its two entities' Poisson(1) weights), 8,228 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | Topsy-Turvy | TUnA-R | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8124 | 0.6906 | +0.1218 (+0.0969, +0.1470) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.9107, +0.9301]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.920 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.1323 (0.1053, 0.1597): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.

### 3. The excluded region, measured

| | Topsy-Turvy | TUnA-R | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.7977 | 0.7364 | Δ_U +0.0613 (+0.0393, +0.0831) |
| AUROC on the target | 0.7989 | 0.7328 | Δ_target +0.0661 (+0.0441, +0.0879) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.0557 (−0.0707, −0.0406).
- c = 0.0605 (0.0442, 0.0768) is below c* = 0.1323; Δ_target has the same sign as Δ_O.
- Δ_target/Δ_O = +0.54 (+0.43, +0.65).
- Outcome under the paper's four-way rule: **stable** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **ratio** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 1.5%.

### Average precision at a fixed positive share (π = 0.5000)

| Negatives | Topsy-Turvy | TUnA-R | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.8438 | 0.6948 | +0.1490 (+0.1236, +0.1752) |
| U | 0.8180 | 0.7348 | +0.0832 (+0.0596, +0.1066) |
| Target | 0.8200 | 0.7314 | +0.0885 (+0.0658, +0.1113) |

G_AP = ΔAP_target − ΔAP_O = −0.0605 (−0.0799, −0.0418).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: endpoints=['protein_a', 'protein_b'], target_counts=[2733253.0, 31613886.0], bootstrap=2000, seed=20261118, ap_share_option=0.5
