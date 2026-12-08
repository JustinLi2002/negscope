# negscope: Topsy-Turvy vs D-SCRIPT

Δ = AUROC(Topsy-Turvy) − AUROC(D-SCRIPT). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `ppi_input.tsv`.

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

| | Topsy-Turvy | D-SCRIPT | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.8124 | 0.7824 | +0.0299 (+0.0093, +0.0504) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.9180, +0.9228]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.920 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0325 (0.0102, 0.0548): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.

### 3. The excluded region, measured

| | Topsy-Turvy | D-SCRIPT | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.7977 | 0.7423 | Δ_U +0.0554 (+0.0371, +0.0740) |
| AUROC on the target | 0.7989 | 0.7455 | Δ_target +0.0534 (+0.0355, +0.0717) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = +0.0234 (+0.0103, +0.0370).
- c = 0.0255 (0.0112, 0.0402) is below c* = 0.0325; Δ_target has the same sign as Δ_O.
- Δ_target/Δ_O = +1.78 (+1.24, +4.20).
- Outcome under the paper's four-way rule: **amplification** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **ratio** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by ε and the regional term by 4Wε, so cancelling the regional term needs ε above 0.6%.

### Average precision at a fixed positive share (π = 0.5000)

| Negatives | Topsy-Turvy | D-SCRIPT | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.8438 | 0.8255 | +0.0183 (+0.0012, +0.0360) |
| U | 0.8180 | 0.7891 | +0.0289 (+0.0119, +0.0457) |
| Target | 0.8200 | 0.7918 | +0.0281 (+0.0118, +0.0444) |

G_AP = ΔAP_target − ΔAP_O = +0.0099 (−0.0051, +0.0251).

Every region keeps the same positives at the same share π. AP is not linear in the negative mixture, so the identification interval, c* and h above apply to AUROC only.

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.1.0; options: endpoints=['protein_a', 'protein_b'], target_counts=[2733253.0, 31613886.0], bootstrap=2000, seed=20261118, ap_share_option=0.5
