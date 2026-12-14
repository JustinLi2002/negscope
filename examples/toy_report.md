# negscope: model A vs model B

Δ = AUROC(model A) − AUROC(model B). Positives are fixed; the eligibility rule splits the negatives into the eligible region O and the excluded region U. Input: `toy.tsv`.

## Denominators

| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |
|---|---|---|---|---|
| Rows scored by both models | 1,881 | 720 | 3,095 | 0.8113 |

W used: **0.8113** (the excluded share of the scored negatives).
Rows left out: none (of 5,696 rows).
Intervals: 95% percentiles of 500 bootstrap replicates over 200 clusters, 200 of them in this comparison; 0 replicates redrawn because the positives or a region received no weight.

### 1. The eligible region

| | model A | model B | Δ_O (95% interval) |
|---|---|---|---|
| AUROC on O | 0.7670 | 0.6872 | +0.0798 (+0.0545, +0.1062) |

### 2. What the eligible region can settle

- Identification interval for Δ_target, letting the excluded-region difference take any value from −1 to 1: [−0.7962, +0.8263]. It contains zero: without assumptions about U the target ordering is not identified. This does not show that a reversal has occurred.
- W = 0.811 exceeds one half, so no eligible-region advantage could identify a strict ordering without assumptions about U.
- Break-even regional difference c* = |Δ_O|/W = 0.0983 (0.0672, 0.1304): the sign of Δ_O persists whenever c = |Δ_U − Δ_O| is below it.
- Within-O scale h = 0.0147 (0.0009, 0.0419), the largest deviation of a tier's Δ from Δ_O over tiers deep (366), shallow (354); c*/h = 6.69. h is a reference scale set by the chosen tiers, not a bound on the excluded region.

### 3. The excluded region, measured

| | model A | model B | Δ (95% interval) |
|---|---|---|---|
| AUROC on U | 0.6218 | 0.6967 | Δ_U −0.0748 (−0.0954, −0.0535) |
| AUROC on the target | 0.6492 | 0.6949 | Δ_target −0.0457 (−0.0648, −0.0253) |

- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = −0.1254 (−0.1488, −0.1039).
- c = 0.1546 (0.1279, 0.1822) is at or above c* = 0.0983; Δ_target has the opposite sign to Δ_O.
- c/h = 10.52: variation within O understates the change across regions.
- Δ_target/Δ_O = −0.57 (−1.09, −0.26).
- Outcome under the paper's four-way rule: **reversal** (reversal if the signs differ and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if |Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).
- Reading under the paper's ratio rule: **reversal** (a reversal needs opposite signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's interval excludes zero).
- Label error: if at most a share ε of each region's scored negatives were undetected positives, each AUROC could move by at most ε and the regional term by at most 4Wε. The implied lower bound on the common cap needed to cancel the change is approximately 3.87%.

### Average precision at a fixed positive share (π = 0.3302)

| Negatives | model A | model B | ΔAP (95% interval) |
|---|---|---|---|
| O | 0.6426 | 0.5061 | +0.1365 (+0.0958, +0.1753) |
| U | 0.4505 | 0.5315 | −0.0810 (−0.1103, −0.0520) |
| Target | 0.4769 | 0.5263 | −0.0494 (−0.0778, −0.0207) |

G_AP = ΔAP_target − ΔAP_O = −0.1859 (−0.2206, −0.1482).

Every region keeps the same positives at the same share π. AP uses score thresholds. The linear mixture identity, c* and h above apply to full AUROC only.

### Unrestricted score completions

| Metric | A − B on O | Possible target extremes | Measured target |
|---|---:|---:|---:|
| AP | +0.1365329 | [-0.6297877, +0.6864896] | -0.04941549 |
| pAUC@0.01 | +0.0008405694 | [-0.0009126932, +0.002012133] | -2.099355e-05 |
| pAUC@0.05 | +0.005417479 | [-0.01548133, +0.02184823] | -0.0008279665 |

Extremes condition on positive and eligible scores. Raw partial areas use linear ROC interpolation up to the stated FPR. A strict partial-area ranking requires W below both the cutoff and one half. AP uses the specified share and groups ties.

### Paired negative deletions at fixed W

| O / U caps | Max rows O / U | Before scoring U | Measured target | Target minus O |
|---|---|---|---|---|
| 0.05 / 0.05 | 36 / 154 | [-0.8034291, +0.8334794] | [-0.08685217, -0.008000771] | [-0.1901584, -0.06391948] |

Caps apply separately within regions. Positive labels stay fixed. These are separate extrema over whole-row deletions, not contamination estimates or sampling intervals.

- First common cap allowing loss of the strict sign (target): 6.20355412% (at most 44 in O and 192 in U).
- First common cap allowing loss of the strict sign (change): 11.11111111% (at most 80 in O and 343 in U).

### Notes

- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because AUROC is linear in the negative mixture.
- The identification interval describes what the excluded region could change; it is not a confidence interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about candidates that were never scored.
- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the ordering is identified.

negscope 0.2.0; options: bootstrap=500, seed=7, ap_share_option=rows, max_fpr=(0.01, 0.05), trim=((0.05, 0.05),)
