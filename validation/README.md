# Validation against the paper's tables

Each script does three things:

1. It rebuilds one domain's input table from the archived data.
2. It runs `negscope compare` on that table once per comparison, in this process, through `negscope.cli.main`.
3. It compares every number in the JSON report with the value recorded when the paper's tables were made.

The scripts add `../src` to the import path and need numpy and pandas, plus pyarrow for the variant table. Table numbers refer to the manuscript of 2 December 2026.

```bash
python -I validate_vep.py VEP_ROOT AP_VEP_TSV OUT_DIR
python -I validate_ppi.py PPI_RESULTS_DIR AP_PPI_TSV OUT_DIR
python -I validate_ptm.py ZENODO_X RECORDED_DIR AP_DIR OUT_DIR
```

Each script writes the following to `OUT_DIR`:

- its input tables;
- one report per comparison (`reports/`);
- every compared number (`*_check.tsv`: case, quantity, negscope value, recorded value, measure, difference and tolerance);
- a summary (`*_check.txt`).

`results/` keeps the summaries, the check tables and the Markdown reports of the run below. A script exits with code 1 if any check fails.

## Results

The run used negscope 0.1.0 with numpy 1.26.4 on 2 December 2026.

| Domain | Tables | Checks | Failed | Agreement |
|---|---|---|---|---|
| Variant effects | Table 4, Supplementary Tables 1 and 5 | 800 | 0 | largest absolute difference 2.2 × 10⁻¹⁶ |
| Protein interactions | Extended Data Table 4, Supplementary Table 5 | 192 | 0 | every number identical |
| Modification sites | Table 1(C), Extended Data Tables 2 and 3, Supplementary Table 5 | 1,376 | 0 | point values to the digits recorded; intervals to Monte Carlo error |

### Variant effects (`validate_vep.py`)

- **Input.** `identification_vep/work/target.parquet`: 211,108 missense variants (62,707 pathogenic, 148,401 benign controls) in 15,058 genes. Every row goes into one gzipped TSV, because s04_regional_auroc.py drew genes from the whole table. Each comparison leaves out the rows that either predictor does not score.
- **Scores.** They are oriented as s04 orients them: by the sign of each score's Spearman correlation with REVEL, checked against s04's log. Reading the TSV back gives every score exactly.
- **Recorded.** `s04_results.tsv` holds the 18 rows of Table 4 (three confirmatory pairs × R1–R3) and Supplementary Table 1 (three exploratory pairs). `ap_posthoc/results/ap_vep.tsv` holds the nine variant rows of Supplementary Table 5.
- **Command.** `--cluster gene --bootstrap 1000 --seed 20261201+100i+j`, with tiers k4/k5 (R1), 2★/3+★ (R2) and k0–k4 (R3), and `--ap` for the confirmatory pairs.
- **Checked.**
  - counts: positives, O, U, genes and tiers;
  - every point value: *W_S*, the six AUROCs, Δ_O, Δ̄_U, Δ_target, *h*, *c* and *c*^{*};
  - the intervals of *W_S*, Δ_O, Δ̄_U, Δ_target, *h*, *c* and *c*^{*};
  - the outcome label;
  - every AP value and interval.
- **Tolerance.** 10⁻¹² absolute. The largest difference was 2.2 × 10⁻¹⁶.

### Protein interactions (`validate_ppi.py`)

- **Input.** The 30,000 sampled pairs of `real_model_ppi/results/target/` (10,000 positives and 10,000 negatives from each region) and the three models' scores. The pairs involve 8,228 proteins.
- **Recorded.** `analysis_tt_4613624.json` (Extended Data Table 4) and `ap_posthoc/results/ap_ppi.tsv` (Supplementary Table 5).
- **Command.** `--endpoints protein_a protein_b --target-counts 2733253 31613886 --bootstrap 2000 --seed 20261118 --ap-share 0.5`. Model A is the second-named model, because the recorded Δ is the second model's AUROC minus the first's.
- **Checked.**
  - W equals the target's W_T exactly;
  - counts, proteins, replicates and redraws (0);
  - every AUROC, Δ_O, Δ̄_U, Δ_target, the regional term and the ratio, each with its interval;
  - the reading;
  - every AP value and interval.

  All 192 numbers and labels were identical.

### Modification sites (`validate_ptm.py`)

- **Input.** For each of the eight tasks, the three splits' baseline and ESM2-augmented scores from `zenodo_x/pdisjoint_runs_v2/`, stacked into one table. Two columns are computed before the tool runs:
  - eligibility under the donor rule (depth ≥ 10, with phosphorylation S/T merged with Y and methylation K with R);
  - three depth tiers within each split's O, cut as `calibrate_cstar.depth_tiers` cuts them.

  The command is `--by split --cluster protein --bootstrap 2000 --seed 20261004 --ap`.
- **Point values per split.** Counts were equal. The values were set against `results_scope_review_perrun.tsv`, which is recorded with 12 significant digits: *W_R*, Δ_O,R, Δ̄_U,R, *c_R* and Δ_R had a largest relative difference of 3.9 × 10⁻¹². *c_R*^{*} and *h* (three tiers) were set against `results_calibration_runs.tsv`, recorded with 6 digits: largest relative difference 3.6 × 10⁻⁶.
- **Means over splits.** All 56 displayed values of Table 1(C), including "Sign persists", and the eight displayed *h* of Extended Data Table 3 came out equal.
- **AP.** Point values per split and their means (Supplementary Table 5) had a largest absolute difference of 2.0 × 10⁻¹⁶.
- **Intervals.** These were compared as differences in units of the recorded interval's width, with a tolerance of 15%. The 656 endpoints cover the per-split intervals (archived in `results_bootstrap_splits.tsv`), the split-mean intervals of Extended Data Table 2, *h* in Extended Data Table 3, and AP. Their differences had a median of 1.5% of the width, a 95th percentile of 4.1% and a largest value of 7.7%.

  The recorded intervals came from one multinomial stream running through all tasks and splits (bootstrap_effects.py). negscope draws split k from `default_rng([20261004, k])`, so the two can agree only to Monte Carlo error. negscope also redrew one replicate (N-glycosylation, split 0) in which a region received no weight.
