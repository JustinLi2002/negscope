"""Modification sites: Table 1(C), Extended Data Tables 2 and 3 and the site rows
of Supplementary Table 5, through the negscope command line.

    python -I validate_ptm.py ZENODO_X RECORDED_DIR AP_DIR OUT_DIR

ZENODO_X holds rebuilt/{task}_all.tsv (annotation depths) and pdisjoint_runs_v2/
(the prediction files). RECORDED_DIR is identification/, with
results_scope_review_perrun.tsv, results_bootstrap_splits.tsv,
results_bootstrap_means.tsv and results_calibration_{runs,summary,bootstrap}.tsv.
AP_DIR is ap_posthoc/results (ap_ptm_splits.tsv, ap_ptm_means.tsv). OUT_DIR
receives one input table per task (ptm_<task>.tsv.gz), one report per task
(reports/), every compared number (ptm_check.tsv) and a summary (ptm_check.txt).
Needs pandas.

Eligibility under the donor rule (annotation depth >= 10, phosphorylation S/T
merged with Y and methylation K with R) and the depth tiers for h (three tiers of
about equal negative count within each split's eligible region, whole proteins,
as calibrate_cstar.depth_tiers cuts them) come before the tool and are columns
of the input. Each task then runs as

    negscope compare ptm_<task>.tsv.gz --by split --label y --score-a aug --score-b base
        --eligible eligible --tier tier --cluster protein
        --bootstrap 2000 --seed 20261004 --ap

Point values are deterministic and must agree to the digits recorded. The
recorded intervals came from one multinomial stream run through all tasks and
splits (bootstrap_effects.py); negscope draws each split from its own generator,
so intervals can agree only to Monte Carlo error. They are compared on the scale
of the recorded interval's width.
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # python -I leaves it out
from common import Checks, fmt, run_cli  # noqa: E402  (also puts ../src on the import path)
from negscope.core import as_float  # noqa: E402
from negscope.table import read_columns  # noqa: E402

TASKS = ['phosphorylation_st', 'phosphorylation_y', 'ubiquitination_k', 'sumoylation_k',
         'acetylation_k', 'methylation_k', 'methylation_r', 'glycosylation_n']
# deployment_scope.MERGED: the donor rule merges phosphorylation S/T with Y and methylation K with R.
MERGED = {"acetylation_k": ["acetylation_k"], "glycosylation_n": ["glycosylation_n"],
          "methylation_k": ["methylation_k"], "methylation_r": ["methylation_k"],
          "phosphorylation_st": ["phosphorylation_st", "phosphorylation_y"],
          "phosphorylation_y": ["phosphorylation_st", "phosphorylation_y"],
          "sumoylation_k": ["sumoylation_k"], "ubiquitination_k": ["ubiquitination_k"]}
KEY = ['protein', 'pos', 'y']
T, SPLITS, SEED, B = 10, 3, 20261004, 2000
TOL_FULL = 1e-12   # absolute; values recorded at full precision
TOL_12 = 1e-11     # relative; values recorded with 12 significant digits
TOL_MEAN = 1e-10   # relative; means and ratios of values recorded with 12 significant digits
TOL_6 = 1e-5       # relative; values recorded with 6 significant digits
TOL_MC = 0.15      # share of the recorded interval's width
# As displayed in the manuscript (MANUSCRIPT_retarget.md, 2 December 2026).
# Table 1(C): W_R, Delta_O,R, mean Delta_U,R, c_R, c_R*, Delta_R, sign persists.
TABLE_1C = {
    'phosphorylation_st': ('0.446', '+0.0312', '−0.0978', '0.1291', '0.0701', '−0.0266', '0/3'),
    'phosphorylation_y': ('0.235', '+0.0480', '−0.0933', '0.1413', '0.2039', '+0.0149', '3/3'),
    'ubiquitination_k': ('0.615', '+0.0453', '−0.0470', '0.0922', '0.0736', '−0.0114', '0/3'),
    'sumoylation_k': ('0.768', '+0.0355', '−0.0967', '0.1321', '0.0455', '−0.0663', '0/3'),
    'acetylation_k': ('0.815', '+0.0273', '−0.2243', '0.2516', '0.0334', '−0.1776', '0/3'),
    'methylation_k': ('0.941', '+0.0729', '−0.2694', '0.3423', '0.0778', '−0.2488', '0/3'),
    'methylation_r': ('0.921', '+0.0622', '−0.2495', '0.3117', '0.0680', '−0.2238', '0/3'),
    'glycosylation_n': ('0.860', '+0.0158', '−0.0818', '0.0976', '0.0178', '−0.0666', '0/3'),
}
# Extended Data Table 3: h with three tiers, mean over splits.
ED3_H = {'phosphorylation_st': '0.021', 'phosphorylation_y': '0.049', 'ubiquitination_k': '0.032',
         'sumoylation_k': '0.038', 'acetylation_k': '0.034', 'methylation_k': '0.128',
         'methylation_r': '0.117', 'glycosylation_n': '0.009'}
# recorded name -> negscope name (A = ESM2-augmented, B = baseline)
AUROC_KEYS = {'W_R': 'W', 'delta_O': 'D_O', 'delta_U': 'D_U', 'c': 'c', 'c_star': 'c_star',
              'delta_R': 'D_target'}
AP_KEYS = {'AP_base_O': 'AP_B_O', 'AP_aug_O': 'AP_A_O', 'AP_base_U': 'AP_B_U', 'AP_aug_U': 'AP_A_U',
           'AP_base_target': 'AP_B_target', 'AP_aug_target': 'AP_A_target'}
AP_INTERVALS = ('dAP_O', 'dAP_U', 'dAP_target', 'G_AP')


def load_depths(base):
    """Positive-site count per protein under the donor rule (scope_reanalysis.load_annotations)."""
    positive = {}
    for task in TASKS:
        frame = pd.read_csv(Path(base) / 'rebuilt' / f'{task}_all.tsv', sep='\t', usecols=KEY)
        if frame.duplicated(KEY).any():
            raise ValueError(f'{task}: repeated sites in reconstruction')
        positive[task] = frame.loc[frame.y == 1].groupby('protein').pos.agg(set).to_dict()
    depths = {}
    for task in TASKS:
        count = {}
        for merged_task in MERGED[task]:
            for protein, positions in positive[merged_task].items():
                count[protein] = count.get(protein, 0) + len(positions)
        depths[task] = count
    return depths


def paired(root, task, split):
    """Baseline and ESM2-augmented scores on the same sites (scope_reanalysis.paired_predictions)."""
    bp = Path(root) / f'{task}__replica__baseline__split{split}__on_rebuilt.pred.tsv'
    ap = Path(root) / f'{task}__replica__ppi__split{split}__esm__on_rebuilt.pred.tsv'
    b, a = pd.read_csv(bp, sep='\t'), pd.read_csv(ap, sep='\t')
    if b.duplicated(KEY).any() or a.duplicated(KEY).any():
        raise ValueError(f'{task}/{split}: repeated site within a model split')
    m = b[KEY + ['y_pred']].merge(a[KEY + ['y_pred']], on=KEY, suffixes=('_base', '_aug'), validate='one_to_one')
    if len(m) != len(a) or len(m) != len(b):
        raise ValueError(f'{task}/{split}: model pair does not score identical sites')
    return m


def depth_tiers(protein, depth, k=3):
    """calibrate_cstar.depth_tiers: k tiers of observed negatives by protein depth, whole
    proteins, cut where the cumulative negative count crosses j/k of the total."""
    frame = pd.DataFrame({'protein': protein, 'depth': depth})
    per = frame.groupby('protein').agg(depth=('depth', 'first'), n=('depth', 'size'))
    per = per.reset_index().sort_values(['depth', 'protein'], kind='mergesort').reset_index(drop=True)
    cum = per.n.cumsum().to_numpy() / per.n.sum()
    per['tier'] = np.minimum((np.ceil(cum * k) - 1).astype(int), k - 1)
    per['tier'] = pd.factorize(per.tier, sort=True)[0]
    return frame.protein.map(dict(zip(per.protein, per.tier))).to_numpy()


def build_input(base, task, depths, path, chk):
    frames = []
    for split in range(SPLITS):
        m = paired(Path(base) / 'pdisjoint_runs_v2', task, split)
        dep = m.protein.map(depths[task]).fillna(0).to_numpy(int)
        neg = m.y.to_numpy() == 0
        o = neg & (dep >= T)
        tier = np.full(len(m), '', dtype=object)
        tier[o] = [f't{x + 1}' for x in depth_tiers(m.protein.to_numpy()[o], dep[o])]
        frames.append(pd.DataFrame({'split': split, 'protein': m.protein.to_numpy(), 'pos': m.pos.to_numpy(),
                                    'y': m.y.to_numpy(int), 'base': m.y_pred_base.to_numpy(float),
                                    'aug': m.y_pred_aug.to_numpy(float),
                                    'eligible': np.where(neg, np.where(o, '1', '0'), ''), 'tier': tier}))
    df = pd.concat(frames, ignore_index=True)
    df.to_csv(path, sep='\t', index=False, compression='gzip')
    back, n = read_columns(path, ['base', 'aug'])
    chk.same(task, 'input rows', n, len(df))
    for c in ('base', 'aug'):
        chk.same(task, f'{c} read back exactly', bool(np.array_equal(as_float(back[c], c), df[c].to_numpy(float))), True)


def main(base, recorded, ap_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    rec = Path(recorded)
    chk = Checks('PTM (Table 1(C), Extended Data Tables 2 and 3, Supplementary Table 5)')
    perrun = pd.read_csv(rec / 'results_scope_review_perrun.tsv', sep='\t', dtype={'split': int})
    perrun = perrun[(perrun.d_min == 0) & (perrun.score == 'y_pred')]
    if perrun.duplicated(['task', 'split']).any():
        raise SystemExit('results_scope_review_perrun.tsv: more than one row per task and split')
    perrun = perrun.set_index(['task', 'split'])
    bsplits = pd.read_csv(rec / 'results_bootstrap_splits.tsv', sep='\t').set_index(['task', 'split'])
    bmeans = pd.read_csv(rec / 'results_bootstrap_means.tsv', sep='\t').set_index('task')
    cal = pd.read_csv(rec / 'results_calibration_runs.tsv', sep='\t')
    cal = cal[(cal.score == 'y_pred') & (cal.k == 3)].set_index(['task', 'split'])
    calsum = pd.read_csv(rec / 'results_calibration_summary.tsv', sep='\t').set_index('task')
    calboot = pd.read_csv(rec / 'results_calibration_bootstrap.tsv', sep='\t').set_index('task')
    apsplits = pd.read_csv(Path(ap_dir) / 'ap_ptm_splits.tsv', sep='\t').set_index(['task', 'split'])
    apmeans = pd.read_csv(Path(ap_dir) / 'ap_ptm_means.tsv', sep='\t').set_index('task')
    depths = load_depths(base)
    for task in TASKS:
        table = os.path.join(out_dir, f'ptm_{task}.tsv.gz')
        build_input(base, task, depths, table, chk)
        args = [table, '--by', 'split', '--label', 'y', '--score-a', 'aug', '--score-b', 'base',
                '--eligible', 'eligible', '--tier', 'tier', '--cluster', 'protein',
                '--bootstrap', str(B), '--seed', str(SEED), '--ap',
                '--name-a', 'ESM2-augmented', '--name-b', 'baseline']
        rep = run_cli(args, os.path.join(out_dir, 'reports', f'ptm_{task}'))
        groups = rep['groups']
        chk.same(task, 'splits', [g['group'] for g in groups], [str(s) for s in range(SPLITS)])
        for s, g in enumerate(groups):
            case = f'{task} split {s}'
            p, ci, den = g['point'], g['ci95'], g['denominators']
            r = perrun.loc[(task, s)]
            for mine, col in (('n_pos', 'n_positive'), ('n_O', 'n_O'), ('n_U', 'n_U')):
                chk.same(case, mine, den[mine], int(r[col]))
            chk.same(case, 'proteins', den['units_in_comparison'], int(bsplits.loc[(task, s), 'n_proteins']))
            for key in ('W_R', 'delta_O', 'delta_U', 'c', 'delta_R'):
                chk.number(case, key, p[AUROC_KEYS[key]], r[key], TOL_12, 'relative')
            for key in ('c_star', 'h'):
                chk.number(case, key + ' (3 tiers)' if key == 'h' else key, p[key], cal.loc[(task, s), key],
                           TOL_6, 'relative')
            for key in AUROC_KEYS:
                lo_r, hi_r = bsplits.loc[(task, s), key + '_lo'], bsplits.loc[(task, s), key + '_hi']
                width = hi_r - lo_r
                chk.number(case, key + '_lo', ci[AUROC_KEYS[key]][0], lo_r, TOL_MC, 'interval width', width)
                chk.number(case, key + '_hi', ci[AUROC_KEYS[key]][1], hi_r, TOL_MC, 'interval width', width)
            a = apsplits.loc[(task, s)]
            chk.number(case, 'AP share', g['ap_share'], a['share'], TOL_FULL)
            for key, mine in AP_KEYS.items():
                chk.number(case, key, p[mine], a[key], TOL_FULL)
            for key in AP_INTERVALS:
                chk.number(case, key, p[key], a[key], TOL_FULL)
                width = a[key + '_hi'] - a[key + '_lo']
                chk.number(case, key + '_lo', ci[key][0], a[key + '_lo'], TOL_MC, 'interval width', width)
                chk.number(case, key + '_hi', ci[key][1], a[key + '_hi'], TOL_MC, 'interval width', width)
        # Means over the three splits: Table 1(C), Extended Data Tables 2 and 3.
        mean = rep['mean_over_groups']
        mp, mci = mean['point'], mean['ci95']
        case = f'{task} mean'
        rec_mean = {k: float(np.mean([perrun.loc[(task, s), k] for s in range(SPLITS)]))
                    for k in ('W_R', 'delta_O', 'delta_U', 'c', 'delta_R')}
        rec_mean['c_star'] = float(np.mean([abs(perrun.loc[(task, s), 'delta_O']) / perrun.loc[(task, s), 'W_R']
                                            for s in range(SPLITS)]))
        for key, mine in AUROC_KEYS.items():
            chk.number(case, key, mp[mine], rec_mean[key], TOL_MEAN, 'relative')
            width = bmeans.loc[task, key + '_hi'] - bmeans.loc[task, key + '_lo']
            chk.number(case, key + '_lo', mci[mine][0], bmeans.loc[task, key + '_lo'], TOL_MC, 'interval width', width)
            chk.number(case, key + '_hi', mci[mine][1], bmeans.loc[task, key + '_hi'], TOL_MC, 'interval width', width)
        chk.number(case, 'c_star (calibration summary)', mp['c_star'], calsum.loc[task, 'c_star'], TOL_6, 'relative')
        shown = (fmt(mp['W'], '.3f'), fmt(mp['D_O'], '+.4f'), fmt(mp['D_U'], '+.4f'), fmt(mp['c'], '.4f'),
                 fmt(mp['c_star'], '.4f'), fmt(mp['D_target'], '+.4f'), mean['sign_persists'])
        for name, got, want in zip(('W_R', 'Delta_O,R', 'Delta_U,R', 'c_R', 'c_R*', 'Delta_R', 'sign persists'),
                                   shown, TABLE_1C[task]):
            chk.same(case, f'Table 1(C) {name} as displayed', got, want)
        chk.number(case, 'h (3 tiers)', mp['h'], calsum.loc[task, 'h'], TOL_6, 'relative')
        chk.same(case, 'Extended Data Table 3 h as displayed', fmt(mp['h'], '.3f'), ED3_H[task])
        width = calboot.loc[task, 'h_3_hi'] - calboot.loc[task, 'h_3_lo']
        chk.number(case, 'h_lo', mci['h'][0], calboot.loc[task, 'h_3_lo'], TOL_MC, 'interval width', width)
        chk.number(case, 'h_hi', mci['h'][1], calboot.loc[task, 'h_3_hi'], TOL_MC, 'interval width', width)
        am = apmeans.loc[task]
        for key in AP_INTERVALS:
            chk.number(case, key, mp[key], am[key], TOL_FULL)
            width = am[key + '_hi'] - am[key + '_lo']
            chk.number(case, key + '_lo', mci[key][0], am[key + '_lo'], TOL_MC, 'interval width', width)
            chk.number(case, key + '_hi', mci[key][1], am[key + '_hi'], TOL_MC, 'interval width', width)
        redraws = [g['bootstrap']['redraws'] for g in groups]
        print(f'{task}: done (redraws per split {redraws})', flush=True)
    chk.write(os.path.join(out_dir, 'ptm_check.tsv'))
    text = chk.report()
    with open(os.path.join(out_dir, 'ptm_check.txt'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(text + '\n')
    print(text)
    return 0 if not chk.failures() else 1


if __name__ == '__main__':
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:]))
