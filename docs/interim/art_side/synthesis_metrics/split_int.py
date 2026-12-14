from pathlib import Path
ROOT = Path(__file__).resolve().parents[4] # the repo
OUT = ROOT / 'raw_results' / 'art_side_synthesis' # per-run metrics (not committed)
import pickle, glob, numpy as np
ACC = [106, 110, 135, 145, 148, 149, 157, 158, 173, 179, 26, 3, 48, 71, 72, 79, 84, 90]
sets = {'d25': [f'{OUT}/d25_s{s}.pkl' for s in range(1, 9)],
        'acc': [f'{OUT}/d{d}_s1.pkl' for d in ACC]}
for name, files in sets.items():
    I, py = [], 0
    for f in files:
        r = pickle.load(open(f, 'rb'))
        y = r['years']; m = (y >= 2005) & (y < 2025); i = r['interruptions']
        i = i[(y[i[:, 1]] >= 2005) & (y[i[:, 1]] < 2025)]
        I.append(i); py += r['py_onart'][m].sum()
    I = np.concatenate(I)
    print(name, 'n', len(I), 'supply/PY %.4f' % ((I[:, 2] == 1).sum()/py), 'choice/PY %.4f' % ((I[:, 2] == 0).sum()/py),
          '%% choice lost %.1f' % (100*I[I[:, 2] == 0, 3].mean()))
keys = ['rate_lost', 'rate_return', 'pr_art_init', 'rate_restart', 'prob_lost_art', 'an_lin_incr_test', 'rate_anc_inc',
        'prob_test_2ndtrim', 'prob_vl_meas_done', 'adh_pattern', 'incr_rate_int_low_adh', 'test_targeting', 'p_hard_reach_w']
for f in sets['d25'][:1] + sets['acc']:
    r = pickle.load(open(f, 'rb'))
    print(r['draw'], {k: round(float(r['pars'].get(k, np.nan)), 3) for k in keys})
