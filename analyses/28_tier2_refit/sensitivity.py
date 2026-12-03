"""
Analysis 28: how the fitted knobs depend on the score (a provisional choice), with no new runs. Each fit's last-stage
design runs are re-emulated and the knobs re-optimised under other scores:
- `main`: as fitted (four parts of the stopping rule, equal weight);
- `mphia_deff2`: MPHIA's intervals twice as wide (a design effect of 4; they are from the number tested, targets.md);
- `no_mphia`: without the MPHIA part (UNAIDS ART coverage, PLHIV, prevalence);
- `prev_plhiv`: prevalence and PLHIV only (the epidemic, not the cascade).

    python sensitivity.py     # outputs/sensitivity.csv
"""
import sys
import json
import numpy as np
import pandas as pd
from run import CONFIG, HYBRIDS, LABEL, OUT, fits
from common import swaps
from common.swaps import refit


def last_stage(row, cfg):
    """ The runs of a fit's last stage: its design around its centre, on the fit's cells """
    h = row['history'][-1]
    choice = HYBRIDS[LABEL[row['name']]] if row['name'] in LABEL else None
    cells = [c for c in swaps.cells(cfg) if refit.fit_key(choice, c) == row['key']][:row['seeds']]
    return [(choice, c, refit.knobs_at(x)) for x in refit.design(np.array(h['centre']), h['half']) for c in cells], h


def main():
    cfg = dict(CONFIG, stop=refit.STOP)
    cfg.pop('knobs', None)
    t0 = refit.targets()
    variants = dict(main=(t0, refit.PARTS), no_mphia=(t0, ['art_unaids', 'plhiv', 'prevalence']), prev_plhiv=(t0, ['plhiv', 'prevalence']))
    t2 = t0.copy()
    m = t2.part == 'mphia'
    mid, half = (t2.upper[m] + t2.lower[m])/2, (t2.upper[m] - t2.lower[m])/2
    t2.loc[m, 'lower'], t2.loc[m, 'upper'] = mid - 2*half, mid + 2*half
    variants['mphia_deff2'] = (t2, refit.PARTS)
    rows = []
    parts0 = refit.PARTS
    for r in fits().to_dict('records'):
        runs, h = last_stage(r, cfg)
        df = swaps.load(cfg, runs=runs, targets=True)
        X = np.log(df[['beta', 'art_uptake']].to_numpy(float))
        for v, (t, parts) in variants.items():
            refit.PARTS = parts
            o = refit.optimum(X, df.reindex(columns=t.index).to_numpy(float), t, np.array(h['centre']), h['half'])
            rows.append(dict(hybrid=LABEL[r['name']], key=r['key'], score_variant=v, **o['knobs'], emulated_score=o['score'], edge=o['edge']))
        refit.PARTS = parts0
    out = pd.DataFrame(rows)
    out.to_csv(OUT / 'sensitivity.csv', index=False)
    print(out.round(3).to_string())


if __name__ == '__main__':
    main()
