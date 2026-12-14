"""
Synthesis′ H (models/synthesis/v4/synth_hiv.py) on a cohort with no network.

    pytest tests/test_synthesis_hiv.py    # env hp_v4; seconds
"""
import sys
from pathlib import Path
import numpy as np
import starsim as ss
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'models' / 'synthesis' / 'v4'))
import check_hiv as ch # noqa: E402


def test_untreated_survival():
    """ Untreated median survival from infection at 35 is near the pre-ART cohorts' ~10 years: catches a hazard on the
    other time scale (per year vs per quarter) or a CD4/VL band off by one """
    log = ch.make(n=2000, years=40, seed=11, ages=(35,)).interventions.cohort.log
    last = {}
    for rec in log:
        last.update(dict.fromkeys(rec['uids'].tolist(), rec['t']))
    med = np.median([last[u] + 0.25 for u in log[0]['uids'].tolist()])
    assert 9.5 < med < 12, med # 4× or ¼ the HIV death hazard gives 8.8 or 14.0


class Mutate(ss.Intervention):
    """ At `at` years, give half the cohort (on TDF/3TC/EFV) M184V and K103N, as if they had just arisen """
    def __init__(self, at, **kwargs):
        super().__init__(**kwargs)
        self.at, self.vl = at, {}
        return

    def step(self):
        h, au = self.sim.diseases.hiv, self.sim.people.auids
        t = self.ti*0.25
        if np.isclose(t, self.at):
            self.mut = au[::2]
            for st in ('m184v', 'e_m184v'):
                getattr(h, st)[self.mut] = True
            h.nnrti[self.mut] = h.e_nnrti[self.mut] = 1.0
        if hasattr(self, 'mut') and h.onart.raw[self.mut].any():
            on = self.mut[h.onart.raw[self.mut]]
            ctl = np.setdiff1d(au[h.onart.raw[au]], self.mut)
            self.vl[round(t, 2)] = (np.median(h.vl.raw[on]), np.median(h.vl.raw[ctl]), h.nactive_tm1.raw[on])
        return


def test_resistance_lag_and_rebound():
    """
    New resistance lowers nactive at once but VL only from the next period (VL reads nactive_tm1, L11080), and VL is
    back at vmax one step after stopping ART (L9142): catches a lost lag or a misindexed table
    """
    sim = ss.Sim(n_agents=1000, start=ch.START, stop=ch.START + 5, dt=0.25, diseases=ch.SynthHIV(), rand_seed=5, verbose=0,
                 interventions=[ch.Cohort(ages=(30, 40), art_at=1, stop_at=4, regimen=2), Mutate(at=2.5)])
    sim.run()
    hiv, coh, mut = sim.diseases.hiv, sim.interventions.cohort, sim.interventions.mutate
    # The mutation is given in the interventions at 2.5, after this period's VL (step_state) and before nactive (step())
    m_now, c_now, _ = mut.vl[2.5]
    assert abs(m_now - c_now) < 0.3 and m_now < 2.7 # Same period: VL not yet affected
    m_next, c_next, nact_tm1 = mut.vl[2.75]
    assert np.mean(nact_tm1 == 1.25) > 0.9 and np.all(nact_tm1 <= 1.25) # 3 − 0.75 (3TC) − 1 (EFV), no EFV bonus; less with K65R
    assert m_next > 2.7 and m_next - c_next > 1.5 and c_next < 2.7 # Next period: VL on nactive_tm1 = 1.25 (vmax_tm1 − 1.15); controls suppressed
    after = next(r for r in coh.log if np.isclose(r['t'], 4.25))
    sel = np.isin(after['uids'], coh.stopped)
    assert sel.sum() > 0.9*len(coh.stopped)
    assert np.allclose(after['vl'][sel], after['vmax_tm1'][sel])
    assert np.isnan(hiv.nactive.raw[coh.stopped]).all()
