"""Per-agent cascade metrics for Synthesis' (Malawi), from the exported synth-explore branch in this repo.
Usage: python run_metrics.py <draw> <seed> [n]  -> writes raw_results/art_side_synthesis/d{draw}_s{seed}.pkl"""
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4] # the repo
OUT = ROOT / 'raw_results' / 'art_side_synthesis' # per-run metrics (not committed)
import sys, sys as _s, pickle
from pathlib import Path
import numpy as np
import starsim as ss
sys.path.insert(0, str(ROOT / 'models/synthesis/v4'))
import components, synth_cascade

SRC = {406: 'nonhiv_sympt', 618: 'anc', 622: 'anc_postpartum', 431: 'sw6m', 435: 'general_first', 439: 'general_repeat',
       447: 'symptom', 574: 'vmmc', 424: 'self'}
_orig_test = synth_cascade.SynthCascade.test

def test(self, uids):
    """Wrap: record which call site tested each person, and count tests among undiagnosed HIV+"""
    line = _s._getframe(1).f_lineno
    uids = np.asarray(uids, int)
    if len(uids):
        a = self._an
        a.grow(uids.max() + 1)
        a.src[uids] = line
        inf = np.asarray(self.hiv.infected.raw[uids], bool) & ~self.registd.raw[uids]
        fem = self.sim.people.female.raw[uids]
        a.tests_undx[self.ti, 0] += int((inf & ~fem).sum()); a.tests_undx[self.ti, 1] += int((inf & fem).sum())
    return _orig_test(self, uids)
synth_cascade.SynthCascade.test = test


class Tracker(ss.Analyzer):
    def __init__(self, **kw):
        super().__init__(name='tracker', **kw)
        self.N = 0
        self.src = np.zeros(0, int); self.dx_src = np.zeros(0, int)
        self.last_alive = np.full(0, -1); self.female = np.zeros(0, bool)
        self.seen = np.zeros(0, bool); self.vl6 = np.full(0, np.nan); self.vl12 = np.full(0, np.nan); self.on6 = np.zeros(0, bool); self.on12 = np.zeros(0, bool)
        self.interruptions = []  # (uid, ti)
        self.restarts = []       # (uid, ti)

    def grow(self, n):
        if n <= self.N: return
        m = max(n, 2*self.N)
        for k, fill in (('src', 0), ('dx_src', 0), ('last_alive', -1), ('female', False), ('vl6', np.nan), ('vl12', np.nan), ('on6', False), ('on12', False), ('seen', False)):
            old = getattr(self, k); new = np.full(m, fill, dtype=old.dtype); new[:len(old)] = old; setattr(self, k, new)
        self.N = m

    def init_post(self):
        super().init_post()
        self.cas = self.sim.interventions.cascade
        self.cas._an = self
        nt = len(self.sim.t)
        self.tests_undx = np.zeros((nt, 2), int)
        self.py_undx = np.zeros((nt, 2)); self.py_onart = np.zeros(nt)
        self.dx_by = np.zeros((nt, 2), int)

    def step(self):
        ti, cas, hiv, ppl = self.ti, self.cas, self.sim.diseases.hiv, self.sim.people
        au = np.asarray(ppl.auids, int)
        self.grow(int(au.max()) + 1)
        self.last_alive[au] = ti
        fem = ppl.female.raw[au]; self.female[au] = fem
        inf = np.asarray(hiv.infected.raw[au], bool)
        reg = cas.registd.raw[au]
        on = np.asarray(hiv.onart.raw[au], bool)
        undx = inf & ~reg
        self.py_undx[ti] = [0.25*(undx & ~fem).sum(), 0.25*(undx & fem).sum()]
        self.py_onart[ti] = 0.25*on.sum()
        # Diagnoses this step (ti_diag == ti) and primary diagnoses dated ti-1 made at this step
        tdx = cas.ti_diag.raw[au]
        new = (tdx == ti) | ((tdx == ti - 1) & ~self._dx_seen(au))
        nu = au[new]
        self.dx_src[nu] = self.src[nu]
        self._mark_seen(nu)
        self.dx_by[ti] += [int((new & ~fem).sum()), int((new & fem).sum())]
        # VL 6 and 12 months after first ART start
        ta = cas.ti_art.raw[au]
        vl = np.asarray(hiv.vl.raw[au], float)
        for k, lag in ((('vl6', 'on6'), 2), (('vl12', 'on12'), 4)):
            m = ta == ti - lag
            getattr(self, k[0])[au[m]] = vl[m]; getattr(self, k[1])[au[m]] = on[m]
        ints = au[cas.ti_interrupt.raw[au] == ti]
        self.interruptions += [(int(u), ti, int(cas.interrupt_supply.raw[u]), int(cas.lost.raw[u])) for u in ints]
        rs = au[cas.ti_restart.raw[au] == ti]
        self.restarts += [(int(u), ti) for u in rs]

    def _dx_seen(self, au):
        return self.seen[au]
    def _mark_seen(self, uids):
        self.seen[uids] = True


def main():
    draw, seed = int(sys.argv[1]), int(sys.argv[2])
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 100_000
    tr = Tracker()
    sim = components.make_sim(n=n, seed=seed, par_seed=draw, verbose=0, analyzers=[tr])
    sim.run()
    tr = sim.analyzers.tracker; cas = sim.interventions.cascade
    N = tr.N
    def full(arr):
        a = np.asarray(arr.raw, float); out = np.full(N, np.nan); k = min(N, len(a)); out[:k] = a[:k]; return out
    res = dict(draw=draw, seed=seed, n=n, years=np.asarray(sim.t.yearvec), tests_undx=tr.tests_undx, py_undx=tr.py_undx,
               py_onart=tr.py_onart, dx_by=tr.dx_by, ti_diag=full(cas.ti_diag), ti_art=full(cas.ti_art), last_alive=tr.last_alive,
               female=tr.female, dx_src=tr.dx_src, vl6=tr.vl6, vl12=tr.vl12, on6=tr.on6, on12=tr.on12,
               interruptions=np.array(tr.interruptions).reshape(-1, 4), restarts=np.array(tr.restarts).reshape(-1, 2),
               outputs=sim.analyzers.synth_outputs.df(), src_names=SRC, ti_inf=full(sim.diseases.hiv.ti_infected), pars=dict(sim.synth_pars))
    out = Path(f'{OUT}'); out.mkdir(exist_ok=True)
    pickle.dump(res, open(out / f'd{draw}_s{seed}.pkl', 'wb'))

if __name__ == '__main__':
    main()
