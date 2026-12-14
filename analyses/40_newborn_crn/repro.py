"""
Minimal reproduction: two sims that differ only in extra deaths (an intervention that kills some women at one step),
with ss.Pregnancy and ss.Deaths. Newborns are matched across the arms by (mother, birth step); for matched births,
compare sex, slot, and a per-agent draw made at birth. Usage: python repro.py [fetal]
"""
import sys
import numpy as np
import pandas as pd
import starsim as ss


class Kill(ss.Intervention):
    """ Kill a fixed share of women aged 15-45 at step `ti` (by a draw, so the same women in every run with this module) """
    def __init__(self, ti=12, p=0.1, **kw):
        super().__init__(**kw)
        self.ti_kill, self.dist = ti, ss.bernoulli(p=p)

    def step(self):
        if self.ti == self.ti_kill:
            ppl = self.sim.people
            w = ((ppl.age >= 15) & (ppl.age < 45) & ppl.female).uids
            ppl.request_death(self.dist.filter(w))


class Record(ss.Analyzer):
    """ Each newborn's mother, birth step, sex, slot, and one uniform draw at birth (by slot) """
    def __init__(self, **kw):
        super().__init__(**kw)
        self.u, self.rows = ss.random(), []

    def step(self):
        ppl = self.sim.people
        new = ss.uids(np.flatnonzero((ppl.age.raw == 0) & (ppl.parent.raw >= 0) & ppl.alive.raw))
        new = new[self.sim.people.ti_born.raw[new] == self.ti] if hasattr(ppl, 'ti_born') else new
        if len(new):
            self.rows.append(pd.DataFrame(dict(ti=self.ti, mother=ppl.parent.raw[new], uid=new, slot=ppl.slot.raw[new] if ppl.slot_raw() is not None else new,
                                               female=ppl.female.raw[new], u=self.u.rvs(new))))


def run(kill, seed=1, fetal=False, n=5000):
    preg = ss.Pregnancy(fertility_rate=150, rate_per=1000, fetal_agents=fetal)
    sim = ss.Sim(n_agents=n, start=2000, stop=2010, dt=ss.month, rand_seed=seed, demographics=[preg, ss.Deaths(death_rate=10, rate_per=1000)],
                 interventions=[Kill()] if kill else [], analyzers=[Record()], verbose=0)
    sim.run()
    df = pd.concat(sim.analyzers[0].rows)
    return df.drop_duplicates(['uid'])  # Once each, at the step it is first seen with age 0


def compare(fetal=False, seed=1):
    a, b = run(False, seed, fetal), run(True, seed, fetal)
    a['k'] = a.groupby(['ti', 'mother']).cumcount()
    b['k'] = b.groupby(['ti', 'mother']).cumcount()
    m = a.merge(b, on=['ti', 'mother', 'k'], suffixes=('_a', '_b'))
    after = m[m.ti > 12]
    out = dict(births_a=len(a), births_b=len(b), matched=len(m), matched_after=len(after),
               slot_differs=(after.slot_a != after.slot_b).mean(), sex_differs=(after.female_a != after.female_b).mean(),
               draw_differs=(after.u_a != after.u_b).mean())
    return out


if __name__ == '__main__':
    fetal = 'fetal' in sys.argv
    print(ss.__version__, 'fetal agents' if fetal else 'no fetal agents', compare(fetal))
