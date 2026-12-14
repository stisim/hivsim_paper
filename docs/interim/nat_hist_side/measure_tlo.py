"""
The TLO (Starsim port)'s natural history (~/ext/TLOmodel/src/tlo/methods/hiv.py, branch starsim-version, unmodified)
driven the same way as the other models in measure.py: a cohort infected at ages 20-24, 30-34 and 40-44 with the
port's own `do_new_infection()` (its draw of the time to AIDS), with the same arms of ART started and stopped at
fixed times since infection, recorded in the same form (one pickle per run in raw_results/nat_hist_side/, which
`measure.py summary` reads).

The port as analysis 35 runs it, less what would change the cohort's course from outside: transmission off
(`beta=0`), no health-system interactions (so no testing or ART but ours), and no TB module (so no AIDS-TB deaths and
no TB-triggered AIDS onsets: TB's effect on HIV is described in nat_hist.md, not measured). ART is set as the port's
`do_at_initiation` sets it (`hv_art` SUPP or UNSUPP, `hv_date_treated`, AIDS symptoms cleared for the suppressed), and
stopped with the port's own `stops_treatment()`. The port has no CD4; its AIDS is the `aids_symptoms` symptom (time
to it recorded in `t_aids`), and its infectiousness is 1 for anyone infected and not suppressed, 0 if suppressed.
Deaths from other causes (its Demography) are censored, as in the other models.

    python measure_tlo.py [SEEDS]      (env: PYTHONNOUSERSITE=1 ~/miniconda/envs/hp_tlo/bin/python)
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys
import pickle
from pathlib import Path
import numpy as np
import pandas as pd
from tlo import Date, Simulation
from tlo.methods import demography, enhanced_lifestyle, healthseekingbehaviour, healthsystem, hiv, simplified_births, symptommanager

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
STORE = REPO / 'raw_results' / 'nat_hist_side'
AGES = [20, 30, 40]
ARMS = dict(untreated=(None, True, None), s1=(1, True, None), s5=(5, True, None), s8=(8, True, None), u5=(5, False, None), stop5_7=(5, True, 7))
SHARE = dict(untreated=0.5, s1=0.1, s5=0.1, s8=0.1, u5=0.1, stop5_7=0.1)
YEARS, N_PER_AGE, N_AGENTS = 21, 3000, 60_000
START = Date(2010, 1, 1)


def run(seed):
    rng = np.random.default_rng(seed + 77)
    sim = Simulation(start_date=START, seed=seed, log_config=dict(suppress_stdout=True))
    sim.register(demography.Demography(), simplified_births.SimplifiedBirths(), enhanced_lifestyle.Lifestyle(),
                 healthsystem.HealthSystem(service_availability=[], cons_availability='all'),
                 symptommanager.SymptomManager(), healthseekingbehaviour.HealthSeekingBehaviour(),
                 hiv.Hiv(beta=0.0), check_all_dependencies=False)
    sim.make_initial_population(n=N_AGENTS)
    sim.initialise(end_date=Date(2010 + YEARS + 1, 1, 2))
    h, sm = sim.hiv, sim.symptommanager
    alive = sim.people.alive.uids
    sm.clear_symptoms(alive, h) # Everyone's HIV of 2010 cleared, and the queued HIV events
    h.hv_inf[alive] = False; h.hv_art[alive] = hiv.NOT; h.hv_date_inf[alive] = np.nan; h.hv_diagnosed[alive] = False
    h.events = hiv.Events()
    age = sim.demography.age_years[alive]
    picks, groups = [], []
    for a in AGES:
        pool = np.asarray(alive[(age >= a) & (age < a + 5)])
        p = rng.permutation(pool)[:N_PER_AGE]
        picks.append(p); groups.append(np.full(len(p), a))
    cohort = np.concatenate(picks)
    import starsim as ss
    cu = ss.uids(cohort)
    n = len(cohort)
    group = np.concatenate(groups)
    age0 = np.asarray(sim.demography.age_years[cu])
    female = np.asarray(sim.people.female[cu])
    h.do_new_infection(cu)
    arm = rng.choice(list(SHARE), size=n, p=list(SHARE.values()))
    t_art = np.array([np.nan if ARMS[x][0] is None else ARMS[x][0] for x in arm])
    t_stop = np.array([np.nan if ARMS[x][2] is None else ARMS[x][2] for x in arm])
    supp = np.array([ARMS[x][1] for x in arm])
    months = 12*YEARS + 1
    rel = np.full((n, months), np.nan, np.float32)
    t_aids = np.full(n, np.nan)
    for m in range(months):
        if m:
            sim.run_simulation_to(to_date=START + pd.DateOffset(months=m))
        al = np.asarray(sim.people.alive[cu])
        y = m/12
        aids = al & np.asarray(sm.has(cu, 'aids_symptoms'))
        t_aids[aids & np.isnan(t_aids)] = y
        art = np.asarray(h.hv_art[cu])
        rel[al, m] = (art[al] != hiv.SUPP).astype(np.float32)
        go = al & np.isclose(t_art, y)
        for s in (True, False):
            k = go & (supp == s)
            if k.any():
                u = cu[k]
                h.hv_art[u] = hiv.SUPP if s else hiv.UNSUPP
                h.hv_date_treated[u] = h.day
                if s:
                    sm.clear_symptoms(u, h)
        st = al & np.isclose(t_stop, y)
        if st.any():
            h.stops_treatment(cu[st])
    deaths = sim.demography.deaths_df()
    deaths = deaths[deaths.person_id.isin(cohort)]
    dd = dict(zip(deaths.person_id.astype(int), zip(deaths.date, deaths.cause)))
    t_end, cause = np.full(n, np.nan), np.zeros(n, int)
    for i, u in enumerate(cohort):
        if int(u) in dd:
            date, c = dd[int(u)]
            t_end[i] = (pd.Timestamp(date) - pd.Timestamp(START)).days/365.25
            cause[i] = 1 if str(c).startswith('AIDS') else 2
    started = np.isfinite(t_art) & (np.isnan(t_end) | (t_end > t_art))
    stopped = np.isfinite(t_stop) & (np.isnan(t_end) | (t_end > t_stop))
    d = pd.DataFrame(dict(uid=cohort, age_group=group, age0=age0, female=female, arm=arm, t_end=t_end, cause=cause, t_aids=t_aids,
                          t_art=np.where(started, t_art, np.nan), t_stop=np.where(stopped, t_stop, np.nan), cd4_art=np.nan))
    STORE.mkdir(parents=True, exist_ok=True)
    out = dict(people=d, cd4=np.full((n, months), np.nan, np.float32), rel=rel, dt=1/12, follow=YEARS)
    (STORE / f'tlo_p0_s{seed}.pkl').write_bytes(pickle.dumps(out))
    print('tlo seed', seed, 'done', n, deaths.cause.value_counts().to_dict(), flush=True)


if __name__ == '__main__':
    seeds = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    if len(sys.argv) > 2: # One seed only (for running seeds in parallel)
        run(int(sys.argv[2]))
    else:
        for s in range(1, seeds + 1):
            run(s)
