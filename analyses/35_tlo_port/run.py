"""
Analysis 35: Thanzi La Onse (Cliff Kerr's Starsim port, starsimhub/TLOmodel `starsim-version`) for Malawi.

One run: python run.py run --config mihpsa --n 50000 --seed 1 --end 2026
Tables:  python run.py tables

Configurations (`MODULES`):
- mihpsa: the modules of TLO's own MIHPSA deaths runs (UCL/TLOmodel branch `tara_mihpsa_deaths_feb2024`,
  `src/scripts/hiv/mihpsa_runs/mihpsa_runs.py`): demography, lifestyle, contraception and the maternal modules,
  health system (appointment constraints mode 1, default consumables), symptoms, care seeking, health burden,
  EPI, HIV and TB
- mihpsa_feb2024: as mihpsa, with the HIV parameters of TLO's Feb 2024 MIHPSA branch where they differ (`FEB2024`)
- light: TLO's HIV calibration set (`src/scripts/hiv/projections_jan2023/calibration_script.py`): SimplifiedBirths
  instead of contraception and the maternal modules, and all consumables available

Each run records, besides TLO's own HIV outputs:
- a snapshot each 1 Jan: population, PLHIV, on ART (suppressed or not), diagnosed, by age;
- at each of TLO's (yearly) HIV polls, the infectious adults by sex and cascade status, which give each year's
  new infections their sources in proportion (TLO's force of infection is mean-field: no source agents);
- each death's cause, age, and cascade status at death (from the dead's states, which TLO keeps).

Run outputs (pickles, logs) go to outputs/runs/ (not committed).
"""
import argparse
import pickle
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
RUNS = HERE / 'outputs' / 'runs'

# Cascade status codes (Figure 3A's and the deaths paper's four, with on ART split by suppression)
STATUS = ['undiagnosed', 'diagnosed_never_art', 'on_art_supp', 'on_art_unsupp', 'interrupted']


# TLO's MIHPSA deaths branch (UCL/TLOmodel `tara_mihpsa_deaths_feb2024`, ResourceFile_HIV.xlsx) where its HIV
# parameters differ from the port's (2026 master): AIDS-TB death certain without TB treatment and 0.5 with it
# (`aids_tb_treatment_adjustment`; the 2026 code has 0.5 and 0.15), FSW relative risk, PrEP
FEB2024 = dict(aids_tb_death_rate_no_tb_treatment=1.0, aids_tb_death_rate_with_tb_treatment=0.5, rr_fsw=25.0,
               prob_prep_for_fsw_after_hiv_test=0.05, prob_prep_for_agyw=0.0, probability_of_being_retained_on_prep_every_3_months=0.5)


def modules(config):
    from tlo.methods import (care_of_women_during_pregnancy, contraception, demography, enhanced_lifestyle, epi,
                             healthburden, healthseekingbehaviour, healthsystem, hiv, labour, newborn_outcomes,
                             postnatal_supervisor, pregnancy_supervisor, simplified_births, symptommanager, tb)
    if config in ('mihpsa', 'mihpsa_feb2024'):
        hiv_pars = FEB2024 if config == 'mihpsa_feb2024' else {}
        return [demography.Demography(), enhanced_lifestyle.Lifestyle(), contraception.Contraception(),
                pregnancy_supervisor.PregnancySupervisor(), care_of_women_during_pregnancy.CareOfWomenDuringPregnancy(),
                labour.Labour(), newborn_outcomes.NewbornOutcomes(), postnatal_supervisor.PostnatalSupervisor(),
                healthsystem.HealthSystem(service_availability=['*'], mode_appt_constraints=1, cons_availability='default',
                                          ignore_priority=True, capabilities_coefficient=1.0),
                symptommanager.SymptomManager(), healthseekingbehaviour.HealthSeekingBehaviour(),
                healthburden.HealthBurden(), epi.Epi(), hiv.Hiv(**hiv_pars), tb.Tb()]
    if config == 'light':
        return [demography.Demography(), simplified_births.SimplifiedBirths(), enhanced_lifestyle.Lifestyle(),
                healthsystem.HealthSystem(service_availability=['*'], mode_appt_constraints=0, cons_availability='all',
                                          ignore_priority=True, capabilities_coefficient=1.0),
                symptommanager.SymptomManager(), healthseekingbehaviour.HealthSeekingBehaviour(),
                healthburden.HealthBurden(), epi.Epi(), hiv.Hiv(), tb.Tb()]
    raise ValueError(config)


def status_of(h, idx):
    """ Cascade status (index into STATUS) of people by raw index, from TLO's states (kept for the dead) """
    from tlo.methods.hiv import NOT, SUPP
    dx = h.hv_diagnosed.raw[idx]
    art = h.hv_art.raw[idx]
    treated = ~np.isnan(h.hv_date_treated.raw[idx])
    out = np.where(~dx, 0, np.where(art == SUPP, 2, np.where(art != NOT, 3, np.where(treated, 4, 1))))
    return out


def snapshot(sim, year):
    """ A 1 January snapshot of the living (`year`: the date's, as the sim's date is still the day before) """
    h = sim.hiv
    d = sim.demography
    alive = sim.people.alive.uids
    age = d.age_years[alive]
    inf = h.hv_inf[alive]
    st = status_of(h, np.asarray(alive))
    row = dict(year=year, pop=len(alive), pop_1549=int(((age >= 15) & (age <= 49)).sum()),
               plhiv=int(inf.sum()), plhiv_15plus=int((inf & (age >= 15)).sum()),
               plhiv_1549=int((inf & (age >= 15) & (age <= 49)).sum()))
    for k, s in enumerate(STATUS):
        row[f'plhiv_{s}'] = int((inf & (st == k)).sum())
    return row


def wrap_poll(h, store):
    """ Record, at each HIV poll, the infectious adults (not suppressed) by sex and status, as TLO's poll counts them """
    from tlo.methods.hiv import SUPP
    orig = h.poll

    def poll():
        p = h.pars
        sim = h.sim
        d = sim.demography
        alive = sim.people.alive.uids
        age = d.age_years[alive]
        female = d.sex[alive] == d.sex.code('F')
        adult = (age >= p.age_threshold_child_adult_distinction) & (age <= p.age_max_adult)
        infectious = adult & h.hv_inf[alive] & (h.hv_art[alive] != SUPP)
        st = status_of(h, np.asarray(alive))
        n_before = {k: len(v[0]) for k, v in h.events.q.items()}
        row = dict(day=h.day, year=sim.date.year)
        for sex, rows in [('m', ~female), ('f', female)]:
            for k, s in enumerate(STATUS):
                row[f'src_{sex}_{s}'] = int((infectious & rows & (st == k)).sum())
            row[f'susc_{sex}'] = int((~h.hv_inf[alive] & adult & rows).sum())
        orig()
        q = h.events.q.get('infection')
        new = q[0][n_before.get('infection', 0):] if q is not None else np.zeros(0, dtype=int)
        fem = d.sex[new] == d.sex.code('F') if len(new) else np.zeros(0, dtype=bool)
        row['scheduled_inf_f'], row['scheduled_inf_m'] = int(fem.sum()), int((~fem).sum())
        store.append(row)
    h.poll = poll
    # The regular event holds the bound method: point it at the wrapper
    for e in h.sim.__dict__.get('regular_events', []):
        if getattr(e, 'fn', None) == orig:
            e.fn = poll


def run(config, n, seed, end, tag):
    from tlo import Date, Simulation
    t0 = time.time()
    sim = Simulation(start_date=Date(2010, 1, 1), seed=seed, log_config=dict(suppress_stdout=True))
    sim.register(*modules(config))
    sim.make_initial_population(n=n)
    sim.initialise(end_date=Date(end, 1, 1))
    polls, snaps = [], [snapshot(sim, 2010)]
    wrap_poll(sim.hiv, polls)
    for year in range(2011, end + 1):
        sim.run_simulation_to(to_date=Date(year, 1, 1))
        snaps.append(snapshot(sim, year))
        print(f'{tag}: {year} done, {time.time() - t0:.0f} s', flush=True)

    h, d = sim.hiv, sim.demography
    deaths = d.deaths_df()
    idx = deaths.person_id.values.astype(int)
    deaths['status'] = np.array(STATUS)[status_of(h, idx)]
    deaths['hiv'] = h.hv_inf.raw[idx]
    deaths['date_inf'] = h.hv_date_inf.raw[idx]
    deaths['date_treated'] = h.hv_date_treated.raw[idx]
    nraw = sim.people.uid.len_used
    infections = pd.DataFrame(dict(day=h.hv_date_inf.raw[:nraw], female=d.sex.raw[:nraw] == d.sex.code('F'),
                                   dob=d.date_of_birth.raw[:nraw]))
    infections = infections[~np.isnan(infections.day)]
    out = dict(config=config, n=n, seed=seed, end=end, scaling_factor=d.scaling_factor, start=str(sim.start_date),
               snaps=pd.DataFrame(snaps), polls=pd.DataFrame(polls), deaths=deaths, infections=infections,
               hiv_outputs=pd.DataFrame(h.hiv_outputs), seconds=time.time() - t0)
    RUNS.mkdir(parents=True, exist_ok=True)
    with open(RUNS / f'{tag}.pkl', 'wb') as f:
        pickle.dump(out, f)
    print(f'{tag}: saved, {time.time() - t0:.0f} s', flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['run'])
    ap.add_argument('--config', default='mihpsa')
    ap.add_argument('--n', type=int, default=50_000)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--end', type=int, default=2026)
    ap.add_argument('--tag', default=None)
    a = ap.parse_args()
    run(a.config, a.n, a.seed, a.end, a.tag or f'{a.config}_n{a.n}_s{a.seed}')
