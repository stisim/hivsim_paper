"""
EMOD′'s mixing on Optima's populations (docs/components.md, the network swap's middle step): coital acts per
person-year between each pair of Optima's 39 populations, by EMOD's relationship type, and the share of those acts with
a condom, by year; measured on EMOD′'s own runs (`Mixing`), stored in `emod_mixing.csv.gz` (`table()`), and read back
for `acts.OptimaActs(mixing=...)` (`load()`), which uses each calendar year's row through that year.

How it is counted (`Mixing`, an analyzer on an EMOD′ sim; it draws no random numbers, so the run is unchanged):
- Each step, every edge of EMOD′'s network with its whole coital acts of that step (`acts`, what EMOD′'s transmission
  reads: Poisson at the type's coital rate × the dilution factor for the partner with more relationships × the step,
  with the first act of a relationship forced; network.py, `consummate`). So EMOD's coital-act rate, its dilution and
  its forced first act all enter as realised acts; nothing is recomputed from the rates.
- Each side of an edge is labelled with its Optima population (poplabel.emod_label: sex, 5-year age band, current sex
  work by EMOD's Risk HIGH) at the step. An act between a man in population a and a woman in population b counts once
  as a's act with b and once as b's act with a: in Optima, as in level 2, each person's acts are their own, and an act
  exposes only the uninfected side. So the measured mixing balances between populations by construction.
- Condoms are counted per act: an edge's `condoms` is the chance each of its acts has one (EMOD's sigmoid by type and
  node), so the condom acts are Σ acts × condoms, and the share is that over the acts. Condom efficacy is not here (it
  stays in T, as decided).
- Person-years of a population: the agents in it at each step × the step, so the rate is acts per person of the
  population (debuted or not), as Optima's acts per person.
- EMOD's nodes (3 regions) and its LOW and MEDIUM risk have no counterpart in Optima's populations, so the mixing is
  over all nodes and risk levels.

The table (`emod_mixing.csv.gz`): one row per EMOD′ parameter set (`set`; `all` pooled over sets), year (1990-2024,
calendar years; the runs stop at the start of 2025), population whose acts they are (`own`), partner population (`other`) and EMOD type (`type`:
TRANSITORY, INFORMAL, MARITAL, COMMERCIAL), with `acts` (per person-year of `own`, mean over the set's runs: Σ acts / Σ
person-years) and `condoms` (share of those acts with a condom). Rows with no acts are left out.

For OptimaActs, EMOD's types map to Optima's kinds (MARITAL regular; TRANSITORY and INFORMAL casual; COMMERCIAL
commercial). The kind is a label only: Optima's per-act probability depends on the sexes, and condom use is per row.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import starsim as ss
import poplabel as pl

HERE = Path(__file__).resolve().parent
TABLE = HERE / 'emod_mixing.csv.gz'
TYPES = ['TRANSITORY', 'INFORMAL', 'MARITAL', 'COMMERCIAL'] # EMOD's order (network.TYPES)
KIND = dict(TRANSITORY=1, INFORMAL=1, MARITAL=0, COMMERCIAL=2) # Optima's kinds (acts.KINDS: reg, cas, com)
NP, NT = len(pl.POPS), len(TYPES)
YEARS = np.arange(1990, 2026)


class Mixing(ss.Analyzer):
    """
    EMOD′'s acts by Optima population pair and type, by calendar year (see the module docstring)

    Results (arrays, years × ...): `acts` and `condom_acts` (own × other × type), `py` (person-years, own), and
    `total` (Σ acts over all edges by type, unlabelled, for the check that labelling loses none)
    """
    def __init__(self, net='emodnet', years=YEARS, name='mixing', **kwargs):
        super().__init__(name=name, **kwargs)
        self.netname, self.years = net, np.asarray(years)
        ny = len(self.years)
        self.acts, self.condom_acts = np.zeros((ny, NP, NP, NT)), np.zeros((ny, NP, NP, NT))
        self.py, self.total = np.zeros((ny, NP)), np.zeros((ny, NT))
        return

    def step(self):
        year = self.t.now('year')
        y = int(np.floor(year + 1e-9)) - self.years[0]
        if not 0 <= y < len(self.years):
            return
        sim = self.sim
        dt = self.t.dt_year
        au = sim.people.auids
        lab = np.full(len(sim.people.alive.raw), -1)
        lab[au] = pl.emod_label(sim, au)
        self.py[y] += np.bincount(lab[au], minlength=NP)*dt
        e = sim.networks[self.netname].edges
        if not len(e.p1):
            return
        acts = np.asarray(e.acts, float)
        typ = np.asarray(e.type, int)
        self.total[y] += np.bincount(typ, weights=acts, minlength=NT)
        a, b = lab[np.asarray(e.p1)], lab[np.asarray(e.p2)]
        assert (a >= 0).all() and (b >= 0).all(), 'an edge with someone not alive'
        cond = acts*np.asarray(e.condoms, float)
        for own, other in ((a, b), (b, a)): # Each act is each side's own
            k = (own*NP + other)*NT + typ
            self.acts[y] += np.bincount(k, weights=acts, minlength=NP*NP*NT).reshape(NP, NP, NT)
            self.condom_acts[y] += np.bincount(k, weights=cond, minlength=NP*NP*NT).reshape(NP, NP, NT)
        return

    def arrays(self):
        return dict(years=self.years, acts=self.acts, condom_acts=self.condom_acts, py=self.py, total=self.total)


def table(runs):
    """ The long table from runs' `Mixing.arrays()`: {set: [arrays, ...]} → DataFrame (with `set` 'all' pooled over sets) """
    groups = {str(k): v for k, v in runs.items()}
    groups['all'] = [r for v in runs.values() for r in v]
    out = []
    for s, rs in groups.items():
        years = rs[0]['years']
        acts = sum(r['acts'] for r in rs)
        cond = sum(r['condom_acts'] for r in rs)
        py = sum(r['py'] for r in rs)
        y, a, b, t = np.nonzero(acts)
        out.append(pd.DataFrame(dict(set=s, year=years[y], own=np.array(pl.POPS)[a], other=np.array(pl.POPS)[b], type=np.array(TYPES)[t],
                                     acts=acts[y, a, b, t]/py[y, a], condoms=cond[y, a, b, t]/acts[y, a, b, t])))
    return pd.concat(out, ignore_index=True)


def load(pid='all', path=TABLE):
    """ One set's mixing (`pid`: an EMOD′ parameter set, or 'all' pooled): the table's rows for it """
    df = pd.read_csv(path, dtype=dict(set=str))
    df = df[df.set == str(pid)]
    assert len(df), f'No mixing for set {pid} in {path}'
    return df.drop(columns='set').reset_index(drop=True)


def rows(df):
    """ OptimaActs' rows from a mixing table: own and other population (indices), kind, the calendar years, and acts per
    person-year and condom use by row × year (0 where a row has no acts in a year) """
    df = df.assign(a=df.own.map(pl.POPS.index), b=df.other.map(pl.POPS.index), t=df.type.map(TYPES.index))
    keys = df[['a', 'b', 't']].drop_duplicates().sort_values(['a', 'b', 't']).to_numpy()
    years = np.arange(df.year.min(), df.year.max() + 1)
    acts, cond = np.zeros((len(keys), len(years))), np.zeros((len(keys), len(years)))
    idx = pd.MultiIndex.from_arrays(keys.T).get_indexer(pd.MultiIndex.from_frame(df[['a', 'b', 't']]))
    acts[idx, df.year - years[0]] = df.acts
    cond[idx, df.year - years[0]] = df.condoms
    kind = np.array([KIND[TYPES[t]] for t in keys[:, 2]])
    return keys[:, 0], keys[:, 1], kind, years, acts, cond
