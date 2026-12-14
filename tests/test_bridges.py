"""
The HIVsim ↔ EMOD′ bridges beyond analysis 16's path (analysis 38; models/hivsim/bridges.py, care_on_host.py,
models/emod/v4/adapters.py).

    pytest tests/test_bridges.py     # env hp_v4; about 2 minutes
"""
import sys
from pathlib import Path
import numpy as np
import pytest

repo = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(repo))
from common import swaps # noqa: E402

ALL_H = dict(D='hivsim', RN='hivsim', V='hivsim', C='hivsim')
NEW = ['HHEH', 'HEHH', 'HEHE', 'HEEH', 'EHHH', 'EHHE', 'EHEH', 'EHEE', 'EEHH', 'EEHE', 'EEEH'] # Off analysis 16's path (D, RN, V, C)


def choice(short):
    return {s: 'hivsim' if b == 'H' else 'emod' for s, b in zip(['D', 'RN', 'V', 'C'], short)}


def test_hivsim_trivial_swap(monkeypatch):
    """ HIVsim's RN and C from 'hivsim_b' (HIVsim's factories under another name) is HIVsim exactly, so no bridge is
    used; and the check would catch one being used: the same hybrid with the bridges forced on (V seeded by HIVOn,
    C through the host) differs """
    cfg = dict(stop=2000, pairs=dict(hivsim=[0], hivsim_b=[0]), models=dict(hivsim_b='models/hivsim/components.py'))
    cell = swaps.cells(cfg)[0]
    ref = swaps.build(ALL_H, cell, cfg).run()
    trivial = dict(ALL_H, RN='hivsim_b', C='hivsim_b')
    assert swaps.differences(swaps.build(trivial, cell, cfg).run(), ref) == []
    comp = swaps.runner.load_model('hivsim')
    monkeypatch.setattr(comp, 'native', lambda ctx: False)
    broken = swaps.build(trivial, cell, cfg).run()
    assert type(broken.diseases.hiv).__name__ == 'HIVOn'
    assert swaps.differences(broken, ref) != []


@pytest.fixture(scope='module')
def bridged(tmp_path_factory):
    """ The 11 hybrids off the path, through the pool to 2005, in a cell where the epidemic takes off on each D """
    cfg = dict(hybrids=[choice(s) for s in NEW], pairs=dict(hivsim=[0], emod=[0]), seeds=4, stop=2005, burnin=False)
    cells = [swaps.cells(cfg)[3]] # Seed 4 (analysis 16's identity case: HIV takes off on HIVsim's D with EMOD′'s V)
    out = tmp_path_factory.mktemp('bridged')
    runs = [(c, cells[0], {}) for c in cfg['hybrids']]
    rows = swaps.runner.run(cfg, out=out, cores=len(runs), runs=runs)
    return cfg, rows, swaps.runner.load(cfg, out=out, runs=runs)


def test_bridged_hybrids_run(bridged):
    """ Every subset of D, RN, V, C off analysis 16's path builds and runs, with HIV spreading and every output finite """
    cfg, rows, y = bridged
    assert len(rows) == len(NEW) and not any(r['error'] for r in rows), [(r['name'], r['error']) for r in rows if r['error']]
    assert y.groupby('name').ngroups == len(NEW)
    for col in ('new_infections', 'hiv_deaths', 'plhiv', 'on_art'):
        assert np.isfinite(y[col]).all(), col
    tx = y[y.year.between(1995, 2004)].groupby('name').tx_n.sum()
    assert (tx > 0).all(), tx # Sexual transmissions logged in every hybrid: catches HIVsim's HIV not transmitting on EMOD′'s network (by name), or its transmissions there not counted as sexual


def test_hivsim_care_on_emod(bridged):
    """ HIVsim's care on EMOD′'s V and D (EEEH) meets Malawi's numbers on ART (n_art.csv / 100 people per agent) once
    anyone is diagnosed (HIVsim's testing starts in 2004, its test_start): catches the target read at the wrong scale
    (HIVsim's people per agent, not D's) or not met through EMOD′'s host """
    cfg, rows, y = bridged
    sys.path.insert(0, str(repo / 'models' / 'hivsim' / 'malawi'))
    import malawi
    n = malawi.read('n_art.csv')
    on = y[y.name == swaps.name(choice('EEEH'))].set_index('year').on_art.loc[2004:2004]
    t = np.floor(np.interp(on.index + 11/12, n.year, n.n_art)/100) # The year's last step
    assert np.all(np.abs(on.to_numpy() - t) <= np.maximum(3, 0.02*t)), (on, t) # Those dying in the year's last step aren't counted


def test_mtct_on_emod_demography():
    """ HIVsim's HIV on EMOD′'s D (no ss.Pregnancy, so no unborn agents) still infects children in pregnancy, at birth
    (bridges.PrenatalAtBirth): catches mother-to-child transmission silently lost with the demography """
    cfg = dict(stop=1995, pairs=dict(hivsim=[0], emod=[0]))
    sim = swaps.build(choice('EHHH'), swaps.cells(cfg)[0], cfg, outputs=False).run()
    assert sim.diseases.hiv.results.new_infections_prenatal.sum() > 0
