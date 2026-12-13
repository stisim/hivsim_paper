"""
Synthesis′ assembled (docs/synthesis/core_interfaces.md): `make_sim()` puts together whichever of its modules exist
in this folder, at dt = 0.25 years, Malawi from 1984.

- Population (synth_population.py): `SynthPop`, and `SynthConception` (its pregnancy step, run after the networks).
- Network (synth_network.py, `SynthPartners`), transmission (synth_transmission.py, `SynthT`), disease (synth_hiv.py,
  `SynthHIV`) and cascade (synth_cascade.py, `SynthCascade`): each slot is `None` (default: the module if its file is there, else left out),
  False (left out), True (required), a module instance, or for the network 'stub' (`StubPartners`: partner states
  only, for running the population alone). Each module is made as `Cls(pars=pars)` and put in the `ss.Sim` keyword
  for its type.
- Parameters: `synth_pars.sample(rng)` if synth_pars.py is there, else `synth_population.sample_pop_pars(rng)`; `pars` given overrides them.

The folder goes on sys.path and the modules are imported flat, as the other models' are; their names start with
`synth_` so they don't clash with EMOD′'s or Optima′'s (hiv.py, network.py, ...) on the swap runner's path.
"""
import sys
import importlib
from pathlib import Path
import numpy as np
import starsim as ss

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
from synth_population import SynthPop, SynthConception, sample_pop_pars # noqa: E402

DT = 0.25 # Years: Synthesis's 3-month step
SLOTS = dict(network=('synth_network', 'SynthPartners'), transmission=('synth_transmission', 'SynthT'), hiv=('synth_hiv', 'SynthHIV'),
             cascade=('synth_cascade', 'SynthCascade'))
KINDS = [(ss.Demographics, 'demographics'), (ss.Network, 'networks'), (ss.Disease, 'diseases'),
         (ss.Intervention, 'interventions'), (ss.Connector, 'connectors'), (ss.Analyzer, 'analyzers')]


class StubPartners(ss.Network):
    """
    A stand-in for SynthPartners with only the partner states pregnancy reads: `ep` (a long-term partner, drawn once
    per person with probability `p_ep`) and `newp` (new partners this step, Poisson with mean `newp_mean`), at 15-64.
    No edges. Not Synthesis's network: for running and testing the population without it.
    """
    def __init__(self, p_ep=0.6, newp_mean=0.05, seed=3, name='synth_partners', **kwargs):
        super().__init__(name=name, **kwargs)
        self.p_ep, self.newp_mean, self.seed = p_ep, newp_mean, seed
        self.define_states(ss.FloatArr('ep_draw'), ss.FloatArr('ep', default=0.0), ss.FloatArr('newp', default=0.0))
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        self.rng = np.random.default_rng([sim.pars.rand_seed, self.seed])
        return

    def step(self):
        uids = self.sim.people.auids
        draw = self.ep_draw.raw[uids]
        new = np.isnan(draw)
        self.ep_draw[uids[new]] = self.rng.random(new.sum())
        age = self.sim.people.age.raw[uids]
        adult = (age >= 15) & (age < 65)
        self.ep[uids] = (adult & (self.ep_draw.raw[uids] < self.p_ep)).astype(float)
        self.newp[uids] = np.where(adult, self.rng.poisson(self.newp_mean, len(uids)), 0).astype(float)
        return


def sample_pars(seed=0):
    """ One run's parameters: synth_pars.sample() if synth_pars.py is there, else the population's own draw """
    rng = np.random.default_rng(seed)
    if (HERE / 'synth_pars.py').exists():
        return importlib.import_module('synth_pars').sample(rng)
    return sample_pop_pars(rng)


def _slot(slot, value, pars, **kw):
    """ The module for a slot, or None """
    if value is False:
        return None
    if slot == 'network' and value == 'stub':
        return StubPartners()
    if value is not None and value is not True:
        return value # A module given
    fname, cls = SLOTS[slot]
    if not (HERE / f'{fname}.py').exists():
        if value is True:
            raise FileNotFoundError(f'{slot} was asked for but {fname}.py is not in {HERE}')
        return None
    Cls = getattr(importlib.import_module(fname), cls)
    return Cls(pars=pars, **kw)


def make_sim(pars=None, n=100_000, start=1984, stop=2025, seed=1, network=None, transmission=None, hiv=None,
             cascade=None, analyzers=None, pop_kw=None, mode='proportional', outputs=None, par_seed=None, **kwargs):
    """
    Synthesis′ as an `ss.Sim` (not initialized)

    Args:
        pars (dict): overrides of the run's parameters (by SAS name)
        n (int): the cohort (Synthesis's `population`); the sim starts with those of it aged 15+
        start, stop (float): years
        seed (int): the sim's rand_seed, and the cohort's
        par_seed (int): the parameter draw's (default: `seed`), so that one draw can be run with several seeds
        network, transmission, hiv, cascade: see the module's docstring
        analyzers (list): added as they are
        pop_kw (dict): passed to SynthPop (e.g. ac_table, cvd, non_hiv_tb, covid)
        mode (str): the network's, 'proportional' (Synthesis) or 'traced'
        outputs (bool): add `synth_outputs.SynthOutputs` (default: if there is a disease `hiv` with H's states)
        kwargs (dict): passed to ss.Sim
    """
    p = sample_pars(seed if par_seed is None else par_seed)
    p.update(pars or {})
    pop = SynthPop(pars=p, n=n, seed=seed, **(pop_kw or {}))
    mods = [pop]
    # Slot order matters within a kind: SynthT before SynthHIV among the diseases, so that this step's infections
    # are in H's step() and results (docs/synthesis/core_interfaces.md, "Order in a step")
    slots = dict(network=network, transmission=transmission, hiv=hiv, cascade=cascade)
    found = [_slot(k, v, p, **(dict(mode=mode) if k == 'network' else {})) for k, v in slots.items()]
    mods += [m for m in found if m is not None]
    if outputs or (outputs is None and any(isinstance(m, ss.Disease) and m.name == 'hiv' and hasattr(m, 'vl') for m in mods)):
        from synth_outputs import SynthOutputs
        analyzers = [SynthOutputs()] + list(analyzers or [])
    kw = {name: [] for _, name in KINDS}
    kw['interventions'].append(SynthConception()) # First, before the cascade reads pregnancy
    for m in mods:
        name = next((name for base, name in KINDS if isinstance(m, base)), None)
        if name is None:
            raise TypeError(f'{type(m).__name__} is not a kind of module ss.Sim takes')
        kw[name].append(m)
    kw['analyzers'] += list(analyzers or [])
    kw = {k: v for k, v in kw.items() if v}
    sim = ss.Sim(n_agents=pop.n_start, start=start, stop=stop, dt=DT, rand_seed=seed, **kw, **kwargs)
    sim.synth_pars = p
    return sim
