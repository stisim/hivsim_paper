"""
Synthesis′ network and transmission (models/synthesis/v4/synth_network.py, synth_transmission.py) over a mock disease
(tests/synth_mock.py): new partners follow Synthesis's transition matrices, step by step and in their stationary
shares; new partners' age bands follow the mixing matrix; in proportional mode the infections per step are
Synthesis's expected number; and traced mode (partners as agents) matches proportional mode in distribution.

    pytest tests/test_synth_network.py    # env hp_v4
"""
import numpy as np
import scipy.stats as st
import starsim as ss
from synth_mock import make_sim, MockHIV
import synth_network as sn


def chain(sex, rred, trans):
    """ The transition matrix of newp categories for one person with that rred (men 4 categories, women 2) """
    s = np.array(trans, float)
    s[:, 1:] *= rred
    return s/s.sum(1, keepdims=True)


def stationary(P):
    w, v = np.linalg.eig(P.T)
    x = np.real(v[:, np.argmin(np.abs(w - 1))])
    return x/x.sum()


def category(newp, male):
    return np.where(male, np.select([newp == 0, newp <= 3, newp < 10], [0, 1, 2], 3), (newp >= 1).astype(int))


def test_newp_matrices_and_age_bands():
    """ With rred held fixed (feedback off) and no HIV: (a) each step's newp category given last step's is drawn with
    the person's row of the sampled matrix, s2..s4 × rred (catches a transposed row/column, rred applied to s1, a
    shifted category boundary); (b) after 80 steps the shares in each category by sex and age band equal the mean of each
    person's stationary distribution (catches spreads that put newp in another category, so the chain drifts);
    (c) new partners' age bands follow the mixing matrix by own band (catches a transposed matrix) """
    obs, exp = {}, {}
    mix_obs = {0: np.zeros((5, 5)), 1: np.zeros((5, 5))}

    class Count(ss.Analyzer):
        def step(self):
            net, ppl = self.sim.networks.synth_partners, self.sim.people
            u = ppl.auids
            age = ppl.age.raw[u]
            u = u[(age >= 15.5) & (age < 65) & ~net.ever_sw.raw[u]]
            male = ~ppl.female.raw[u]
            c0, c1 = category(net.newp_tm1.raw[u], male), category(net.newp.raw[u], male)
            for sx in (0, 1):
                m = male == sx
                trans = net.trans_m if sx else net.trans_w
                k = trans.shape[1]
                s = trans[c0[m]]*np.column_stack([np.ones(m.sum())] + [net.rred.raw[u][m]]*(k - 1))
                p = s/s.sum(1, keepdims=True)
                for c in range(k):
                    sel = c0[m] == c
                    obs[(sx, c)] = obs.get((sx, c), 0) + np.bincount(c1[m][sel], minlength=k)
                    exp[(sx, c)] = exp.get((sx, c), 0) + p[sel].sum(0)
                ab = net.age_band_newp.raw[u][m]
                np.add.at(mix_obs[sx], (sn.band5(age[(age >= 15.5) & (age < 65) & ~net.ever_sw.raw[ppl.auids]][m]) - 1, ab - 1), 1)

    sim = make_sim(n=40_000, steps=80, hiv=MockHIV(prev=0.0), feedback=False, analyzers=[Count()], seed=2)
    sim.run()
    net, ppl = sim.networks.synth_partners, sim.people

    # (a) one-step transitions
    for key in obs:
        o, e = obs[key], exp[key]
        keep = e > 5
        z = (o[keep] - e[keep])/np.sqrt(e[keep])
        assert np.all(np.abs(z) < 4.5), (key, o, np.round(e, 1))

    # (b) stationary shares by sex and band at the end
    u = ppl.auids
    age = ppl.age.raw[u]
    u = u[(age >= 15.5) & (age < 65) & ~net.ever_sw.raw[u]]
    male = ~ppl.female.raw[u]
    cat, b, rred = category(net.newp.raw[u], male), sn.band5(ppl.age.raw[u]), net.rred.raw[u]
    for sx in (0, 1):
        trans = net.trans_m if sx else net.trans_w
        k = trans.shape[1]
        for bb in range(1, 6):
            m = (male == sx) & (b == bb)
            pi = np.array([stationary(chain(sx, r, trans)) for r in rred[m]])
            o = np.bincount(cat[m], minlength=k)
            e = pi.sum(0)
            var = (pi*(1 - pi)).sum(0)
            keep = e > 5
            z = (o[keep] - e[keep])/np.sqrt(var[keep])
            assert np.all(np.abs(z) < 4.5), (sx, bb, o, np.round(e, 1))

    # (c) age bands of new partners
    for sx in (0, 1):
        n = mix_obs[sx].sum(1, keepdims=True)
        e = n*net.mix[sx]
        keep = e > 5
        z = (mix_obs[sx][keep] - e[keep])/np.sqrt(e[keep])
        assert np.all(np.abs(z) < 4.5), (sx, np.round(z, 1))


# Busy, with prevalence higher, and primary infection more common, among the most active at the start, so that the
# cap, the activity weighting and the jitter's order matter
PARS = dict(newp_factor=2, sex_beh_trans_matrix_m=9, sex_beh_trans_matrix_w=9)
TPARS = dict(fold_tr_newp=0.3, fold_change_w=1.5, fold_change_yw=3, fold_change_sti=2)


def mock():
    return MockHIV(prev=0.3, prev_active=0.8, bands=(0.2, 0.1, 0.15, 0.15, 0.1, 0.3), bands_active=(0.05, 0.05, 0.1, 0.1, 0.1, 0.6))


def test_expected_infections_proportional():
    """ Proportional mode on a fixed population: infections over 40 steps equal the sum of each step's expected number
    by Synthesis's formula, 1 − E[(1 − r)^nip] with nip = min(Poisson(newp·p), newp), then the long-term partner
    (catches a missing cap at newp, infected partners not tried in turn, the jitter applied before fold_tr_newp); and
    nobody is infected twice in a step (catches the long-term partner tried after a new partner has infected) """
    obs, exp = np.zeros(2), np.zeros(2)
    for seed in (1, 2, 3):
        sim = make_sim(n=80_000, steps=40, hiv=mock(), expected=True, net_pars=PARS, t_pars=TPARS, seed=seed)
        sim.run()
        t = sim.diseases.synth_t
        L = t.log()
        assert not L.duplicated(['ti', 'uid']).any()
        obs += np.bincount(L.route, minlength=2)
        exp += np.sum(t.expected, 0)
    assert np.all(exp > 1000)
    z = (obs - exp)/np.sqrt(exp)
    assert np.all(np.abs(z) < 3.5), (obs, exp, z)


def test_traced_matches_proportional():
    """ Traced mode (partners real agents from the activity-weighted pool in the chosen band, the source that agent)
    matches proportional mode in distribution: in each mode, infections by new partners and by the long-term partner
    equal Synthesis's expected numbers on the same people (runs differ more than that, as the network's balancing
    drifts); with the same seeds (so, on the fixed mock, the same behaviour), the sources' VL bands have the same
    distribution in the two modes, and their cascade status nearly so (Synthesis weights the cascade shares by all
    partners, np = ep + newp, and traced sources are weighted by newp, which in one population differ by a point or two
    even though the mock's cascade is independent of activity); and each traced source is an agent with HIV of the
    opposite sex in the person's chosen band (catches partners drawn uniformly instead of by newp, from the other sex
    or band, the Poisson cap lost, or the source's status misread) """
    import pandas as pd
    logs = {}
    for mode, seeds in (('proportional', (11, 12, 13)), ('traced', (11, 12, 13))):
        obs, exp, logs[mode] = np.zeros(2), np.zeros(2), []
        for seed in seeds:
            sim = make_sim(n=80_000, steps=40, mode=mode, hiv=mock(), net_pars=PARS, t_pars=TPARS, seed=seed, expected=True)
            sim.run()
            t = sim.diseases.synth_t
            L = t.log()
            logs[mode].append(L)
            obs += np.bincount(L.route, minlength=2)
            exp += np.sum(t.expected, 0)
        z = (obs - exp)/np.sqrt(exp)
        assert np.all(np.abs(z) < 3.5), (mode, obs, exp)
    P, T = pd.concat(logs['proportional']), pd.concat(logs['traced'])
    tab = np.array([np.bincount(X[X.route == 0].vl_source, minlength=7) for X in (P, T)])
    tab = tab[:, tab.sum(0) > 0]
    assert st.chi2_contingency(tab)[1] > 1e-3, tab
    for a, b in zip(logs['proportional'], logs['traced']):
        sa, sb = [np.bincount(X[X.route == 0].category, minlength=4)/(X.route == 0).sum() for X in (a, b)]
        assert np.abs(sa - sb).max() < 0.04, (sa, sb)
    # Sources are real: with HIV, opposite sex, in the band; new partners only
    ppl, net = sim.people, sim.networks.synth_partners
    last = logs['traced'][-1]
    new = last[(last.route == 0) & (last.ti == last.ti.max())]
    assert len(new) and (new.source >= 0).all() and (last[last.route == 1].source == -1).all()
    src = new.source.to_numpy()
    assert (ppl.female.raw[src] != new.female.to_numpy()).all()
    assert (sn.band5(ppl.age.raw[src]) == net.age_band_newp.raw[new.uid.to_numpy()]).all()
    assert sim.diseases.hiv.infected.raw[src].all()
