"""
Common random numbers for modules written as code: draws keyed to each agent's slot (Starsim's distributions), not to
their position in an array, so an agent draws the same in two runs of a cell whoever else is alive or eligible.

- `uniforms()`: an `ss.random()` with float64 values. Declared on a module and called with UIDs (`u.rvs(uids)`), it
  gives each agent the uniform of its slot for that call. Starsim keys a call by the module's step and the number of
  calls of that distribution so far in the step, so each call site needs its own distribution, called a fixed number
  of times per step (an empty call counts).
- `AgentDraws`: for call sites whose number of calls in a step varies (a step's infections from several routes, a
  campaign's chains of events, a person's queue entries): each agent's own stream for the step, from which each call
  takes the agent's next uniform. An agent's draws then depend only on the step and on how many draws that agent has
  had from it in the step, not on anyone else.

Starsim's CRN uniforms are float32 by default (2^24 values: probabilities below about 1e-7 can't be drawn, and
those near it are coarse); `ss.random(dtype=np.float64)` still hashes float32 under CRN, so the hash dtype is set as
Starsim's own `ss.RandomNet` sets it.
"""
import numba as nb
import numpy as np
import starsim as ss

draws = ss.draws


def uniforms(**kwargs):
    """ An `ss.random()` with float64 values (see the module docstring) """
    d = ss.random(**kwargs)
    d.hash_dtype = np.float64
    return d


@nb.njit(cache=True)
def _next(key, epoch, uids, slots, state, stamp, out):
    for i in range(len(uids)):
        u = uids[i]
        if stamp[u] != epoch: # First draw of this agent in this step: its stream, from the step's key and its slot
            stamp[u] = epoch
            state[u] = draws.stream(draws.uniform(key, slots[i]))
        x, st = draws.next_u(state[u])
        state[u] = st
        out[i] = x
    return out


class AgentDraws(ss.random):
    """
    Each agent's stream of uniforms (float64) for the step: `draw(uids)` gives each agent listed its next one, in
    order (an agent listed twice gets two). One `key()` call of the distribution per step, at its first draw, so the
    streams depend only on the distribution (its path in the sim), the step and the agent's slot.
    """
    def __init__(self, dtype=None, **kwargs):
        super().__init__(dtype=dtype, **kwargs)
        self._at, self._key, self._epoch = None, 0, 0
        self._state, self._stamp = np.zeros(0, np.uint64), np.zeros(0, np.int64)
        return

    def draw(self, uids):
        uids = np.asarray(uids, dtype=np.int64)
        at = (bool(self.sim.started), int(self.module.t.ti))
        if at != self._at:
            self._at, self._key, self._epoch = at, self.key(), self._epoch + 1
        n = len(self.sim.people.uid.raw)
        if len(self._state) < n:
            grow = n - len(self._state)
            self._state = np.concatenate([self._state, np.zeros(grow, np.uint64)])
            self._stamp = np.concatenate([self._stamp, np.zeros(grow, np.int64)])
        slots = self.sim.people.slot_raw()
        slots = uids if slots is None else np.asarray(slots[uids], dtype=np.int64)
        return _next(self._key, self._epoch, uids, slots.astype(np.uint64), self._state, self._stamp, np.empty(len(uids)))

    def shrink(self, *args, **kwargs):
        self._state, self._stamp = np.zeros(0, np.uint64), np.zeros(0, np.int64)
        return super().shrink(*args, **kwargs)


class warmup_draws:
    """
    Context manager: a module's distributions draw from a range past the end of the run while it is open, then return
    to where each was. For warm-ups that take many of a module's steps inside one sim step, which would otherwise
    use more calls than a step has (`dt_jump_size`) and run into the next step's numbers.
    """
    def __init__(self, module):
        self.module = module

    def __enter__(self):
        mod = self.module
        self.dists = [d for d in mod.sim.dists.dists.values() if d.module is mod]
        far = mod.t.npts + 1 # Past the last step's range
        self.where = [d.ind for d in self.dists] # Reading ind first moves each to this step's range if it isn't there yet
        for d in self.dists:
            d.jump(to=d.dt_jump_size*far, force=True)
        return self

    def __exit__(self, *exc):
        for d, ind in zip(self.dists, self.where):
            d.jump(to=ind, force=True) # Back where it was in this step's range
        return False
