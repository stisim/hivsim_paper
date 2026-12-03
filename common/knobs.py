"""
The tier-2 knobs (docs/swap_design.md §3): two scalars every model's slot factories read from the runner's context,
`ctx.knobs`, and apply in the slot that owns them. At 1 (the default, and when a context has no knobs) they change nothing.

- `beta`: transmission scale, multiplying the per-act probability of sexual transmission (T, or V where T is inside it).
- `art_uptake`: multiplies the rates into ART (testing and linkage) in a flow cascade; in a cascade whose number on ART
  is a target, it multiplies testing (C). For a table cascade, `common.cascade.params.UPTAKE` lists the rows.

Where each acts, by model, is in common/swaps/README.md ("Knobs").
"""
KNOBS = dict(beta=1.0, art_uptake=1.0)


def knob(ctx, name):
    """ The value of knob `name` in a factory's context (1 without one) """
    return float((getattr(ctx, 'knobs', None) or {}).get(name, KNOBS[name]))


def full(knobs=None):
    """ Every knob, the defaults filled in """
    knobs = dict(knobs or {})
    assert set(knobs) <= set(KNOBS), f'unknown knobs {set(knobs) - set(KNOBS)}'
    return {k: float(knobs.get(k, v)) for k, v in KNOBS.items()}


def is_default(knobs):
    return full(knobs) == KNOBS
