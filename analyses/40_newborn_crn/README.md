# 40: Common random numbers for newborns

**Question:** paired swap runs share a seed, but the network figures (`docs/interim/networks/figures_networks.md`, "Same people" caveat) found that pairing holds only for the 1985 population. Among births to the same mother in the same month, a quarter have a different sex in the other arm. Why aren't newborns paired, where should it be fixed, and how much does fixing it buy the swap runs?

**Background:** with common random numbers (CRN), an agent's draws are those of their *slot*. The 1985 agents' slots are their UIDs, the same in every arm. Newborns' UIDs are the next free indices, so they shift as soon as the arms' births differ. Starsim's design (v3, and v4 before the declarative `ss.Pregnancy`) therefore gave a newborn a slot drawn from the mother's (`Pregnancy.choose_slots`, `slot_scale`, `People.grow(new_slots=)`), so the same mother conceiving at the same step gets the same child in both arms.

**Also checked:** analysis 14's Starsim engine leak (untagged rounds of moves): fixed in Starsim 4.0.1?

**What's run:**
- `repro.py`: minimal reproduction. `ss.Pregnancy` + `ss.Deaths`, 5,000 agents, monthly, 2000 to 2010. One arm adds an intervention that kills 10% of women aged 15–45 at step 12. Newborns are matched across arms by (mother, birth step, order among her children in the step). For matched births after step 12, it compares slot, sex and one draw by slot. With and without fetuses as agents.
- `run.py arms`: analysis 14's paired swap (C = `hivsim` vs `hivsim_cx`, all other slots HIVsim, 10,000 agents, 1985–2025), seeds 1–60, built by the runner's `build()` and run here (not stored: the runner's IDs don't see a patched Starsim). Run twice: with the installed Starsim 4.0.1 (`before`) and with the fixed Starsim (`after`, `PYTHONPATH=~/src/starsim-newborn-crn`, branch `newborn-crn`). An analyzer records every agent made after the start (mother, step, sex, slot) without drawing anything.
- `run.py net`: the network figures' two hybrids (D = hivsim, V = C = emod; RN = hivsim vs emod), seeds 1–4 to 2015, newborns' pairing only, before and after.
- `run.py analyse`: variance reduction factor (VRF = (var(base) + var(swap)) / var(swap − base), 95% bootstrap interval over seeds) for 2000, 2010, 2020 and 2024, before and after; the ratio of paired variances before/after; newborns' agreement by decade.

**What would count:** after the fix, matched births have the same slot and sex in both arms (100%). The VRF of stocks and shares in 2020/2024 rises if the late loss of pairing is driven by newborns (by 2024 most of the 15–49 population was born after 1985).
