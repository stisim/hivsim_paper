# 35: Thanzi La Onse (TLO) on Starsim, for Malawi

**Question:** What does Cliff Kerr's Starsim port of TLO (starsimhub/TLOmodel, branch `starsim-version`, 4be9df6e) give for Malawi's HIV epidemic and HIV deaths to 2025, against TLO's numbers in the PLoS Med 2026 deaths paper (17,835 HIV deaths in 2025; deaths on ART and after interruption), and where do its deaths come from? Scoping: `docs/tlo/scoping.md`; results: `docs/tlo/run_2026-12-13.md`.

**Environment:** conda env `hp_tlo`, a clone of `hp_v4` (Starsim 4.0.1) with `pip install -e ~/ext/TLOmodel --no-deps` and `click pyshp squarify` (the Azure packages aren't needed to run). TLO's `tests/test_hiv.py` (24) and `tests/test_tb.py` (14) pass.

**Design** (`run.py`):
- Configurations:
  - `mihpsa`: the modules of TLO's own MIHPSA deaths runs (UCL/TLOmodel `tara_mihpsa_deaths_feb2024`, `src/scripts/hiv/mihpsa_runs/mihpsa_runs.py`): demography, lifestyle, contraception and the maternal modules, health system with appointment limits (mode 1) and default consumable availability, symptoms, care seeking, health burden, EPI, HIV, TB. TLO's default parameters (the port's, i.e. TLO's 2026 master).
  - `mihpsa_feb2024`: as `mihpsa`, with the HIV parameters of the Feb 2024 branch where they differ (AIDS-TB death 1.0/0.5 without/with TB treatment, against 0.5/0.15; `rr_fsw` 25 against 7.8; PrEP).
  - `light`: TLO's HIV calibration set (`projections_jan2023/calibration_script.py`): `SimplifiedBirths` instead of contraception and the maternal modules; health system unconstrained (all consumables, no appointment limits).
- 150,000 agents (as TLO's MIHPSA runs), 2010 to 1 Jan 2026; counts scaled by TLO's scaling factor (Malawi's 2010 population / agents). Seeds 1–5 (`mihpsa`), 1–3 (others).
- Recorded besides TLO's own outputs: a 1 Jan snapshot (population, PLHIV, cascade status); at each yearly HIV poll, the infectious (unsuppressed) adults by sex and status, and the infections the poll schedules; each death's cause, age, and cascade status at death (TLO keeps the dead's states).
- Cascade status: undiagnosed; diagnosed, never on ART; on ART suppressed; on ART unsuppressed; interrupted (diagnosed, off ART, with an ART start date).
- Infection sources: TLO's force is mean-field (no source agents) and each unsuppressed infected adult of the other sex counts equally, so each poll's infections are split over the source statuses in proportion to their counts (`tables.py`).

**Run:** `python run.py run --config mihpsa --n 150000 --seed 1 --end 2026` (about 11 min; `light` about 5 min), detached; then `python tables.py` → `outputs/yearly_<config>.csv`, `outputs/report.txt`.
