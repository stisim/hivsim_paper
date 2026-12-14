# 43: Why Synthesis′ (first draft) differs from published Synthesis for Malawi

**Question:** `docs/synthesis/first_run.md`'s 18 accepted draws (of 200) of Synthesis′, our first-draft translation of `hiv_synthesis_MLW21Jan25.sas` + `malawi_parameters.sas`, differ from published Synthesis:
- new infections in 2024: about 42k against 22,689 (Lancet Global Health 2025, Figure 3A caption);
- the 2024 Figure 3A shares (undiagnosed / diagnosed never treated / on ART / interrupted): 83 / 0 / 12 / 5 against 68 / 4 / 17 / 11;
- HIV deaths in 2024: about 3.5k against about 5.6k (PLoS Med 2026, read off Fig 2), with 59% of them on ART.

Which of the known leads account for these gaps, and by how much?

**Leads tested** (each a single change, run on the 18 accepted draws × 20 seeds, paired with the unchanged model by draw and seed):
- (a) **Source attribution, traced vs drawn.** `mode='traced'`: new partners are agents drawn in proportion to their last-quarter newp, and the source's status is that agent's own. Diagnostic: the same, but weighted by the partners' newp *this* quarter (`pool_newp='current'`, not Synthesis). An analyzer also measures the newp-weighted share of the infected partner pool held by people in primary infection, with Synthesis's weights (their newp in the quarter they were infected) and with their newp a quarter later.
- (b) **The long-term partner infected this quarter** transmits at the primary rate (SAS 6416, followed). Sensitivity: the chronic 0.05 × `fold_tr` instead (`ep_primary=False`).
- (c) **`ych2_risk_beh_newp`, the two readings of SAS 3321–3323** (`synth_pars.py` note 5). `run` (the run-level trend from 2018, as first drafted) against `quarter` (SAS executes the macro calls inside the `*` comment, so every person's `ych_risk_beh_newp` and `ych2_risk_beh_newp` are redrawn each quarter after `rred_rc` is computed). Also `ych2_risk_beh_newp = 1` (no trend; not a reading, first_run.md's check).
- (d) **Deaths on ART.** Terms of the SAS that H leaves out or sets differently:
  - co-trimoxazole (`pcp_p`, ×0.8 on the HIV death rate and on ADC, everyone on ART; `pcp_p_on_art=True`);
  - `altered_adh_sec_line` left missing as the SAS reads (`sas_missing_adh_sec_line=True`).
  - Read from the SAS, not run: toxicity, the other prophylaxes, TB inside WHO3, `fold_decr_hivdeath`, IRIS.
  - Deaths and person-quarters on ART are split by VL ≥ 1000 and CD4 < 200 (analyzer).
- (e) **Seeding.** The cohort is 4× larger (400,000; 10 seeds), so 4× as many people are seeded at 1989.25. We look at the spread of 2024 infections between seeds within a draw, and at whether the mean moves. We also compare the startup with the SAS's.

Then **the 200-draw rejection** (draws 0–199 × seeds 1–3, the Malawi windows of MLW21Jan25 23215–23221) under the `run` and `quarter` readings, and with `ych2_risk_beh_newp = 1`. We report the pass rates and the accepted runs against the published numbers.

**Code changes** (`models/synthesis/v4/`, all opt-in; defaults unchanged):
- `synth_network.py`: `ych_reading` ('run' | 'quarter') and `pool_newp` ('lagged' | 'current', traced mode only).
- `synth_transmission.py`: `ep_primary`.
- `synth_hiv.py`: `pcp_p_on_art`, `effect_pcp_p_death_rate`, and status at death (`dead_onart`).
- `synth_outputs.py`: HIV deaths by status at death.

**Run:** `setsid nohup bash go.sh &` (experiments, then the rejection; 16 workers, about 4–6 s a run), then `python run.py diag` (analyzers), then `python run.py analyse`. Output tables are in `outputs/`:
- `runs_*.csv.gz`: one row per run;
- `experiments.csv`, `paired_effects.csv`, `seeding.csv`;
- `rejection.csv`, `rejection_windows.csv`, `accepted_vs_published.csv`;
- `diag.csv`.

National numbers are scaled as Synthesis scales them: × 11.85M / modelled 15+ in 2022.5.

**What would count:** a lead counts if its change moves the 2024 numbers toward the published ones by more than the seed noise of paired runs. A reading of SAS 3321–3323 is "better supported" if its accepted runs match the published 2024 infections, shares and deaths better. That is evidence on the code's behaviour, not a decision about UCL's intent: the point stays one to clarify with the Synthesis team.
