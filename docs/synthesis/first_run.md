# Synthesis′ first end-to-end runs (Malawi, 1984–2025)

*13 Dec 2026, branch `synth-explore`. All five parts together (`components.make_sim`, proportional mode, 100,000 cohort), run by `models/synthesis/v4/run_malawi.py`. Outputs are in `raw_results/synthesis/{single,draws20,draws200}/`, which is gitignored. The interface decisions are in `core_interfaces.md`, "Integration". National numbers are scaled as Synthesis scales them: × 11.85M / modelled 15+ in 2022.5 (about 465–535).*

## Update, 13 Dec (analysis 43, `analyses/43_synth_diagnostics/`)

- **The 42k was partly seed selection.** The 18 draws were accepted on seed 1, a high seed for them. Over 20 seeds the same draws give a median of 31k in 2024 (30k among runs passing the windows).
- **The executed reading of SAS 3321–3323 fits better.** Read that way (`ych_reading='quarter'`: per-person, per-quarter redraws), the 200-draw × 3-seed rejection accepts 66 of 600 runs (11.0%). Their 2024 median is 26.1k (p10–p90 6.8–52.7k), against 35.0k for the run-level trend (61 of 600) and 22,689 published.
- **The Figure 3A gap stays** under either reading (81 / 0 / 11 / 5 against 68 / 4 / 17 / 11).
  - Traced attribution changes the shares by under 2 points.
  - The roughly 58% primary share comes from two SAS features Synthesis′ copies: partners weighted by their newp of the quarter they were infected, and the long-term partner's same-quarter primary rule.
- **HIV deaths are 3.6k, about 0.64× the published level in every status.** The SAS terms H omits (co-trimoxazole, prophylaxis, IRIS) would lower deaths further.
- **Seeding** is the SAS's and gives a median of 31 seeded people, not 80. A 4× cohort halves the spread between seeds and lowers 2024 infections by 29%.
- The explorer now shows the 66 `quarter` runs. Synthesis′'s default stays `run`, pending UCL.

The sections below are the first run as of 13 Dec, unchanged.

## Rejection windows (MLW21Jan25 23215–23221)

Prevalence 15–49 must be 0.08–0.19 in 1998.5 and 1999.5, 0.07–0.20 in 2004.5 and 0.07–0.13 in 2016.5. VL < 1000 among all people with HIV aged 15–64 (`p_vl1000`) must be ≥ 0.75 in 2020.

| Set | Runs passing all windows |
|---|---|
| 20 draws × 1 seed | 1 (5%) |
| 200 draws × 1 seed | 18 (9%); each window alone: 35%, 37%, 45%, 19%, 62% |
| draw 0 × 5 seeds / draw 25 × 5 seeds | 2 / 1 |

Synthesis itself accepts about 10%. The prior predictive is wide: prevalence 15–49 in 1998.5 has a median of 0.17, with 10–90% 0.05–0.41. Of the 24 runs that pass the four prevalence windows, 18 also pass the VL window.

## One draw, five seeds (draw 25: mean, with min–max over seeds)

| | 1998 | 2004 | 2010 | 2016 | 2020 | 2024 |
|---|---|---|---|---|---|---|
| Prevalence 15–49 (mid-year) | 0.163 (0.13–0.18) | 0.158 | 0.153 | 0.141 (0.13–0.15) | 0.115 | 0.092 |
| Incidence 15–49 per 100 py | 2.29 | 1.55 | 1.41 | 0.64 | 0.43 | 0.38 (0.09–0.57) |
| PLHIV 15+ (per 100k cohort) | 1,763 | 2,019 | 2,464 | 2,978 | 3,035 | 3,093 |
| % diagnosed | 0 | 0 | 53 | 85 | 94 | 95 |
| % on ART (of PLHIV) | 0 | 0 | 37 | 70 | 83 | 87 |
| % VL < 1000 on ART | – | – | 92 | 93 | 95 | 98 |
| `p_vl1000` | 0.01 | 0.01 | 0.34 | 0.64 | 0.79 | 0.85 |
| Infections / year (cohort) | 205 | 160 | 173 | 98 | 77 | 78 (22–117) |
| HIV deaths / year (cohort) | 63 | 145 | 31 | 24 | 17 | 18 |

Draw 0 (5 seeds) is a lower-prevalence draw: 0.093 in 1998, 0.063 in 2016 and 0.041 in 2024. Seeds matter a lot: the epidemic grows from about 80 seeded people in 1989.25, and in 2024 infections range from 0.2 to 1.5 times the mean across seeds.

## The 18 accepted draws of 200 (medians)

| | 1998 | 2004 | 2010 | 2016 | 2020 | 2024 |
|---|---|---|---|---|---|---|
| Prevalence 15–49 | 0.143 | 0.120 | 0.108 | 0.098 | 0.088 | 0.076 |
| Incidence 15–49 per 100 py | 1.96 | 1.05 | 0.83 | 0.46 | 0.42 | 0.39 |
| PLHIV 15+ (national) | 759k | 790k | 858k | 1.01M | 1.10M | 1.14M |
| % diagnosed / on ART / VL < 1000 on ART | | | 63 / 43 / 87 | 85 / 77 / 89 | 91 / 88 / 91 | 93 / 91 / 96 |
| New infections (national) | 85k | 54k | 54k | 37k | 37k (11–58k) | 42k (10–60k) |
| HIV deaths (national) | 28k | 63k | 12k | 6.3k | 4.2k | 3.5k |

**Figure 3A shares** (%: undiagnosed / diagnosed never treated / on ART / interrupted), from the medians of the accepted runs, against the published values (`common/fig3a_malawi.csv`, Synthesis panel digitised ±1–2 points):

| | Synthesis′ (accepted runs) | Published Synthesis |
|---|---|---|
| 2020 | 78 / 1 / 16 / 2 | 65 / 5 / 23 / 7 |
| 2024 | 83 / 0 / 12 / 5 | 68 / 4 / 17 / 11 |

The published 2024 total is 22,689 new infections; the accepted draws give a median of 42k.

## Discrepancies and likely causes (not tuned)

1. **Incidence rises after 2020 and is about twice the published 2024 value.** The run-level `ych2_risk_beh_newp`, drawn from 1.05 and 1.1, raises new partners by 5–10% a year from 2018 (mean newp of men goes from 0.34 to 0.46, 2020 to 2024). Rerunning the 18 accepted draws with `ych2_risk_beh_newp` = 1 gives a median of 26.6k infections in 2024 (35.3k in 2020) instead of 42.3k (37.5k). That is close to the published 22.7k. This is `pars.md`'s point 5: in our reading of the SAS text, the 2021 redraw sits inside a `*` comment, and SAS would still run the macro call, which would make the factor per-person, per-quarter noise around 1 rather than a run-level trend. We may have misread this; it is the clearest point to clarify with UCL. It is not tuned here.
2. **Too many infections are attributed to undiagnosed sources** (about 80% against 65–68%), and too few to people on or off ART. About 57% of the 2020–24 infections come from partners in primary infection: band 6 for new partners, and for the long-term partner one whose virtual partner was infected in the same step and transmits at `tr_rate_primary`. Primary sources are all undiagnosed. Whether Synthesis has the same primary share is unknown without its `s_I_*` outputs. Candidates:
   - the activity weighting (recently infected people have high newp);
   - the long-term partner's same-step primary rule;
   - the points to clarify in the published split (`synthesis_scoping.md`, finding 1).

   The share drawn as diagnosed-never-treated is near 0 in most runs, because ART coverage among the diagnosed is above 95% by 2020.
3. **HIV deaths look low after 2010** (4–6k a year nationally, against roughly 10k or more a year in UNAIDS estimates for Malawi). Deaths in 2004 (63k) are in the expected range, so the gap is on ART. Candidates: `fold_decr_hivdeath` = 0.15 (Malawi) with `ind_effect_art_hiv_disease_death`, and the absent toxicity, prophylaxis, CVD and TB-on-ART terms that H leaves out. Not checked against Synthesis's own deaths.
4. **Untreated VL is almost never below 1000** (`p_vl1000` about 0.01 before ART): vset ~ N(4.075, 0.5) and rises with time. So the 2020 VL window is purely about ART. This is Synthesis's model as transcribed.
5. **Stochastic spread between seeds is large** (seeding of about 80 people), so a draw's acceptance depends on its seed (draw 0: 2 of 5 seeds pass). Synthesis, unseeded, has the same property.
