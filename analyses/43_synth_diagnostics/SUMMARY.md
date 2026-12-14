# 43: Why Synthesis′ differs from published Synthesis for Malawi: summary

*13 Dec 2026. Tables in `outputs/`. "×" is the ratio of paired means (same draw and seed) against the unchanged model. Shares are medians in % (undiagnosed / diagnosed never treated / on ART / interrupted). National numbers are × 11.85M / modelled 15+ in 2022.5.*

**Answer**

1. **Part of the 42k was seed selection.** The 18 draws were accepted on seed 1, a high seed for them: 42.3k in 2024, reproducing `docs/synthesis/first_run.md`. Over 20 seeds the same draws give a median of 31k (mean 36k), and 30k among runs passing the windows.
2. **The reading of SAS 3321–3323 matters most for the level.** With the macro calls run (`quarter`: per-person, per-quarter redraws), the 200-draw × 3-seed rejection accepts 66 of 600 runs (11.0%). Their 2024 median is 26.1k, against 35.0k for the run-level trend (61 of 600, 10.2%) and 22,689 published. This is still a point to clarify with the Synthesis team.
3. **No lead closes the Figure 3A gap.** Both readings give about 81–83 / 0–1 / 11 / 4–5, against 68 / 4 / 17 / 11 published.
   - The high primary share (about 58% of 2020–24 transmissions) comes from two features Synthesis′ copies from the SAS: partners weighted by their newp of the quarter they were infected, and the long-term partner's same-quarter primary rule.
   - Drawn vs traced attribution makes almost no difference.
4. **The HIV deaths gap is in the level, not the split.** Accepted runs give 3.6k against about 5.6k published, with a status split close to the published one. The SAS terms H omits would all lower deaths.

## Experiments (18 accepted draws × 20 seeds)

| Change | 2024 infections | Primary share | Δ shares 2024 (undiag / on ART / interr., points) | Deaths 2024 | Pass |
|---|---|---|---|---|---|
| None | median 31.1k, mean 35.9k | 58% | (82/0/12/4) | 3.6k | 52% |
| (a) traced sources | ×0.97 | 59% | +1.9/−1.3/−0.6 | ×0.98 | 49% |
| (a) partners weighted by this quarter's newp (diagnostic) | ×0.55 | 49% | −13.4/+8.3/+4.1 | ×0.73 | 34% |
| (b) long-term partner at the chronic rate | ×0.78 | 38% | −5.3/+3.0/+2.1 | ×0.87 | 58% |
| (c) ych2 = 1 | ×0.77 | 56% | −3.0/+1.4/+1.6 | ×0.94 | 54% |
| (c) SAS 3321–3323 macro calls run (`quarter`) | ×0.73 | 57% | −3.6/+2.1/+1.4 | ×0.94 | 49% |
| (d) co-trimoxazole on ART | ×1.07 | 59% | ≈0 | ×0.92 | 54% |
| (d) altered_adh_sec_line missing | ×1.04 | 58% | ≈0 | ×0.94 | 55% |
| (e) cohort 400,000 | ×0.71 | 62% | +3.9/−2.9/−1.0 | ×0.73 | 49% |

**(a)** Both modes weight partners by their previous-quarter newp. People in primary infection have newp 2.68 in their infection quarter and 1.58 a quarter later. Their share of the infected pool's weight is 6.7% lagged and 4.2% current. The implied acute:chronic ratio is about 27, measured as transmissions per person-quarter in primary infection against untreated chronic (the earlier figure of over 100 used another denominator).

**(b)** SAS 6416 (followed) gives 60% of long-term-partner transmissions. This is a sensitivity, not a reading.

**(c)** Under `quarter`, every person's rred_rc after 1995 is the average over the distribution (E[ych^5] ≈ 0.29), noisy per quarter.

**(d)** Deaths on ART: 0.23 per 100 person-years.
- 68% of them are among the 1.2% on ART with VL ≥ 1000 and CD4 < 200, who die at 13 per 100 person-years. Suppressed people with CD4 ≥ 200 die at 0.03 per 100 person-years.
- Omitted terms all lower deaths: co-trimoxazole (L12335, L12717), the other prophylaxes, the in-care early-diagnosis effect, IRIS (pop-wide TLD only).
- Toxicity enters only rdcause 2 deaths, which are excluded from death_hiv. TB sits inside WHO3 in both versions. fold_decr_hivdeath = 0.15 (MW 42) is applied.
- Accepted deaths by status are 8/8/54/31, against 7.8/1.5/59.1/31.6 published: every status about ×0.64.
- Synthesis′ has 97% of people on ART with VL < 1000.

**(e)** Startup is the SAS's (1989.25, newp ≥ 7, probability 0.8, population 100000). It seeds a median of 31 people (not 80, as `first_run.md` said). At 4× the cohort:
- the within-draw CV falls from 0.47 to 0.27;
- infections ×0.71, deaths ×0.73;
- prevalence 15–49 in 1998 falls from 0.143 to 0.125.

So results depend on cohort size, not only through noise.

## 200-draw rejection (seeds 1–3)

| | Run-level trend | `quarter` | ych2 = 1 | Published |
|---|---|---|---|---|
| Pass | 61/600 (10.2%) | 66/600 (11.0%) | 56/600 (9.3%) | about 10% |
| Infections 2024 (p10–p90) | 35.0k (9.2–60.8k) | 26.1k (6.8–52.7k) | 22.1k | 22,689 |
| Shares 2024 | 83/1/11/4 | 81/0/11/5 | 79/0/12/4 | 68/4/17/11 |
| Shares 2020 | 78/1/16/2 | 81/1/14/3 | 77/1/16/3 | 65/5/23/7 |
| Deaths 2024 | 4.0k | 3.6k | 3.6k | about 5.6k |
| Deaths by status | 8/6/52/33 | 8/8/54/31 | 7/6/57/30 | 8/2/59/32 |

Each window's pass rate is about the same under both readings. The 2016 window binds most (17–21%).

**Best-supported reading:** `quarter`. The model default stays `run`, pending the Synthesis team. The explorer shows the `quarter` runs, labelled as such.

## Points to clarify
Added to `docs/synthesis_scoping.md`:
- SAS 3321–3323, with the evidence above.
- Previous-quarter newp weights, and the primary share in the Synthesis team's runs.
- The long-term partner's same-quarter primary rate (L6416).
- Cohort-size dependence.
- The share of people on ART with VL ≥ 1000, and deaths per 100 person-years on ART, in the Synthesis team's runs.

## Caveats
- Medians are compared with one published ensemble mean, and the accepted runs' range is wide.
- Death shares are pooled over accepted runs.
- The co-trimoxazole switch covers everyone on ART only, not the SAS's pre-2015 off-ART rules.
- There is no test yet for `ych_reading='quarter'`.
