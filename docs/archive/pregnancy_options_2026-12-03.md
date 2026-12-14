*Archived 13 Dec 2026, superseded: option A-i was decided on 3 Dec and built (analyses 28 and 29; A-ii checked in 29).*

# Pregnancies on Optima′'s people: options (3 Dec 2026)

Scoping only: no code has changed. This follows Robyn's decision that Optima's people must have pregnancies. The aim is that EMOD's C (ANC testing, PMTCT, eligibility in pregnancy, infant testing) can act on Optima′'s D. Background: analysis 27, adapter 8 and decision 2; analysis 28's SUMMARY, where Optima′ + EMOD's C reaches only 55–73% ART coverage.

## 1. How Optima HIV represents births, pregnancy and PMTCT

Source: `~/src/optima/optima/model.py` (2.12.2, env `optima`). The Malawi project was saved by 2.11.4, so `do_births` sends it to `deprecated_births` (`model.py:1196-1201`).

- **Pregnancy is not a state or a flow.** It is a rate on the female populations. `birth` is births per woman per year, by population and year (`model.py:144`). `birthtransit` sends those births into the child populations (`model.py:557`: mother pop × child pop × time). "Pregnant women" in a step are the women in a population times its birth rate times dt (`model.py:1347-1348`, 1223-1226). Optima's own comment says it "only consider[s] people pregnant if they are giving birth in this time step". There is no gestation, no mother and no delivery event.
- **Malawi inputs** (`simpars`):
  - Mother populations are FSW and F15-19 … F45-49. Birth rates fall over time: F20-24 is 0.281/yr in 1990 and 0.198 in 2020; FSW is 0.207 and 0.131. Children go to F0-4 and M0-4.
  - `relhivbirth` = 1, forced in `parameters.py:1422`, so HIV doesn't change fertility.
  - MTCT `effmtct` = mtctbreast 0.367 × breast 0.57 + mtctnobreast 0.205 × 0.43.
  - On PMTCT: `pmtcteff` = (1 − effpmtct 0.9) × effmtct (`model.py:273-274`).
  - `numpmtct` is the number of women receiving PMTCT per year: 1.1k in 2000, 25.9k in 2005, 53.9k in 2010, 78.2k in 2015 and 116.2k in 2020 (also row 29 of `common/cascade/tables/malawi_optima_params.csv`). `proppmtct` is NaN.
- **The PMTCT arithmetic (2.11.4 "old behaviour"):**
  - The PMTCT share is numpmtct·dt over the diagnosed women giving birth in the step, including those on ART, capped at 1.
  - Infected births are: undiagnosed mothers × effmtct, plus all diagnosed mothers × (share × pmtcteff + (1 − share) × effmtct), plus mothers on ART × pmtcteff.
  - So mothers on ART are counted twice in MTCT (Optima′ copies this: `optima_prime.py:101`, `modules.py:289`).
- **No ANC testing in this project.** `diagnosemothersforpmtct = False` for versions before 2.12.0 (`model.py:1355-1357`). Optima ≥ 2.12.0 does have an ANC-like step: when numpmtct exceeds the diagnosed mothers, it diagnoses undiagnosed pregnant women to fill it (`model.py:1240-1272`, `raw_dxforpmtct`). The Malawi project doesn't use it.
- **Outputs:** `raw['births']`, `hivbirths`, `mtct`, `pmtct` (women on PMTCT, annualised), and `diagpmtct` (0 here).

## 2. Optima′ today

- **D (`models/optima/v4/modules.py`, `OptimaDR`):**
  - Births are aggregate. Per population, births a year = `rates.T @ counts` (`modules.py:276-290`). Infected births are split into those to undiagnosed and to diagnosed mothers, using Optima's `numpmtct` share and the double count above.
  - Births are then drawn as Poisson agents (`modules.py:220-233`).
  - Infected births to diagnosed mothers are diagnosed at once (`host.test(kids[2])`, `modules.py:232`). This is Optima's `birth_dx`: diagnosis of the infant, which is a C behaviour, sits inside D.
  - The PMTCT number, a C input, is also read inside D (`modules.py:120-121, 285`).
  - Newborns get an age drawn within the 0–5 band (`set_people`, `modules.py:159-165`), so their age doesn't say they are newborn.
- **`ModulesHost` (`modules.py:731-812`):**
  - `pregnant()` is always False (752).
  - `twelve_weeks_pregnant()` and `six_weeks_old()` are empty (772-776).
  - `start_pmtct()` raises if it is given anyone (810-812).
  - The declared host says the same (`host.py:18-20, 179-200, 255-257`).
- **Optima's C slot:**
  - `TableCascade(pmtct=PMTCT)` with `PMTCT = True` (`components.py:17-20, 35, 138`).
  - `TableCascade.step_pmtct` (`common/cascade/pathways.py:22-24, 138-153`) does the following. At `twelve_weeks_pregnant()`, a woman who is diagnosed and not on ART starts PMTCT (efficacy 0.9, for 280 days). Her chance is p = numpmtct ÷ (diagnosed pregnant women counted now ÷ (280/365)), capped at 1. Those diagnosed pregnant women are counted on ART or not, as Optima counts them.
  - So the PMTCT number is drawn per person only where the host has pregnancies. On EMOD′ (analysis 24, direction 1) it does something. On Optima′'s own agents it does nothing, because no event fires.
  - `variants/optima_c_pmtct.py` and `optima_c_switch.py` in analysis 24 only set `PMTCT`/`SWITCH` on that slot.
- **Analysis 24's compartmental form already had pregnancies on Optima′.**
  - `table_cascade(..., pregnancy=sp['birth'])` (`optima_prime.py:249-251`) makes Optima's birth rate per woman the pregnancy rate.
  - EMOD's ANC is then a rate: pregnancy × p_test (`common/cascade/rates.py:119, 192, 228`).
  - The PMTCT effect is `mtct_averted` (`rates.py:273ff`), and `Births(cx=...)` uses it in place of numpmtct, with infant diagnosis from EMOD's infant test (`optima_prime.py:93-99`).
  - This is the precedent for "pregnancies at Optima's birth rate", and it is why analysis 24's direction 2 had ANC and analysis 27's agents don't.
- **Finding: direction 2 today is worse than "no ANC".** EMOD's C on Optima′ agents has no ANC testing, no pregnancy eligibility and no infant testing. Meanwhile **Optima's** PMTCT (numpmtct) and Optima's infant diagnosis (birth_dx) still run inside Optima's D. Part of Optima's C stays in the hybrid.

## 3. What EMOD's C needs from the host

EMOD's C in a hybrid is the condensed cascade (`models/emod/v4/components.py:203-235` → `common/cascade/cascade.py`). On Optima's D it runs `every_step=True`, with flows summed over nodes. It reads only the `CascadeHost` interface (`common/cascade/interface.py`):

- `twelve_weeks_pregnant()` → the ANC test (`cascade.py:283`; trigger map at line 46). A positive test leads to `ANC` (`cascade.py:170-186`): staging with `p_stage`, and PMTCT through `host.start_pmtct(uids, efficacy, days)`, which is option B or A, or sdNVP, each with its own efficacy.
- `pregnant(uids)` → eligibility at staging: `Adult_By_Pregnant` (B+) and `cd4_pregnant` (`cascade.py:160-165`).
- `six_weeks_old()` → infant testing (from 2004).
- `start_pmtct` must change transmission at birth. On EMOD′ it sets `hiv.pmtct` and `pmtct_until` (`cascade_host.py:113-116`), and EmodT reads them at each delivery (`hiv.py:479-487`). It needs the delivering mothers (`emoddemog.mothers`), not just a flag.

How EMOD's own D supplies these:
- `EmodDemography` (`demography.py:8-10, 49-52, 107-120`): `preg_days` per woman. Conception happens at r/(1 − 280r)·dt, r from EMOD's FertilityDistribution by age and year (ages 14–45). There is a 280-day gestation. `twelve_weeks` is computed each step, and delivery gives `born` and `mothers`.
- `EmodHost` (`cascade_host.py:45-46, 67-75`) reads these. Its `twelve_weeks_pregnant()` returns the previous step's list, following EMOD's update order.

On STIsim's D, `EmodPeople` and `EmodHostOnSti` (`adapters.py:55-63, 100-116, 153-164`) build the same thing from `ss.Pregnancy` (`P`, `ti_P`, `ti_delivered`). This is a working precedent for EMOD's C reading pregnancies from another model's D.

**ModulesHost:** the four members above are stubs. `start_prep` is a deliberate no-op. Note also that `OptimaDR.clone()` (`modules.py:310-315`), used for population-forcing arrivals, copies every people array except those in `SKIP`. A pregnancy or PMTCT state added later must go in `SKIP`, or arrivals will be cloned pregnant.

## 4. Options

All the options keep EMOD's numbers out of Optima's D. The pregnancy rate is Optima's `birth` by population and year: FSW and F15–49, with ages fixed within the band.

| | A. Pregnancy record in Optima's D; births stay Optima's aggregate | B. Births from deliveries (per-mother births in Optima's D) | C. EMOD's pregnancy machinery on Optima's people | D. `ss.Pregnancy` in Optima's D |
|---|---|---|---|---|
| **What it is** | `OptimaDR` gains `preg_until` (plus `ti_conceived`). A woman in a mother population who is not pregnant conceives at r/(1 − 280r) per year. At the start, women are pregnant with share r × 280 days, at a uniform gestation. The draws use their own numpy stream. `ModulesHost` gains `pregnant`, `twelve_weeks_pregnant`, `six_weeks_old` (from D's birth step, not age) and `start_pmtct` (per-person `pmtct` and `pmtct_until`). The number of births is unchanged. Only the **PMTCT term** in `births()` reads C: the efficacy ē averaged over pregnant women who are diagnosed and not on ART replaces numpmtct-share × effpmtct in Optima's own formula. The double count and effmtct are unchanged. | As A, but each newborn comes from a delivery 280 days after conception, and MTCT is drawn per mother from her status at delivery. Optima's C supplies PMTCT per person (`TableCascade(pmtct=True)`, as on EMOD′). | `EmodDemography`'s conception, gestation and delivery code, with EMOD's fertility table, on Optima's women; births from deliveries. | Starsim's declared `ss.Pregnancy` with `fertility_rate` as a function giving Optima's rate by population. It replaces OptimaDR's births. `EmodHostOnSti`'s reading of `P`/`ti_P` is reused. |
| **Faithful to** | Optima's births exactly. Its "pregnant women = women × birth rate" in expectation (pregnancies a year ≈ Optima's births a year). Its MTCT formula and quirks. EMOD's ANC trigger, eligibility in pregnancy and PMTCT with its efficacies. | Optima's fertility. Gestation becomes explicit. | EMOD's fertility. | Optima's fertility, via a standard module. |
| **Not faithful to** | Pregnancies and births are not linked (no mother of a newborn). The PMTCT share is pooled over the mother populations, as Optima's own is. | Optima has no gestation lag: births lag conception by 0.77 y, so roughly 1–2% differences while rates fall and the population grows. Mothers on ART need an explicit double-count factor to keep Optima's MTCT. | Optima's D: it **puts EMOD's D into Optima's**. | The same lag as B. Starsim's defaults (32–42-week gestation, burn-in, breastfeeding, fetal agents, p_female 0.5) need turning off or setting. Children per delivery may need a "no children" mode upstream. |
| **Optima′'s own results** | **Bit-identical** if, on Optima's D, Optima's C keeps its PMTCT in D (A-i: D uses numpmtct; `TableCascade` pmtct is skipped there). Near no-op if instead Optima's C always supplies it per person (A-ii: same expectation, new noise). | Changes. It should be within noise of Optima (2% standard) but needs the analysis 26 check rerun, and every Optima′-own arm (analyses 24, 27, 28) rerun. | Changes, by EMOD's fertility. | Changes, as B, plus Starsim's draws. |
| **Effort** | Small: about 100–150 lines in `modules.py` (DR and ModulesHost), an Optima-D mode set from `ctx` in `components.make_D`, and 3 tests. No change to `common/cascade`. | Medium: A, plus births rewritten, the double-count factor, and a re-acceptance. | Small in code, but rejected on design. | Medium to large: wiring a declared module into the procedural OptimaDR, with possible upstream work. |
| **Where it lives** | Component: Optima's D (pregnancy at Optima's own rate is Optima's demography). The mode (whose PMTCT D's births read, and whether D diagnoses infected births) is an **adapter**, on by default only when C isn't Optima's. | Component (D) | Would be an adapter that is really EMOD's D | Component (D) |
| **Risk to the decomposition** | Low. The D numbers are Optima's. The C step changes only PMTCT's source (C, as decided 10 Nov). In A-i, the step also changes the form of the PMTCT term, from aggregate share to realised per-person share, with the same expectation. A-ii removes that and shows its size. | Low to medium: the lag and per-mother draws make a new Optima′ baseline that all earlier Optima′ numbers rest on. | **High**: the C step then carries some of EMOD's D (number and ages of pregnancies), against the logic of swapping one component. | Medium: Starsim defaults can bring in non-Optima demography unless every one is pinned. |

### Sub-decisions any option needs

1. **Optima's C pieces inside D, in a hybrid.**
   - When C isn't Optima's, D should not apply numpmtct, and should not diagnose infected births to diagnosed mothers (`modules.py:232`). That diagnosis is Optima's infant pathway. EMOD's infant test, through `six_weeks_old()`, should replace it, as analysis 24's compartmental `Births(cx=...)` already does (`optima_prime.py:93-99`).
   - Today both still run in direction 2.
2. **Mothers on ART** keep Optima's MTCT (`pmtcteff`, and the double count). That is Optima's biology in D, not C. EMOD's ART multiplier at birth leaves with EMOD's T, as it should.
3. **`art_uptake` and ANC** (analysis 28, decision 2): pregnancies make ANC fire, but `art_uptake` still won't scale it. Decide separately.

## 5. Recommendation

**Option A.** Add a pregnancy record to Optima's D, driven by Optima's own birth rates, and keep Optima's aggregate births and MTCT formula. Have the births' PMTCT term read per-person PMTCT from whichever C runs.

- Make A-i the default, so Optima′ alone is bit-identical. Run A-ii once as a check that the form change at the C step is within noise.
- Implement it with: a separate numpy stream for conception; the new states added to `OptimaDR.SKIP`; `six_weeks_old()` from D's birth step; and turning off D's numpmtct and its infant diagnosis when C isn't Optima's.
- This is the agent form of what analysis 24 did compartmentally (pregnancy = Optima's `birth`). So the two forms of direction 2 become comparable, which also tests the open "+2.0k vs −4.6k" item in analysis 27.
- Tests:
  - Optima′ alone is identical with the record on.
  - EMOD's C on Optima′ fires ANC tests and gives PMTCT.
  - Pregnancies a year are within noise of Optima's births a year.

Reject C, because it imports EMOD's D. B and D cost a new Optima′ baseline and re-acceptance, for a gestation lag that Optima doesn't have.
