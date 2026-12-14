# HIV Synthesis inventory: sexual behaviour, partnerships, transmission

*13 Dec 2026, for `docs/synthesis_scoping.md`. Code: github.com/UCL/hiv-modelling, branch `core` at 1252894c (3 Nov 2026), `hiv_synthesis.sas`; line numbers refer to that file. Read, not run (no SAS here). Blocks marked `ts1m` (a commented-out 1-month step) are ignored. Time step: 3 months.*

## Headline

1. **No explicit partner network.** Each person aged 15–64 has, each step:
   - `newp`: a number of new condomless partners this period, from a Markov chain on last period's `newp`;
   - `ep`: 0/1, a condomless long-term partner.

   Partners are virtual:
   - **New partners:** each new partner's HIV status and viral-load (VL) group is drawn from population summaries of the previous step (`t_*` = previous `s_*`, 21874ff; computed 20380ff). This is a mean-field per-partner draw, close to Optima′'s level 2, but with partners **weighted by their own `newp`** (activity-weighted), and per 3-month partnership rather than per act.
   - **Long-term partner:** a set of states carried on the person (`epi`, `epdiag`, `epart`, `epvls`), updated by Markov draws with balancing terms (4498–4616). No equivalent in EMOD′, Optima′ or HIVsim.
2. **Transmission is per partner per 3-month period, never per act.**
   - There are no acts, no condom efficacy and no condom fraction: "condomless" is built into the partner counts (comments at 3674, 4376, 14549).
   - The fall in condomless sex from 1995 is a multiplier on `newp` (`rred_rc`, `ych_risk_beh_newp`) and on long-term partners (`ch_risk_beh_ep`) (3463–3484).
   - This doesn't fit the 13 Dec placement (condom use on the network; condom efficacy and per-act probability in the disease).
3. **The source of an infection is not an individual.**
   - The newly infected person records the route (`infected_newp`/`infected_ep`), the source's VL group (`vl_source_inf`, 1–6 with 6 = primary), `infected_primary` and `infected_vlsupp` (6716–6724, 6918–6922).
   - The cascade status of the source is drawn after the fact (8119–8151):
     - for new partners, "diagnosed" with probability `t_prop_vlgX_rmY_diag`, the partner-weighted share diagnosed among people with HIV in that VL group × resistance cell (15750–15775; ratios 20614–20640), and "naive" likewise;
     - for long-term partners, the status comes from `epdiag_tm1`/`epart_tm1`.
   - Outputs: `s_inf_diag`, `s_inf_naive` only (15934–15944, 19075). So undiagnosed and diagnosed-never-treated can be computed. **On ART and interrupted aren't separated anywhere in the repo's `.sas` files** (`naive=0` lumps them). How Bansi-Matharu et al. got Synthesis's split is unknown (another version? VL group 1 as a proxy for on ART?). **Ask UCL.**

## Mechanisms

Each item: what it is, line refs, the part it maps to, difficulty (S/M/L).

**A. Number of new condomless partners (`newp`).** Network. M.
- Men (3591–3787): 15 sampled 4-state transition matrices (`sex_beh_trans_matrix_m`) on last period's category (0, 1–3, 4–9, ≥10), with fixed spreads within categories, up to 35. The ≥10 branch uses `e` without a fresh draw, so it reuses the value drawn earlier in the step (3784–3785); to clarify with UCL whether a new draw is intended.
- Women (3878–3965): 15 sampled matrices, 0 vs ≥1; values up to 3, or up to 9 under age 25.
- Multiplier `rred`, the product of:
  - newp_factor;
  - age (`rred_a`, 4 age profiles, 1695–1760);
  - lifelong low risk (`rred_p` = 1e-5 for a share `p_rred_p` = 0.3–0.7, 1682–1685);
  - AIDS ×0.2;
  - after diagnosis;
  - time trend;
  - sex balance;
  - concurrency with a long-term partner (`conc_ep`);
  - poor adherence (3586–3587).
- Balancing:
  - `rred_balance` (3634–3666) is a step function of men's minus women's total `newp` (`d_s_newp`, 20460);
  - the age-band multipliers `rred_a_*` are rescaled, cumulatively, when men's demand for partners in a band (from the mixing matrix, `ptnewp*`) and that band's own `newp` differ by more than about 10% (3563–3583, 20813ff).
- This is the same two-sided imbalance as Optima's acts, balanced softly with feedback.
- It can reuse `OptimaActs`'s "each person's own contacts" design (one-way, one-step edges), with counts from a per-person Markov chain.

**B. Sex work.** Network. S–M.
- Women with `life_sex_risk` ≥ 2 start sex work at `base_rate_sw` × √`rred_rc` × age (×10 for risk 3; ×10 if they sold sex before) (4078–4100).
- They stop at `base_rate_stop_sexwork`/√`rred_rc`, ×3 from 40, always by 50 (4146–4170).
- While selling sex, `newp` moves between 5 levels (0, 1–3, 4–20, 21–50, 51–150) with sampled transitions (4202–4231), capped at 30 after age 30. It is reduced by trend (`p_rred_sw_newp`) and by an FSW programme (4318–4327).
- **No clients:** sex workers enter men's risk only through women's activity-weighted partner pool. Decision 5 (report current sex workers and clients) has no native counterpart; with edges, "had an edge to a sex worker this step" would do.

**C. Age mixing of new partners.** Network. S.
- 6 sampled matrices per sex (`sex_age_mixing_matrix_m/w`), 5 ten-year bands (5833–6447).
- **One partner age band is drawn per person per step**, for all that step's new partners. This must be copied for equivalence: it clusters infections more than a band drawn per partner.
- The men's and women's matrices are reconciled only through the `rred_a` rescaling (A).

**D. Infected new partners and their VL.** Disease, with the network supplying the partner. M.
- `risk_nippnp` = `t_prop_newp_i_<sex>_<age>` = Σ`newp` of people with HIV / Σ`newp`, in the chosen band, previous step (14290–14300, 20430–20441).
- `nip` = min(Poisson(`risk_nippnp`·`newp`), `newp`) (6452–6455).
- Each infected partner's VL group (<2.7, 2.7–3.7, 3.7–4.7, 4.7–5.7, >5.7 log copies/mL, or primary) is drawn from the `newp`-weighted distribution in that age-sex band (6462–6515; weights 15505–15560; ratios 20540ff), or the sex-wide distribution if the band has nobody with HIV.
- The partner's resistance mutations are drawn from population prevalences (6555–6672), for the PrEP and resistance logic.
- **Agent equivalent:** draw a real partner agent in the band with probability ∝ its `newp` last step. Its VL group and cascade status then give the source exactly, and Figure 3A follows. It won't match exactly in two respects:
  - Synthesis's diagnosed/naive shares are weighted by all partners (`np`), not new partners only;
  - the real agent's resistance replaces independent per-mutation draws.

**E. Per-partner transmission probability.** Disease. S.
- Per 3-month period, by VL group: `tr_rate_undetec_vl` (0, 1e-4 or 1e-3), then 0.01, 0.03, 0.06, 0.10 (×`fold_tr`); primary 0.16. Each with a Normal jitter (6534–6539).
- New partners: × `fold_tr_newp` (0.3–2.5).
- Exposed person: × `fold_change_w` (women 20+), × `fold_change_yw` (women under 20), × `fold_change_sti` (2–3), × 0.4 if circumcised, × PrEP terms (6674–6710).
- Long-term partner (6762–6769): suppressed → the undetectable rate; newly infected this step → primary; otherwise a **fixed 0.05 × `fold_tr`**, not the partner's VL.
- Superinfection is possible (6714, 6926–6929).
- Acute infection is VL group 6 (`primary`), exactly one 3-month step.
- Converting per-partner-per-period to per-act needs acts per partnership, which Synthesis doesn't specify. Decision 7 (relative to the model's own untreated chronic stage) makes the relative profile swappable, not the absolute scale.

**F. Long-term partner (`ep`).** Network for formation and ending; disease and cascade for the partner's status. L, no equivalent elsewhere.
- Formation (4383–4408): `eprate` ≈ 0.1/period at ages 15–34, then /2, /3, /5 at older ages. Modified by men/women balance (`r_ep_mw`), same-band balance (`r_s_ep_*`, 4337–4358), diagnosis (`ch_risk_diag`), trend and MSM.
- Three durations: per-period end probability 0.25, 0.05 or 0.02 (× trend), higher after either partner's diagnosis (4360–4380).
- The partner's age band is the person's own. At most one long-term partner.
- **The partner's infection (`epi`, 4498–4575):**
  - With probability `prop_mono` the partner is monogamous: the share, for the partner's sex and age, of people with a long-term partner and no new partners (20420ff). Then only the person can infect them: per period `rep` by the person's own VL, primary 0.16, × `fold_change_w`/`yw`/`sti`. **The only place a person's own VL infects anyone.**
  - Otherwise the partner is infected at the incidence among people with both a long-term partner and new partners (20398–20410).
  - Balancing:
    - `ep_incidence_factor`, from `d_hiv_epi_*` (HIV− people with an infected partner against HIV+ people with an uninfected one, 20697–20698);
    - `epi` forced to 0 when that gap is positive (4572–4573);
    - concordant couples dissolved by `r_hiv_epi_both` (4579–4582);
    - a 10% random reset (4489).
- **The partner's cascade (4588–4616):**
  - diagnosis, ART and suppression are drawn at the population rates (`p_diag_<sex>`, `p_diag_onart`, `p_onart_vls`), throttled by how far the partners' shares lag the population's (`d_diag`, `d_onart`, `d_vls`, 20680–20695);
  - ART is kept with probability 0.98/period; suppression is lost at 3%/period.
- A virtual partner can't be an edge to a real agent without changing the model. Pairing real agents would be level-3-like (newly introduced durations and matching).

**G. STI cofactor.** Nearest part: a network-driven state the disease reads. S.
- `sti` is acquired with probability `newp_tm1`·`rate_sti` (1/20) and persists with probability `newp_tm1`·`rate_persist_sti` (1/5) (3540–3548; 303–305).
- It multiplies susceptibility (6676, 6875), and the person's infectiousness toward their own long-term partner (4566).
- Unlike STIsim, it isn't a disease module, so HIVsim's version differs.

**H. MSM and PWID.** Network + disease. S, probably negligible for Malawi.
- MSM, 1–1.5% of men (1397): per-period risk = prevalence among MSM × `msm_risk_cls` (0.3–0.7), then a VL group draw, × `msm_tr_factor` = 3 (6988–7040). They also keep heterosexual partners.
- PWID: start/stop (3226–3233); risk = prevalence among PWID × `fold_tr_pwid` (7201–7230).
- Not overridden by `Malawi_parameters.sas`, so probably on. EMOD′ and HIVsim have no MSM.

**I. Seeding.** Disease. S.
- At `startyr` (default 1989.25, line 139), people with `newp` ≥ `newp_seed` (7) are infected with probability 0.8, plus 5% of MSM (7557–7565).
- `Malawi_parameters.sas` sets only `caldate1` = 1984. Malawi's seeding year is unverified.

**J. Behaviour response.** Network, reading disease and cascade. S.
- AIDS ×0.2.
- Diagnosis → `ch_risk_diag_newp` for 6 months, then its square root (3610–3622). Long-term-partner formation and ending also change after diagnosis.
- In 20% of parameter sets, "external exposure" lowers the suppressed share of partners (`u1`/`external_exp_factor`, 6500–6507).

**K. Condom intervention** (2319–2324, 714–718, 3504–3512, 4331–4334). Interventions. S.
- It acts only when switched off after `year_interv` (`newp`+1, or a higher long-term-partner rate, for a sampled share).
- Before that, condoms are only implicit in the trends.

## Can a Synthesis network part swap with the others?

- **New partners: yes**, as one-way, one-step edges like `OptimaActs`:
  - per-person `newp` from the Markov chain;
  - one age band per person per step;
  - a partner agent drawn from that band ∝ last step's `newp`;
  - each edge carries one per-period exposure (condom use 0: the partners are already condomless).

  This is equivalent in distribution to Synthesis's draw and makes sources identifiable. It reuses the `OptimaActs` pool and edges and `OptimaNetT`'s infect-and-pick-the-source step. New: activity-weighted pool sampling, and a per-period hazard.
- **Long-term partner: not as edges.** It needs a richer interface, an **exposure list**: for each susceptible person, exposures with source attributes (relative infectiousness or VL group, cascade status, source uid if there is one).
  - Edge networks fill it from real agents; Synthesis's long-term partner fills it from a virtual partner. Measurement reads cascade status from the exposure.
  - Alternative: a Synthesis-equivalent level that pairs real agents, as newly introduced (cf. Optima's level 3).
- **Middle step** (as for Optima):
  - into Synthesis's network: measure EMOD′'s or HIVsim's quantities in Synthesis's terms (new-partner count transitions by age and sex, age mixing of new partners, long-term partnership formation and ending, condomless share, which needs EMOD's condom use and acts);
  - the other way: Synthesis's new partners go into EMOD′ as one-off edges, and its long-term partner needs the exposure list or pairing.
- **Unit of exposure — decision needed.** Synthesis's disease is per partnership per period; under our decisions the disease is per act with condom efficacy. Either:
  - (a) Synthesis's disease gets an acts-per-partner assumption (newly introduced; p_partner = 1 − (1 − p_act)^acts), or
  - (b) the network tells the disease each exposure's number of acts and condom use, and Synthesis's network says "1 exposure, 0 condoms, per-period probability".

## Risks

1. **Figure 3A's on-ART vs interrupted split isn't computed by this code**: only diagnosed and naive, drawn after the fact from VL-group shares. Ask UCL how the published split was made.
2. **The virtual long-term partner, kept in balance by rules** (thresholds, forced resets, dissolutions), can't be reproduced as edges. Exact equivalence needs a virtual-partner state; swapping needs a new interface.
3. **No condoms or acts.** A per-partnership vs per-act choice is needed before Synthesis ↔ other disease or network swaps mean anything.
4. **Feedback balancing** (`rred_balance`, cumulative `rred_a` rescaling) depends on population size and on the previous step's summaries. Matches will be in distribution only, and the rescaling can drift.
5. **No clients** (decision 5).
6. **Parameters are sampled per run**: 15 × 15 transition matrices, 6 × 6 mixing matrices, `rred_a_p`, `fold_*`. A reference Synthesis′ needs UCL's Malawi parameter sets.
7. **Details to copy for equivalence:**
   - the reuse of the earlier `e` draw at 3784 (to clarify with UCL);
   - the fixed 0.05 per period for long-term partners who aren't suppressed;
   - one age band per step.

   Unverified: Malawi's seeding year, and whether MSM/PWID are on.

**Difficulty:** new partners + transmission M; long-term partner L; the rest S.

## Synthesis′ prototype (13 Dec, branch `synth-net`)

*`models/synthesis/v4/network.py` (`SynthPartners`), `transmission.py` (`SynthT`); tests `tests/test_synth_network.py` over a mock disease (`tests/synth_mock.py`). Read from `hiv_synthesis_MLW21Jan25.sas`; its line numbers.*

**Built**
- New partners: the 15 + 15 transition matrices (3519–3826, read from the SAS text, cross-checked against the demand lines 21869–21968), `rred` with all its terms, sex work (start, initial level, stop, 5 levels, trend reduction), `rred_balance`, and the `rred_a` rescaling kept per person from the step they turned 15 (as in Synthesis, where the multipliers live on each person's row).
- One age band of new partners per person per step (5505–6110).
- The virtual long-term partner: ending and forming, `epi` (monogamous by the person's own VL; otherwise the incidence among people with an ep and new partners), the balancing terms, dissolution, and the partner's cascade.
- Totals at the end of each step, used the next step; absolute thresholds scaled to 100,000 people.
- `SynthT`: per-partner-per-quarter probability by VL band with the jitter after `fold_tr_newp`; acquisition multipliers; new partners first (min(Poisson, newp), tried in turn), then the long-term partner; records of route, source VL band, source status and source uid.
- Two modes. `proportional` is Synthesis. `traced` draws new partners as agents of the opposite sex in the chosen band, in proportion to last step's newp; by default the number of infected partners keeps Synthesis's capped Poisson, and `cap='binomial'` draws all partners from the whole pool.

**The infection-source split in MLW21Jan25** (7755–8100; shares 21620–21680; weights 14885–14990). For a new partner: diagnosed with the share diagnosed in the source's VL band × resistance cell, weighted by np = ep + newp, both sexes and all ages; then never treated with the share never treated among the diagnosed; then on ART with the share on ART among those who started (`t_p_onart`), else off ART. For the long-term partner: diagnosed and on ART from `epdiag_tm1`/`epart_tm1`; diagnosed and off ART → never treated with the band's share; started → on or off ART with `t_p_onart`, even when `epart_tm1` says on ART (to clarify with UCL whether this is by design). Implemented as written, with the resistance cells pooled. The finer split (< 6 months, 1st interruption, …) isn't implemented; its ep branch uses `t_p_onart_lt6m_nvs` for > 6 months too (8070; to clarify with UCL whether the < 6 months share is intended there).

**Checks (tests; each made to fail by a deliberate break)**
- One-step newp transitions equal each person's matrix row, s2..s4 × rred. Category shares by sex and band after 80 steps equal the mean stationary distribution (with `feedback=False`, which holds rred fixed). Age bands of new partners follow the mixing matrix.
- Proportional mode, fixed mock population (80,000 people, 40 steps, 3 seeds): new-partner infections 27,914 against 27,825 expected by Synthesis's formula (z = 0.5); long-term 110,890 against 110,719 (z = 0.5).
- Traced mode, the same people: 27,780 (z = −0.3) and 110,266 (z = −1.4). Source VL bands are the same in distribution. Source status is within 1–2 points per run: the np weighting against newp, see below. With `cap='binomial'`: 29,085 (+4.5%, z = 7.6).
- Breaks caught:
  - newp cap removed;
  - jitter before `fold_tr_newp`;
  - long-term partner also tried after a new-partner infection;
  - rred on s1;
  - an altered spread;
  - transposed mixing;
  - traced partners drawn uniformly, from the same sex, or binomially;
  - status naive/on ART swapped.

**Departures from Synthesis**
- The resistance cells of the source-status shares are pooled. This is the same in distribution when transmitted resistance follows the cell's share.
- The ≥10 men's spread uses a fresh uniform; Synthesis reuses the step's earlier `e` (3624; see Risks 7).
- newp is 0 from 65; Synthesis leaves the last value, which enters some totals.
- MSM and PWID are off, as are the SW programme, condom intervention and COVID branches, and superinfection.
- In traced mode the long-term partner stays virtual, so its source status is drawn as in Synthesis.

**Findings**
- Without deaths or a real age structure the `rred_a` rescaling doesn't settle: mean newp drifts over 30 years (risk 4 above). Whether it settles at Malawi's pyramid needs SynthPop.
- The capped Poisson matters: a pure agent draw (binomial) gives about 4.5% more new-partner infections in a busy population, 2–3% in a quieter one.
- Synthesis weights source status by all partners (np), traced sources by new partners: 1–2 points of difference per run, even with status independent of activity, because sex workers dominate the newp weights.

**Open questions**
1. Interface with H:
   - `vl_band` should include Synthesis's +0.5 log with an STI (14607; the STI is the network's `sti`);
   - H should offer `band_rate(bands, factor)` so the jitter order (after `fold_tr_newp`) stays exact with H's scale;
   - `infect(source=-1)` for virtual or proportional sources.
2. Should traced mode use Synthesis's capped Poisson (default, equal in distribution) or a pure agent draw?
3. Long-term partners in traced mode: keep them virtual (S4a) or pair real agents (S4b)?
4. The rred_a drift: copy as is, or note it as a sensitivity (`feedback=False`)?
