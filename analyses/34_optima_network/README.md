# 34: Optima′ with a network (level 2)

**Question:** Level 1 is Optima′'s agents infected by Optima's average force of infection (analyses 20 and 26). Level 2 (`docs/components.md`, "Optima: from compartments to agents to a network"; decision 3, 13 Dec) moves Optima′'s mixing out of the disease into a network of one-off contacts. Does level 2 reproduce level 1 in distribution?

**Why it should.** Optima already works per act, with a fresh partner for every act. In each 0.2-year step, a person in population *a* has Optima's acts with each partner population *b* (regular, casual, commercial). Each act's partner is infected with *b*'s prevalence, weighted by infectiousness. Drawing each act's partner as an agent of *b* gives the same chance of infection to first order in the per-act probability. The second-order terms are far below agent noise: for example, Optima takes a product over infected states, where level 2 takes one drawn partner per act.

**Design** (`models/optima/v4/acts.py`; switch `components.NETWORK`, off by default, so level 1 is unchanged):
- **Network part, `OptimaActs` (an `ss.Network`)**, built each step:
  - **Acts:** each agent present at the step's start has a number of acts for each of its population's partnership rows. The rows are Optima's `actsreg`, `actscas` and `actscom`; Malawi has no injecting (`actsinj` is empty and `injects` is 0 everywhere). The number is Binomial(whole, dt/0.2) + Bernoulli(frac·dt/0.2), where whole and frac are the whole and fractional parts of Optima's acts per 0.2-year step, as Optima counts them.
  - **Partners:** each act is one edge, to a partner drawn uniformly from the partner population at the step's start.
  - **Edge columns:** the act's type and Optima's condom factor, 1 − condom use × condom efficacy.
  - **One way:** edges are the person's **own** acts, from partner to person. Optima's acts don't balance between populations, so this is not a two-sided partnership network.
  - **Lifetime:** edges last one step.
- **Transmission, `OptimaNetT` (an `OptimaT`)**:
  - **Per act:** the hazard is −log(1 − q). Here q = Optima's per-act probability for the sexes of the pair (`transmfi`, `transmfr`; MSM half insertive, half receptive) × the edge's condom factor × the partner's infectiousness at the step's start. The partner's infectiousness is H's, over Optima's base, × `effdx`, as in level 1.
  - **Multipliers on the person**, as in level 1:
    - Optima's susceptibility (`alleff`: circumcision, PrEP/PEP, STIs);
    - `force`;
    - the heterogeneity factor `inhomo`, from the population's prevalence at the step's start;
    - (1 − background death in the step).
  - **Infection:** a person is infected with probability 1 − exp(−Σ hazards over their acts in the step). The source is the partner of one act, drawn in proportion to its hazard.
- **Kept as in level 1:**
  - Starsim's dt of 0.02. Optima's 0.2-year step enters through its whole and fractional acts per step.
  - Exposure happens after the cascade, among those present at the step's start and not dying or leaving.
  - D, H, S and C are unchanged.

**Labelled assumptions** (components.md):
- *Inherited:* acts by population pair and type, condom use, per-act probabilities, `force`, and `inhomo` as a multiplier.
- *Needed for equivalence:* a new partner for every act, no memory of partners, and everyone in a population following the same rules.
- *Second-order differences from level 1:*
  - The per-step act counts are independent across steps. Spreading Optima's whole acts in a 0.2-year step over its ten 0.02-year steps would make them slightly anticorrelated.
  - The multipliers act on each act's hazard rather than on Optima's per-step probability. (Level 1 already turns Optima's per-step probability into a rate.)
  - Optima's cap on the per-step probability (1 − eps − maximum background death) isn't applied, because it is never reached.

**Checks:**
1. **Tests** (`tests/test_optima_network.py`):
   1. Acts per agent per year by population pair and type, counted from the network's edges, equal Optima's inputs (`actsreg/cas/com` by pair).
   2. On the same people, the expected infections per step over the network (Σ over susceptibles of 1 − exp(−Σ hazards), averaged over draws) equal level 1's Σ rate·dt, within a few per cent.
   3. With the switch off, `components.make_sim()` builds level 1 (no network, `OptimaT`). Its results are equal whether or not a level-2 sim was built first in the same process. Against e317a28's code, the results are bit-identical (checked once, recorded in SUMMARY).
2. **In distribution** (`run.py sweep`, `run.py tables`): level 2 against level 1, both from `components.make_sim()`.
   - Setup: 1990–2021, dt 0.02, unpaired seeds, with analysis 26's Welch-by-year tables over 2000–2020.
   - Outputs: new infections, sexual transmissions, PLHIV, diagnosed, on ART, HIV deaths, the Figure 3A shares, and HIV prevalence by group (FSW, clients, MSM, women and men 15–24 and 25–49).
   - Size: start at 20,000 agents × 16 seeds, and go to more if time allows.

**What would answer it:** level 2 reproduces level 1 if, for each output, about 5% of years are at p < 0.05, no output has a run of one-signed z beyond what year-to-year correlation explains, and the SD ratios are near 1. A systematic difference is a finding to explain (or fix), not to tune.
