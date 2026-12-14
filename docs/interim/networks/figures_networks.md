# What swapping the network means: figures for 15 December

*13 Dec. Made by `make_network_figures.py` in this folder (`run` simulates and records the networks into `raw_results/networks/`, which is gitignored; `figures` draws them). PNG and SVG for each figure, plus a GIF.*

## What the network part supplies, and what a swap keeps

In the rebuilds the network part (slot RN: risk groups and the sexual network) decides:
- **who has partnerships with whom**: who is sexually active, who is a sex worker or a client, and how partners are chosen by age and risk;
- **when, and for how long**: when partnerships start and end, and how many a person can have at once (concurrency);
- **what happens inside them**: the number of sex acts in each step and the share of acts with a condom.

The disease part then decides what an act between an infected and an uninfected person does.

**Swapping the network** replaces only this part. Here the swap is HIVsim's network for EMOD′'s. Everything else stays the same, with common random numbers:
- the people (HIVsim's demography: the same births, deaths and ages);
- the disease and its per-act transmission (EMOD′'s, in both arms);
- the cascade (EMOD′'s, in both arms).

The two arms are the hybrids D=hivsim, RN=hivsim, V=emod, C=emod and D=hivsim, RN=emod, V=emod, C=emod: the RN step of analysis 16's HIVsim → EMOD′ path. Neither is HIVsim with all its own parts. HIVsim's own disease can't yet run on EMOD′'s network, because `sti.HIV`'s seeding reads `StructuredSexual`'s risk groups. The network figures don't depend on that choice.

**Optima′ level 2** (`models/optima/v4/acts.py`) is the third kind of network. It has no partnerships at all. Each person has Optima's acts per year with each partner population, and each act is with a partner drawn afresh. It runs on Optima′'s own agents, so in the figures it shows other people of the same ages.

**Setup.** One seed; 10,000 agents from 1985 for the two hybrids, 20,000 from 1990 for Optima′. Edges were recorded every step from 2003 to 2015. Partnership types are grouped into four kinds:

| Kind | HIVsim | EMOD′ | Optima′ |
|---|---|---|---|
| Long | stable | marital | regular |
| Medium | casual | informal | casual |
| Short | one-time | transitory | none |
| Commercial | sex work | commercial | commercial |

## Figure 1: the same people under two networks (`networks1_snapshot_2010`)

**Title:** "Same people: HIVsim's partnerships mostly last; EMOD′'s turn over".

**What it shows:**
- 80 adults aged 15–49 drawn at random, plus their partners in either arm: 268 people in all.
- Each person is placed by age, with men above and women below. The layout is the same in A and B.
- Each line is a partnership at any time in 2010, coloured by kind.
- Hollow dots are people with no partner in 2010. Diamonds and squares are female sex workers and clients, in that arm. Who sells or buys sex is part of the network, so it differs between the arms.
- Panel C: 12 of Optima′'s agents and every act they had in 2010: 791 partners for the 12.

**What it says:**
- **Who has a partner.** Under HIVsim's network, 66% of the 80 have a partner in 2010; under EMOD′'s, 41%.
- **What kind of partnership.** HIVsim's lines are mostly long (stable) partnerships. EMOD′'s are a mix of informal partnerships and visits to sex workers.
- **Sex workers.** EMOD′'s sex workers are younger (15–25) and busier.
- **Optima′.** It looks like neither: the same few people are linked to hundreds of others.

## Figure 2: ten years of partnerships (`networks2_swimlanes`)

**Title:** "Over ten years: one partner for life in HIVsim, a succession in EMOD′".

**What it shows:**
- The same 30 people (aged 18–35 in 2005, all alive to 2015), one row each, 2005–2015.
- Each bar is a partnership. Bars stacked within a row are concurrent.
- One-month partnerships are ticks under the row: HIVsim's one-time and sex-work partnerships, and EMOD′'s commercial ones.
- Panel C: 10 of Optima′'s agents; each tick is one act with a fresh partner.

**What it says:**
- **Durations, which a snapshot can't show.** Under HIVsim most people have one stable partnership that lasts the whole decade. HIVsim draws stable partnerships in its lowest risk group as 100 years long, so they end only at a death. The others run strings of casual partnerships.
- **Under EMOD′:** the same people have gaps, a succession of informal and transitory partnerships, and visible concurrency among men who are clients.
- **Under Optima′:** every row is a continuous rain of one-off acts.

## Figure 3: summary statistics, same people (`networks3_summary`)

**Title:** "EMOD′: fewer partnered, marriages end, casual ties last longer". Adults aged 15–49 in 2010, the same people in both arms.

| | HIVsim's network | EMOD′'s network | Optima′ level 2 |
|---|---|---|---|
| In a partnership on 1 July 2010, women / men | 76% / 67% | 38% / 40% | n/a |
| 2+ partners at once, women / men | 1.5% / 12% | 10% / 11% | n/a |
| No partner in 2010 | 23% | 53% | 0% (median 53 partners) |
| Length of long partnerships (median) | until death (drawn as 100 years) | 18 years | one act |
| Length of medium partnerships (median) | 4 months | 1.5 years | one act |
| Length of short partnerships (median) | 1 month | 9 months | n/a |
| Acts per adult in 2010 | 78 | 65 | 70 |
| Share of acts in long / medium / short / commercial partnerships | 74 / 17 / 2 / 7% | 50 / 37 / 9 / 4% | 71 / 4 / 0 / 25% |
| Condom use in long / medium / short / commercial partnerships (share of acts) | 16 / 56 / 56 / 66% | 16 / 51 / 72 / 85% | 23 / 55 / – / 62% |

Durations are as drawn when the partnership forms, for partnerships formed 2005–2010. The condom-use row is not drawn in the figure. The acts per adult are close across the three models (65–78). Where the acts happen differs:
- HIVsim puts three quarters of them in stable partnerships, mostly with one partner.
- EMOD′ puts over a third in informal partnerships, which turn over.
- Optima′ puts a quarter in commercial sex, and every act is with someone new.

## Figure 4: age mixing of sex acts (`networks4_age_mixing`)

**Title:** "HIVsim pairs women with older men far more often than EMOD′".

**What it shows:** the share of all acts in 2010 by the man's and the woman's age group.

**What it says:**
- In HIVsim, 81% of acts have the man in an older age group, along a band about one age group (5 years) above the diagonal.
- In EMOD′ the share is 58%: more acts between peers, and many among people aged 50–64.
- Optima′'s matrix is broad: each act's partner is drawn from a whole population, by Optima's acts between populations. Its share happens to equal EMOD′'s, 58%.

This is the matrix the network swap can go through without choosing durations for Optima (`docs/components.md`, "Swapping the network without choosing durations for Optima"): Optima's mixing of acts, then the other model's measured mixing of acts, then the other model's network.

## Animation (`networks_animation.gif`, 3.7 MB)

Figure 1's panels A and B month by month, 2008–2012: the partnerships present at each month among the same 268 people. HIVsim's lines barely move. EMOD′'s flicker as informal and commercial partnerships start and end.

## Things to know

- **"Same people" holds exactly only for the 1985 population.** A newborn's UID shifts as soon as the arms' births differ: HIV deaths differ, so mothers differ. Newborns get no slot of their own here (their slots are their UIDs), so their draws are not paired either: among people born since 1985, a quarter of "the same birth" (same mother, same month) have a different sex in the other arm.
  - In these figures, people born since 1985 are matched by mother, birth month and sex.
  - For the swap method this means that **common random numbers pair the 1985 population, but not those born after the arms first differ.**
- **Optima′'s panels show other people.** Its agents come from Optima's demography and populations; level 2 runs on no other model's people yet.
- **One seed, and approximate acts.** Small samples drawn at random, so the exact people shown are an illustration; the summary statistics are over all 7,709 matched adults aged 15–49 (Optima′: 1,598 of its recorded agents). Acts per adult for HIVsim and EMOD′ count every act (all ages) for both partners and divide by the adults aged 15–49.
- **Provisional parameters.** HIVsim's network parameters are its provisional reference set (`models/hivsim/reference/pars.json`), not refitted on this STIsim; EMOD′ is parameter set 0.
