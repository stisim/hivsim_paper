# 41: EMOD′ and Optima′ with draws by person

**Question:** EMOD′ and Optima′ drew from NumPy streams by position (`np.random.default_rng(seed + k).random(len(uids))`), so as soon as two arms of a cell differ in who is alive or eligible, every later draw shifts to other people, and common random numbers (CRN) pair nothing (analyses 14 and 40). Make their draws each person's (Starsim's distributions, keyed to agents' slots), keeping the models' arithmetic, and measure what it buys the swaps. Robyn approved this knowing that every EMOD′ and Optima′ run changes.

**Background:** analysis 40 (newborns' slots are their UIDs in Starsim 4.0.1; fixed in starsim#1680, opt-in as `ss.options.crn_newborns`), analysis 14 (VRF), analysis 33 (the release check, and the C+H arms used here), `docs/swap_design.md` (where CRN holds).

## Inventory of random draws (before: commit 25ff822)

Positional means the draws go to agents by their position in an array, so they shift to others when the array changes. Line numbers are at 25ff822.

| File:line | Draw | Positional | Now |
|---|---|---|---|
| **EMOD′** | | | |
| demography.py:76 | starting age (CDF) | yes (start only) | `u_age` by slot |
| demography.py:81, 82 | starting pregnancy, time left | yes | `u_preg0`, `u_left0` |
| demography.py:104 | background death | yes | `u_death` |
| demography.py:118, 119 | conception, birth timing | yes | `u_conceive`, `u_due` |
| risk.py:53 | Risk when first seen | yes | `u_low` |
| risk.py:69 | STI flag at debut | yes | `u_sti` |
| risk.py:72, 73 | ever sex work, delay | yes | `u_ever`, `u_delay` |
| risk.py:83, 84 | dropout (Weibull for women, uniform for men; two streams) | yes | `u_dropout`, one draw each |
| adapters.py:101 | node (`rng.choice`) | yes (start only) | `ss.choice` by slot |
| adapters.py:131 | STI flag from StructuredSexual (EmodPeople) | yes | `u_sti` |
| adapters.py:187, 191, 193, 194–195 | start history (STI, ever sex work, uptake, dropout ×2) | yes | `h_sti`, `h_ever`, `h_uptake`, `h_dropout` |
| adapters.py:235, 259 | reseed Numba's global stream (`own_stream`) | – | removed (no global stream) |
| adapters.py:272 | `seed_per_capita` | yes | EmodS's `u_seed` |
| network.py:46 (`nb_seed`), 99, 101 | queue entry: waiting times and type (Numba global stream) | yes | each person's `streams()` for the step |
| network.py:154, 165, 171 | matching: bin, Risk level, woman (`int(u*count)` in the class) | yes | each man's entry: three draws (`AgentDraws`); woman: next key after his uniform (below) |
| network.py:266, 277, 283 | debut, flags (×4), maxima (×4) | yes | `u_debut`, `u_flag`, `u_max`, called every time |
| network.py:415 | duration | yes | the man's (`u_dur`) |
| network.py:434 | acts (`rng.poisson`) | yes | the man's uniform per relationship, Poisson inverse CDF |
| hiv.py:126, 142, 156, 180, 234, 314 | H: prognosis, symptoms, WHO stages ×3, fast-forward, CD4-band seeding, ART death times | yes (and shared between call sites) | one `AgentDraws` per draw (several calls a step from several routes) |
| hiv.py:487 | MTCT | yes | `u_birth` (mother) |
| hiv.py:522, 524, 527 | per act: condom, transmission, order | yes | the exposed person's streams (`AgentDraws`) |
| hiv.py:591, 597 | traditional circumcision, seeding | yes | `u_circ`, `u_seed` |
| hiv.py:62–63 (`stream()`, `shared_stream`) | one stream per module, or shared | – | removed |
| emod_cascade.py:125, 217, 238, 241, 271 | coverage, random choice, diagnostics ×2, delays | yes | one `AgentDraws` each |
| emod_cascade.py:440 | NChooser (`permutation[:n]`) | yes | n smallest of each candidate's draw (as `ss.choose_n`) |
| compile_campaign.py:369, 371 | delays (`ss.uniform`, `ss.expon`) | no (Starsim) | unchanged |
| cascade_host.py, on_optima.py, inputs.py, harness.py, extract_cascade.py | – | – | – |
| hivsim/components.py:156 | HIVsim's seeding rule on EMOD′'s V (`hiv.rng`) | yes | EmodS's `u_seed` |
| **From main after 25ff822 (analysis 38, merged in)** | | | |
| adapters.py `EmodRiskOnSti` | STI flag at debut (`rng`) | yes | `u_sti` (shared `read_risk()`) |
| hivsim/bridges.py `HIVOn` | HIVsim's V on another D or RN: seeding (`hiv.rng`) | yes | `u_seed` |
| hivsim/care_on_host.py `HostCare` | care seeking (normal), adherence, willingness, testing, ANC attendance and month, initiation, time on ART (lognormal, two call sites) | yes | `ss.normal`, `uniforms()` ×6, `ss.lognormal` ×2 |
| **Optima′** | | | |
| modules.py:175 | starting populations (exact split, random order) | yes (start only) | `u_split` |
| modules.py:186, 622; host.py:174, 226 | `fixed_fraction(uids)`: age within band, CD4 within band | by UID (newborns shift) | by slot |
| modules.py:236 | background death and departure | yes | `u_go` |
| modules.py:249 | births: Poisson counts by population and kind, no mothers | yes (no agents) | given mothers (below) |
| modules.py:265, 269 | arrivals: Poisson counts, donors `rng.integers` | yes | Poisson copies per resident (below) |
| modules.py:280 | ageing and risk transfers (skipped when empty) | yes | `u_move`, once per transfer |
| modules.py:313 | conception (pregnancy record) | yes | `u_conceive` |
| modules.py:486 | infection (OptimaT) | yes | `u_hit` |
| modules.py:507, 508 | source group, source agent | yes | the recipient's `u_cell`, `u_pick` (agent by position: left) |
| modules.py:677 | H's competing draw (twice a step) | yes | `u_draw[0]`, `u_draw[1]` |
| modules.py:751 | S: 1990 states (random order per population) | yes (start only) | `u_split` |
| host.py:150, 151 | OptimaTracker's sources (declared Optima′) | yes | the recipient's `u_cell`, `u_pick` |
| acts.py:114 | acts per row (binomial + Bernoulli) | yes | each person's stream for the step, two per row always |
| acts.py:119 | partner (`rng.integers`) | yes | the actor's stream; partner by position in the population (left) |
| acts.py:201, 207 | infection, which act | yes | the recipient's `u_hit`, `u_cell` |
| agents.py | declared engine | no (Starsim, by transition) | unchanged |
| **Cascades (the C of EMOD′ and Optima′)** | | | |
| common/cascade/cascade.py:119 | flows (VMMC, PrEP): `permutation[:n]` | yes | n smallest of each eligible's draw |
| cascade.py:177, 197 | ANC (×3), ART arm | yes | `AgentDraws` (products are called several times a step) |
| pathways.py:152, 170, 216, 231 | PMTCT, rate rows (×2), level rules up/down | yes | `u_pmtct`, `u_go`, `u_dst`, one per level rule |
| rates.py:65–71 | Eligibility table: Monte Carlo with a fixed seed | no (not per agent) | unchanged |

Counts: 51 positional call sites in EMOD′ (including HIVsim's seeding rule for its V; plus the Numba reseeds), 23 in Optima′ (4 of them `fixed_fraction` by UID), 7 in the two cascades; 2 already Starsim's (compile_campaign) and 1 fixed-seed table (rates.py). All 81 converted; with main merged in (analysis 38), 9 more call sites (1 in adapters.py, 1 in bridges.py, 7 in care_on_host.py), also converted. Not in scope and still positional: Synthesis′ (models/synthesis/v4) and the test mock (tests/synth_mock.py).

## How (common/crn.py)

- `uniforms()`: an `ss.random()` declared on the module, called with UIDs, float64. Starsim keys a call by (distribution path, step, number of calls of it so far in the step) and each agent by slot, so each call site has its own distribution, called a fixed number of times per step (empty calls count; guards like `if len(uids):` around draws were removed where a site can be called more than once a step).
- `AgentDraws`: where the number of calls in a step varies (H's draws at infection, from seeding, births and sexual transmission, and at ART start/dropout from the cascade; the interpreted campaign's chains of events; cascade products; per-act and per-entry draws), each agent has its own stream for the step (from one `key()` per step and their slot), and each call takes that agent's next uniform. An agent's draws then depend only on the step and on how many draws that agent had from that distribution earlier in the step.
- Float64 throughout: Starsim's CRN uniforms are float32 by default (2^24 values), too coarse for EMOD's background mortality as EMOD reads it (about 1e-6 a step). `ss.random(dtype=np.float64)` still hashes float32 under CRN (a Starsim bug, reported below); the hash dtype is set as Starsim's own `ss.RandomNet` does.
- The arithmetic is unchanged: the same transforms of the same uniforms (inverse CDFs, `u < p`, competing risks), one uniform per person where two NumPy streams were split by sex (sex-work dropout).

**EMOD′'s pair formation.** Starsim has no CRN-safe matching for this algorithm, so: each man's queue entry draws its own three uniforms (bin, Risk level, woman), always, whatever the queue holds; each woman's entry draws a key; a man takes the unmatched woman of the class whose key comes next after his uniform (going round). By symmetry this picks a woman of the class at random, as EMOD's `int(u*count)` does, but when someone joins or leaves the class, only the men whose next key was theirs move. Remaining leak: competition (the same woman wanted by two men, men's queue order) and the class counts that weight the Risk level.

**Optima′'s births** are Optima's births per woman by population (`rates[mother pop, child pop]`; only the 9 female populations have any). So each woman has Poisson(r·dt) births at her population's rate, each into a population by Optima's split, and each infected with the chance Optima gives a birth to a mother in her place in care (`OptimaDR.mtct()`: effmtct undiagnosed; Optima's PMTCT mix for the diagnosed, and its double count on ART; with the pregnancy record, the cascade's share). Poisson thinning makes the sums over women exactly Optima's independent Poisson births by population and kind (tested: `test_births_per_mother`). Newborns have their mother as parent, so with `crn_newborns` their slots come from hers.

**Optima′'s arrivals** (population forcing): Poisson(λ/m) copies of each of the m residents of the population and class, the same as Poisson(λ) arrivals copying residents drawn at random. Arrivals are made with the births, each with the resident it copies as parent (cleared after), so with `crn_newborns` their slots come from that resident's too. By 1993 they are 80% of the agents Optima′ makes at 5,000 agents.

## Validity and gain (run.py)

- `runs before`: main (25ff822) on Starsim 4.0.1; `runs after_nofix`: this branch on 4.0.1; `runs after`: this branch with `PYTHONPATH=~/src/starsim-newborn-crn` (`crn_newborns` on via common/crn.py). Each: analysis 33's own and C+H arms, both directions (into EMOD′: Optima's C and H; into Optima′: EMOD's), the same 48 cells (EMOD′ sets 0/25/50 × 16 seeds), to 2025, 20 processes, `raw_results/a41/<tag>` (not committed).
- `check`: analysis 33's release check on the own arms, `after_nofix` against `before`, paired by cell (draws are now independent, so it is unpaired in effect): flag an output if |z| > 2 and the difference is over 1%.
- `vrf`: VRF = (var(own) + var(CH)) / var(CH − own), 95% bootstrap over cells, for counts (new infections, PLHIV, on ART), HIV deaths and the four Figure 3A shares, in 2010, 2020 and 2024, per tag; and the ratio of paired variances before/after.
- Tests: `tests/test_crn.py` (two copies of a sim, a woman over 60 with no partners removed from one: after 4 steps, the share of everyone else whose states differ), `test_optima_modules.py::test_births_per_mother`.
