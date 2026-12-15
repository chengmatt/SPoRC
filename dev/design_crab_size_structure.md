# Size-structured crab models, with GMACS as the reference

Design note. A dev prototype is in `dev/crab_gmacs/`; nothing is in the package yet.

## What this is for

Crab is the one of Grant's FIMS test cases SPoRC cannot run: 1 sex, 2 sexes, 2 areas with
movement, a monthly model and 2 stocks all work today, crab does not. Alaska crab stocks are
assessed with GMACS, so GMACS is the reference. This note sets out what a crab model needs,
what SPoRC already has, where the missing pieces would go, and a staged plan where every stage
is bridged to a GMACS run before the next one starts.

The aim, in Matt's words (2026-12-15): "Basically goal is a me to do gmacs assessments in sporc so
cover almost all options". So the target is GMACS's option menu, not one stock: each option is
checked against a GMACS run that uses it, and options no run here uses are checked by simulation.

Later the same day: "naw i think i just wanna set it up so we can readily port gmacs over if we want
to". So nothing goes into `R/` for now. The work keeps a port ready: the inputs read, a reference
objective that reproduces GMACS, a bridge for each GMACS run, and the plan below.

## Porting kit

What a port into SPoRC would start from, all in `dev/crab_gmacs/` (run from the SPoRC root; the
scripts use `here::here`):

1. **Inputs.** `gmacs3_read_inputs.R` reads a GMACS 2.20.44 or 3.00.02 model in GMACS's own order,
   checked against GMACS's echo of what it read. `gmacs_convert_to_3.R` writes 3.00.02 inputs from a
   2.20.44 model. The 2025 models (2.20.17 to 2.20.30) need more conversion steps first.
2. **A reference objective.** `gmacs3_objective.R` computes GMACS 3.00.02's objective in RTMB from
   those inputs, with the season step in `crab_dynamics.R`, the process forms in `crab_processes.R`
   and the comp likelihoods in `crab_observations.R`. It has the options SMBKC uses; any other
   option stops with the list of what is missing (`check_gmacs3_options`).
3. **Bridges.** One script per GMACS run, comparing every likelihood component and biomass with
   GMACS at its estimates, then refitting: `smbkc_bridge.R` (3.00.02, total within 3e-10) and the
   snow crab scripts (the 2024 copy, 2.01.M.07, within 3e-8; their catch, discard and survey
   predictions go through SPoRC's own observation functions).
4. **The plan.** "Scope" gives the sites in `R/` for each stage, and "Every GMACS option" says where
   each option goes.

A port would go one stage at a time: SPoRC's code for the stage, fed the same inputs, gives the
reference objective's numbers for every stock it covers, and the 19 reference models stay unchanged.

| File | What it is |
|---|---|
| `gmacs3_read_inputs.R`, `gmacs_convert_to_3.R` | reader (2.20.44, 3.00.02) and converter to 3.00.02 |
| `gmacs3_objective.R` | data, objective, map and bounds for GMACS 3.00.02 |
| `smbkc_bridge.R` | SMBKC 26.1b against GMACS 3.00.02 |
| `gmacs3_runs/` | SMBKC 26.1b and BBRKC 26.0 converted, with GMACS 3.00.02's output at the 2.20.44 estimates |
| `crab_dynamics.R`, `crab_processes.R`, `crab_observations.R` | season step, process forms, comp likelihoods |
| `gmacs_read_inputs.R`, `snow_crab_*.R` | reader and snow crab bridge for the 2024 workshop copy (M.07) |

To run GMACS 3.00.02 on another model: build it from the clone in
`~/Desktop/References/GMACS-project/GMACS_tpl-cpp_code` (`git archive origin/devel_202610-3-00-01`
into an empty folder, `cat gmacsbase.TPL personal.TPL > gmacs.tpl`, then
`CXXFLAGS="-DUSE_ADMB_CONTRIBS" ~/admb/build/admb/bin/admb -f gmacs.tpl src/*.cpp`), and evaluate at a
par file with `gmacs -maxFnCalls 1 -phase <last phase> -nox`; without `-phase` some priors and
likelihood terms are left out.

Not ready yet: the reference objective has only SMBKC's options. The next runs to add are BBRKC 26.0
(two sexes) and the 2025 models (snow crab, Tanner crab, NSRKC, EAG golden king crab). The
`dev/crab_gmacs` folder is in `.gitignore`, so the kit is on this computer only; this note is tracked.

## The reference

GMACS from the February 2024 size-structured modeling workshop:

    ~/Desktop/References/Size structured modeling workshop Feb 2024/GMACS /GMACS 2024-01-11/

The folder name `GMACS ` ends in a space. `gmacs.tpl` is the source (10,826 lines, version
2.01.M.07, compiled 2024-01-11), and the `gmacs` binaries there are arm64 Mac builds, so they run
on this machine. The snow crab run below was made with 2.01.M.08 (compiled 2024-01-29), one
version past the source, so a bridge should rerun it with the binary in `build/Snow_crab/` rather
than read equations off `gmacs.tpl` alone.

`build/Snow_crab/` has a fitted snow crab run: `snow.dat`, `snow.ctl`, `snow.prj`, `gmacs.par`,
`gmacs.std`, `gmacs.rep`, and `Gmacsall.out`, which prints numbers at size, molt probability, the
growth and size transition matrices, F by season and fleet, and SSB. That is everything a bridge
needs. The snow crab setup:

| Setting | Snow crab |
|---|---|
| Years | 1982 to 2022 |
| Seasons | 3; survey in season 1, fishery in season 2; recruitment, molting and SSB in season 3 |
| M by season | 0.62, 0.01, 0.37 of the annual rate |
| Sexes | 2 |
| Maturity states | 2, with a terminal molt to maturity |
| Shell conditions | 1 |
| Size classes | 22, 25 to 135 mm by 5 |
| Fleets | pot fishery, trawl bycatch, NMFS trawl survey 1982 and 1989 periods |
| Growth | option 4 (post-molt size gamma distributed), linear mean increment |
| Recruits | first 3 size classes, gamma shaped |
| Initial numbers | free parameters (option 2) |
| Stock-recruit | none: with the terminal molt on, recruitment is a mean plus deviations |

`~/Downloads/rtmbGMACS_DesignConsiderations.docx` is an outline for an RTMB port of GMACS. Its
dimensions are year, season, region, sex, maturity, post-recruitment age, post-molt age and size,
which is the same list as below with an age axis kept alongside size.

## How GMACS runs a season

GMACS keeps numbers as `d4_N(group, year, season, size)`. A group is one combination of sex,
maturity and shell condition, read from the lookups `isex(group)`, `imature(group)` and
`ishell(group)`. That is a category table, the thing FIMS rule 2 proposes.

Each season, for each group (`update_population_numbers_at_length`, `gmacs.tpl` line 5200):

1. Survival: numbers at the start of the season times $S_l = \exp(-(m_j M_{h,m} + F_{h,j,l}))$,
   where $m_j$ is the share of annual M in season $j$, $M$ is by sex $h$ and maturity $m$, and
   $F_{h,j,l} = \sum_k f_{k,h,j}\, s_{k,h,l} \left(r_{k,h,l} + (1 - r_{k,h,l})\, d_k\right)$ sums over fleets
   with capture selectivity $s$, retention $r$ and discard mortality $d$.
2. In the growth season, molting and growth (below).
3. In the recruitment season, recruits are added: $R_h$ times a gamma distribution over the
   first few size classes (`rec_sdd`).
4. The result is the next season's starting numbers, or next year's season 1.

SSB is mature male biomass at the start of `season_ssb`. An index is
$\sum_l N_l\, s_l\, e^{-Z_l t}$ with $t$ the timing column, the same form as SPoRC's survey at
`t_srv`. Initial numbers are either free parameters or a brute-force equilibrium: the year step
run `NyrEquil` years at constant recruitment (`calc_brute_equilibrium`, line 6967).

### Molting, worked

Three size classes, one sex, numbers after survival $x = (100, 50, 20)$, molt probability
$p = (1, 0.5, 0.2)$, and growth matrix $G$ with rows the size before the molt and columns the size
after:

|  | to 1 | to 2 | to 3 |
|---|---|---|---|
| from 1 | 0.2 | 0.6 | 0.2 |
| from 2 | 0 | 0.3 | 0.7 |
| from 3 | 0 | 0 | 1 |

Molters are $x \odot p = (100, 25, 4)$, and after growth they sit at
$(100 \cdot 0.2,\ 100 \cdot 0.6 + 25 \cdot 0.3,\ 100 \cdot 0.2 + 25 \cdot 0.7 + 4) = (20, 67.5, 41.5)$.
Non-molters stay where they are, $(0, 25, 16)$. The new numbers are $(20, 92.5, 57.5)$, which
still sum to 170. Some fish in class 1 jump two classes and some stay; in SPoRC's ageing step all
of them would move up exactly one.

The general form is $x' = (x \odot p)\, G + x \odot (1 - p)$. With shell condition, the
non-molters become old shell and the molters become new shell. With maturity (snow crab), every
immature crab molts each year, and a share $q_l$ of the post-molt numbers become mature:
$x G \odot (1 - q)$ stays immature and $x G \odot q$ moves to the mature group. Mature crab do not
molt again.

## What the snow crab run uses

Read from `snow.dat` and `snow.ctl`. The first bridge needs these options and no others.

| Piece | Snow crab |
|---|---|
| Catch | 4 series, all season 2, biomass: male retained (pot), male discard (pot), female discard (pot), trawl bycatch (both sexes, discard) |
| Indices | 4 series, season 1, timing 0, biomass, q fixed at 1: mature females and mature males, each for the 1982 and 1989 survey periods |
| Size comps | 13 series: pot retained males, pot total males, pot discard females, trawl females, trawl males, and survey immature and mature by sex for both periods; likelihood type 2 (`robust_multi` in GMACS, a normal approximation to the multinomial) with fixed weights, none joint |
| Growth data | 110 molt increments (premolt size, sex, increment, CV) |
| Selectivity | pot: logistic by sex; trawl: logistic, one for both sexes; surveys: one parameter per size class, by sex |
| Retention | pot males: logistic; everything else retains nothing |
| F | mean F by fleet with yearly deviations, and a female offset |
| M | by sex and maturity, with its own value in 2018 and in 2019 and the default after (type 6) |
| Terminal molt | probability by size, sex and year, given as data |
| Growth | post-molt size gamma (option 4), mean increment linear in premolt size, estimated with priors |
| Recruits | mean plus yearly deviations, sex ratio by year (`logit_rec_prop`), gamma size distribution fixed |
| Initial numbers | free parameters (option 2) |

## What SPoRC has today

| GMACS piece | SPoRC today | Gap |
|---|---|---|
| Size bins as the state | `NAA[pop, region, year, season, age, sex]`; length enters only through `SizeAgeTrans` | Use the age axis as size bins and pass an identity `SizeAgeTrans` (already accepted by `Setup_Mod_Biologicals`) |
| Molting and growth | Ageing: every fish moves up one age at the end of the last season | New: a molt probability and growth matrix in place of the shift |
| Recruit sizes | Recruits enter at age 1 only | New: recruits spread over the first few bins |
| Maturity, terminal molt | `MatAA` ogive; no maturity state | New: see the next section |
| Shell condition | None | New: same |
| M by size and season | `natmort` by age (here size), sex and season | None. Set `seasdur` to GMACS's M shares: SPoRC uses `natmort * seasdur` and does not scale F by `seasdur`, so `Z = m_j M + F` matches |
| M by maturity | None | Comes with the maturity state |
| F, selectivity, retention, discard mortality | Length-based selectivity and retention (`fish_selex_type`, `ret_selex_type = "length"`), `dmr` | Same form as GMACS. GMACS's female F is an offset on male F; check whether sex-specific selectivity can take that offset |
| Catch by sex (male retained, male discards, female discards) | Catch and discards are by fleet, region, year and season, not sex | Workaround: one fleet per sex. Or fit catch at age (here size) by sex, which `CatchAA` already is |
| Index by sex and maturity | Index summed over ages and sexes; `SrvIdxAA` by age and sex | Sex via `SrvIdxAA` or fleets by sex; maturity comes with the maturity state |
| Size comps by sex, shell, maturity, retained or discard | Length comps and discard comps, split or joint by sex | Shell and maturity come with those states |
| Growth increment data (tagging) | None | New observation: premolt size, increment, CV |
| SSB | Sex 1 biomass times `MatAA` at `t_spawn` of `spawn_seas` | Put males as sex 1, `spawn_seas = season_ssb`, `t_spawn = 0`. Matches for one maturity state |
| Initial numbers | Geometric series (`Get_Init_NAA`), or free deviations (`InitDevs_type = "free"`) | Equilibrium with a growth matrix is a linear solve, or GMACS's brute-force iteration |
| SPR reference points, OFL tiers | `Get_SBPR_Table` and the refpts solvers step one age at a time | Per-recruit with a growth matrix; an OFL tier rule could be an `hcr_function` |

## Where maturity and shell condition go

This is the decision the rest depends on. Three ways:

1. **A new axis on every array.** `NAA` and everything beside it gains a seventh dim. Every
   array, loop, setup stage and the operating model changes. Too wide.
2. **Turn the sex axis into a group axis**, as GMACS does. A table lists each group's sex,
   maturity and shell condition. Everything already has a sex dim, so sex-specific M,
   selectivity, weight and growth come for free. What is new: a group-to-group transition at the
   molt, tied to growth; recruits entering only the immature new-shell groups; observations that
   sum the groups matching a sex, maturity and shell filter (GMACS's 0 = combined, 1, 2 codes); and
   SSB from the mature male groups. What has to change: the cap of 2 sexes
   (`setup_dimensions.R:105`), the 27 lines that test `n_sexes` against 1 or 2 (11 of them in
   `setup_recruitment.R`), and the sex ratio, which is one logit for two sexes.
3. **Use regions as maturity states**, with `Movement` as maturation. Rejected: growth runs the
   same in every region, so mature crab would keep growing; F and catch are by region; and it
   takes the region axis away from space.

Option 2 is the recommendation. It is also the FIMS rule 2 design, done on an axis SPoRC
already has.

## Prototype: the GMACS season step with regions

`dev/crab_gmacs/crab_dynamics.R` is the GMACS season step written in R with a region axis:
movement (before or after survival), survival, the molt in the growth season (terminal molt to
maturity when there are two maturity states) and recruits by size in the recruitment season.
`dev/crab_gmacs/snow_crab_bridge.R` reads GMACS's own M, F at size, terminal molt probability,
growth transition and recruits from the snow crab `Gmacsall.out`, runs the step, and compares.

| Check | Max difference |
|---|---|
| Z built from M and F vs GMACS's Z (read check) | 9e-9 |
| Numbers at size, 4 groups, season 2, 1982 to 2022, relative to the largest | 8e-9 |
| Total numbers by group and year, relative | 2e-8 |
| SSB (mature male biomass), relative | 4e-6, from the printed mean weights |
| 2 regions, no movement, region 2 at half F: each region vs a one-region run | 0 and 7e-17 |
| 2 regions, movement by season, size and group, same F: region sum vs one region | 1e-16, both timings |

The differences are print precision: Gmacsall.out prints 8 decimals. Season 1 of 1982 is backed
out of season 2 (no molt or recruits in season 1), so 1982 matches by construction and the check
is the 40 years after it. Negative controls: no terminal molt gives 0.36, no growth 0.64, and
recruits 1% high 0.01, against 8e-9.

What this covers is the population step given GMACS's process values. It does not cover how
GMACS builds those values from parameters (F from selectivity, retention and discard mortality;
the growth transition from the gamma post-molt form; the terminal molt probability; recruit
sizes, recomputed here from ra = 32.5 and rbeta = 1), the observations, the likelihoods, initial
numbers, or reference points. With the same F in every region the two movement timings give the
same answer, so the region checks show numbers are kept, not which timing is right.

SPoRC's ageing is this step with molt probability 1, a shift as the growth transition (each age
to the next, the last age to itself, which is the plus group) and every recruit in the first bin.
So doing it like GMACS does not need a second model in SPoRC: the shared step becomes the GMACS
step, and the age models are the shift case.

### Observations with split fleets

`dev/crab_gmacs/snow_crab_obs_bridge.R` puts the snow crab numbers through SPoRC's own
`get_fishery_observation_model` and `get_survey_observation_model`, unchanged, with groups on the
sex axis and size classes on the age axis. The fleets are split as in stage 3: pot males, pot
females and trawl, and three survey fleets (all groups, mature females, mature males) with
selectivity blocked at 1989. The inputs are GMACS's printed F by fleet and sex, capture
selectivity and retention. `dev/crab_gmacs/crab_observations.R` has the pieces option B adds: the
group mask, total catch at size, comps by sex over groups, and `robust_multi`.

| Check | Max difference |
|---|---|
| Z from the split fleets vs GMACS's Z | 3e-8 |
| Predicted catch, 4 series, vs 4 printed decimals | 8e-5 |
| Predicted index, 4 series, relative | 8e-6, from the printed mean weights |
| Survey comps, 8 series, proportions vs 6 printed digits (one 1982 row aside, below) | 5e-7 |
| Catch comps, 5 series, proportions | 1e-4; 8e-7 with GMACS's Z (below) |
| Catch likelihood by series | 6e-5 |
| Index likelihood by series | 2e-4 |
| Survey comp likelihood by series (series 6 aside) | 8e-7 |
| Catch comp likelihood by series | 3e-3; 2e-4 with GMACS's Z |

Two gaps are GMACS's, not the split fleets':

- GMACS's catch comps use the mature group's Z for immature crab (`calc_predicted_composition`
  reads `Z(h,1,i,j)`), while its catch predictions use each group's own Z. M differs by maturity
  in snow crab (`m_maturity = 1`), so SPoRC's comps, which use each group's own Z, differ by up to
  1e-4 in a proportion and 3e-3 in a series likelihood. Rerunning the catch with the mature Z
  closes it. That rerun is a check, not an option to add.
- In 1982 GMACS has about 1e-6 immature females (N(females) and N(females_mature) agree to six
  decimals), yet fits the 1982 survey comp of immature females. Recovered as a difference of two
  printed numbers they are good to about 1%, so that row differs by 1e-3, and so does series 6's
  likelihood. The other six rows of series 6 match to 5e-7.

Nothing in SPoRC's two observation functions had to change. Beyond the four pieces in
`crab_observations.R`, the bridge found two more needs: a survey at the start of year
n_yrs + 1 (GMACS fits the 2023 survey; the bridge calls the survey function with one more year),
and a discard mortality of exactly 1 (stage 3, items 5 and 6).

### The whole objective from parameters

`dev/crab_gmacs/snow_crab_objective.R` computes the snow crab objective from GMACS's parameters:
`crab_processes.R` builds the process values (logistic curves scaled to 1 at the largest size,
the linear increment and gamma post-molt size, recruit sizes, recruits by sex, M by sex,
maturity and year block), then the season step, SPoRC's two observation functions with split
fleets, the growth increment likelihood, GMACS's penalties and its priors. The terminal molt
probability and weight at size are data from the control file. `snow_crab_param_bridge.R`
evaluates it at the 407 estimates in `gmacs.par`.

| Check | Max difference |
|---|---|
| M, 4 selectivities, retention, F at size, growth transition | 3e-8 (8 printed decimals) |
| Recruits, relative; numbers at size; SSB, relative | 5e-11; 7e-10; 6e-10 |
| Catch; index; comp likelihood (GMACS's comp Z) | 5e-7; 5e-9; 5e-7 |
| Recruitment; growth increments; penalties; priors | 7e-10; 4e-9; 1e-9; 1e-9 |
| Total, -19894.6718138 | 3e-8 |

With each group's own Z in the catch comps the total moves by 0.0068.

The objective tapes in RTMB unchanged (taped and plain R totals agree exactly). It has 405 free
parameters: GMACS's 407, less log mean recruitment (below) and one dimension of the male share
deviations, which sum to zero. At GMACS's estimates the largest gradient off the bounds is 16.6,
on the retention size at 50%.

`snow_crab_refit.R` fits it with `nlminb` within GMACS's bounds. From GMACS's estimates it finds
nothing lower (5e-11). Off the bounds the largest gradient there is 0.02, aside from the
retention size at 50%: with the spread at its 0.001 bound, that parameter only sets the retained
share of the 97.5 mm class (0.31), and the objective is so stiff in it that a move of 1e-11
changes its gradient from 16.6 to 0.007. With the two retention parameters fixed at GMACS's
values, a refit from a start jittered by 0.1 (86,895 above the minimum) returns to GMACS's
objective within 7e-8 in 1.4 seconds. SSB agrees to 4e-6 and every parameter to 4e-4, except the
1982 initial numbers of immature females, which move together by 0.011 on the log scale (about
1e-6 crab, seen only by the 1982 survey comp).

## Scope

Surveyed 2026-12-15 across `R/` in three read-only passes, with the key claims checked against
the code. `n_sexes` appears on 1,488 lines in 56 files, but most of those index one sex at a time
and work unchanged when sex means group. The work sits in four kinds of place:

1. **The year step is written more than once.** The fit (`get_population_projection`), the
   simulator (`apply_pop_dy`), the projection (`run_proj_year`), tag cohorts
   (`end_tag_cohort_season`) and the initial numbers (`Get_Init_NAA`) each age fish by hand. Per
   recruit (`Get_SBPR_Table`) and the reference point solvers step age by age with their own plus
   group solve. The closed-loop catch solver (`om_season_catch`) is a fifth copy of the season.
2. **Sex 1 is the spawning sex.** SSB, the stock-recruit inputs, per recruit, the projection and
   the reference points slice sex 1. The sex ratio is one logit for two sexes, and any other
   number of sexes falls back to 1 in the fit and 0.5 in the projection.
3. **Totals sum every group, and nothing maps groups to sexes.** Predicted catch, discards and
   indices add up all groups, the catch and index data have no sex dim, and no composition type
   sums the groups of one sex.
4. **The age axis is age.** Recruits enter at age 1; growth models, ageing error, CAAL, tags and
   the plus group are by age.

Sizes: S is a few sites in one file family; M is a new option or 10 to 40 sites; L is a new layer
through both the fit and the simulator, which have to stay in lockstep.

### Stage 0: one shared ageing step (M)

Move the one-age shift and plus group into one function in `model_transition.R`, called from:

| Copy | Function | Lines |
|---|---|---|
| Fit | `get_population_projection` | `model_population_dynamics.R:616-620` |
| Simulator | `apply_pop_dy` | `sim_population.R:890-893` |
| Projection | `run_proj_year` | `projection.R:1044-1047` |
| Tag cohorts (fit and simulator) | `end_tag_cohort_season` | `model_obs_tagging.R:484-494` |
| Initial numbers | `Get_Init_NAA` | `model_init_naa.R` 193, 211, 248, 338, 355, 454, 471 |

Per recruit and the reference point solvers wait for stage 4.
Check: the 19 reference models give the same results.

### Stage 1: groups and the GMACS step (L)

- **Dimensions.** A group table (`group_sex`, `group_mature`) with one group per sex as the
  default, so age models are unchanged. Lift the two-sex cap (`setup_dimensions.R:105`).
- **Recruits by group.** Female share to the female immature group, the rest to the male
  immature group, none to mature groups. The fit's fallback `sexratio[] = 1`
  (`model_objective.R:571-581`) would put full recruitment in every group without an error.
  Sites: `setup_recruitment.R` 118, 1038-1117 and 2292; `sim_population.R` 635 and 747-755;
  `projection.R` 596, 860-868 and 989-999; `model_projection.R:190`.
- **Recruit sizes.** A size distribution over the first bins in place of bin 1:
  `model_population_dynamics.R` 420, 435-436 and 504-505, plus the simulator and projection sites
  above. `do_recruits_move` reads bin 1 as recruits (`model_population_dynamics.R` 450-458,
  513-520, 561, 580; `sim_population.R` 795 and 861; `model_movement.R:240`), so refuse it with
  size models at first.
- **The molt.** The prototype's step inside the stage 0 function: a growth transition by sex and
  year, a terminal molt probability by size, sex and year, in the growth season. SPoRC ages only
  at the end of the last season, so the molt becomes an event in any season.
- **SSB.** The mature groups of the spawning sex, with GMACS's male share `spr_lambda`, in place
  of the sex 1 slice and the one-sex half (`model_biomass.R` 114-120 and 127-130).
- **Stock-recruit inputs** slice sex 1 (`model_population_dynamics.R:357-376`,
  `sim_population.R:508-523`). Snow crab has no stock-recruit curve, so refuse one with groups
  until stage 4.
- **Sharing parameters by sex.** M and movement already take a list of group indices per sex
  block (`M_sexblk_spec_vals`, `Movement_sexblk_spec`). Selectivity (`est_shared_s`,
  `setup_mapping.R` 1314-1331, 1571-1621, 1849-1942), growth, weight-length and initial
  deviations are all or nothing and need a by-sex option. Selectivity sex offsets
  (`model_selectivity.R` 531, 559, 563; `utils_setup.R` 846-886) and the initial deviation tie
  (`model_priors_penalties.R:1028-1033`) are relative to sex 1 and need to be relative to the
  first group of each sex.
- **Inputs that switch age pieces off.** Identity `SizeAgeTrans` and ageing error,
  `growth_model = "none"`, CAAL off, and tags refused in `Setup_Sim_Tagging` and
  `Setup_Mod_Tagging`.

Check: snow crab numbers at size and SSB against GMACS, to the prototype's differences; two
regions with no movement against one; the 19 reference models unchanged.

### Stage 2: process values from parameters (M)

- **Growth.** Post-molt size gamma (option 4) with the mean increment linear in premolt size,
  for snow crab; then GMACS options 1, 2, 3 and 8.
- **Terminal molt.** Probability by size, sex and year as data (snow crab); GMACS's logistic and
  free molt probability options later.
- **F.** GMACS's female offset is `sex_scale_offset` (`model_selectivity.R:562`), a constant
  log-scale offset on the whole curve for sexes after the first; with groups it has to apply by
  sex. GMACS's female F deviations (`log_fdov`) have no counterpart.
- **Selectivity and retention.** Logistic by sex, one parameter per size class by sex, and
  logistic retention exist. Discard mortality by fleet matches GMACS.
- **M.** By sex and maturity through `M_sexblk_spec_vals`, with 2018 and 2019 as year blocks
  through `M_yearblk_spec_vals`.
- **Recruit sizes.** Gamma with `ra` and `rbeta`.

Check: GMACS's printed selectivity, retention, F at size, and growth and size transition matrices.
Done for snow crab in the prototype (`snow_crab_param_bridge.R`), to print precision.

### Stage 3: observations and likelihoods (M)

Each GMACS series is a fleet plus a filter on sex, maturity, shell and type. Each SPoRC series is
a whole fleet. Matt chose to keep SPoRC's observations by fleet and split a fleet wherever GMACS
fits more than one series from it, so no existing feature changes. GMACS's F is already by fleet
and sex, so a SPoRC fleet per sex is GMACS's own F structure.

Snow crab as SPoRC fleets:

| SPoRC fleet | What it fits |
|---|---|
| Pot, males | male retained catch, male discards, retained comps, total catch comps |
| Pot, females | female discards, discard comps |
| Trawl | bycatch of both sexes, comps by sex |
| Survey, all groups | comps for each sex and maturity (`spltRspltS`, one per group) |
| Survey, mature females | mature female biomass index |
| Survey, mature males | mature male biomass index |

GMACS's two survey fleets (1982 and 1989) become a selectivity block at 1989 in each survey
fleet; their comp weights differ by period, which input sample sizes by year cover. Survey fleets
remove no fish, so the extra survey fleets add no parameters once their selectivity is shared
(`est_shared_f_<x>`), and q is fixed at 1.

Additions, each in the fit and the simulator:

1. **Selectivity masked to a set of groups**, with exact zeros, so a fleet catches only males or
   only mature females. S.
2. **Female F.** GMACS's female pot F is male F times exp(`log_foff` + `log_fdov`), with a
   female deviation estimated every year and not penalized (snow crab: 40 `log_fdov`, offset
   -8.9; the trawl offset is fixed at 0, so one trawl fleet works). That makes female F free each
   year, so the female pot fleet with its own mean and deviations is the same model, and needs
   nothing new. A stock that turns the female deviations off would need the female fleet's
   deviations mirrored to the male fleet's: a map that mirrors `ln_F_devs` works today, since the
   deviation penalty reads the map. `Use_F_pen` is one switch for all fleets; GMACS's male F
   deviation penalty ends at SD 45.5, so close to off.
3. **Comps of total catch**, retained plus caught and released, for the pot total male comps. S.
4. **Comps by sex in a group model**: each sex's groups summed. The trawl fleet needs it, since
   its catch is both sexes together and its comps are by sex. S to M.
5. **A survey at the start of year n_yrs + 1.** GMACS fits the survey at the start of the year
   after the last model year (snow crab: 2023). SPoRC's observation arrays stop at n_yrs, so
   this needs a slot for that survey or a last model year with no catch. S.
6. **Discard mortality of 1.** The snow crab catch data set it to 1. SPoRC's is on the logit
   scale, so it reaches 1 only as a large fixed logit (logit 30 gives 1 - 1e-13); reading it as
   data would be exact. S.

New likelihoods: GMACS's `robust_multi`, a normal approximation to the multinomial
(`lib/robust_multi.cpp`, about ten lines), and growth increment data.
Check: at GMACS's estimates, done in `snow_crab_param_bridge.R` (Prototype section) for every
prediction, likelihood, penalty and prior, and a refit that returns to GMACS's minimum.

The other way, a series layer with a filter on each series (the GMACS layout), needs no extra
fleets, but moves everything indexed by fleet onto series: input sample sizes, data weights,
likelihood options, OSA residuals, Francis weights, the simulator, diagnostics and plots. It is
the fallback if split fleets become unwieldy, for example with shell condition as well.

#### Discards

SPoRC predicts discards as all crab caught and released. Dead discards are
F × selectivity × (1 − retention) × discard mortality × N(1 − e^(−Z))/Z
(`model_obs_fishery_survey.R:275-282`), and the prediction divides by discard mortality
(`model_obs_fishery_survey.R:352-353`), which cancels it. What is left is GMACS's discard
prediction in `calc_predicted_catch`. Discard mortality is estimated on the logit scale, so it
never reaches 0. The discard F in Z is selectivity × (1 − retention) × discard mortality in both.

### Stage 4: initial numbers, per recruit and reference points (L)

- **Initial numbers.** Free numbers by group and size (snow crab) first. `InitDevs_type = "free"`
  is deviations over ages 2 and up seeded by the sex ratio (`model_init_naa.R` 501 and 509).
  For a steady state, the iterated option (0) adapts most easily: swap in the shared step.
- **Per recruit and reference points.** `Get_SBPR_Table` (`model_recruitment.R` 74-142, plus group
  solves at 216 and 410), `refpts_spr.R`, each solver in `refpts_msy.R`, and `refpts_main.R`
  (`build_plus_group_T`, `solve_plus_group`, 77-147) step age by age with sex 1 as spawners and
  sex 1 yield. Replace with the equilibrium of the full annual step over region, size and group,
  solved or iterated as GMACS's `calc_brute_equilibrium` does. SSB is mature male biomass; yield
  is retained catch, and the OFL also counts discard mortality.
- **Projection.** `run_proj_year` (`projection.R:838`) is its own copy, and `model_projection.R`
  504-586 and `setup_projection.R` 93-96 slice sex 1.
- **OFL tiers** as an `hcr_function`.

Check: GMACS's SPR reference points and OFL ("Reference points and OFL" in `Gmacsall.out`).

### Stage 5: shell condition (M)

Groups gain shell condition: new shell crab that skip the molt become old shell, and old shell
crab that molt become new shell. GMACS runs maturity or shell, not both (the branches for both are
empty in `update_population_numbers_at_length`). Bridge: a GMACS example with two shell
conditions from the GMACS repository (none is on this machine).

### Last: plots and diagnostics (S)

Group labels would read "Sex 3" and "Sex 4" (`plot_figures_tables.R` 258, 267, 381-411, 919;
`diag_fits.R` 885-984; `diag_francis.R` 167 and 844-869). Age axes and the retrospective cohort
line assume ages (`plot_figures_tables.R` 429-472, 938, 1275). `get_key_quants` slices sex 1
(`plot_figures_tables.R:1720-1729`).

## Every GMACS option

Read from the option codes in `gmacs.tpl` (lines 10236 to 10409) and the control files of the five
stocks in `build/` (snow crab, BBRKC, SMBKC, AIGKC, NSRKC). Each option either exists in SPoRC, is
in a stage above, or is a small addition not yet in the plan. None needs a different structure.

| Area | Already in SPoRC | In the plan (stage) | Not in the plan yet |
|---|---|---|---|
| Structure | seasons, M share by season, regions | groups by sex, maturity and shell (1, 5); molt and recruits in any season (1) | instantaneous seasons, whose catch uses contact F (selectivity without discard mortality) in Z (S) |
| Growth and molt | | growth matrix options 1 to 8; linear and individual increments; molt probability fixed, constant, logistic or free; blocks (2); terminal molt (1, in the prototype) | |
| Natural mortality | by size (age axis), sex and season; year and size blocks; iid and random walk deviations; fixed input | by maturity, through groups (1) | cubic spline over years; female M relative to male (S each) |
| Selectivity and retention | two logistic forms, nonparametric, double normal, shared across fleets, blocks, random walk deviations, by sex | masked to groups (3) | 3 parameter and flat-topped double normal, GMACS's declining logistic, spline over size, one parameter logistic, one gear's selectivity inside another's (S each); environmental links (M) |
| F | mean and yearly deviations by fleet; discard mortality by year and fleet | female F as its own fleet (3); discard mortality of exactly 1 (3) | F deviation penalty by fleet; mean F penalty (S) |
| Catch data | retained and discards, biomass or numbers, weights | | total catch series (S); catch from effort where catch is missing (S to M) |
| Indices | survey or retained index, timing, q estimated, fixed or solved, q priors, added CV, weights | by sex and maturity (3); survey in year n_yrs + 1 (3) | GMACS's solved q, weighted by inverse variance and with a prior (S) |
| Comps | multinomial, Dirichlet-multinomial, logistic normal, joint over sexes, Francis weights | `robust_multi`, total catch comps, comps by sex over groups (3); by shell (5) | Dirichlet, estimated sample size multiplier, tail compression (S each) |
| Growth data | | increments with a CV (3) | size class at release and recapture (data types 2 and 3) (M) |
| Recruitment | mean with deviations, Beverton-Holt, Ricker, random walk deviations | recruit sizes from a gamma (1, 2) | sex ratio by year with deviations (S) |
| Initial numbers | | unfished, fished steady state, free, free scaled (4) | |
| Priors | on M, q, selectivity, retention, steepness, movement | on growth and molt parameters (2) | gamma prior (S) |
| Reference points and projections | SPR and MSY solvers, projections, harvest control rules, MCMC, jitter, retrospectives, profiles, simulation | per recruit with the group step (4) | crab OFL tiers 3 and 4 with the ABC buffer, the state harvest strategy, yield curve (S to M) |

GMACS lists three options it does not run: logistic normal and multivariate-t comps ("NIY" in its
control files) and exploitation rate seasons ("not coded yet" in `gmacs.tpl`).

Joined comps: BBRKC joins male and female comps of each bycatch and survey fleet, and NSRKC
joins new and old shell comps of each fleet. Each join is inside one fleet, so under split fleets
it is a comp joint over groups. A join across two split fleets (pot males with pot females, say)
would need the series layer; none of the five stocks has one.

### What the five workshop stocks use

`gmacs_read_inputs.R` reads a .dat and .ctl in the order `gmacs.tpl` reads them (versions M.06 to
M.09; M.09 adds three format flags to the .dat). All five stocks read to their end marker with
nothing left over, and every parameter count matches its `gmacs.par`. The switches that differ:

| Option | Snow crab | SMBKC | BBRKC | NSRKC | AIGKC |
|---|---|---|---|---|---|
| Sexes / shell / maturity / sizes / seasons | 2/1/2/22/3 | 1/1/1/3/5 | 2/2/1/20/7 | 1/2/1/8/5 | 1/1/1/17/6 |
| Growth matrix | post-molt gamma (4) | fixed (1) | increment gamma (3) | increment normal (8) | increment normal (8) |
| Molt probability | fixed by year (0) | logistic (2) | logistic, 2 periods | logistic | logistic |
| M | time blocks (6), by maturity | time blocks | time blocks, female relative | constant, size step | constant |
| Initial numbers | free (2) | free | free, scaled (3) | free, scaled | unfished, brute force (0) |
| Selectivity forms | logistic, per size | per size, logistic 95 | logistic, one nested in another | declining logistic, one parameter logistic, mirrors | logistic, flat |
| Comps | `robust_multi` | `robust_multi` | `robust_multi` | multinomial | multinomial |
| Other | growth increments | | effort based catch, high grading | shell comps, size class growth data, survey timing by row | size class growth data, added index CV |

Every season in the five stocks is continuous, and no stock uses a stock recruit curve,
environmental links, selectivity random walks, a spline or the von Bertalanffy growth options.

### Options built so far

From parameters, in `crab_processes.R` and `crab_dynamics.R`, each checked against its GMACS formula
and taped in RTMB with the gradient checked numerically:

- Selectivity and retention, all eleven GMACS forms (0 to 10), the spline with GMACS's zero slope
  end conditions.
- Growth: post-molt gamma (4), increment gamma (3), increment normal (8), linear increment;
  logistic molt probability (2).
- The season step: continuous and instantaneous seasons (survival `1 - Z / Z_contact (1 - exp(-Z_contact))`),
  one or two shell conditions (molters new shell, the rest old shell), growth by year, and GMACS's
  brute force equilibrium for unfished or fished initial numbers.
- Comps: GMACS's multinomial and Dirichlet besides `robust_multi`.

The snow crab bridge gives the same numbers after these changes. Not built yet: the von
Bertalanffy growth options (5 to 7, which branch on parameter values, so they need RTMB's
`ifelse`), M random walk and spline, stock recruit curves and effort based catch. The reader now
drives one objective (`gmacs3_objective.R`), so far with the options SMBKC uses.

### Current GMACS

The GMACS project on GitHub (github.com/GMACS-project) has the current code (2.20.x,
`GMACS_tpl-cpp_code`), the accepted 2025 and 2026 models for these stocks plus Tanner crab and
western Aleutian golden king crab (`GMACS_Models`, most with `gmacs.par` and `Gmacsall.out`), and an R
package with input readers (`gmr`). The workshop copy here is 2.01.M.07, so the bridges above are
to the 2024 versions; real assessments would be bridged to 2.20.

The three repositories are cloned in `~/Desktop/References/GMACS-project/` (2026-12-15). `main` is
2.20.22; the newest code is 3.00.02 on `devel_202610-3-00-01` (2026-10-27), and the September 2026
assessments (BBRKC 26.0, SMBKC 26.1b) ran 2.20.44 (`devel_202608`). The accepted 2025 models in
`models-for_testing.csv` ran 2.20.17 to 2.20.30, most with `gmacs.par`. Every 2025 and 2026 model
writes its catch, index or comp data in GMACS's new formats (format flag 1), which the M.07
source does not have, so `gmacs_read_inputs.R` stops on all of them. The 2.20.44 data section is
5,016 lines against M.07's 2,891, with about the same number of reads.

**Target: GMACS 3.00.02** (Matt, 2026-12-15). Built from `devel_202610-3-00-01` with ADMB's own
script (`gmacsbase.TPL` + `personal.TPL`, the nine `src/` files, `-DUSE_ADMB_CONTRIBS`); it compiles
clean. 3.00.00 moved the model dimensions and run options into the starter `gmacs.dat`, moved
`m_prop` into the .ctl, renamed the projection inputs (`prj_`, `mey_`) and added an MSE input
file; apart from that, the .dat and .ctl read in the same order as 2.20.46. No model in either
repository is written in the 3.00 format yet, so the 2.20.44 models (SMBKC 26.1b, BBRKC 26.0) are
converted to it.

What 3.00.02 changes on the model side, against the 2024 copy:

- Selectivity: codes 5 and 6 swapped (5 flat at zero, 6 flat at one, since 2025-05-28); new forms
  11 prespecified, 12 spline with a floor, 13 two weighted logistics, 14 ascending normal, 15 double
  normal with the descending peak placed between the ascending peak and a fixed size. The spline is
  now the log selectivity itself (not a logistic of it), with knots as log parameters.
  `slx_max_at_1` scales any form to 1 at the largest size, retention included, and `slx_1_at_size`
  scales to 1 at a chosen size. `get_gmacs_log_selex` now follows these codes; all 15 forms are
  checked against their formulas and tape.
- Growth and maturity by group (sex by maturity), each with time blocks: power-law increments
  (two forms), four TCSAM02 growth matrices (9 to 12), and a probability of molting to maturity
  (fixed, constant, logistic or free) in place of the fixed terminal molt input alone.
- Comps can be scaled to the input sample size or to total abundance (`lf_catch_in` sign), a
  `multinomial_alt` likelihood, gamma growth increment data, `NO_PRIOR` (-1), a TCSAM02 season
  type (3) for the OFL, male maturity ogive data.

**Reader and converter for 3.00.02** (`gmacs3_read_inputs.R`, `gmacs_convert_to_3.R`; run from the
SPoRC root, they use `here::here`). The reader reads 2.20.44 or 3.00.02 inputs in GMACS's order, and
the converter writes 3.00.02 inputs from a 2.20.44 model by moving whole lines. Both September 2026
models convert with no field differences, GMACS 3.00.02 reads every converted file to its end
marker, and the reader matches GMACS's own echo of what it read. Evaluated at the 2.20.44
estimates, 3.00.02 gives the 2.20.44 objective to 8 decimals: SMBKC -433.34875645 (every component
equal) and BBRKC -32663.32103095 (components within 7e-6, from a pin built from the 8 decimal
print). The 2025 models (2.20.17 to 2.20.30) need more steps (missing fields in gmacs.dat, the
.dat and the .prj); not done.

GMACS 3.00.02 traps found on the way:

- Evaluating at a pin needs `-phase <last phase>`: priors, the recruitment deviation penalty, the
  sex ratio likelihood and the initial size term count only active parameters. Without it SMBKC
  is off by 2.29 (priors) and BBRKC by 392.
- `clv_DoMSE` is never initialized, so in this build `doMSE` is 1 whatever `gmacs.dat` says: the MSE
  file is always opened, the standard projections are skipped, and its discard mortality replaces
  `dmr` in the OFL. The converter writes an MSE file whose discard mortality is the last year's.
- The mean F penalty divides by the projection years too (zero when it is computed), so it is
  shrunk; it matters only when its weight is above 0.
- A molt probability of type 0 sends `iYrsMoltChanges` into an endless loop (2.20.44 to 3.00.02).

**The 3.00.02 objective, driven by the reader** (`gmacs3_objective.R`, bridge in `smbkc_bridge.R`; the
converted runs are kept in `dev/crab_gmacs/gmacs3_runs/`). `get_gmacs3_data` builds the data and
settings from `read_gmacs3_model`, `get_gmacs3_nLL` computes GMACS's objective, and `get_gmacs3_map`
sets RTMB's map and bounds from the phases and bounds in the control file. Options a stock uses that
are not built yet stop in `check_gmacs3_options`, with the list of what is missing.

SMBKC 26.1b (one sex, three sizes, five seasons, five fleets) at the 2.20.44 estimates:

| Component | RTMB minus GMACS 3.00.02 |
|---|---|
| Catch, four series | 4e-9 |
| Index, two surveys | 9e-10 |
| Size comps, three | -4e-9 |
| Recruitment | -3e-10 |
| Priors | -4e-10 |
| Total (-433.34875645) | 3e-10 |
| Mature male biomass, every year | 5e-12 (relative) |

The penalties with weight 0 also match (recruitment smoothness 51.190989, selectivity smoothness
8.489072, initial numbers 2.003153). Taped, the objective has GMACS's 165 estimated parameters. Refit
from GMACS's estimates, and from a jittered start (sd 0.1), it returns to GMACS's minimum, 1.4e-7
lower: GMACS leaves the 2009 pot selectivity of size class 2 at -1.1e-8, inside its upper bound of 0,
and the refit puts it on the bound (gradient 13.14 there). Biomass after the jittered refit is within
9e-7 of GMACS. Every other gradient is below 4e-5 at GMACS's estimates.

What the SMBKC objective covers, from GMACS 3.00.02's code: free initial numbers, mean recruitment with
deviations and GMACS's residual (lag rho, and the bias term of the second year added to every later
year), M blocks with absolute values, selectivity blocks with absolute values, flat selectivity and
retention, logistic molt probability with a fixed growth matrix (read transposed: the control file has
the size after the molt down the rows), catch in numbers or biomass with discards being every crab
released, survey indices in numbers or biomass with an added CV, catch and survey comps, the uniform
priors (GMACS uses the bounds, not the prior columns), and the F deviation penalty.

GMACS details found on the way:

- With two sexes and an index of both (sex 0), GMACS keeps adding numbers over the sexes but resets
  the predicted index to the last sex's sum, so it uses the last sex's selectivity on both.
- Catch comps use the Z of maturity 1 for every group (as in M.07).
- The uniform selectivity at one is log(1 - 1e-8), not 0.

## Bridge traps to expect

- GMACS adds recruits at the end of the recruitment season, after the molt, so with recruitment
  in the last season `recruits[y]` first appear in season 1 of year y + 1. SPoRC's `Rec[y]`
  enters season 1 of year `y`, so the two label the same recruits one year apart. The prototype
  follows GMACS.
- GMACS seasons are event slots, not lengths of time. Setting `seasdur` to the M shares matches
  mortality, but `t_srv` and `t_spawn` then read as fractions of those shares. Snow crab uses
  timing 0 throughout, so it does not matter there.
- SPoRC ages fish only at the end of the last season. GMACS molts in its growth season, so the
  shared step needs the molt as an event in any season.
- With two maturity states, GMACS's SSB is the biomass of the mature groups, and the maturity
  vector by size (0 or 1 in the snow crab `gmacs.rep`) is used only when `use_func_mat = 1`
  (`calc_ssb`, line 6898). SPoRC's SSB always multiplies by `MatAA`.
- Gmacsall.out prints the growth transition transposed (rows the size after the molt).
- GMACS's catch comps use the mature group's Z for every maturity state (`Z(h,1,i,j)` in
  `calc_predicted_composition`); its catch uses each group's own Z. Document it, do not add it.
- GMACS normalizes observed comps when it reads them, and `robust_multi` adds 1e-8 after that.
  Adding it to the raw rows (some sum to 0.006) moved the 1989 survey likelihoods by up to 3e-3.
- Gmacsall.out prints the maturity labels swapped: code 1 (mature) prints as "Immature" in
  `Index_fit_summary`, and code 2 prints as "Mature" in `Size_fit_summary`. Go by the codes in
  the data file.
- GMACS's index likelihood drops 0.5 log(2 pi) per observation (`log(sd) + 0.5 z^2`). Its catch
  likelihood (ADMB `dnorm`) keeps it, as SPoRC does for both.
- The `Index_fit_summary` header row has no `#`, so a reader that keys on the column count
  reads it as data.
- A uniform prior on a selectivity parameter takes the parameter's bounds as its limits; GMACS
  overwrites the control file's prior values with them. On the core parameters a uniform prior
  uses the prior values. Snow crab's 7 uniform selectivity priors differ by 21 between the two.
- The added index CV applies only where the "additional variance" switch is above 0. Snow crab
  lists added CVs of 1e-4 but its switches are 0, so none is added (1e-4 in the likelihood).
- Under terminal molt GMACS skips the stock-recruit step, so the recruitment deviation residuals
  are zero and their likelihood is a constant (0.776). The deviations are constrained only by the
  smoothness penalty on their first differences, and log mean recruitment enters only through
  its sum with them, so the objective is flat along a common shift. The refit fixes log mean
  recruitment.
- The survey smoothness penalty counts each survey fleet twice: there is one selectivity pattern
  per sex, and each pattern sums the penalty over both sexes.
- A knife-edge retention (spread at its 0.001 bound) past every size makes GMACS's scaling to the
  largest size 0 / 0. On the log scale the same curve gives 1 at the largest size.
- Gmacsall.out's penalty labels 1 and 2 are swapped: "Mean_Fbar=0" (weight 10000) is the mean F
  deviation penalty, and "Mean_Fdev" (weight 0) is the mean F penalty.
- The snow crab data file separates words with tabs, so patterns need `[[:space:]]+`.

## Decisions

2026-12-15, Matt: "Gmacs stock but allow spatial ... do it like gmacs".

- The aim is GMACS stocks, with regions allowed. Every stage bridges to a GMACS run with one
  region, and a run with regions and no movement must sum to the one-region run.
- Do it like GMACS: the state is numbers by group and size, groups come from a sex, maturity and
  shell table, and each season runs survival, then the molt in the growth season, then recruits
  in the recruitment season. GMACS's own option menus (growth, molt probability, initial
  numbers) are the menus.
- Movement is new to GMACS and goes inside the season, before or after survival, as SPoRC's
  `move_timing` 0 and 1 do now. The molt and recruits come after it.
- Stage 3 keeps SPoRC's observations by fleet and splits fleets where GMACS has more than one
  series per fleet. Matt first picked the series layer, then: "B I guess? I just don't wanna lose
  functionality from sporc".
- Coverage: "Basically goal is a me to do gmacs assessments in sporc so cover almost all
  options". The items under "Not in the plan yet" in "Every GMACS option" are in scope, and the
  five stocks in `build/` are the bridges.
- Target GMACS 3.00.02, over 2.20.44 (Matt, 2026-12-15).
- No port for now: "naw i think i just wanna set it up so we can readily port gmacs over if we want
  to". The dev kit and this plan are kept ready; `R/` is not changed.

## Open questions

- Whether movement differs by maturity and sex, or only by size.
