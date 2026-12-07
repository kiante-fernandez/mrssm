# mrssm rewrite plan

Written 2026-12-07. Phases 0 to 4 and 6 are done. Next: the Stan functions, and changing drift rates for the MR-LBA.

## Aim

`mrssm` becomes for multi-response race models what `rtdists` is for single-response ones: `d` and `r` functions with an analytic likelihood. It follows the design of `rtdists` (arguments, conventions, messages and errors) and differs only where several responses per trial force it. Package conventions follow `masc` (roxygen2 markdown, testthat 3e, README.Rmd, pkgdown, NEWS.md, R-CMD-check action).

**Estimation.** The goal is general support: whatever estimation method an end user picks, or someone building the models into their own software, should be able to use the package, as with `rtdists`. That work comes after the interface and the core models (phase 6), and until then the design is not bent toward any one tool. What keeps the routes open is the split between the accumulator functions and the race level, and density math that is written plainly enough to carry elsewhere.

## What was cut (phase 0)

Everything below is in git at commit `2a0cc64`.

| Old piece | Lines | Why it went |
|---|---|---|
| `rSCOIA` … `rPSODA`, `src/simulators.cpp` | 462 + 1681 | Eight simulators in 1 ms steps. The carry-over independent model is the stationary MR-RDM, which has an exact simulator in a few lines. The carry-over dependent model is the logistic competition of `choose_k` (phase 2). The start-over models have a closed form (construction 2 below). |
| `dSCOIA` … `dPSODA`, `src/density.cpp` | 879 + 220 | Densities estimated from 2000 simulations per trial with a temperature for soft matching, ignoring selection order. Replaced by the analytic likelihood. |
| `ll_*` | 364 | Wrappers around the simulated densities. |
| Tests, `vignettes/recovery.Rmd`, man pages | 2109 + 270 | Tested and documented the code above. |
| `Rcpp`, `doParallel`, `foreach` | | Nothing left uses them. |

Kept: `DESCRIPTION`, the license, the package doc file, the RStudio project and pkgdown config.

## The construction

A trial has N accumulators. The person selects K of them: item c_r at time t_r, with t_1 < … < t_K measured from trial onset, non-decision time removed. Accumulator j has finishing-time density f_j and distribution function F_j.

1. **Carry-over, accumulators unchanged by a selection (stationary).** The finishing times are independent, so

   L = ∏_r f_{c_r}(t_r) × ∏_{j not selected} [1 − F_j(t_K)]

   K = 1 is `rtdists::n1PDF`. Only a single-accumulator pdf and cdf are needed, so this holds for any independent race, not only the racing diffusion model.

2. **Reset after each selection (the old "start over").** Each selection is a new race among the items left, on the time since the previous selection Δ_r:

   L = ∏_r f_{c_r}(Δ_r) × ∏_{j still racing, j ≠ c_r} [1 − F_j(Δ_r)]

   Again any pdf and cdf.

3. **Carry-over with parameters that change at a selection** (a scaler per selection, competition among the items still racing). The state of each surviving accumulator at t_r has to be carried into the next selection. For a diffusion that state is the distribution of its position below b, which `choose_k` has by the method of images and Gauss–Legendre quadrature (Equations 9–15 and 21). This is the only part specific to the accumulator family: an LBA accumulator would carry its start point and drift, which is not derived.

So the race level is generic, and an accumulator family supplies a pdf, a cdf and, for construction 3 only, a way to carry its state forward.

The package is built in that order: the general race level first, then each model as a thin wrapper on it, with features added to the general level when a model needs them.

Checked on 2026-12-07 with a 12-line prototype of construction 1:

- With `rtdists::dwald` and `pwald` it equals `trial_log_lik_stationary()` of `choose_k` on 200 simulated trials (N = 4, K = 3) to 4e-15.
- The quadrature likelihood of `choose_k` with one scaler agrees with it to 4e-5 per trial.
- With `rtdists::dlba_norm` and `plba_norm` (N = 3, K = 2), its integral over t_1 < t_2 for the order "1 then 2" is 0.3573; simulation gives 0.3577 (SE 0.0005).

## Interface and layout

End users see one pair of functions per model, with the arguments of the `rtdists` model it extends. The race level is internal.

```r
dMRRDM(rt, response, A, b, t0, v, s = 1, st0 = 0, gamma = 0, reset = NULL, silent = FALSE)
rMRRDM(n, k, A, b, t0, v, s = 1, st0 = 0, gamma = 0, reset = NULL, silent = FALSE)
dMRLBA(rt, response, A, b, t0, ..., st0 = 0, reset = NULL, distribution = "norm", args.dist = list(), silent = FALSE)
rMRLBA(n, k, A, b, t0, ..., st0 = 0, reset = NULL, distribution = "norm", args.dist = list(), silent = FALSE)
```

The `d` functions return the density of each trial; the `r` functions return a data frame with `rt_1..rt_k` and `response_1..response_k`.

Same as `rtdists::dRDM()`, `dLBA()` and their `r` functions:

- `response` is 1-based.
- The drift rate parameters (`v`; `mean_v`, `sd_v` and so on for the LBA) are a vector with one value per accumulator, or a list with one vector per accumulator for values that differ between trials. Their length is the number of accumulators.
- `A`, `b`, `s` are a vector of trialwise values that the accumulators share, or a list with one such vector per accumulator.
- The message "Results based on N accumulators/drift rates." unless `silent = TRUE`; the errors for a threshold below `A`, a response above the number of accumulators, and fewer than two accumulators.
- The density is 0 at or before `t0` and for a selected accumulator with a negative drift rate, which never finishes.
- With one selection per trial the values equal `dRDM()` and `dLBA()`, and the data frame of `rRDM()` (columns `rt`, `response`) is accepted.
- `st0`: the non-decision time is uniform between `t0` and `t0 + st0`, by one numerical integration per trial. The same non-decision time is added to all RTs of a trial.

Different, because a trial has several responses:

- `t0` is one value, or one per trial: a trial has one non-decision time, added once to all of its RTs. `rtdists` also allows one per accumulator; here that is an error.
- `rt` and `response` are matrices with one row per trial and one column per selection, or the data frame of the `r` function. RTs cannot decrease within a row, and an accumulator can be selected only once.
- The `r` functions take the number of selections `k`. A selection that never happens is `NA`, where `rtdists` drops the trial.
- Drift rates that change between selections (MR-RDM only): an element of the list `v` can be a trials × selections matrix, and `gamma` makes the racing accumulators compete. The drift rate of an accumulator is then its own minus `gamma` times the highest among the others still racing.
- `reset`: a selection sets the evidence of every accumulator still racing to the given value (0 for a full reset, or any other value below `b`), so each selection is a new race. The default, `NULL`, leaves the accumulators as they are. With the LBA the accumulators rise from `reset` at a newly drawn drift rate.
- No `p` or `q` functions: the distribution function of k RTs is k-dimensional and nothing needs it yet.

The functions take drift rates, as `rtdists` does. Item values, stimulus strength or conditions are turned into drift rates by the user (`v = scaler * values`); that is an application, shown in the examples of `?dMRRDM`, and not part of the interface.

| File | Contents |
|---|---|
| `R/race.R` | The race level, for every accumulator family. `mr_race()` is construction 1 (`carry_density()`) or construction 2 (`reset_density()`) given the density and distribution function of one accumulator, in the form `rtdists` exports them. `with_st0()` averages a density over the non-decision time. `select_k()` is the loop of the simulators for races that change after a selection. `first_k()` turns the accumulators' response times into the data frame the `r` functions return. `trials()`, `par_matrix()`, `race_pars()` and `selected()` read and check the arguments the way `rtdists` does. |
| `R/mrrdm.R` | `dMRRDM()` and `rMRRDM()`. They use `mr_race()` when no drift rate changes and `R/diffusion.R` otherwise. |
| `R/diffusion.R` | Construction 3 for the diffusion: density and survival from a starting position, the distribution of positions below the threshold, the quadrature density of a trial (`diffusion_trial()`), competition (`compete()`), and an exact sampler (`r_diffusion_race()`). |
| `R/mrlba.R` | `dMRLBA()` and `rMRLBA()`, for the four drift rate distributions of `rtdists`. |

The single-accumulator functions of construction 1 come from `rtdists` (Imports), so a new stationary model is two short wrappers. `rtdists` has the same author, so what `mrssm` needs and `rtdists` lacks can be added there instead of worked around here. Candidates:

- Samplers that return the response time of every accumulator. `rtdists::rwald()` and `rlba_*()` return only the winner, so the `r` functions here draw the finishing times themselves.
- The diffusion functions of `R/diffusion.R`.
- A negative drift rate. With no changing drift rates the MR-RDM follows `rtdists` (the accumulator never finishes); with changing drift rates it follows the diffusion (the accumulator finishes with probability exp(2vb/s²)), which the competition models need. The two agree only for drift rates that are not negative.

## Phases

1. **Stationary MR-RDM. Done.** The tests check that:
   - fixed trials equal stored values from `trial_log_lik_stationary()` of `choose_k` (with `A = 0`);
   - one selection equals `rtdists::dRDM()`, with `A > 0`, trialwise drift rates and a threshold per accumulator;
   - `mr_race()` with the `rtdists` LBA functions equals `rtdists::dLBA()` for one selection;
   - the integral of `dMRRDM()` over an order equals that order's frequency in `rMRRDM()`, and the first selection of `rMRRDM()` follows `rtdists::pRDM()`;
   - vectors, lists and data frames give the same values;
   - impossible trials and misshapen arguments are errors, with the wording of `rtdists` where the condition is the same.
2. **Changing drift rates (construction 3). Done.** The quadrature likelihood of `choose_k`, for `A = 0` and a `t0` that the accumulators share.
   - Fixed trials equal stored values from `trial_log_likelihood()` and from `trial_ll_drifts()` with the `HYB` (gamma = 0.4) and `DEPLIN` (gamma = 1) drifts, to 5e-11 in the log density.
   - With drift rates that do not change, it equals the closed form to 4e-5 (relative).
   - Quadrature of order 100 against order 1600: relative error 1.5e-6 for selections 1 ms apart and below 1e-9 from 3 ms (k = 2).
   - Two selections at the same RT give `NA` with a warning. The density has a finite limit there, but the quadrature cannot compute it; `choose_k` drops such trials.
3. **Simulator for changing drift rates. Done, and exact.** In place of the 1 ms steps of `simulate_race()`: the racing accumulators draw inverse Gaussian finishing times from where they are, the first is selected, and the others draw the position they have reached without finishing (a free diffusion's position, kept with the probability that the path to it stayed below the threshold). No time step, no ties, no time limit. Checked against the density with 80 million trials at gamma = 1: z-scores between −1.7 and 2.6 in the first run of 9 comparisons, and between −0.7 and 0.8 in an independent second run of 4.
4. **MR-LBA. Done.** `dMRLBA()` and `rMRLBA()` on `mr_race()` and `first_k()`. One selection equals `rtdists::dLBA()` for all four distributions, and `rMRLBA()` agrees with the density and with `rtdists::pLBA()`.
5. **Next.**
   - **Stan functions.** Each model's density as Stan functions in a file users can `#include`, for stanli, cmdstanr, rstan and brms, tested against the R functions.
   - **Drift rates that change between selections for the MR-LBA** (`gamma`, a drift rate per selection). Not derived yet. An LBA accumulator rises in a straight line, so what it carries past a selection is its evidence and, depending on the model, its drift rate. There are two versions to choose between; this is a sketch, and nothing in it is derived or checked.
     - *A new drift rate is drawn at each selection.* The accumulator carries only its evidence, as the diffusion does. The quadrature of `R/diffusion.R` would then apply with three LBA functions in place of the diffusion's: the density and survival from a starting value, and the distribution of the evidence reached without finishing, which for a straight line is the drift rate distribution rescaled and cut off at the threshold.
     - *The accumulator keeps its drift rate for the trial*, and a selection changes only the mean it deviates from. It then carries its evidence and that deviation, and the density needs a derivation of its own.
6. **`st0` and the reset race. Done.**
   - `st0`: one selection equals `rtdists::dRDM()` and `dLBA()`. For two selections it equals the density averaged over a grid of earlier RTs to 1e-8, also when the drift rates change.
   - `reset` (construction 2, with the reset value as a parameter): the density equals a computation by hand with `rtdists::dwald()` and `pwald()`, and the two implementations (through `rtdists`, and through `R/diffusion.R` when the drift rates change) agree to 1e-15. With changing drift rates and a reset there is no quadrature. The simulators agree with the densities for the MR-RDM, the MR-RDM with `gamma`, and the MR-LBA.
   - Found in `rtdists` 0.12-0: `dLBA()` and `pLBA()` (and so `dRDM()`, `pRDM()`) give a trialwise `st0` to the wrong trials. For each response they pass the whole `st0` vector on, where it is cut to the first elements, in place of the elements of the trials with that response (`st0 = list(st0)` in `R/lba.r`, lines 300 and 394). A single `st0` is not affected.
   - Not written: start-point variability (`A > 0`) with changing drift rates.
7. **Estimation support, as an extension.** The routes, and what each needs from the package:
   - **Tools that take an R function** (`optim`, `nlminb`, StanEstimators, samplers written in R). These work now: the log-likelihood is `sum(log(dMRRDM(..., silent = TRUE)))`. Checked on 2026-12-07 with StanEstimators 0.3.1 on 300 simulated trials (true values 2, 1.5, 0.2): `stan_sample()` with finite-difference gradients gave posterior means 1.99, 1.42, 0.21 with R-hat 1.01 and no divergences, and `stan_optimize()` gave 2.00, 1.42, 0.21. Two chains of 600 iterations took 209 s, so speed is the thing to improve here. A `log` argument on the `d` functions would help too.
   - **Gradients by automatic differentiation** (StanEstimators with RTMB). `rtdists::dwald()` cannot be taped by RTMB. `choose_k` has Wald functions that can (`wald_pdf_x0()`, `wald_cdf_x0()`, start at 0 only).
   - **Tools that take a Stan program** (stanli, cmdstanr, rstan, brms). They cannot call R, so each model needs its density as Stan functions, in a file users can `#include`.
   - **EMC2** (3.4.1) defines a model as a list with `dfun`, `pfun` and `rfun` for one accumulator and a `log_likelihood(pars, dadm, model, min_ll)` that calls its race likelihood. That is the split used here, so a multi-response model would supply its own `log_likelihood`. Whether EMC2's data format can carry several responses per trial is not checked.
   - **Other software** (C++, Python, Julia). WienR and RWiener show the form that ports: the math as scalar functions of plain doubles, working in logs, in files that do not touch R types, with a separate wrapper for R. The densities here are R code on top of `rtdists::dwald()` and `pwald()`, so this would be a rewrite of the accumulator level.
8. **Release work.** A vignette, pkgdown, NEWS.md, the R-CMD-check action.

## Decisions

- 2026-12-07: the race level is internal; end users get model functions (`dMRRDM`, `dMRLBA`, ...).
- 2026-12-07: `rtdists` is the oracle, and its design is followed unless multi-response forces a difference.
- 2026-12-07: `mrssm` imports `rtdists` and calls its accumulator functions.
- 2026-12-07: the stationary case first, then the non-stationary one; build the general level first and add features as models need them.
- 2026-12-07: estimation is wanted as an extension after the interface and core are done. The goal is general support for whatever estimation method an end user, or someone building the models into their own software, wants to use (StanEstimators was named as the closest example, with stanli, EMC2 and the portable style of WienR).
- 2026-12-07: all the R code first, then the Stan functions.
- 2026-12-07: the general functions take drift rates. Encoding item values is an application of them, not something the package does out of the box.
- 2026-12-07: `st0`, and the reset race in a general form where the reset is to a given value (0 for a full reset, a mean value, or another target).
- 2026-12-07: `t0` is one per trial, over all k selections; no `t0` per accumulator.
- 2026-12-07: a reset is to an exact value. Changing drift rates for the MR-LBA are to be worked on next, with the Stan functions.

Chosen without being asked, so open to change: a trials × selections matrix per accumulator for drift rates that change; `gamma` as a numeric argument for competition; an exact simulator in place of the stepped one. Also: a reset sets the evidence to exactly the given value (no start-point variability after it), and in the MR-LBA it comes with a new drift rate.

## To circle back to

- **`rtdists`: trialwise `st0` goes to the wrong trials** in `dLBA()` and `pLBA()` (and so `dRDM()`, `pRDM()`), version 0.12-0. For each response they pass the whole `st0` vector on (`st0 = list(st0)`, `R/lba.r` lines 300 and 394), where it is cut to its first elements, in place of the elements of the trials with that response. Example: 8 trials with `st0 = rep(c(0.3, 0), 4)`; the last trial (`st0 = 0`) gets 0.0869 in the vectorised call and 0.0369 when called alone. A single `st0` is not affected. Noted 2026-12-07, not fixed.

## Not in the package

- Fitting: priors, bounds, inits, MCMC wrappers, LOO, posterior predictive scoring, figures.
- The rejection models of `mrssm_rejection.R`. They are a special case that belongs to another project (decided 2026-12-07).
- Drift rate rules other than `gamma`: the logistic, normalization, capacity and time rules of `mrssm_accounts.R` (`DEP`, `ILOG`, `NORM`, `CAP*`, `TIME`). They are not general (decided 2026-12-07). Their density can still be computed here, with the drift rates of the observed selections given as matrices.
- The models sketched in `MRRDM/` (rank accumulators, slot filling, curate-then-decide), none of which has a likelihood.
