# mrssm plan

Updated 2026-12-09.

`mrssm` is for multi-response race models what `rtdists` is for single-response ones: `d` and `r` functions with an analytic likelihood, following the design of `rtdists`. Two models are in, the MR-RDM and the MR-LBA, and the means to build others on them: a drift rate rule of the user's own (`drift_fun`), a race for an accumulator of the user's own (`dMRrace`), trials with fewer selections, and a deadline. `dMRRDM` and `dMRrace` can be differentiated by RTMB. The interface is documented in `?dMRRDM`, `?dMRLBA` and `?dMRrace`; what was built, how it was checked and what was found is in the commit messages. The reference for the MR-RDM is the analysis code of `choose_k`, which is not modified.

## Next

- **Stan functions.** Each model's density as Stan functions in a file users can `#include`, for stanli, cmdstanr, rstan and brms, tested against the R functions. A model built in R on `drift_fun` or `dMRrace` has no counterpart there: Stan cannot take a user's function as an argument, so the Stan side would give the pieces (the accumulator functions, the race of one selection, the recursion over the evidence) for a user to call in a loop of their own. The recall model's own fit is hierarchical and in Stan, so this is what it needs.
- **Drift rates that change between selections for the MR-LBA** (`gamma`, a drift rate per selection). Not derived yet. An LBA accumulator rises in a straight line, so what it carries past a selection is its evidence and, depending on the model, its drift rate. There are two versions to choose between; this is a sketch, and nothing in it is derived or checked.
  - *A new drift rate is drawn at each selection.* The accumulator carries only its evidence, as the diffusion does. The quadrature of `R/diffusion.R` would then apply with three LBA functions in place of the diffusion's: the density and survival from a starting value, and the distribution of the evidence reached without finishing, which for a straight line is the drift rate distribution rescaled and cut off at the threshold. A ballistic accumulator moves little in a short gap, so the fixed grid of evidence values would not resolve it; the integral would have to be over the drift rate.
  - *The accumulator keeps its drift rate for the trial*, and a selection changes only the mean it deviates from. It then carries its evidence and that deviation, and the density needs a derivation of its own. Its path is one straight piece per selection once the start and the deviation are drawn, so a closed form looks possible. The piecewise LBA (Holmes, Trueblood, & Heathcote, 2016) is the place to look first; not read for this yet.
- **What the building blocks do not cover yet.** The models of two projects were built on them as a check, with nothing of either in the package: the rule models of `choose_k` (logistic, normalization, time) through `drift_fun`, and a recall model in the style of Fernandez, Agadzhanyan and Castel through `dMRrace` (a race that restarts after each recall, drift rates from the recall history, drift variability across races, typing time, a variable start time, a lapse mixture, a recall period that ends). Both were simulated and fitted with `nlminb`. What a user still has to write, or cannot do:
  - *Truncation.* A `deadline` is censoring: the trial is in the data and was stopped. Trials that were removed for being too slow need the density divided by the probability that a trial is complete by the cutoff, which is the distribution function of the k-th RT. There are no `p` functions. For accumulators that a selection leaves unchanged it has a closed form (at least k of the accumulators have finished); otherwise it is an integral over the RTs.
  - *A simulator for an accumulator of the user's own.* `dMRrace` has no `r` counterpart. The recall model was simulated with `rMRRDM`, with the drift variability drawn inside `drift_fun`, which works because its accumulator is a diffusion. A lapse that replaces a selection during the race cannot be simulated that way, as it changes what the later races are.
  - *`drift_fun` and the density of each selection for the MR-LBA*, and the density of each selection without `reset` (there the selections are not separate races, and `st0` does not factor).
  - *The single-accumulator functions* (`diffusion_pdf()`, `diffusion_cdf()`: a diffusion with a start interval and a drift rate of either sign) are internal. `dMRrace` users bring their own; export these if someone wants the package's.
  - *A deadline in the `r` functions.* The user sets the selections after it to `NA`.
- **More of the plain path in C++, if it is needed.** The recursion of the changing-drift density is in C++ for plain numbers (`src/trial.cpp`); what is left in R there is the handling of the arguments and `compete()`, about a third of the time for 300 trials with three selections. The closed forms and the reset path are R and take milliseconds. `st0` calls the recursion many times per trial through `integrate()`, so a fixed quadrature rule over the non-decision time in C++ would be the next gain.
- **Automatic differentiation: what is left.**
  - `st0` under AD. `integrate()` cannot be recorded; a fixed Gauss-Legendre rule over the non-decision time would do it. The recall model needs this for its start time.
  - The MR-LBA. The LBA functions of `rtdists` compare parameters, so `dMRLBA` stops under AD; it would need LBA functions written for it.
  - `value_of()` reads the values on the tape with `getValues()`, which RTMB does not export (RTMBdist does the same). Run the tests when RTMB changes; they pass on 1.9 and 2.0.
  - A hierarchical example (many parameters, where the exact gradient matters most), and an example in the README once its Fitting section is merged.

## Later

- **Estimation support, as an extension.** The goal is general support for whatever estimation method an end user, or someone building the models into their own software, wants to use. The routes, and what each needs:
  - *Tools that take an R function* (`optim`, `nlminb`, StanEstimators): these work now, with `sum(log(dMRRDM(..., silent = TRUE)))` as the log-likelihood. Speed is the thing to improve (two chains of 600 iterations on 300 trials took 209 s with finite-difference gradients, on the old grid; one likelihood of 300 trials with three selections now takes 0.15 s, and about 21 times that with `st0`). A `log` argument on the `d` functions would help.
  - *Gradients by automatic differentiation* (StanEstimators with RTMB): `rtdists::dwald()` cannot be taped by RTMB. `choose_k` has Wald functions that can, for a start at 0.
  - *Tools that take a Stan program*: the Stan functions above.
  - *Moving the two projects onto the package* (measured 2026-12-09). Both can take their model from it now, the likelihood and the simulator, and keep only what is theirs: the drift rate rule or the accumulator, the priors and the fitting scripts. Neither can run its fits on it yet at the speed it has, because both fit with gradients and the package's density is plain R:
    - `choose_k`, one participant (97 trials, three selections, `gamma` free, 6 parameters): the package gives the project's log-likelihood (-721.044 against -721.045, the difference of the grids) and is 1.8 times faster per evaluation (0.077 s against 0.138 s). But the project tapes its own code with RTMB (0.024 s per value, 0.11 s per gradient), and the package's density cannot be taped (it compares parameters), so a gradient by finite differences takes 0.92 s, about 8 times longer. Its rejection models are not in the package.
    - The recall project fits a hierarchical model in Stan, which cannot call R.
    - What closes it for both is the likelihood in a form that can be differentiated: the Stan functions, or an R path without comparisons on parameters.
  - *EMC2* (3.4.1) defines a model as `dfun`, `pfun` and `rfun` for one accumulator plus a `log_likelihood` that calls its race likelihood, which is the split used here. Whether its data format can carry several responses per trial is not checked.
  - *Other software* (C++, Python, Julia): WienR and RWiener show the form that ports, with the math as scalar functions of plain doubles, in logs, in files that do not touch R types. That would be a rewrite of the accumulator level.
- **Release work.** A vignette, pkgdown, NEWS.md, the R-CMD-check action.

## To circle back to

- **`rtdists`: trialwise `st0` goes to the wrong trials** in `dLBA()` and `pLBA()` (and so `dRDM()`, `pRDM()`), version 0.12-0. For each response they pass the whole `st0` vector on (`st0 = list(st0)`, `R/lba.r` lines 300 and 394), where it is cut to its first elements, in place of the elements of the trials with that response. Example: 8 trials with `st0 = rep(c(0.3, 0), 4)`; the last trial (`st0 = 0`) gets 0.0869 in the vectorised call and 0.0369 when called alone. A single `st0` is not affected. Noted 2026-12-07, not fixed.
- **What `mrssm` needs and `rtdists` lacks**, which could move there:
  - samplers that return the response time of every accumulator (`rwald()` and `rlba_*()` return only the winner, so the `r` functions here draw the finishing times themselves);
  - the diffusion functions of `R/diffusion.R`;
  - a negative drift rate that can still finish. Here the MR-RDM follows `rtdists` (never finishes) unless the drift rates change, where it follows the diffusion.
- **The `choose_k` fits used the fixed grid** (100 nodes on [-10, b)). Recheck them with the grid that follows each accumulator. The paper's own check (800 nodes, lower limit -20) moved the summed log-likelihood by 0.5 and 6.7, so the effect at the fitted values is probably small; it grows with `gamma`, the drift rates and the length of a trial. In a simulated setting with `gamma` = 0.9 the fixed grid put the probability of the most common order at 0.48 where simulation and the new grid give 0.63.

## Decisions

All on 2026-12-07.

- End users get model functions (`dMRRDM`, `dMRLBA`, ...). The race level was internal until 2026-12-09, when it was exported as `dMRrace()` so that a model with another accumulator can be built on the package (as `rtdists` exports `n1PDF()`).
- `rtdists` is the oracle, and its design is followed unless multi-response forces a difference. `mrssm` imports it and calls its accumulator functions.
- Build the general level first and add features as models need them.
- The general functions take drift rates. Encoding item values is an application of them, not something the package does out of the box.
- `t0` is one per trial, over all k selections; no `t0` per accumulator.
- A reset is to an exact value (0 for a full reset, a mean value, or another target).
- Estimation is an extension after the interface and core, and should not be tied to one tool.
- All the R code first, then the Stan functions.
- The package supports other models through general means and holds none of them (2026-12-09): a project's own drift rate rule is a `drift_fun`, its own accumulator goes to `dMRrace()`. `choose_k` and the recall model are examples of use, in the tests.
- `drift_fun` is given the selections made so far as they are observed (RTs with the non-decision time), so that it is the same function for the density and the simulator, also with `st0`. Survey of 2026-12-08: other packages name such an argument for what it returns, and none passes the state of a race.
- A trial with fewer selections than columns ended with its last selection unless it has a `deadline`; a deadline is not applied to a trial that has all its selections (2026-12-09).
- Gradients come from RTMB recording the package's R code, not from Stan code, hand-derived derivatives or C++ templates (2026-12-09). A survey of about 30 packages and systems found: most software for these models avoids gradients (EMC2, pmwg, DMC, ggdmc, dRiftDM, hddm, PyDDM); gradients derived by hand exist for closed-form and series densities (WienR, fddm, rtmpt, Stan's Wiener functions); the rest write the likelihood in a language that differentiates it (Stan, JAX, Julia). R density functions written for an AD system are rare and none is for response times (RTMBdist, LaMa, nimbleEcology). Measured on one `choose_k` participant (97 trials, 6 parameters): a gradient takes 0.062 s on a tape of `dMRRDM`, 0.11 s on the project's own tape, 0.09 s by finite differences in C++ and 0.82 s by finite differences in R; only the tape's cost does not grow with the number of parameters.
- Under AD a comparison of parameters is made on their values when the tape is recorded, and only where that is a check of the arguments or changes the numerical accuracy alone (the number of nodes of a grid). What changes the result is recorded as an operation (`min`, `max`). This is the rule RTMBdist states for its own code.
- The recursion of the changing-drift density exists twice (2026-12-09): `diffusion_trial()` in R, which is the reference and what RTMB records, and `diffusion_trials()` in C++, which the package runs when no argument is of the AD type. A test keeps them equal (to 1e-10 on random trials with negative drift rates, gaps of 8 ms, start intervals and censored trials). This is how LaMa is built. Measured with an optimised build: 300 trials with two selections 0.023 s to 0.004 s, with three 0.118 s to 0.026 s; the `choose_k` participant 0.069 s to 0.009 s per value, so a finite-difference gradient in 6 parameters takes 0.11 s (0.82 s before; 0.07 s on the tape). The package now has compiled code and needs a C++ compiler to install from source. `devtools::load_all()` compiles without optimisation, and `R CMD INSTALL` reuses object files it finds in `src/`: time only a clean install.
- The quadrature grid follows each accumulator (2026-12-09). It replaces the paper's fixed grid, so values differ from the paper's code where that grid was inaccurate.

Chosen without being asked, so open to change: the names `drift_fun`, `dMRrace`, `deadline` and `each`, and the arguments `drift_fun` is called with; a trials × selections matrix per accumulator for drift rates that change; `gamma` as a numeric argument for competition; an exact simulator in place of a stepped one; a new drift rate after a reset in the MR-LBA.

## Not in the package

- Fitting: priors, bounds, inits, MCMC wrappers, LOO, posterior predictive scoring, figures.
- The rejection models of `choose_k`. They are a special case that belongs to another project.
- Drift rate rules other than `gamma` (the logistic, normalization, capacity and time rules of `choose_k`). They are not general. A user gives one as a `drift_fun`.
