# mrssm plan

Updated 2026-12-08.

`mrssm` is for multi-response race models what `rtdists` is for single-response ones: `d` and `r` functions with an analytic likelihood, following the design of `rtdists`. Two models are in, the MR-RDM and the MR-LBA. The interface is documented in `?dMRRDM` and `?dMRLBA`; what was built, how it was checked and what was found is in the commit messages. The reference for the MR-RDM is the analysis code of `choose_k`, which is not modified.

## Next

- **Stan functions.** Each model's density as Stan functions in a file users can `#include`, for stanli, cmdstanr, rstan and brms, tested against the R functions.
- **Drift rates that change between selections for the MR-LBA** (`gamma`, a drift rate per selection). Not derived yet. An LBA accumulator rises in a straight line, so what it carries past a selection is its evidence and, depending on the model, its drift rate. There are two versions to choose between; this is a sketch, and nothing in it is derived or checked.
  - *A new drift rate is drawn at each selection.* The accumulator carries only its evidence, as the diffusion does. The quadrature of `R/diffusion.R` would then apply with three LBA functions in place of the diffusion's: the density and survival from a starting value, and the distribution of the evidence reached without finishing, which for a straight line is the drift rate distribution rescaled and cut off at the threshold. A ballistic accumulator moves little in a short gap, so the fixed grid of evidence values would not resolve it; the integral would have to be over the drift rate.
  - *The accumulator keeps its drift rate for the trial*, and a selection changes only the mean it deviates from. It then carries its evidence and that deviation, and the density needs a derivation of its own. Its path is one straight piece per selection once the start and the deviation are drawn, so a closed form looks possible. The piecewise LBA (Holmes, Trueblood, & Heathcote, 2016) is the place to look first; not read for this yet.
- **Simulating drift rate rules that depend on how the race goes.** `rMRRDM()` simulates drift rates given as matrices and `gamma`. A rule that depends on which accumulators are still racing or on the earlier RTs (the logistic, normalization and time rules of `choose_k`) has a density here, through matrices, but cannot be simulated. The general way is `v` as a function of the state of the race. Not decided.

## Later

- **Estimation support, as an extension.** The goal is general support for whatever estimation method an end user, or someone building the models into their own software, wants to use. The routes, and what each needs:
  - *Tools that take an R function* (`optim`, `nlminb`, StanEstimators): these work now, with `sum(log(dMRRDM(..., silent = TRUE)))` as the log-likelihood. Speed is the thing to improve (two chains of 600 iterations on 300 trials took 209 s with finite-difference gradients). A `log` argument on the `d` functions would help.
  - *Gradients by automatic differentiation* (StanEstimators with RTMB): `rtdists::dwald()` cannot be taped by RTMB. `choose_k` has Wald functions that can, for a start at 0.
  - *Tools that take a Stan program*: the Stan functions above.
  - *EMC2* (3.4.1) defines a model as `dfun`, `pfun` and `rfun` for one accumulator plus a `log_likelihood` that calls its race likelihood, which is the split used here. Whether its data format can carry several responses per trial is not checked.
  - *Other software* (C++, Python, Julia): WienR and RWiener show the form that ports, with the math as scalar functions of plain doubles, in logs, in files that do not touch R types. That would be a rewrite of the accumulator level.
- **Release work.** A vignette, pkgdown, NEWS.md, the R-CMD-check action.

## To circle back to

- **`rtdists`: trialwise `st0` goes to the wrong trials** in `dLBA()` and `pLBA()` (and so `dRDM()`, `pRDM()`), version 0.12-0. For each response they pass the whole `st0` vector on (`st0 = list(st0)`, `R/lba.r` lines 300 and 394), where it is cut to its first elements, in place of the elements of the trials with that response. Example: 8 trials with `st0 = rep(c(0.3, 0), 4)`; the last trial (`st0 = 0`) gets 0.0869 in the vectorised call and 0.0369 when called alone. A single `st0` is not affected. Noted 2026-12-07, not fixed.
- **What `mrssm` needs and `rtdists` lacks**, which could move there:
  - samplers that return the response time of every accumulator (`rwald()` and `rlba_*()` return only the winner, so the `r` functions here draw the finishing times themselves);
  - the diffusion functions of `R/diffusion.R`;
  - a negative drift rate that can still finish. Here the MR-RDM follows `rtdists` (never finishes) unless the drift rates change, where it follows the diffusion.

## Decisions

All on 2026-12-07.

- The race level is internal; end users get model functions (`dMRRDM`, `dMRLBA`, ...).
- `rtdists` is the oracle, and its design is followed unless multi-response forces a difference. `mrssm` imports it and calls its accumulator functions.
- Build the general level first and add features as models need them.
- The general functions take drift rates. Encoding item values is an application of them, not something the package does out of the box.
- `t0` is one per trial, over all k selections; no `t0` per accumulator.
- A reset is to an exact value (0 for a full reset, a mean value, or another target).
- Estimation is an extension after the interface and core, and should not be tied to one tool.
- All the R code first, then the Stan functions.

Chosen without being asked, so open to change: a trials × selections matrix per accumulator for drift rates that change; `gamma` as a numeric argument for competition; an exact simulator in place of a stepped one; a new drift rate after a reset in the MR-LBA.

## Not in the package

- Fitting: priors, bounds, inits, MCMC wrappers, LOO, posterior predictive scoring, figures.
- The rejection models of `choose_k`. They are a special case that belongs to another project.
- Drift rate rules other than `gamma` (the logistic, normalization, capacity and time rules of `choose_k`). They are not general. Their density can still be computed here, with the drift rates of the observed selections given as matrices.
