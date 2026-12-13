# mrssm (development version)

- `dMRLBA()` computes the density and the survival function of an LBA accumulator itself, in place of calling `rtdists`, whose functions were wrong in four cases that reached `dMRLBA()`: without `posdrift`, a start interval of 0 (which is also every race after the first with `reset`); a Fréchet drift rate at long times, where an accumulator that was sure to have finished counted as not finished; `A` equal to `b` with a gamma or Fréchet drift rate; and `robust = TRUE`. `args.dist` now takes `posdrift` only. `rtdists` is no longer imported (it is suggested, for the tests), and `gsl` is.
- `dMRLBA()` and `rMRLBA()`: the mean drift rates can change between selections, in the three ways of `dMRRDM()` (a mean drift rate per selection, competition through `gamma`, or a rule of the user's own through `drift_fun`), for normal drift rates. An accumulator keeps its drift rate deviation for the trial and a selection changes only the mean, so the density has a closed form and needs no numerical integration. With `reset`, `gamma` and `drift_fun` give the mean of the drift rate drawn for each selection, and `rMRLBA()` takes parameters per selection.

# mrssm 0.1.0

First release.

- `dMRRDM()` and `rMRRDM()`: the multi-response racing diffusion model. Drift rates can change between selections (a drift rate per selection, competition through `gamma`, or a rule of the user's own through `drift_fun`), the accumulators can start again after each selection (`reset`), and the non-decision time can vary (`st0`).
- `dMRLBA()` and `rMRLBA()`: the multi-response linear ballistic accumulator, with the drift rate distributions of `rtdists`.
- `dMRrace()`: the density of a multi-response race for an accumulator of the user's own.
- Trials can have fewer selections than others (`NA`), and a `deadline` at which a trial was stopped.
- `dMRRDM()` and `dMRrace()` can be differentiated by `RTMB`, for estimation with gradients.
- A negative drift rate in the MR-RDM can still finish, as a diffusion does: with probability exp(2vb/s²) from a start at 0.
- With one selection per trial the functions give the values of `rtdists::dRDM()` and `rtdists::dLBA()`, for drift rates of 0 or above in the MR-RDM.
