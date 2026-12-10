# mrssm 0.1.0

First release.

- `dMRRDM()` and `rMRRDM()`: the multi-response racing diffusion model. Drift rates can change between selections (a drift rate per selection, competition through `gamma`, or a rule of the user's own through `drift_fun`), the accumulators can start again after each selection (`reset`), and the non-decision time can vary (`st0`).
- `dMRLBA()` and `rMRLBA()`: the multi-response linear ballistic accumulator, with the drift rate distributions of `rtdists`.
- `dMRrace()`: the density of a multi-response race for an accumulator of the user's own.
- Trials can have fewer selections than others (`NA`), and a `deadline` at which a trial was stopped.
- `dMRRDM()` and `dMRrace()` can be differentiated by `RTMB`, for estimation with gradients.
- A negative drift rate in the MR-RDM can still finish, as a diffusion does: with probability exp(2vb/s²) from a start at 0.
- With one selection per trial the functions give the values of `rtdists::dRDM()` and `rtdists::dLBA()`, for drift rates of 0 or above in the MR-RDM.
