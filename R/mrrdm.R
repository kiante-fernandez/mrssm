#' The Multi-Response Racing Diffusion Model (MR-RDM)
#'
#' Density and random generation functions for the multi-response racing
#' diffusion model, in which `k` of the response alternatives are selected in
#' order and each selection has a response time. The arguments are those of
#' the racing diffusion model in \pkg{rtdists} (see [rtdists::dRDM()]).
#'
#' @param rt matrix of RTs with one row per trial and one column per
#'   selection, in the order of the selections. A vector is taken as one
#'   selection per trial. Or for convenience also a `data.frame` with columns
#'   `rt_1`, `rt_2`, ... and `response_1`, `response_2`, ... (such as returned
#'   from `rMRRDM`), or with columns `rt` and `response` (such as returned from
#'   [rtdists::rRDM()]). A selection that was not made is `NA`, as are the
#'   selections after it (see Details).
#' @param response integer matrix with the dimensions of `rt`: the accumulator
#'   selected at each RT. Cannot contain values larger than the number of
#'   accumulators, and an accumulator can be selected only once in a trial.
#'   First response/accumulator must receive value 1, second 2, and so forth.
#'   `NA` where `rt` is. Ignored if `rt` is a `data.frame`.
#' @param n desired number of trials (scalar integer).
#' @param k number of selections in each trial (scalar integer).
#' @param A start point interval or evidence in accumulator before beginning
#'   of decision process. Start point varies from trial to trial in the
#'   interval \[0, `A`\] (uniform distribution).
#' @param b response threshold. (`b` - `A`/2) is a measure of "response
#'   caution".
#' @param t0 non-decision time or response time constant (in seconds). One
#'   value, or one value per trial. A trial has one non-decision time, which
#'   is added once to all of its RTs.
#' @param v drift rate. Mean rate of evidence accumulation within a trial.
#'   See Details for drift rates that change between selections.
#' @param s within-trial standard deviation of the evidence accumulation
#'   process (i.e., the diffusion constant), scales `A`, `b`, and `v`. Needs
#'   to be fixed to a constant in most applications. Default is 1.
#' @param st0 variability of non-decision time, such that `t0` is uniformly
#'   distributed between `t0` and `t0` + `st0`. Default is 0. Can be
#'   trialwise, and will be recycled to the number of trials. The same
#'   non-decision time is added to all RTs of a trial.
#' @param gamma strength of the competition between the accumulators that
#'   are still racing. One value, or one value per selection. Default is 0
#'   (independent accumulators).
#' @param drift_fun function that gives the drift rates of a selection from
#'   `v` and the selections made before it, for a rule of your own by which
#'   the drift rates depend on how the race goes. Default is `NULL`: the
#'   drift rates are those in `v`. See Details.
#' @param reset evidence to which the accumulators that are still racing are
#'   set after each selection: 0 for a full reset, or any other value below
#'   `b`. Given in the same way as `b`. Default is `NULL`: the accumulators
#'   are not reset and keep the evidence they have.
#' @param deadline time (in seconds, on the scale of `rt`) at which a trial
#'   with fewer selections than `rt` has columns was stopped. One value, or
#'   one value per trial. Default is `NA`: such a trial ended with its last
#'   selection. See Details.
#' @param silent logical. Should the number of accumulators used be
#'   suppressed? Default is `FALSE` which prints the number of accumulators.
#'
#' @details The MR-RDM is a race between diffusion processes, one per
#'   response alternative, as in the racing diffusion model. The first
#'   accumulator to reach its threshold is the first selection, and the others
#'   keep racing for the later selections.
#'
#'   The parameters are given as in \pkg{rtdists}. `v` is a numeric vector
#'   with one drift rate per accumulator, or a `list` with one vector per
#'   accumulator, whose elements are the drift rates of that accumulator in
#'   each trial. Its length is the number of accumulators. `A`, `b`, and `s`
#'   are a numeric vector (recycled to the number of trials) for values that
#'   all accumulators share, or a `list` of such vectors with one element per
#'   accumulator. Unlike in \pkg{rtdists}, `t0` cannot differ between the
#'   accumulators.
#'
#'   \subsection{Accumulators that a selection leaves unchanged}{
#'   With drift rates as above and `gamma = 0`, the accumulators are
#'   independent and keep racing unchanged after a selection. The density of a
#'   trial is then the product of the finishing-time densities of the selected
#'   accumulators at their RTs and of the probabilities that the other
#'   accumulators have not finished by the last RT. With one selection per
#'   trial the functions give the same values as [rtdists::dRDM()] and
#'   [rtdists::rRDM()]. As there, an accumulator with a negative drift rate
#'   never finishes.}
#'
#'   \subsection{Drift rates that change between selections}{
#'   The drift rates can change after each selection in two ways.
#'
#'   An element of the list `v` can be a matrix with one row per trial (or one
#'   row, for all trials) and one column per selection: the drift rate of
#'   that accumulator while the first, second, ... selection is being made.
#'
#'   With `gamma` different from 0, the racing accumulators compete: the
#'   drift rate of an accumulator is its drift rate in `v` minus `gamma` times
#'   the highest drift rate in `v` among the *other* accumulators that are
#'   still racing. An accumulator with no competitor left keeps its drift
#'   rate. With `gamma = 1` an accumulator is driven by how much its drift
#'   rate exceeds its best competitor's.
#'
#'   In both cases an accumulator that is still racing carries the evidence it
#'   has into the next selection. The density has no closed form and is
#'   computed by numerical integration over that evidence, which is slower.
#'   A drift rate can be negative; such an accumulator can still finish, as a
#'   diffusion does. Two selections at the same RT have no density, and `NA`
#'   is returned for such a trial with a warning.}
#'
#'   \subsection{A drift rate rule of your own}{
#'   `gamma` is one rule by which the drift rates depend on how the race
#'   goes. `drift_fun` takes any other: a function
#'   `function(v, i, racing, response, rt)` that returns the drift rates of
#'   selection `i`, as a matrix with one row per trial and one column per
#'   accumulator. It is called once for each selection, with
#'   * `v`: the drift rates in `v` for that selection, as such a matrix;
#'   * `i`: the number of the selection;
#'   * `racing`: a logical matrix like `v`, `TRUE` for the accumulators that
#'     have not been selected yet;
#'   * `response` and `rt`: the selections made before selection `i` and their
#'     RTs (non-decision time included), as matrices with one row per trial
#'     and one column per selection, `NA` from selection `i` on.
#'
#'   `dMRRDM` calls it with the observed selections and `rMRRDM` with the
#'   selections simulated so far, so one function gives a model both its
#'   density and its simulator. The rows are the trials in their order, so the
#'   function can use anything else that has one row per trial (the values of
#'   the items, for example) from where it is defined. `gamma`, if not 0, is
#'   applied to what the function returns. The accumulators are diffusions
#'   that keep their evidence, as above, or start again with `reset`.}
#'
#'   \subsection{Resetting the accumulators}{
#'   With `reset`, a selection sets the evidence of every accumulator that is
#'   still racing to the given value, so each selection is a new race that
#'   starts when the one before ends. `reset = 0` starts every race from
#'   nothing; another value (for example the mean start point `A / 2`, or a
#'   value close to `b`) lets the later selections start from there. The first
#'   selection is not affected. The density has a closed form, also when the
#'   drift rates change between selections. A selection at the same RT as the
#'   one before it is a race that ends the moment it starts, which has
#'   density 0.}
#'
#'   \subsection{Trials that stop before all selections are made}{
#'   A trial can have fewer selections than `rt` has columns; the selections
#'   it does not have are `NA`. Without a `deadline` the trial ended with its
#'   last selection (because fewer selections were asked for in it), and its
#'   density is that of the selections it has. With a `deadline` it was
#'   stopped then, while more selections could have been made (censoring):
#'   its density is multiplied by the probability that no other accumulator
#'   finished between its last selection and the deadline. A trial without
#'   any selection needs a deadline, and what is returned for it is the
#'   probability that no accumulator finished by then. `deadline` is not used
#'   for a trial that has all its selections.
#'
#'   The `r` functions have no deadline: set the RTs after it, and their
#'   responses, to `NA` in what they return. Trials that were removed from
#'   the data for being too slow (truncation) are a different case, which is
#'   not handled.}
#'
#'   \subsection{Gradients by automatic differentiation}{
#'   `dMRRDM` and [dMRrace()] can be differentiated by \pkg{RTMB}. Called
#'   with parameters of its AD type, as they are inside `RTMB::MakeADFun()`
#'   or in the function given to `StanEstimators::stan_sample()` with
#'   `grad_fun = "RTMB"`, they return a density of that type, and the
#'   gradient of what is computed from it is exact. The values are those
#'   without AD.
#'
#'   A tape is recorded once, at the parameter values of that first call,
#'   and nothing on it can be compared. Under AD, therefore:
#'   * The checks of the parameters (`b` not below `A`, `reset` below `b`)
#'     are made at those values only. Keep `t0` below the first RT of every
#'     trial while fitting, with a bound: beyond it the density is not 0 but
#'     `NaN`.
#'   * Each quadrature grid keeps the number of nodes chosen at those values.
#'     The grid itself still follows the parameters, so this changes the
#'     numerical accuracy only.
#'   * The accumulators are diffusions also when the drift rates do not
#'     change, so an accumulator with a negative drift rate can finish.
#'     (Without AD it never does then, as in \pkg{rtdists}.)
#'   * With `st0`, the average over the non-decision time is taken by a
#'     Gauss-Legendre rule with 30 nodes in place of [stats::integrate()],
#'     over the non-decision times at which the first RT of the trial is
#'     possible. `st0` can then be a parameter; keep it above 0 with a
#'     bound. Every trial with `st0` is computed 30 times, which is slow
#'     when the drift rates change.
#'   * A `drift_fun`, and the `pdf` and `cdf` given to `dMRrace`, cannot
#'     compare parameters either: no `if`, `ifelse`, `pmax` or `pmin` on them
#'     (`min` and `max` work), and `RTMB::pnorm()` in place of
#'     `stats::pnorm()`.
#'
#'   `dMRLBA` cannot be differentiated.}
#'
#' @section The likelihood:
#' The density is that of Fernandez et al. The numbered equations below are
#' theirs, with their numbers: Equations 1 to 24 of the paper and S4, S5 and
#' S19 of its supplement. What the package adds to their model (start point
#' variability, a variable non-decision time, and resets) follows them.
#'
#' \subsection{Notation and assumptions}{
#' A trial has \eqn{N} accumulators, one per response alternative, and
#' \eqn{k \le N} selections: accumulator \eqn{c_r} is selected at the decision
#' time \eqn{T_r}, with \eqn{T_1 < T_2 < \cdots < T_k}. `response` holds
#' \eqn{\mathbf{c} = (c_1, \ldots, c_k)} and `rt` the observed times
#' \eqn{RT_r = T_r + t_0}. The non-decision time \eqn{t_0} is the same for
#' every selection, so the density is evaluated at \eqn{T_r = RT_r - t_0} and
#' is 0 unless \eqn{RT_1 > t_0}. The evidence \eqn{X_j(t)} of accumulator
#' \eqn{j} starts at \eqn{X_j(0) = 0}, and the accumulator finishes when its
#' evidence first reaches the threshold \eqn{b > 0}, at the first-passage time
#' \deqn{D_j = \inf\{t > 0 : X_j(t) \ge b\}, \qquad (1)}
#' which has the density \eqn{f_j}, the distribution function \eqn{F_j} and
#' the survival function \eqn{S_j = 1 - F_j}.
#' \eqn{\mathcal{S}_r = \{c_1, \ldots, c_r\}} is the set of accumulators
#' selected by selection \eqn{r}, and \eqn{R_r} is the set of accumulators
#' still racing after it, with \eqn{R_0 = \{1, \ldots, N\}}. (The paper writes
#' \eqn{A_r} for this set; here `A` is the start point interval.)
#' \eqn{\Delta_r = T_r - T_{r-1}}, with \eqn{T_0 = 0}, is the duration of
#' selection \eqn{r}.
#'
#' There are four assumptions. A1, independence: the noise that drives each
#' accumulator is independent of the noise that drives the others. A2, no
#' reset: after a selection the other accumulators continue from the evidence
#' they have. A3, stationarity: the parameters of an accumulator do not change
#' across selections. A4, removal: a selected accumulator leaves the race.}
#'
#' \subsection{Stationary accumulation}{
#' In a race with one response, the joint density of response \eqn{i} at time
#' \eqn{t} is the density of accumulator \eqn{i} finishing at \eqn{t} times
#' the probability that no other accumulator has finished by then,
#' \deqn{p(i, t) = f_i(t) \prod_{j \ne i} S_j(t). \qquad (2)}
#' With several selections, the chain rule gives one term per selection,
#' \deqn{p(\mathbf{c}, \mathbf{T}) = p(c_1, T_1) \prod_{r=2}^{k}
#'   p(c_r, T_r \mid \mathcal{S}_{r-1}, T_{1:r-1}), \qquad (3)}
#' the first of which is a race among all \eqn{N} accumulators,
#' \deqn{p(c_1, T_1) = f_{c_1}(T_1) \prod_{j \in R_1} S_j(T_1). \qquad (4)}
#' An accumulator \eqn{j} that is still racing at the start of selection
#' \eqn{r} has not finished by \eqn{T_{r-1}}. Given that, its first-passage
#' time has the density and the survival function
#' \deqn{f_j(t \mid D_j > T_{r-1}) = \frac{f_j(t)}{S_j(T_{r-1})},
#'   \quad t > T_{r-1}, \qquad (5)}
#' \deqn{P(D_j > t \mid D_j > T_{r-1}) = \frac{S_j(t)}{S_j(T_{r-1})},
#'   \quad t \ge T_{r-1}. \qquad (6)}
#' Equation 2 for the accumulators still racing, with these two functions,
#' is the density of selection \eqn{r}:
#' \deqn{p(c_r, T_r \mid \mathcal{S}_{r-1}, T_{1:r-1}) =
#'   \frac{f_{c_r}(T_r)}{S_{c_r}(T_{r-1})}
#'   \prod_{j \in R_r} \frac{S_j(T_r)}{S_j(T_{r-1})}. \qquad (7)}
#' In the product of Equations 4 and 7 the survival terms telescope. The
#' accumulator selected at \eqn{r \ge 2} contributes
#' \eqn{S_{c_r}(T_1) \cdot S_{c_r}(T_2) / S_{c_r}(T_1) \cdots
#' S_{c_r}(T_{r-1}) / S_{c_r}(T_{r-2}) = S_{c_r}(T_{r-1})} before selection
#' \eqn{r} and \eqn{f_{c_r}(T_r) / S_{c_r}(T_{r-1})} in it, which is
#' \eqn{f_{c_r}(T_r)} in all. In the same way an accumulator that is never
#' selected contributes \eqn{S_j(T_k)}. The joint density is therefore
#' \deqn{p(\mathbf{c}, \mathbf{T}) = \prod_{r=1}^{k} f_{c_r}(T_r)
#'   \prod_{j \notin \mathcal{S}_k} S_j(T_k),
#'   \quad 0 < T_1 < \cdots < T_k, \qquad (8)}
#' the joint density of the \eqn{k} smallest of \eqn{N} independent
#' first-passage times. This is the density that `dMRRDM` returns when the
#' drift rates do not change, and the density that [dMRLBA()] returns.
#'
#' The probability of the order \eqn{(c_1, \ldots, c_k)}, at any times, is the
#' integral of Equation 8 over the times,
#' \deqn{P(c_1, \ldots, c_k) = \int_0^\infty \int_0^{T_k} \cdots \int_0^{T_2}
#'   \prod_{r=1}^{k} f_{c_r}(T_r) \prod_{j \notin \mathcal{S}_k} S_j(T_k)
#'   \, dT_1 \cdots dT_{k-1} \, dT_k, \quad (S4)}
#' and the probability of the set \eqn{\mathcal{S}_k} of selected
#' accumulators, in any order, is the sum of this over the \eqn{k!} orders of
#' the set,
#' \deqn{P(\mathcal{S}_k) = \sum_{\pi \in \mathrm{Perm}(\mathcal{S}_k)}
#'   P(c_{\pi(1)}, \ldots, c_{\pi(k)}). \qquad (S5)}
#' The package has no function for these probabilities.}
#'
#' \subsection{Nonstationary accumulation}{
#' Now the drift rate of an accumulator is constant within a selection and can
#' change when a selection is made, so A3 is given up. The survival terms no
#' longer telescope, and by A2 an accumulator that is still racing starts
#' selection \eqn{r} from the evidence it had at the end of selection
#' \eqn{r - 1}. Let \eqn{g_j(x, t \mid x_0, \theta)} be the sub-density of
#' accumulator \eqn{j}: the density of its evidence being \eqn{x} at time
#' \eqn{t} without having reached the threshold, from the start \eqn{x_0} and
#' with the parameters \eqn{\theta}. There is no lower boundary, so \eqn{x}
#' ranges over \eqn{(-\infty, b)} and
#' \deqn{S_j(t \mid x_0, \theta) = \int_{-\infty}^{b}
#'   g_j(x, t \mid x_0, \theta) \, dx. \qquad (9)}
#' At the start of selection \eqn{r}, each accumulator \eqn{j} that is still
#' racing has a distribution of evidence \eqn{p_j^{(r)}(x)} on
#' \eqn{(-\infty, b)}. Every accumulator starts selection 1 at 0, so at the
#' start of selection 2
#' \deqn{p_j^{(2)}(x) = \frac{g_j(x, \Delta_1 \mid 0, \theta_j^{(1)})}
#'   {S_j(\Delta_1 \mid 0, \theta_j^{(1)})}, \quad x < b, \qquad (10)}
#' and for \eqn{r \ge 3}, carrying the evidence through selection \eqn{r - 1}
#' and conditioning on not having finished,
#' \deqn{p_j^{(r)}(x) = \frac{\int_{-\infty}^{b}
#'   g_j(x, \Delta_{r-1} \mid x', \theta_j^{(r-1)}) \, p_j^{(r-1)}(x') \, dx'}
#'   {\int_{-\infty}^{b} S_j(\Delta_{r-1} \mid x', \theta_j^{(r-1)}) \,
#'   p_j^{(r-1)}(x') \, dx'}, \quad x < b. \qquad (11)}
#' Averaging over this evidence gives the effective first-passage density and
#' survival function of selection \eqn{r},
#' \deqn{\widetilde{f}_j^{(r)}(\Delta_r) = \int_{-\infty}^{b}
#'   f_j(\Delta_r \mid x, \theta_j^{(r)}) \, p_j^{(r)}(x) \, dx, \qquad (12)}
#' \deqn{\widetilde{S}_j^{(r)}(\Delta_r) = \int_{-\infty}^{b}
#'   S_j(\Delta_r \mid x, \theta_j^{(r)}) \, p_j^{(r)}(x) \, dx, \qquad (13)}
#' where \eqn{f_j(\cdot \mid x, \theta)} and \eqn{S_j(\cdot \mid x, \theta)}
#' are those of an accumulator that starts at \eqn{x}; for \eqn{r = 1} they
#' are those of the start at 0. The denominator of Equation 11 is
#' \eqn{\widetilde{S}_j^{(r-1)}(\Delta_{r-1})}. The density of selection
#' \eqn{r} has the form of the stationary case with the effective functions,
#' \deqn{p(c_r, T_r \mid \mathcal{S}_{r-1}, T_{1:r-1}) =
#'   \widetilde{f}_{c_r}^{(r)}(\Delta_r)
#'   \prod_{j \in R_r} \widetilde{S}_j^{(r)}(\Delta_r), \qquad (14)}
#' and the joint density is
#' \deqn{p(\mathbf{c}, \mathbf{T}) = \prod_{r=1}^{k} \left[
#'   \widetilde{f}_{c_r}^{(r)}(\Delta_r)
#'   \prod_{j \in R_r} \widetilde{S}_j^{(r)}(\Delta_r) \right]. \qquad (15)}
#' This is the density that `dMRRDM` returns when the drift rates change.}
#'
#' \subsection{The racing diffusion model}{
#' Each accumulator is a Wiener process with the drift rate \eqn{\mu_j} and
#' the diffusion coefficient \eqn{\sigma} (the argument `s`),
#' \deqn{dX_j(t) = \mu_j \, dt + \sigma \, dW_j(t), \quad X_j(0) = 0,
#'   \qquad (16)}
#' with \eqn{\mu_j > 0}. Its first-passage time has the Wald density
#' \deqn{f_j(t) = \frac{b}{\sqrt{2 \pi \sigma^2 t^3}}
#'   \exp\left( -\frac{(b - \mu_j t)^2}{2 \sigma^2 t} \right),
#'   \quad t > 0, \qquad (17)}
#' and the distribution function
#' \deqn{F_j(t) = \Phi\left( \frac{\mu_j t - b}{\sigma \sqrt{t}} \right) +
#'   \exp\left( \frac{2 \mu_j b}{\sigma^2} \right)
#'   \Phi\left( -\frac{\mu_j t + b}{\sigma \sqrt{t}} \right), \qquad (18)}
#' where \eqn{\Phi} is the standard normal distribution function. With drift
#' rates that do not change, Equation 8 is then
#' \deqn{p(\mathbf{c}, \mathbf{T}) = \prod_{r=1}^{k}
#'   \frac{b}{\sqrt{2 \pi \sigma^2 T_r^3}}
#'   \exp\left( -\frac{(b - \mu_{c_r} T_r)^2}{2 \sigma^2 T_r} \right)
#'   \prod_{j \notin \mathcal{S}_k} S_j(T_k), \qquad (19)}
#' with \eqn{S_j(T_k) = 1 - F_j(T_k)} from Equation 18, and the log-likelihood
#' of the parameters \eqn{\theta} for \eqn{n} trials, indexed by \eqn{i}, is
#' \deqn{\ell(\theta) = \sum_{i=1}^{n} \left[ \sum_{r=1}^{k}
#'   \log f_{c_r^{(i)}}(T_r^{(i)}) +
#'   \sum_{j \notin \mathcal{S}_k^{(i)}} \log S_j(T_k^{(i)}) \right],
#'   \qquad (20)}
#' which is `sum(log(dMRRDM(...)))`.
#'
#' When the drift rates change, the sub-density is needed. For a Wiener
#' process with the drift rate \eqn{\mu} that starts at \eqn{x_0 < b}, the
#' density of the evidence that has not reached \eqn{b} is
#' \deqn{g(x, t \mid x_0, \mu) = \frac{1}{\sigma \sqrt{2 \pi t}} \left[
#'   \exp\left( -\frac{(x - x_0 - \mu t)^2}{2 \sigma^2 t} \right) \right.}
#' \deqn{\left. - \exp\left( \frac{2 \mu (b - x_0)}{\sigma^2} \right)
#'   \exp\left( -\frac{(x - 2b + x_0 - \mu t)^2}{2 \sigma^2 t} \right)
#'   \right] \qquad (21)}
#' for \eqn{x < b} and \eqn{t > 0}. The effective functions of selection
#' \eqn{r} (Equations 12 and 13) use the density and the distribution function
#' of a process that starts at \eqn{x}, with the drift rate
#' \eqn{\mu_j^{(r)}} and the distance \eqn{b - x} to go:
#' \deqn{f_j(\Delta_r \mid x, \mu_j^{(r)}) =
#'   \frac{b - x}{\sqrt{2 \pi \sigma^2 \Delta_r^3}}
#'   \exp\left( -\frac{(b - x - \mu_j^{(r)} \Delta_r)^2}
#'   {2 \sigma^2 \Delta_r} \right), \qquad (22)}
#' \deqn{F_j(\Delta_r \mid x, \mu_j^{(r)}) =
#'   \Phi\left( \frac{\mu_j^{(r)} \Delta_r - (b - x)}
#'   {\sigma \sqrt{\Delta_r}} \right)}
#' \deqn{+ \exp\left( \frac{2 \mu_j^{(r)} (b - x)}{\sigma^2} \right)
#'   \Phi\left( -\frac{\mu_j^{(r)} \Delta_r + (b - x)}
#'   {\sigma \sqrt{\Delta_r}} \right). \qquad (23)}
#' Equations 21 to 23 hold for a drift rate of either sign. The joint density
#' is Equation 15, with the integrals of Equations 11 to 13 computed by
#' Gauss-Legendre quadrature.
#'
#' The evidence of an accumulator that has not finished can be anywhere below
#' \eqn{b}, so the quadrature needs a range. Here the range follows each
#' accumulator: after a selection of duration \eqn{\Delta} with the drift
#' rate \eqn{\mu}, evidence that was between \eqn{l} and \eqn{u} is between
#' \eqn{\min(l + \mu \Delta, b) - 8 \sigma \sqrt{\Delta}} and
#' \eqn{\min(b, u + \mu \Delta + 8 \sigma \sqrt{\Delta})}, up to a normal tail
#' beyond 8 standard deviations; the trial starts with \eqn{l = 0} and
#' \eqn{u = A}. The number of nodes on a range is 3 for each standard
#' deviation \eqn{\sigma \sqrt{\Delta}} of the shorter of the two selections
#' next to it, and at least 20 and at most 400. With 400 nodes the density is
#' no longer exact when two selections are less than about 1 ms apart. The
#' fits in the paper used a fixed range instead, 100 nodes on
#' \eqn{[-10 \sigma, b)}, which loses the probability of an accumulator whose
#' evidence falls below \eqn{-10 \sigma} (a strongly negative drift rate over
#' a long trial) and is too coarse for selections a few hundredths of a
#' second apart.}
#'
#' \subsection{Drift rates and competition}{
#' Let \eqn{\nu_j^{(r)}} be the drift rate given in `v` for accumulator
#' \eqn{j} in selection \eqn{r}, and \eqn{\gamma_r} the value of `gamma` for
#' that selection. The drift rate of the accumulator is
#' \deqn{\mu_j^{(r)} = \nu_j^{(r)} - \gamma_r
#'   \max_{i \in R_{r-1} \setminus \{j\}} \nu_i^{(r)},}
#' and \eqn{\mu_j^{(r)} = \nu_j^{(r)}} for an accumulator with no competitor
#' left. In the paper the drift rate given is proportional to the value of the
#' item, \eqn{\nu_j^{(r)} = v_r \cdot \mathrm{val}_j}, where \eqn{v_r > 0} is
#' the drift rate per unit of value at selection \eqn{r}, so that
#' \deqn{\mu_j^{(r)} = v_r \cdot (\mathrm{val}_j - \gamma m_j^{(r)}), \quad
#'   m_j^{(r)} = \max_{i \in R_{r-1} \setminus \{j\}} \mathrm{val}_i,
#'   \qquad (24)}
#' where \eqn{m_j^{(r)}} is the value of the best competitor of \eqn{j} among
#' the items still racing at the start of selection \eqn{r}. With
#' \eqn{\gamma = 0} the accumulators are independent. With \eqn{\gamma = 1}
#' the drift rate is proportional to the advantage of the item over its best
#' competitor, and only the best item still racing has a positive drift rate.
#' An item worth less than \eqn{\gamma m_j^{(r)}} has a negative drift rate
#' and moves away from the threshold. With one \eqn{\gamma_r} per selection,
#' \deqn{\mu_j^{(r)} = v_r \cdot (\mathrm{val}_j - \gamma_r m_j^{(r)}).
#'   \qquad (S19)}
#'
#' With \eqn{\gamma \ne 0} the drift rates change at every selection, also
#' when the \eqn{\nu_j^{(r)}} do not: when the best competitor of \eqn{j} is
#' selected, \eqn{m_j} goes down and the drift rate of \eqn{j} goes up. The
#' density is then always Equation 15. It still factors as in Equation 15
#' because, within a selection, the drift rates are fixed by the parameters
#' and by the selections observed before it, not by the evidence of the other
#' accumulators. The noise of the accumulators is independent, and A1 holds.}
#'
#' \subsection{Additions in this package}{
#' *Start point variability.* With `A` > 0 the evidence of an accumulator at
#' the start of the trial is uniform in \eqn{[0, A]} instead of 0. When the
#' drift rates do not change, \eqn{f_j} and \eqn{F_j} in Equation 8 are the
#' density and the distribution function of the Wald with a uniform start
#' (Tillman et al., 2020), computed by [rtdists::dwald()] and
#' [rtdists::pwald()]. When they change, only the first selection is
#' affected: \eqn{f_j}, \eqn{S_j} and \eqn{g_j} from the start 0, in Equations
#' 10, 12 and 13, are replaced by their averages over the start,
#' \deqn{\bar{f}_j(t) = \frac{1}{A} \int_0^A f_j(t \mid x_0, \mu) \, dx_0,
#'   \quad \bar{S}_j(t) = \frac{1}{A} \int_0^A S_j(t \mid x_0, \mu) \, dx_0,}
#' \deqn{\bar{g}_j(x, t) = \frac{1}{A} \int_0^A g(x, t \mid x_0, \mu)
#'   \, dx_0.}
#' The first and the third have closed forms. With \eqn{\phi} the standard
#' normal density and \eqn{z_d = (d - \mu t) / (\sigma \sqrt{t})},
#' \deqn{\bar{f}_j(t) = \frac{1}{A} \left[
#'   \mu \left\{ \Phi(z_b) - \Phi(z_{b-A}) \right\} +
#'   \frac{\sigma}{\sqrt{t}} \left\{ \phi(z_{b-A}) - \phi(z_b) \right\}
#'   \right],}
#' \deqn{\bar{g}_j(x, t) = \frac{1}{A} \left[
#'   \Phi\left( \frac{x - \mu t}{\sigma \sqrt{t}} \right) -
#'   \Phi\left( \frac{x - A - \mu t}{\sigma \sqrt{t}} \right) \right.}
#' \deqn{\left. - \exp\left( \frac{2 \mu (x - b)}{\sigma^2} \right) \left\{
#'   \Phi\left( \frac{x - 2b + \mu t + A}{\sigma \sqrt{t}} \right) -
#'   \Phi\left( \frac{x - 2b + \mu t}{\sigma \sqrt{t}} \right)
#'   \right\} \right].}
#' \eqn{\bar{S}_j(t)} is computed by Gauss-Legendre quadrature with 100
#' nodes, because its closed form divides by the drift rate and is inaccurate
#' for a drift rate near 0.
#'
#' *Variability of the non-decision time.* With `st0` > 0 the non-decision
#' time of a trial is uniform in \eqn{[t_0, t_0 + \mathrm{st}_0]}, and the
#' density is averaged over it,
#' \deqn{p(\mathbf{c}, \mathbf{RT}) = \frac{1}{\mathrm{st}_0}
#'   \int_0^{\mathrm{st}_0} p(\mathbf{c}, \mathbf{RT} - t_0 - u) \, du,}
#' where the density on the right is the one above, of the decision times. The
#' integral is computed with [stats::integrate()], as in \pkg{rtdists}.
#'
#' *Resets.* With `reset`, A2 is replaced: a selection sets the evidence of
#' every accumulator \eqn{j} that is still racing to \eqn{\rho_j}, the value
#' of `reset`, so that each selection is a new race. The distribution of
#' evidence in Equation 15 is then a known value, and
#' \deqn{p(\mathbf{c}, \mathbf{T}) = \prod_{r=1}^{k} \left[
#'   f_{c_r}(\Delta_r \mid x_{c_r}^{(r)}, \mu_{c_r}^{(r)})
#'   \prod_{j \in R_r} S_j(\Delta_r \mid x_j^{(r)}, \mu_j^{(r)}) \right],}
#' where \eqn{x_j^{(r)} = \rho_j} for \eqn{r \ge 2}, so that the functions
#' are Equations 22 and 23 with \eqn{x = \rho_j}, and for \eqn{r = 1} the
#' functions are those of the start of the trial (0, or uniform in
#' \eqn{[0, A]}). No integral over the evidence is needed.
#'
#' *A deadline.* A trial that is stopped at the decision time \eqn{T_d},
#' after \eqn{m < k} selections, adds to the selections it has the event that
#' no accumulator in \eqn{R_m} finishes in \eqn{(T_m, T_d]}. In Equation 8
#' the survival functions are then evaluated at \eqn{T_d} in place of the
#' last decision time,
#' \deqn{p(\mathbf{c}, \mathbf{T}) = \prod_{r=1}^{m} f_{c_r}(T_r)
#'   \prod_{j \in R_m} S_j(T_d).}
#' In Equation 15, and with resets, there is one more selection of the
#' duration \eqn{T_d - T_m} that has the survival functions of the
#' accumulators in \eqn{R_m} and no density of a selected accumulator; its
#' drift rates are those of selection \eqn{m + 1}.}
#'
#' \subsection{Random generation}{
#' `rMRRDM` draws the finishing times themselves and takes no steps in time.
#' From the evidence \eqn{x}, an accumulator with the drift rate \eqn{\mu}
#' reaches \eqn{b} after an inverse Gaussian time with the mean
#' \eqn{(b - x) / |\mu|} and the shape \eqn{(b - x)^2 / \sigma^2}. An
#' accumulator with \eqn{\mu < 0} reaches \eqn{b} at all only with
#' probability \eqn{\exp(2 \mu (b - x) / \sigma^2)} when the drift rates
#' change, and never when they do not (as in \pkg{rtdists}). When the drift
#' rates change, the evidence \eqn{x'} of an accumulator that is still racing
#' after a selection of duration \eqn{\Delta} is drawn from the normal
#' distribution with the mean \eqn{x + \mu \Delta} and the variance
#' \eqn{\sigma^2 \Delta}, and is kept with probability
#' \eqn{1 - \exp(-2 (b - x)(b - x') / (\sigma^2 \Delta))}, the probability
#' that a path between \eqn{x} and \eqn{x'} stayed below \eqn{b}; otherwise
#' it is drawn again.}
#'
#' @return `dMRRDM` returns the density of each trial (a vector with one
#'   element per row of `rt`); for a trial that a `deadline` stopped, the
#'   density of its selections times the probability of no further selection
#'   by the deadline. `rMRRDM` returns a `data.frame` with one row
#'   per trial and columns `rt_1`, ..., `rt_k` and `response_1`, ...,
#'   `response_k`. A selection that never happens (possible only with negative
#'   drift rates) is `NA`.
#'
#' @references
#' Fernandez, K. A., Callaway, F., Karmarkar, U. R., & Krajbich, I. A
#' multi-response sequential sampling model of the order and timing of
#' selections. Manuscript.
#'
#' Tillman, G., Van Zandt, T., & Logan, G. D. (2020). Sequential sampling
#' models without random between-trial variability: The racing diffusion model
#' of speeded decision making. *Psychonomic Bulletin & Review*, 27(5),
#' 911-936. \doi{10.3758/s13423-020-01719-6}
#'
#' @seealso [rtdists::dRDM()] for the racing diffusion model with one response
#'   per trial, [dMRLBA()] for the multi-response LBA, and [dMRrace()] for a
#'   race between accumulators of your own.
#'
#' @examples
#' ## generate random MR-RDM data: 3 of 4 accumulators are selected per trial
#' v <- c(2.4, 1.6, 1.2, 0.8)
#' rt1 <- rMRRDM(500, k = 3, A = 0.5, b = 1, t0 = 0.5, v = v)
#' head(rt1)
#' prop.table(table(rt1$response_1))
#'
#' # original parameters have 'high' log-likelihood:
#' sum(log(dMRRDM(as.matrix(rt1[1:3]), as.matrix(rt1[4:6]),
#'                A = 0.5, b = 1, t0 = 0.5, v = v)))
#'
#' # data can also be passed as data.frame:
#' sum(log(dMRRDM(rt1, A = 0.5, b = 1, t0 = 0.5, v = v)))
#'
#' # with one selection per trial the model is the RDM of rtdists:
#' rt2 <- rMRRDM(500, k = 1, A = 0.5, b = 1, t0 = 0.5, v = c(2.4, 1.6))
#' all.equal(
#'   dMRRDM(rt2, A = 0.5, b = 1, t0 = 0.5, v = c(2.4, 1.6), silent = TRUE),
#'   rtdists::dRDM(rt2$rt_1, rt2$response_1, A = 0.5, b = 1, t0 = 0.5,
#'                 v = c(2.4, 1.6), silent = TRUE)
#' )
#'
#' ## an application: choosing 2 of 4 items whose values differ between trials
#' values <- matrix(runif(100 * 4), 100, 4)
#'
#' # the drift rate of an item is 3 times its value:
#' # a list with one vector of trialwise drift rates per accumulator
#' v <- lapply(1:4, function(i) 3 * values[, i])
#' rt3 <- rMRRDM(100, k = 2, A = 0, b = 1.5, t0 = 0.2, v = v)
#' sum(log(dMRRDM(rt3, A = 0, b = 1.5, t0 = 0.2, v = v, silent = TRUE)))
#'
#' # a scaler of 3 for the first selection and 2 for the second:
#' # a list with one trials x selections matrix per accumulator
#' v <- lapply(1:4, function(i) outer(values[, i], c(3, 2)))
#' rt4 <- rMRRDM(100, k = 2, A = 0, b = 1.5, t0 = 0.2, v = v)
#' sum(log(dMRRDM(rt4, A = 0, b = 1.5, t0 = 0.2, v = v, silent = TRUE)))
#'
#' # and the items that are still racing compete:
#' rt5 <- rMRRDM(100, k = 2, A = 0, b = 1.5, t0 = 0.2, v = v, gamma = 0.5)
#' sum(log(dMRRDM(rt5, A = 0, b = 1.5, t0 = 0.2, v = v, gamma = 0.5,
#'                silent = TRUE)))
#'
#' # and the items that are still racing start again from 0.5 after each
#' # selection:
#' rt6 <- rMRRDM(100, k = 2, A = 0, b = 1.5, t0 = 0.2, v = v, gamma = 0.5,
#'               reset = 0.5)
#' sum(log(dMRRDM(rt6, A = 0, b = 1.5, t0 = 0.2, v = v, gamma = 0.5,
#'                reset = 0.5, silent = TRUE)))
#'
#' ## a drift rate rule of your own: the drift rate of an item is its value
#' ## divided by 0.5 plus the summed value of the items still racing, times 3
#' v <- lapply(1:4, function(i) values[, i])
#' normalize <- function(v, i, racing, response, rt) {
#'   3 * v / (0.5 + rowSums(v * racing))
#' }
#' rt7 <- rMRRDM(100, k = 2, A = 0, b = 1.5, t0 = 0.2, v = v,
#'               drift_fun = normalize)
#' sum(log(dMRRDM(rt7, A = 0, b = 1.5, t0 = 0.2, v = v, drift_fun = normalize,
#'                silent = TRUE)))
#'
#' ## gradients by automatic differentiation, with RTMB
#' if (requireNamespace("RTMB", quietly = TRUE)) {
#'   # scalers for the two selections, gamma, b and t0
#'   nll <- function(p) {
#'     v <- lapply(1:4, function(i) outer(values[, i], p[1:2]))
#'     -sum(log(dMRRDM(rt5, A = 0, b = p[4], t0 = p[5], v = v, gamma = p[3],
#'                     silent = TRUE)))
#'   }
#'   obj <- RTMB::MakeADFun(function(par) nll(par$p),
#'                          list(p = c(3, 2, 0.5, 1.5, 0.2)), silent = TRUE)
#'   obj$gr()
#'   nlminb(obj$par, obj$fn, obj$gr, lower = c(0.1, 0.1, 0, 0.1, 0),
#'          upper = c(10, 10, 1, 5, min(rt5$rt_1) - 0.01))$par
#' }
#'
#' ## trials that were stopped 1.5 s after they began: the selections after
#' ## that were not made
#' rt8 <- as.matrix(rt7[c("rt_1", "rt_2")])
#' response8 <- as.matrix(rt7[c("response_1", "response_2")])
#' response8[rt8 > 1.5] <- NA
#' rt8[rt8 > 1.5] <- NA
#' sum(log(dMRRDM(rt8, response8, A = 0, b = 1.5, t0 = 0.2, v = v,
#'                drift_fun = normalize, deadline = 1.5, silent = TRUE)))
#'
#' @name MRRDM
NULL

# Do the drift rates change between selections?
changing <- function(v, gamma, drift_fun) {
  if (!is.numeric(gamma) || anyNA(value_of(gamma))) {
    stop("gamma needs to be one value, or one value per selection.",
         call. = FALSE)
  }
  # more than one gamma goes where its length is checked
  !is.null(drift_fun) || is_ad(gamma) || length(gamma) > 1 ||
    any(gamma != 0) || (is.list(v) && any(vapply(v, is.matrix, NA)))
}

#' @rdname MRRDM
#' @export
dMRRDM <- function(rt, response, A, b, t0, v, s = 1, st0 = 0, gamma = 0,
                   drift_fun = NULL, reset = NULL, deadline = NA,
                   silent = FALSE) {
  if (changing(v, gamma, drift_fun)) {
    return(diffusion_race(rt, response, A = A, b = b, t0 = t0, v = v, s = s,
                          st0 = st0, gamma = gamma, drift_fun = drift_fun,
                          reset = reset, deadline = deadline,
                          silent = silent))
  }
  pars <- list(A = A, b = b, t0 = t0, v = v, s = s)
  # rtdists cannot be taped; under AD the accumulators are those of the
  # changing-drift case, where a negative drift rate can finish
  ad <- any_ad(pars, st0, reset)
  mr_race(rt, response, pars = pars, drift = "v",
          pdf = if (ad) with_s(diffusion_pdf) else rtdists::dwald,
          cdf = if (ad) with_s(diffusion_cdf) else rtdists::pwald,
          st0 = st0, reset = reset, deadline = deadline, silent = silent)
}

#' @rdname MRRDM
#' @export
rMRRDM <- function(n, k, A, b, t0, v, s = 1, st0 = 0, gamma = 0,
                   drift_fun = NULL, reset = NULL, silent = FALSE) {
  if (changing(v, gamma, drift_fun)) {
    return(r_diffusion_race(n, k, A = A, b = b, t0 = t0, v = v, s = s,
                            st0 = st0, gamma = gamma, drift_fun = drift_fun,
                            reset = reset, silent = silent))
  }
  pars <- race_pars(list(A = A, b = b, t0 = t0, v = v, s = s), drift = "v",
                    nn = n, silent = silent)
  # start uniform in [0, A] (or at start), then inverse Gaussian to b
  draw <- function(start = stats::runif(length(pars$A), 0, pars$A)) {
    distance <- (pars$b - start) / pars$s
    drift <- pars$v / pars$s
    finish <- statmod::rinvgauss(length(distance),
                                 mean = distance / abs(drift),
                                 shape = distance^2)
    # as in rtdists, a negative drift rate never finishes
    finish[drift < 0] <- Inf
    matrix(finish, n)
  }
  race_sim(n, k, pars, draw, st0, reset)
}
