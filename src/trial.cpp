// The changing-drift density of the MR-RDM for plain numbers: the same
// recursion as diffusion_trial() in R/diffusion.R, which stays the reference
// and is what RTMB records. A test keeps the two equal.
#include <Rcpp.h>
#include <cmath>
#include <map>
#include <vector>
using namespace Rcpp;

static inline double pnorm_std(double z, bool log_p = false) {
  return R::pnorm(z, 0.0, 1.0, 1, log_p);
}

static inline double dnorm_std(double z) {
  return R::dnorm(z, 0.0, 1.0, 0);
}

// First passage from x0 to b at time t, for a drift of either sign.
static inline double pdf_from(double t, double x0, double b, double v) {
  double d = b - x0, e = d - v * t;
  return d / std::sqrt(2.0 * M_PI * t * t * t) * std::exp(-e * e / (2.0 * t));
}

static inline double surv_from(double t, double x0, double b, double v) {
  double d = b - x0, st = std::sqrt(t);
  return pnorm_std((d - v * t) / st) -
    std::exp(2.0 * v * d + pnorm_std(-(d + v * t) / st, true));
}

// Position at time t of a diffusion from x0 that has not reached b.
static inline double position(double x, double t, double x0, double b,
                              double v) {
  double z1 = x - x0 - v * t, z2 = x - 2.0 * b + x0 - v * t;
  return (std::exp(-z1 * z1 / (2.0 * t)) -
          std::exp(2.0 * v * (b - x0) - z2 * z2 / (2.0 * t))) /
    std::sqrt(2.0 * M_PI * t);
}

// Gauss-Legendre nodes and weights on [0, 1], kept for each n.
struct Rule {
  std::vector<double> nodes, weights;
};

static const Rule& legendre(int n) {
  static std::map<int, Rule> rules;
  std::map<int, Rule>::iterator found = rules.find(n);
  if (found != rules.end()) return found->second;
  Rule rule;
  rule.nodes.resize(n);
  rule.weights.resize(n);
  for (int i = 0; i < (n + 1) / 2; ++i) {
    // Newton's method on the Legendre polynomial of degree n
    double z = std::cos(M_PI * (i + 0.75) / (n + 0.5)), slope = 1.0;
    for (int iteration = 0; iteration < 100; ++iteration) {
      double p1 = 1.0, p2 = 0.0;
      for (int j = 1; j <= n; ++j) {
        double p3 = p2;
        p2 = p1;
        p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
      }
      slope = n * (z * p1 - p2) / (z * z - 1.0);
      double step = p1 / slope;
      z -= step;
      if (std::fabs(step) < 1e-15) break;
    }
    double weight = 1.0 / ((1.0 - z * z) * slope * slope);
    rule.nodes[i] = (1.0 - z) / 2.0;
    rule.nodes[n - 1 - i] = (1.0 + z) / 2.0;
    rule.weights[i] = rule.weights[n - 1 - i] = weight;
  }
  return rules[n] = rule;
}

// The three functions above for a start uniform in [0, A].
static inline bool no_interval(double A) {
  return A < 2e-10;
}

static double pdf_start(double t, double A, double b, double v) {
  if (no_interval(A)) return pdf_from(t, 0.0, b, v);
  double st = std::sqrt(t), zb = (b - v * t) / st, za = (b - A - v * t) / st;
  double out = (v * (pnorm_std(zb) - pnorm_std(za)) +
                (dnorm_std(za) - dnorm_std(zb)) / st) / A;
  return out > 0.0 ? out : 0.0;
}

static double surv_start(double t, double A, double b, double v,
                         const Rule& rule) {
  if (no_interval(A)) return surv_from(t, 0.0, b, v);
  double out = 0.0;
  for (size_t q = 0; q < rule.nodes.size(); ++q) {
    out += rule.weights[q] * surv_from(t, A * rule.nodes[q], b, v);
  }
  return out;
}

static double position_start(double x, double t, double A, double b,
                             double v) {
  if (no_interval(A)) {
    double sd = std::sqrt(t);
    return (dnorm_std((x - v * t) / sd) -
            std::exp(2.0 * v * b) * dnorm_std((x - 2.0 * b - v * t) / sd)) / sd;
  }
  double st = std::sqrt(t);
  double upper = pnorm_std((x - 2.0 * b + v * t + A) / st, true);
  double lower = pnorm_std((x - 2.0 * b + v * t) / st, true);
  double image = std::exp(2.0 * v * (x - b) + upper +
                          std::log1p(-std::exp(lower - upper)));
  return (pnorm_std((x - v * t) / st) - pnorm_std((x - A - v * t) / st) -
          image) / A;
}

// Density of each trial. time has the decision times of the selections and,
// in its last column, when the trial stopped; a censored trial has one more
// step, to that time, in which no accumulator finished. drift is trials x
// accumulators x selections.
// [[Rcpp::export]]
NumericVector diffusion_trials(NumericMatrix time, IntegerMatrix response,
                               IntegerVector made, LogicalVector censored,
                               NumericVector drift, NumericMatrix A,
                               NumericMatrix b, double reach, double per_sd,
                               IntegerVector node_limits, int start_nodes) {
  int n = time.nrow(), k = time.ncol() - 1, n_v = b.ncol();
  const Rule& start_rule = legendre(start_nodes);
  NumericVector out(n);
  // evidence of each racing accumulator: an interval, nodes x and weights p
  std::vector<std::vector<double> > x(n_v), p(n_v);
  std::vector<double> lo(n_v), hi(n_v), gap(k + 1), new_x, new_p;
  std::vector<char> racing(n_v);
  for (int row = 0; row < n; ++row) {
    int steps = made[row] + (censored[row] ? 1 : 0);
    for (int i = 0; i < steps; ++i) {
      double until = time(row, i < made[row] ? i : k);
      gap[i] = i == 0 ? until : until - time(row, i - 1);
    }
    if (!(gap[0] > 0.0)) {
      // before the accumulators start: no selection can be made
      out[row] = made[row] == 0 ? 1.0 : 0.0;
      continue;
    }
    for (int j = 0; j < n_v; ++j) {
      racing[j] = 1;
      lo[j] = 0.0;
      hi[j] = A(row, j);
    }
    double density = 1.0;
    bool stop = false;
    for (int i = 0; i < steps && !stop; ++i) {
      double t = gap[i], st = std::sqrt(t);
      const double* v = &drift[row + n * n_v * i];  // v[n * j]: accumulator j
      if (i < made[row]) {
        int acc = response(row, i) - 1;
        double value = 0.0;
        if (i == 0) {
          value = pdf_start(t, A(row, acc), b(row, acc), v[n * acc]);
        } else {
          for (size_t q = 0; q < x[acc].size(); ++q) {
            value += p[acc][q] * pdf_from(t, x[acc][q], b(row, acc),
                                          v[n * acc]);
          }
        }
        density *= value;
        racing[acc] = 0;
      }
      for (int j = 0; j < n_v; ++j) {
        if (!racing[j]) continue;
        double bj = b(row, j), vj = v[n * j], surv = 0.0;
        size_t m = x[j].size();
        if (i == 0) {
          surv = surv_start(t, A(row, j), bj, vj, start_rule);
        } else {
          for (size_t q = 0; q < m; ++q) {
            surv += p[j][q] * surv_from(t, x[j][q], bj, vj);
          }
        }
        density *= surv;
        if (!R_finite(density) || density <= 0.0) {
          if (density < 0.0) density = 0.0;
          stop = true;
          break;
        }
        if (i == steps - 1) continue;
        lo[j] = std::min(lo[j] + vj * t, bj) - reach * st;
        hi[j] = std::min(bj, hi[j] + vj * t + reach * st);
        double width = hi[j] - lo[j];
        double wanted = std::ceil(per_sd * width /
                                  std::sqrt(std::min(t, gap[i + 1])));
        int count = node_limits[0];
        if (wanted >= node_limits[1]) {
          count = node_limits[1];
        } else if (wanted > node_limits[0]) {
          count = (int) wanted;
        }
        const Rule& rule = legendre(count);
        new_x.resize(count);
        new_p.resize(count);
        for (int q = 0; q < count; ++q) {
          double at = lo[j] + width * rule.nodes[q], moved = 0.0;
          if (i == 0) {
            moved = position_start(at, t, A(row, j), bj, vj);
          } else {
            for (size_t from = 0; from < m; ++from) {
              moved += position(at, t, x[j][from], bj, vj) * p[j][from];
            }
          }
          new_x[q] = at;
          new_p[q] = width * rule.weights[q] * moved / surv;
        }
        x[j] = new_x;
        p[j] = new_p;
      }
    }
    out[row] = density;
  }
  return out;
}
