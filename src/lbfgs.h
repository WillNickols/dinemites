// Limited-memory BFGS minimization with a Wolfe line search, following Stan's L-BFGS optimizer (see NOTICE): the same
// steps, line search, and convergence tests with CmdStan's default settings. func(x, f, g) sets the objective f and
// its gradient g at x and returns false if either is not finite.
#ifndef DINEMITES_LBFGS_H
#define DINEMITES_LBFGS_H

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <deque>
#include <limits>
#include <string>
#include <vector>

namespace lbfgs {

using Vec = Eigen::VectorXd;

struct Options {
  size_t history = 5;
  double alpha0 = 1e-3, c1 = 1e-4, c2 = 0.9, min_alpha = 1e-12;
  int max_ls_iterations = 20, max_ls_restarts = 10;
  int max_iterations = 10000;
  double tol_abs_x = 1e-8, tol_abs_f = 1e-12, tol_rel_f = 1e4, tol_abs_grad = 1e-8, tol_rel_grad = 1e7;
};

enum Status {
  CONTINUE = 0,
  ABS_X = 10,
  ABS_F = 20,
  REL_F = 21,
  ABS_GRAD = 30,
  REL_GRAD = 31,
  MAX_ITERATIONS = 40,
  LINE_SEARCH_FAILED = -1
};

inline std::string message(int status) {
  switch (status) {
    case ABS_X: return "absolute parameter change was below tolerance";
    case ABS_F: return "absolute change in objective function was below tolerance";
    case REL_F: return "relative change in objective function was below tolerance";
    case ABS_GRAD: return "gradient norm is below tolerance";
    case REL_GRAD: return "relative gradient magnitude is below tolerance";
    case MAX_ITERATIONS: return "maximum number of iterations hit, may not be at an optimum";
    case LINE_SEARCH_FAILED: return "line search failed to achieve a sufficient decrease";
    default: return "";
  }
}

// Minimum on [lo, hi] of the cubic through (0, 0) and (x1, f1) with slopes df0 and df1
inline double cubic_min(double df0, double x1, double f1, double df1, double lo, double hi) {
  const double c3 = (-12 * f1 + 6 * x1 * (df0 + df1)) / (x1 * x1 * x1);
  const double c2 = -(4 * df0 + 2 * df1) / x1 + 6 * f1 / (x1 * x1);
  const double c1 = df0;
  auto cubic = [&](double x) { return x * (x * (x * c3 / 3.0 + c2) / 2.0 + c1); };
  const double t = std::sqrt(c2 * c2 - 2.0 * c1 * c3);
  double min_x = lo, min_f = cubic(lo);
  if (cubic(hi) < min_f) {
    min_f = cubic(hi);
    min_x = hi;
  }
  for (double s : {-(c2 + t) / c3, -(c2 - t) / c3}) {
    if (lo < s && s < hi && cubic(s) < min_f) {
      min_f = cubic(s);
      min_x = s;
    }
  }
  return min_x;
}

// Narrows a bracket [alo, ahi] of step sizes until one satisfies the strong Wolfe conditions
template <typename F>
bool zoom(F& func, double& alpha, Vec& x1, double& f1, Vec& g1, const Vec& x0, double f0, double c1dfp,
          double c2dfp, const Vec& p, double alo, double alo_f, double alo_dfp, double ahi, double ahi_f,
          double ahi_dfp) {
  const double min_range = 1e-16;
  for (int it = 1;; ++it) {
    if (std::fabs(alo - ahi) < min_range) return false;
    if (it % 5 == 0) {
      alpha = 0.5 * (alo + ahi);
    } else {
      double d1 = alo_dfp + ahi_dfp - 3 * (alo_f - ahi_f) / (alo - ahi);
      double d2 = std::sqrt(d1 * d1 - alo_dfp * ahi_dfp);
      if (ahi < alo) d2 = -d2;
      alpha = ahi - (ahi - alo) * (ahi_dfp + d2 - d1) / (ahi_dfp - alo_dfp + 2 * d2);
      double margin = 0.01 * std::fabs(alo - ahi);
      if (!std::isfinite(alpha) || alpha < std::min(alo, ahi) + margin || alpha > std::max(alo, ahi) - margin) {
        alpha = 0.5 * (alo + ahi);
      }
    }
    x1 = x0 + alpha * p;
    while (!func(x1, f1, g1)) {
      alpha = 0.5 * (alpha + std::min(alo, ahi));
      if (std::fabs(std::min(alo, ahi) - alpha) < min_range) return false;
      x1 = x0 + alpha * p;
    }
    double dfp = g1.dot(p);
    if (f1 > f0 + alpha * c1dfp || f1 >= alo_f) {
      ahi = alpha;
      ahi_f = f1;
      ahi_dfp = dfp;
    } else {
      if (std::fabs(dfp) <= -c2dfp) return true;
      if (dfp * (ahi - alo) >= 0) {
        ahi = alo;
        ahi_f = alo_f;
        ahi_dfp = alo_dfp;
      }
      alo = alpha;
      alo_f = f1;
      alo_dfp = dfp;
    }
  }
}

// Finds a step size alpha along p from x0 satisfying the strong Wolfe conditions, starting from the given alpha;
// x1, f1, and g1 are the new point, objective, and gradient
template <typename F>
bool line_search(F& func, double& alpha, Vec& x1, double& f1, Vec& g1, const Vec& p, const Vec& x0, double f0,
                 const Vec& g0, const Options& o) {
  const double dfp = g0.dot(p), c1dfp = o.c1 * dfp, c2dfp = o.c2 * dfp;
  double alpha0 = o.min_alpha, alpha1 = alpha, prev_f = f0, prev_dfp = dfp;
  int iterations = 0, restarts = 0;
  while (true) {
    if (iterations >= o.max_ls_iterations) return false;
    x1 = x0 + alpha1 * p;
    if (!func(x1, f1, g1)) {
      if (restarts >= o.max_ls_restarts) return false;
      alpha1 = 0.5 * (alpha0 + alpha1);
      ++restarts;
      continue;
    }
    restarts = 0;
    double dfp1 = g1.dot(p);
    if (f1 > f0 + alpha * c1dfp || (f1 >= prev_f && iterations > 0)) {
      return zoom(func, alpha, x1, f1, g1, x0, f0, c1dfp, c2dfp, p, alpha0, prev_f, prev_dfp, alpha1, f1, dfp1);
    }
    if (std::fabs(dfp1) <= -c2dfp) {
      alpha = alpha1;
      return true;
    }
    if (dfp1 >= 0) {
      return zoom(func, alpha, x1, f1, g1, x0, f0, c1dfp, c2dfp, p, alpha1, f1, dfp1, alpha0, prev_f, prev_dfp);
    }
    alpha0 = alpha1;
    prev_f = f1;
    prev_dfp = dfp1;
    alpha1 *= 10.0;
    ++iterations;
  }
}

template <typename F>
class Minimizer {
 public:
  Minimizer(F& func, const Options& o) : func_(func), o_(o) {}

  // Returns false if the objective or its gradient is not finite at x0
  bool initialize(const Vec& x0) {
    x_ = x0;
    g_.resize(x0.size());
    if (!func_(x_, f_, g_)) return false;
    p_ = -g_;
    iterations_ = 0;
    return true;
  }

  // One iteration; returns CONTINUE or why the optimizer stopped
  int step() {
    ++iterations_;
    // 1 on the first iteration, 2 after a failed line search
    int reset = iterations_ == 1;
    while (true) {
      if (reset) p_ = -g_;
      if (iterations_ > 1 && reset != 2) {
        alpha_ = std::min(1.0, 1.01 * cubic_min(g_prev_.dot(p_prev_), alpha_prev_, f_ - f_prev_, g_.dot(p_prev_),
                                                 o_.min_alpha, 1.0));
      } else {
        alpha_ = o_.alpha0;
      }
      if (line_search(func_, alpha_, x_prev_, f_prev_, g_prev_, p_, x_, f_, g_, o_)) break;
      if (reset) return LINE_SEARCH_FAILED;
      reset = 2;
    }
    std::swap(f_, f_prev_);
    x_.swap(x_prev_);
    g_.swap(g_prev_);
    p_.swap(p_prev_);
    Vec s = x_ - x_prev_, y = g_ - g_prev_;
    if (reset) {
      double scale = update(y, s, true);
      p_prev_ /= scale;
      alpha_prev_ = alpha_ * scale;
    } else {
      update(y, s, false);
      alpha_prev_ = alpha_;
    }
    search_direction();

    const double eps = std::numeric_limits<double>::epsilon();
    if (std::fabs(f_prev_ - f_) < o_.tol_abs_f) return ABS_F;
    if (g_.norm() < o_.tol_abs_grad) return ABS_GRAD;
    if (s.norm() < o_.tol_abs_x) return ABS_X;
    if (iterations_ >= o_.max_iterations) return MAX_ITERATIONS;
    if (std::fabs(f_prev_ - f_) / std::max({std::fabs(f_prev_), std::fabs(f_), 1.0}) < o_.tol_rel_f * eps) {
      return REL_F;
    }
    if (-p_.dot(g_) / std::max(std::fabs(f_), 1.0) < o_.tol_rel_grad * eps) return REL_GRAD;
    return CONTINUE;
  }

  const Vec& x() const { return x_; }
  double f() const { return f_; }
  const Vec& g() const { return g_; }
  int iterations() const { return iterations_; }

 private:
  struct Pair {
    double rho;
    Vec y, s;
  };

  // Adds the curvature pair (y, s), first dropping the history if reset; returns the scale of the initial inverse
  // Hessian on a reset
  double update(const Vec& y, const Vec& s, bool reset) {
    double sy = y.dot(s);
    double scale = 1;
    if (reset) {
      scale = y.squaredNorm() / sy;
      history_.clear();
    }
    gamma_ = sy / y.squaredNorm();
    history_.push_back({1 / sy, y, s});
    if (history_.size() > o_.history) history_.pop_front();
    return scale;
  }

  void search_direction() {
    std::vector<double> a(history_.size());
    p_ = -g_;
    for (int i = static_cast<int>(history_.size()) - 1; i >= 0; --i) {
      a[i] = history_[i].rho * history_[i].s.dot(p_);
      p_ -= a[i] * history_[i].y;
    }
    p_ *= gamma_;
    for (size_t i = 0; i < history_.size(); ++i) {
      double b = history_[i].rho * history_[i].y.dot(p_);
      p_ += (a[i] - b) * history_[i].s;
    }
  }

  F& func_;
  Options o_;
  Vec x_, g_, p_, x_prev_, g_prev_, p_prev_;
  double f_ = 0, f_prev_ = 0, alpha_ = 0, alpha_prev_ = 0, gamma_ = 1;
  int iterations_ = 0;
  std::deque<Pair> history_;
};

}  // namespace lbfgs

#endif
