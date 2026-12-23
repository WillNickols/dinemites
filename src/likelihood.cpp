// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>

#include <atomic>
#include <thread>

#include "lbfgs.h"
#include "likelihood.h"

using namespace likelihood;

namespace {

// Calls f(i, worker) for i in 0, ..., n - 1 on up to `threads` workers
template <typename F>
void parallel_for(int n, int threads, F f) {
  std::atomic<int> next(0);
  auto work = [&](int worker) {
    for (int i; (i = next++) < n;) f(i, worker);
  };
  std::vector<std::thread> pool;
  for (int t = 1; t < std::min(threads, n); ++t) pool.emplace_back(work, t);
  work(0);
  for (auto& t : pool) t.join();
}

Data make_data(const Rcpp::List& data) {
  Data D;
  D.visit_start = Rcpp::as<std::vector<int>>(data["visit_start"]);
  D.visit_end = Rcpp::as<std::vector<int>>(data["visit_end"]);
  D.type = Rcpp::as<std::vector<int>>(data["type"]);
  D.p_start = Rcpp::as<std::vector<int>>(data["p_start"]);
  D.p_end = Rcpp::as<std::vector<int>>(data["p_end"]);
  D.p_loc = Rcpp::as<std::vector<int>>(data["p_loc"]);
  D.L_start = Rcpp::as<std::vector<int>>(data["L_start"]);
  D.L_end = Rcpp::as<std::vector<int>>(data["L_end"]);
  D.L_idx = Rcpp::as<std::vector<int>>(data["L_idx"]);
  D.a_start = Rcpp::as<std::vector<int>>(data["a_start"]);
  D.G = Rcpp::as<MatD>(data["G"]);
  D.X_psi = Rcpp::as<MatD>(data["X_psi"]);
  D.log_d = Rcpp::as<VecD>(data["log_d"]);
  D.gh_nodes = Rcpp::as<VecD>(data["gh_nodes"]);
  D.gh_log_weights = Rcpp::as<VecD>(data["gh_log_weights"]);
  D.first_pos.resize(D.visit_start.size());
  for (size_t s = 0; s < D.visit_start.size(); ++s) {
    int v = D.visit_start[s];
    while (v <= D.visit_end[s] && D.type[v - 1] != 1) ++v;
    D.first_pos[s] = v;
  }
  return D;
}

// The optimizer's unconstrained parameters, in the order alpha_a, alpha_0, beta_g, beta_0, beta_w, beta_c, gamma_U,
// beta_age, beta_keep, sigma, delta, omega, with beta_w = -exp(x), sigma = exp(x), delta = inv_logit(x), and omega
// the isometric log-ratio inverse of its two values
struct Layout {
  int J, K_g, K_c, alpha_0, beta_g, beta_0, beta_w, beta_c, gamma_U, beta_age, beta_keep, sigma, delta, omega, size;

  Layout(int J_, int K_g_, int K_c_) : J(J_), K_g(K_g_), K_c(K_c_) {
    int i = J;
    alpha_0 = i++;
    beta_g = i;
    i += K_g;
    beta_0 = i++;
    beta_w = i++;
    beta_c = i;
    i += K_c;
    gamma_U = i++;
    beta_age = i++;
    beta_keep = i++;
    sigma = i++;
    delta = i++;
    omega = i;
    size = i + 2;
  }
};

// log(omega) for the simplex omega given by y
VecD log_simplex(const VecD& y) {
  int N = y.size();
  VecD v = VecD::Zero(N + 1);
  double sum_w = 0;
  for (int i = N; i > 0; --i) {
    double w = y[i - 1] / std::sqrt(static_cast<double>(i) * (i + 1));
    sum_w += w;
    v[i - 1] += sum_w;
    v[i] -= w * i;
  }
  double mx = v.maxCoeff();
  return (v.array() - mx - std::log((v.array() - mx).exp().sum())).matrix();
}

VecD simplex_free(const VecD& omega) {
  int N = omega.size() - 1;
  VecD y(N);
  double cumsum = 0;
  for (int i = 0; i < N; ++i) {
    cumsum += std::log(omega[i]);
    double n = i + 1;
    y[i] = (cumsum - n * std::log(omega[i + 1])) / std::sqrt(n * (n + 1));
  }
  return y;
}

// Detection probabilities of the three components
VecD make_Delta(double delta) { return (VecD(3) << 1e-10, delta, 1 - 1e-10).finished(); }

Params constrain(const Layout& L, const VecD& x) {
  Params p;
  p.kappa = x.head(L.J).unaryExpr([](double a) { return inv_logit(a); });
  p.alpha_0 = x[L.alpha_0];
  p.beta_g = x.segment(L.beta_g, L.K_g);
  p.beta_psi.resize(2 + L.K_c);
  p.beta_psi[0] = x[L.beta_0];
  p.beta_psi[1] = -std::exp(x[L.beta_w]);
  p.beta_psi.tail(L.K_c) = x.segment(L.beta_c, L.K_c);
  p.gamma_U = x[L.gamma_U];
  p.beta_age = x[L.beta_age];
  p.beta_keep = x[L.beta_keep];
  p.sigma = std::exp(x[L.sigma]);
  p.Delta = make_Delta(inv_logit(x[L.delta]));
  p.log_omega = log_simplex(x.segment(L.omega, 2));
  p.log_A.resize(3);
  p.a_all.resize(3);
  p.A_post.resize(3);
  for (int d = 0; d < 3; ++d) {
    double D = p.Delta[d];
    p.log_A[d] = p.kappa.unaryExpr([D](double k) { return log1m(D * k); }).sum();
    p.A_post[d] = (p.kappa.array() * (1 - D) / (1 - D * p.kappa.array())).matrix();
    p.a_all[d] = p.A_post[d].sum();
  }
  return p;
}

// Gradient in the unconstrained parameters given the gradient g in the model's parameters p
VecD unconstrain_gradient(const Layout& L, const Params& p, const Params& g) {
  VecD out(L.size);
  VecD g_kappa = g.kappa;
  VecD g_Delta = g.Delta;
  for (int d = 0; d < 3; ++d) {
    double D = p.Delta[d];
    for (int j = 0; j < L.J; ++j) {
      double k = p.kappa[j], q = 1 - D * k;
      double g_A = g.A_post[d][j] + g.a_all[d];
      g_kappa[j] += -g.log_A[d] * D / q + g_A * (1 - D) / (q * q);
      g_Delta[d] += -g.log_A[d] * k / q + g_A * k * (k - 1) / (q * q);
    }
  }
  out.head(L.J) = (g_kappa.array() * p.kappa.array() * (1 - p.kappa.array())).matrix();
  out[L.alpha_0] = g.alpha_0;
  out.segment(L.beta_g, L.K_g) = g.beta_g;
  out[L.beta_0] = g.beta_psi[0];
  out[L.beta_w] = g.beta_psi[1] * p.beta_psi[1];
  out.segment(L.beta_c, L.K_c) = g.beta_psi.tail(L.K_c);
  out[L.gamma_U] = g.gamma_U;
  out[L.beta_age] = g.beta_age;
  out[L.beta_keep] = g.beta_keep;
  out[L.sigma] = g.sigma * p.sigma;
  out[L.delta] = g_Delta[1] * p.Delta[1] * (1 - p.Delta[1]);
  VecD omega = p.log_omega.array().exp().matrix();
  VecD g_v = g.log_omega - omega * g.log_omega.sum();
  double below = 0;
  for (int j = 1; j <= 2; ++j) {
    below += g_v[j - 1];
    out[L.omega + j - 1] = (below - j * g_v[j]) / std::sqrt(static_cast<double>(j) * (j + 1));
  }
  return out;
}

// The log-likelihood and its gradient g. Subjects are summed in fixed blocks so the result does not depend on the
// number of threads.
double log_likelihood(const Data& D, const Params& p, int threads, Params& g) {
  int N = D.visit_start.size();
  int n_blocks = std::min(N, 64);
  std::vector<double> values(n_blocks, 0);
  std::vector<Params> grads(n_blocks, p.zeros());
  std::vector<StepWork> work(threads);
  parallel_for(n_blocks, threads, [&](int b, int worker) {
    for (int s = static_cast<long>(N) * b / n_blocks; s < static_cast<long>(N) * (b + 1) / n_blocks; ++s) {
      Subject subject(D, p, s, true);
      values[b] += subject.value;
      if (values[b] == Step::NEG_INF) return;
      subject.backward(D, p, grads[b], work[worker]);
    }
  });
  g = p.zeros();
  double total = 0;
  for (int b = 0; b < n_blocks; ++b) {
    total += values[b];
    g.add(grads[b]);
  }
  return total;
}

// The negative log-likelihood and its gradient in the unconstrained parameters
struct Objective {
  const Data& D;
  const Layout& L;
  int threads;
  int evaluations = 0;

  bool operator()(const VecD& x, double& f, VecD& grad) {
    ++evaluations;
    Params p = constrain(L, x);
    Params g;
    f = -log_likelihood(D, p, threads, g);
    if (!std::isfinite(f)) return false;
    grad = -unconstrain_gradient(L, p, g);
    return grad.allFinite();
  }
};

}  // namespace

// Fits the likelihood-based model by maximum likelihood from the starting values in init and returns the estimates,
// each visit's probability of a new infection (p_event), and each detected allele's probability of being new (p_new)
// [[Rcpp::export]]
Rcpp::List fit_likelihood(Rcpp::List data, Rcpp::List init, int iter, double tol_rel_obj, int threads,
                          int refresh) {
  const Data D = make_data(data);
  VecD beta_c = Rcpp::as<VecD>(init["beta_c"]);
  const Layout L(Rcpp::as<int>(data["J"]), D.G.cols(), beta_c.size());
  VecD x(L.size);
  x.head(L.J) = Rcpp::as<VecD>(init["alpha_a"]);
  x[L.alpha_0] = Rcpp::as<double>(init["alpha_0"]);
  x.segment(L.beta_g, L.K_g) = Rcpp::as<VecD>(init["beta_g"]);
  x[L.beta_0] = Rcpp::as<double>(init["beta_0"]);
  x[L.beta_w] = std::log(-Rcpp::as<double>(init["beta_w"]));
  x.segment(L.beta_c, L.K_c) = beta_c;
  x[L.gamma_U] = Rcpp::as<double>(init["gamma_U"]);
  x[L.beta_age] = Rcpp::as<double>(init["beta_age"]);
  x[L.beta_keep] = Rcpp::as<double>(init["beta_keep"]);
  x[L.sigma] = std::log(Rcpp::as<double>(init["sigma"]));
  double delta = Rcpp::as<double>(init["delta"]);
  x[L.delta] = std::log(delta / (1 - delta));
  x.segment(L.omega, 2) = simplex_free(Rcpp::as<VecD>(init["omega"]));

  Objective objective{D, L, std::max(threads, 1)};
  lbfgs::Options options;
  options.max_iterations = iter;
  options.tol_rel_f = tol_rel_obj;
  lbfgs::Minimizer<Objective> optimizer(objective, options);
  if (!optimizer.initialize(x)) Rcpp::stop("the log-likelihood is not finite at the starting values");
  int status = lbfgs::CONTINUE;
  while (status == lbfgs::CONTINUE) {
    Rcpp::checkUserInterrupt();
    status = optimizer.step();
    if (refresh > 0 && (optimizer.iterations() % refresh == 0 || status != lbfgs::CONTINUE)) {
      Rcpp::Rcout << "iteration " << optimizer.iterations() << ": log-likelihood " << -optimizer.f()
                  << ", gradient norm " << optimizer.g().norm() << std::endl;
    }
  }
  if (refresh > 0) Rcpp::Rcout << lbfgs::message(status) << std::endl;

  const Params p = constrain(L, optimizer.x());
  VecD p_event = VecD::Zero(D.type.size());
  VecD p_new = VecD::Zero(D.p_loc.size());
  parallel_for(D.visit_start.size(), objective.threads,
               [&](int s, int) { subject_probabilities(D, p, s, p_event, p_new); });

  const VecD& x_hat = optimizer.x();
  Rcpp::List estimates = Rcpp::List::create(
      Rcpp::Named("alpha_a") = Rcpp::wrap(VecD(x_hat.head(L.J))), Rcpp::Named("alpha_0") = p.alpha_0,
      Rcpp::Named("beta_g") = Rcpp::wrap(p.beta_g), Rcpp::Named("beta_0") = p.beta_psi[0],
      Rcpp::Named("beta_w") = p.beta_psi[1], Rcpp::Named("beta_c") = Rcpp::wrap(VecD(p.beta_psi.tail(L.K_c))),
      Rcpp::Named("gamma_U") = p.gamma_U, Rcpp::Named("beta_age") = p.beta_age,
      Rcpp::Named("beta_keep") = p.beta_keep, Rcpp::Named("sigma") = p.sigma, Rcpp::Named("delta") = p.Delta[1],
      Rcpp::Named("omega") = Rcpp::wrap(VecD(p.log_omega.array().exp())));
  Rcpp::List fit = Rcpp::List::create(
      Rcpp::Named("estimates") = estimates, Rcpp::Named("log_likelihood") = -optimizer.f(),
      Rcpp::Named("iterations") = optimizer.iterations(), Rcpp::Named("evaluations") = objective.evaluations,
      Rcpp::Named("converged") = status != lbfgs::LINE_SEARCH_FAILED, Rcpp::Named("message") = lbfgs::message(status));
  return Rcpp::List::create(Rcpp::Named("fit") = fit, Rcpp::Named("p_event") = Rcpp::wrap(p_event),
                            Rcpp::Named("p_new") = Rcpp::wrap(p_new));
}
