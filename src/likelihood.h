// The likelihood-based model's filter: each subject's log-likelihood with its hand-written gradient, and each visit's
// probability of a new infection and each detected allele's probability of being new at given parameters.
#ifndef DINEMITES_LIKELIHOOD_H
#define DINEMITES_LIKELIHOOD_H

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace likelihood {

using MatD = Eigen::MatrixXd;
using RowD = Eigen::RowVectorXd;
using VecD = Eigen::VectorXd;

inline double log1m(double x) { return std::log1p(-x); }

inline double log1p_exp(double x) { return x > 0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x)); }

inline double log1m_exp(double x) {
  if (x > 0) return std::numeric_limits<double>::quiet_NaN();
  return x > -0.693147 ? std::log(-std::expm1(x)) : log1m(std::exp(x));
}

inline double inv_logit(double x) {
  if (x < 0) {
    double exp_x = std::exp(x);
    return x < std::log(std::numeric_limits<double>::epsilon()) ? exp_x : exp_x / (1 + exp_x);
  }
  return 1 / (1 + std::exp(-x));
}

inline double log_inv_logit(double x) { return x < 0 ? x - log1p_exp(x) : -log1p_exp(-x); }

inline double log1m_inv_logit(double x) { return x > 0 ? -x - log1p_exp(-x) : -log1p_exp(x); }

inline double lse(const double* x, const std::vector<int>& idx) {
  double mx = -std::numeric_limits<double>::infinity();
  for (int i : idx) mx = std::max(mx, x[i]);
  if (mx == -std::numeric_limits<double>::infinity()) return mx;
  double s = 0;
  for (int i : idx) s += std::exp(x[i] - mx);
  return mx + std::log(s);
}

// A subject's quantities that are the same at every visit, by column c (kk and group map columns to nodes k)
struct Columns {
  VecD kappa, phi_U;
  RowD log_A, a_pool, delta, lw_d;
  MatD A_post;
  std::vector<int> kk;
  std::vector<std::vector<int>> group;
};

// Adjoints of a step's inputs
struct StepGrad {
  MatD F_Uk, F_Dk, phi_D, A_post;
  RowD mk, logit_pi, log_A, a_pool, delta, lw_d;
  VecD phi_U, kappa, log_p_O;
};

// Scratch space for Step::backward, reused across steps
struct StepWork {
  RowD g_l, g_nm, g_hp, g_m, g_omd, g_e, g_w, g_lw1;
  MatD g_nU, g_nD, g_F_U, g_F_D, g_HU, g_HD, g_GPU, g_GPD, g_P, g_LC, g_S, g_dk, g_GU, g_GD, g_R, g_Z, g_A, g_ND;
  VecD g_Kp;
  std::vector<MatD> g_Ap, g_NDp;
  std::vector<double> gW, g_h, g_omh;
};

// One filter step for all K nodes at once, run for each column c (node kk[c] and a detection-probability
// component). force = 0 / 1 conditions on no new infection / a new infection at this visit, -1 sums over both. The
// step keeps the intermediates needed by its reverse pass.
struct Step {
  static constexpr double NEG_INF = -std::numeric_limits<double>::infinity();
  MatD F_Uk, F_Dk, phi_D;
  RowD mk, logit_pi;
  VecD log_p_O;
  const VecD& kappa;
  const VecD& phi_U;
  const RowD& log_A;
  const RowD& a_pool;
  const RowD& delta;
  const RowD& lw_d;
  const MatD& A_post;
  const std::vector<int>& kk;
  const std::vector<std::vector<int>>& group;
  int typ, force, L, K, C, O, np;
  bool do0, with_new, all_inf;
  std::vector<int> pres;

  MatD F_U, F_D;
  RowD m, e, omd;
  std::vector<MatD> A, ND, R, GU, GD, Z;
  MatD S, LC, P;
  std::vector<char> bad0;
  VecD Kp;
  MatD dk;
  RowD lw1;
  std::vector<MatD> op, ndp, mp, den, h, omh;
  std::vector<RowD> r;
  std::vector<std::vector<char>> has_r, branch_r, ok1;
  RowD total, hp, w, nm, l, tot, Wc;
  MatD HUt, HDt, GPU, GPD, nU, nD;
  MatD oU, oD;
  RowD om;

  Step(MatD F_Uk_, MatD F_Dk_, RowD mk_, int typ_, const std::vector<int>& pres_, RowD logit_pi_, MatD phi_D_,
       VecD log_p_O_, const Columns& cols, int force_)
      : F_Uk(std::move(F_Uk_)), F_Dk(std::move(F_Dk_)), phi_D(std::move(phi_D_)), mk(std::move(mk_)),
        logit_pi(std::move(logit_pi_)), log_p_O(std::move(log_p_O_)), kappa(cols.kappa), phi_U(cols.phi_U),
        log_A(cols.log_A), a_pool(cols.a_pool), delta(cols.delta), lw_d(cols.lw_d), A_post(cols.A_post),
        kk(cols.kk), group(cols.group), typ(typ_), force(force_) {
    L = F_Uk.rows();
    K = F_Uk.cols();
    C = kk.size();
    O = phi_U.size();
    np = pres_.size();
    pres.resize(np);
    for (int p = 0; p < np; ++p) pres[p] = pres_[p] - 1;
    forward();
  }

  void forward() {
    F_U.resize(L, C);
    F_D.resize(L, C);
    m.resize(C);
    e.resize(C);
    for (int c = 0; c < C; ++c) {
      F_U.col(c) = F_Uk.col(kk[c]);
      F_D.col(c) = F_Dk.col(kk[c]);
      m[c] = mk[kk[c]];
      e[c] = logit_pi[kk[c]];
    }
    omd = (1 - delta.array()).matrix();
    A.resize(O);
    ND.resize(O);
    R.resize(O);
    GU.resize(O);
    GD.resize(O);
    Z.resize(O);
    S.resize(O, C);
    for (int o = 0; o < O; ++o) {
      A[o] = phi_U[o] * F_U + phi_D.col(o).asDiagonal() * F_D;
      Z[o] = (1 - A[o].array()).max(0.0).matrix();
      ND[o] = (Z[o] * delta.asDiagonal()).rowwise() + omd;
      for (int c = 0; c < C; ++c) S(o, c) = ND[o].col(c).array().log().sum() - phi_U[o] * delta[c] * m[c];
      R[o] = ND[o].cwiseInverse() * omd.asDiagonal();
      GU[o] = phi_U[o] * R[o];
      GD[o] = phi_D.col(o).asDiagonal() * R[o];
    }
    LC = MatD::Constant(2 * O, C, NEG_INF);
    do0 = force != 1;
    bad0.assign(O * C, 0);
    if (do0) {
      for (int c = 0; c < C; ++c) {
        double base = log1m_inv_logit(e[c]) + np * std::log(delta[c]);
        for (int o = 0; o < O; ++o) {
          bool bad = false;
          double s = 0;
          for (int p = 0; p < np; ++p) {
            double a = A[o](pres[p], c);
            if (a < 1e-300) bad = true;
            s += std::log(a) - std::log(ND[o](pres[p], c));
          }
          bad0[o * C + c] = bad;
          if (!bad) LC(o, c) = base + log_p_O[o] + S(o, c) + s;
        }
      }
    }
    with_new = typ == 1 && force != 0;
    if (with_new) {
      Kp.resize(np);
      for (int p = 0; p < np; ++p) Kp[p] = kappa[pres[p]];
      dk = Kp * delta;
      lw1.resize(C);
      for (int c = 0; c < C; ++c) {
        double s = 0;
        for (int p = 0; p < np; ++p) s += log1m(dk(p, c));
        lw1[c] = log_inv_logit(e[c]) - log1m_exp(log_A[c]) + log_A[c] - s;
      }
      op.resize(O);
      ndp.resize(O);
      mp.resize(O);
      den.resize(O);
      h.resize(O);
      omh.resize(O);
      r.resize(O);
      has_r.assign(O, std::vector<char>(C, 0));
      branch_r.assign(O, std::vector<char>(C, 0));
      ok1.assign(O, std::vector<char>(C, 0));
      for (int o = 0; o < O; ++o) {
        op[o].resize(np, C);
        ndp[o].resize(np, C);
        for (int p = 0; p < np; ++p) {
          op[o].row(p) = A[o].row(pres[p]);
          ndp[o].row(p) = ND[o].row(pres[p]);
        }
        mp[o] = ndp[o].cwiseProduct((1 - dk.array()).matrix());
        den[o] = (op[o] + Kp.replicate(1, C) - dk.cwiseProduct(op[o]));
        h[o] = Kp.replicate(1, C).cwiseQuotient(den[o]);
        omh[o] = ((1 - dk.array()) * op[o].array() / den[o].array()).matrix();
        r[o].resize(C);
        for (int c = 0; c < C; ++c) {
          double rc = 1;
          for (int p = 0; p < np; ++p) rc *= omh[o](p, c);
          r[o][c] = rc;
          double log1m_r = 0;
          if (op[o].col(c).minCoeff() > 0) {
            has_r[o][c] = 1;
            if (h[o].col(c).maxCoeff() >= 0.5) {
              branch_r[o][c] = 1;
              log1m_r = log1m(std::min(rc, 0.5));
            } else {
              double s = 0;
              for (int p = 0; p < np; ++p) s += log1m(std::min(h[o](p, c), 0.5));
              log1m_r = log1m_exp(s);
            }
          }
          if (mp[o].col(c).maxCoeff() >= 1) continue;
          ok1[o][c] = 1;
          double s = 0;
          for (int p = 0; p < np; ++p) s += log1m(mp[o](p, c)) - std::log(ndp[o](p, c));
          LC(O + o, c) = lw1[c] + log_p_O[o] + S(o, c) + s + log1m_r;
        }
      }
    }
    total.resize(C);
    double max_total = NEG_INF;
    for (int c = 0; c < C; ++c) {
      double mx = LC.col(c).maxCoeff();
      total[c] = mx == NEG_INF ? NEG_INF : mx + std::log((LC.col(c).array() - mx).exp().sum());
      max_total = std::max(max_total, total[c]);
    }
    all_inf = max_total == NEG_INF;
    if (all_inf) {
      tot = RowD::Constant(K, NEG_INF);
      oU = MatD::Zero(L, K);
      oD = MatD::Zero(L, K);
      om = RowD::Zero(K);
      return;
    }
    // std::exp, unlike Eigen's vectorized exp, gives exactly 0 for impossible branches
    P.resize(2 * O, C);
    for (int c = 0; c < C; ++c) {
      double sh = total[c] == NEG_INF ? 0 : total[c];
      for (int j = 0; j < 2 * O; ++j) P(j, c) = std::exp(LC(j, c) - sh);
    }
    HUt = MatD::Zero(L, C);
    HDt = MatD::Zero(L, C);
    hp = RowD::Zero(C);
    for (int o = 0; o < O; ++o) {
      HUt += GU[o] * P.row(o).asDiagonal();
      HDt += GD[o] * P.row(o).asDiagonal();
      hp += phi_U[o] * P.row(o);
    }
    if (with_new) {
      GPU = MatD::Zero(L, C);
      GPD = MatD::Zero(L, C);
      w = RowD::Zero(C);
      for (int o = 0; o < O; ++o) {
        GPU += GU[o] * P.row(O + o).asDiagonal();
        GPD += GD[o] * P.row(O + o).asDiagonal();
        hp += phi_U[o] * P.row(O + o);
        w += P.row(O + o);
      }
      HUt += ((1 - A_post.array()) * GPU.array()).matrix();
      HDt += ((1 - A_post.array()) * GPD.array()).matrix();
      nU = F_U.cwiseProduct(HUt) + A_post * w.asDiagonal();
      nm = (m.array() * omd.array() * hp.array() + a_pool.array() * w.array()).matrix();
    } else {
      nU = F_U.cwiseProduct(HUt);
      nm = (m.array() * omd.array() * hp.array()).matrix();
    }
    nD = F_D.cwiseProduct(HDt);
    for (int p = 0; p < np; ++p) {
      nU.row(pres[p]).setZero();
      nD.row(pres[p]).setOnes();
    }
    l = lw_d + total;
    tot.resize(K);
    Wc = RowD::Zero(C);
    oU = MatD::Zero(L, K);
    oD = MatD::Zero(L, K);
    om = RowD::Zero(K);
    for (int k = 0; k < K; ++k) {
      tot[k] = lse(l.data(), group[k]);
      if (tot[k] == NEG_INF) continue;
      for (int c : group[k]) {
        Wc[c] = std::exp(l[c] - tot[k]);
        oU.col(k) += Wc[c] * nU.col(c);
        oD.col(k) += Wc[c] * nD.col(c);
        om[k] += Wc[c] * nm[c];
      }
    }
  }

  // Adjoints g of the inputs given adjoints of the outputs
  void backward(const RowD& g_tot, const MatD& g_oU, const MatD& g_oD, const RowD& g_om, StepGrad& g,
                StepWork& ws) const {
    g.F_Uk.setZero(L, K);
    g.F_Dk.setZero(L, K);
    g.phi_D.setZero(L, O);
    g.A_post.setZero(L, C);
    g.mk.setZero(K);
    g.logit_pi.setZero(K);
    g.log_A.setZero(C);
    g.a_pool.setZero(C);
    g.delta.setZero(C);
    g.lw_d.setZero(C);
    g.phi_U.setZero(O);
    g.kappa.setZero(kappa.size());
    g.log_p_O.setZero(O);
    if (all_inf) return;

    RowD& g_l = ws.g_l;
    MatD& g_nU = ws.g_nU;
    MatD& g_nD = ws.g_nD;
    RowD& g_nm = ws.g_nm;
    std::vector<double>& gW = ws.gW;
    g_l.setZero(C);
    g_nU.setZero(L, C);
    g_nD.setZero(L, C);
    g_nm.setZero(C);
    for (int k = 0; k < K; ++k) {
      if (tot[k] == NEG_INF) continue;
      double sbar = 0;
      gW.resize(group[k].size());
      for (size_t j = 0; j < group[k].size(); ++j) {
        int c = group[k][j];
        g_nU.col(c) = Wc[c] * g_oU.col(k);
        g_nD.col(c) = Wc[c] * g_oD.col(k);
        g_nm[c] = Wc[c] * g_om[k];
        gW[j] = g_oU.col(k).dot(nU.col(c)) + g_oD.col(k).dot(nD.col(c)) + g_om[k] * nm[c];
        sbar += gW[j] * Wc[c];
      }
      for (size_t j = 0; j < group[k].size(); ++j) {
        int c = group[k][j];
        g_l[c] = g_tot[k] * Wc[c] + Wc[c] * (gW[j] - sbar);
      }
    }
    g.lw_d = g_l;
    const RowD& g_total = g_l;
    for (int p = 0; p < np; ++p) {
      g_nU.row(pres[p]).setZero();
      g_nD.row(pres[p]).setZero();
    }
    MatD& g_F_U = ws.g_F_U;
    MatD& g_F_D = ws.g_F_D;
    MatD& g_HU = ws.g_HU;
    MatD& g_HD = ws.g_HD;
    RowD& g_hp = ws.g_hp;
    RowD& g_m = ws.g_m;
    RowD& g_omd = ws.g_omd;
    MatD& g_P = ws.g_P;
    MatD& g_GPU = ws.g_GPU;
    MatD& g_GPD = ws.g_GPD;
    g_F_U = g_nU.cwiseProduct(HUt);
    g_F_D = g_nD.cwiseProduct(HDt);
    g_HU = g_nU.cwiseProduct(F_U);
    g_HD = g_nD.cwiseProduct(F_D);
    g_hp = (g_nm.array() * m.array() * omd.array()).matrix();
    g_m = (g_nm.array() * omd.array() * hp.array()).matrix();
    g_omd = (g_nm.array() * m.array() * hp.array()).matrix();
    g_P.setZero(2 * O, C);
    if (with_new) {
      g.A_post += g_nU * w.asDiagonal();
      RowD& g_w = ws.g_w;
      g_w.resize(C);
      for (int c = 0; c < C; ++c) g_w[c] = g_nU.col(c).dot(A_post.col(c)) + g_nm[c] * a_pool[c];
      g.a_pool += g_nm.cwiseProduct(w);
      g_GPU = ((1 - A_post.array()) * g_HU.array()).matrix();
      g_GPD = ((1 - A_post.array()) * g_HD.array()).matrix();
      g.A_post -= g_HU.cwiseProduct(GPU) + g_HD.cwiseProduct(GPD);
      for (int o = 0; o < O; ++o) {
        for (int c = 0; c < C; ++c) {
          g_P(O + o, c) += g_GPU.col(c).dot(GU[o].col(c)) + g_GPD.col(c).dot(GD[o].col(c)) + g_hp[c] * phi_U[o]
                           + g_w[c];
        }
        g.phi_U[o] += g_hp.dot(P.row(O + o));
      }
    }
    for (int o = 0; o < O; ++o) {
      for (int c = 0; c < C; ++c) {
        g_P(o, c) += g_HU.col(c).dot(GU[o].col(c)) + g_HD.col(c).dot(GD[o].col(c)) + g_hp[c] * phi_U[o];
      }
      g.phi_U[o] += g_hp.dot(P.row(o));
    }
    MatD& g_LC = ws.g_LC;
    g_LC.setZero(2 * O, C);
    for (int c = 0; c < C; ++c) {
      if (total[c] == NEG_INF) continue;
      double s = g_P.col(c).dot(P.col(c));
      for (int j = 0; j < 2 * O; ++j) g_LC(j, c) = P(j, c) * (g_total[c] + g_P(j, c) - s);
    }
    // Adjoints of A[o] and ND[o] in the rows of the present alleles
    std::vector<MatD>& g_Ap = ws.g_Ap;
    std::vector<MatD>& g_NDp = ws.g_NDp;
    g_Ap.resize(O);
    g_NDp.resize(O);
    for (int o = 0; o < O; ++o) {
      g_Ap[o].setZero(np, C);
      g_NDp[o].setZero(np, C);
    }
    MatD& g_S = ws.g_S;
    RowD& g_e = ws.g_e;
    g_S.setZero(O, C);
    g_e.setZero(C);
    if (with_new) {
      RowD& g_lw1 = ws.g_lw1;
      MatD& g_dk = ws.g_dk;
      VecD& g_Kp = ws.g_Kp;
      std::vector<double>& g_h = ws.g_h;
      std::vector<double>& g_omh = ws.g_omh;
      g_lw1.setZero(C);
      g_dk.setZero(np, C);
      g_Kp.setZero(np);
      g_h.resize(np);
      g_omh.resize(np);
      for (int o = 0; o < O; ++o) {
        for (int c = 0; c < C; ++c) {
          if (!ok1[o][c]) continue;
          double g1 = g_LC(O + o, c);
          if (g1 == 0) continue;
          g_lw1[c] += g1;
          g.log_p_O[o] += g1;
          g_S(o, c) += g1;
          for (int p = 0; p < np; ++p) {
            g_NDp[o](p, c) -= g1 / ndp[o](p, c);
            double g_mp = -g1 / (1 - mp[o](p, c));
            g_NDp[o](p, c) += g_mp * (1 - dk(p, c));
            g_dk(p, c) -= g_mp * ndp[o](p, c);
          }
          if (!has_r[o][c]) continue;
          if (branch_r[o][c]) {
            double dLdr = -1 / (1 - r[o][c]);
            for (int p = 0; p < np; ++p) {
              double others = 1;
              for (int q = 0; q < np; ++q) if (q != p) others *= omh[o](q, c);
              g_omh[p] = g1 * dLdr * others;
              g_h[p] = 0;
            }
          } else {
            double s = 0;
            for (int p = 0; p < np; ++p) s += log1m(h[o](p, c));
            double dLds = std::exp(s) / std::expm1(s);
            for (int p = 0; p < np; ++p) {
              g_h[p] = g1 * dLds * (-1 / (1 - h[o](p, c)));
              g_omh[p] = 0;
            }
          }
          for (int p = 0; p < np; ++p) {
            double d = den[o](p, c), o_ = op[o](p, c), dkp = dk(p, c);
            double g_den = -g_h[p] * Kp[p] / (d * d) - g_omh[p] * (1 - dkp) * o_ / (d * d);
            g_Kp[p] += g_h[p] / d + g_den;
            g_Ap[o](p, c) += g_omh[p] * (1 - dkp) / d + g_den * (1 - dkp);
            g_dk(p, c) += -g_omh[p] * o_ / d - g_den * o_;
          }
        }
      }
      for (int c = 0; c < C; ++c) {
        if (g_lw1[c] == 0) continue;
        g_e[c] += g_lw1[c] * (1 - inv_logit(e[c]));
        double x = log_A[c];
        g.log_A[c] += g_lw1[c] * (1 + std::exp(x) / -std::expm1(x));
        for (int p = 0; p < np; ++p) g_dk(p, c) += g_lw1[c] / (1 - dk(p, c));
      }
      for (int p = 0; p < np; ++p) {
        for (int c = 0; c < C; ++c) {
          g_Kp[p] += g_dk(p, c) * delta[c];
          g.delta[c] += g_dk(p, c) * Kp[p];
        }
        g.kappa[pres[p]] += g_Kp[p];
      }
    }
    if (do0) {
      for (int c = 0; c < C; ++c) {
        double g_base = 0;
        for (int o = 0; o < O; ++o) {
          if (bad0[o * C + c]) continue;
          double g0 = g_LC(o, c);
          if (g0 == 0) continue;
          g_base += g0;
          g.log_p_O[o] += g0;
          g_S(o, c) += g0;
          for (int p = 0; p < np; ++p) {
            g_Ap[o](p, c) += g0 / A[o](pres[p], c);
            g_NDp[o](p, c) -= g0 / ND[o](pres[p], c);
          }
        }
        g_e[c] -= g_base * inv_logit(e[c]);
        g.delta[c] += g_base * np / delta[c];
      }
    }
    MatD& g_GU = ws.g_GU;
    MatD& g_GD = ws.g_GD;
    MatD& g_R = ws.g_R;
    MatD& g_Z = ws.g_Z;
    MatD& g_A = ws.g_A;
    MatD& g_ND = ws.g_ND;
    for (int o = 0; o < O; ++o) {
      if (with_new) {
        g_GU = g_GPU * P.row(O + o).asDiagonal();
        g_GD = g_GPD * P.row(O + o).asDiagonal();
        g_GU += g_HU * P.row(o).asDiagonal();
        g_GD += g_HD * P.row(o).asDiagonal();
      } else {
        g_GU = g_HU * P.row(o).asDiagonal();
        g_GD = g_HD * P.row(o).asDiagonal();
      }
      g_A.setZero(L, C);
      g_ND.setZero(L, C);
      for (int p = 0; p < np; ++p) {
        g_A.row(pres[p]) = g_Ap[o].row(p);
        g_ND.row(pres[p]) = g_NDp[o].row(p);
      }
      g_R = phi_U[o] * g_GU + phi_D.col(o).asDiagonal() * g_GD;
      g.phi_U[o] += g_GU.cwiseProduct(R[o]).sum();
      g.phi_D.col(o) += g_GD.cwiseProduct(R[o]).rowwise().sum();
      g_omd += g_R.cwiseQuotient(ND[o]).colwise().sum();
      g_ND -= g_R.cwiseProduct(R[o]).cwiseQuotient(ND[o]);
      for (int c = 0; c < C; ++c) {
        g_ND.col(c) += g_S(o, c) * ND[o].col(c).cwiseInverse();
        g.phi_U[o] -= g_S(o, c) * delta[c] * m[c];
        g.delta[c] -= g_S(o, c) * phi_U[o] * m[c];
        g_m[c] -= g_S(o, c) * phi_U[o] * delta[c];
      }
      g_omd += g_ND.colwise().sum();
      for (int c = 0; c < C; ++c) g.delta[c] += g_ND.col(c).dot(Z[o].col(c));
      g_Z = g_ND * delta.asDiagonal();
      g_A -= (Z[o].array() > 0).select(g_Z, 0.0);
      g.phi_U[o] += g_A.cwiseProduct(F_U).sum();
      g_F_U += phi_U[o] * g_A;
      g.phi_D.col(o) += g_A.cwiseProduct(F_D).rowwise().sum();
      g_F_D += phi_D.col(o).asDiagonal() * g_A;
    }
    g.delta -= g_omd;
    for (int c = 0; c < C; ++c) {
      g.F_Uk.col(kk[c]) += g_F_U.col(c);
      g.F_Dk.col(kk[c]) += g_F_D.col(c);
      g.mk[kk[c]] += g_m[c];
      g.logit_pi[kk[c]] += g_e[c];
    }
  }
};

// Probability that each detected allele at the step comes from the new infection, in column c
inline VecD p_clone(const Step& s, int c) {
  VecD total_pc = VecD::Zero(s.np);
  if (s.all_inf || s.total[c] == Step::NEG_INF) return total_pc;
  double d = s.delta[c];
  if (s.with_new) {
    for (int o = 0; o < s.O; ++o) {
      double P1 = s.P(s.O + o, c);
      if (P1 == 0) continue;
      VecD pc(s.np), oD(s.np), a(s.np), kp(s.np);
      bool positive = true;
      for (int p = 0; p < s.np; ++p) {
        int l = s.pres[p];
        kp[p] = s.kappa[l];
        a[p] = s.A[o](l, c);
        oD[p] = s.phi_D(l, o) * s.F_D(l, c);
        double m_p = s.ND[o](l, c) * (1 - d * kp[p]);
        pc[p] = 1 - (1 - kp[p]) * oD[p] * d / (1 - m_p);
        if (!(a[p] > 0)) positive = false;
      }
      if (positive) {
        double r = 1;
        for (int p = 0; p < s.np; ++p) r *= (1 - d * kp[p]) * a[p] / (a[p] + kp[p] - d * kp[p] * a[p]);
        for (int p = 0; p < s.np; ++p) {
          double n_missed = kp[p] * (1 - d) / (1 - d * kp[p]);
          pc[p] = (pc[p] - r * (1 - (1 - n_missed) * oD[p] / a[p])) / (1 - r);
        }
      }
      total_pc += P1 * pc;
    }
  }
  for (int o = 0; o < s.O; ++o) {
    double P0 = s.P(o, c);
    if (!(P0 > 0)) continue;
    for (int p = 0; p < s.np; ++p) {
      int l = s.pres[p];
      total_pc[p] += P0 * s.phi_U[o] * s.F_U(l, c) / s.A[o](l, c);
    }
  }
  return total_pc;
}

inline double log_sum_exp_row(const RowD& x) {
  double mx = x.maxCoeff();
  if (mx == Step::NEG_INF) return mx;
  return mx + std::log((x.array() - mx).exp().sum());
}

// The model's data, with 1-based indices. first_pos is each subject's first visit with an allele present (one past
// its last visit if none).
struct Data {
  std::vector<int> visit_start, visit_end, first_pos, type, p_start, p_end, p_loc, L_start, L_end, L_idx, a_start;
  MatD G, X_psi;
  VecD log_d, gh_nodes, gh_log_weights;
};

// Parameters (and, with the same shapes, their gradients)
struct Params {
  double alpha_0 = 0, gamma_U = 0, beta_age = 0, beta_keep = 0, sigma = 0;
  VecD beta_g, kappa, log_A, a_all, beta_psi, Delta, log_omega;
  std::vector<VecD> A_post;

  Params zeros() const {
    Params z;
    z.beta_g = VecD::Zero(beta_g.size());
    z.kappa = VecD::Zero(kappa.size());
    z.log_A = VecD::Zero(log_A.size());
    z.a_all = VecD::Zero(a_all.size());
    z.beta_psi = VecD::Zero(beta_psi.size());
    z.Delta = VecD::Zero(Delta.size());
    z.log_omega = VecD::Zero(log_omega.size());
    for (const auto& a : A_post) z.A_post.push_back(VecD::Zero(a.size()));
    return z;
  }

  void add(const Params& o) {
    alpha_0 += o.alpha_0;
    gamma_U += o.gamma_U;
    beta_age += o.beta_age;
    beta_keep += o.beta_keep;
    sigma += o.sigma;
    beta_g += o.beta_g;
    kappa += o.kappa;
    log_A += o.log_A;
    a_all += o.a_all;
    beta_psi += o.beta_psi;
    Delta += o.Delta;
    log_omega += o.log_omega;
    for (size_t d = 0; d < A_post.size(); ++d) A_post[d] += o.A_post[d];
  }
};

// One subject's filter over its visits from the first positive one, for each of the Q Gauss-Hermite nodes k, with
// the M detection-probability components d in columns c = d * Q + k of each step. Its steps refer to its columns,
// so it is not copied.
struct Subject {
  static constexpr double NEG_INF = Step::NEG_INF;
  static constexpr double clear[2] = {-100, 0};
  int vs, ve, v1, L, Q, M, C;
  std::vector<int> own, idx_d;
  VecD a_pool, lp0;
  std::vector<VecD> A_post_s;
  Columns cols;
  RowD u, lk;
  double value;
  std::vector<std::vector<int>> pres;
  std::vector<RowD> lk_before;
  std::vector<Step> steps;

  Subject(const Subject&) = delete;

  // stop_at_inf: stop with value -inf as soon as a node's likelihood is 0, which is all the log-likelihood needs
  Subject(const Data& D, const Params& p, int s, bool stop_at_inf) {
    vs = D.visit_start[s] - 1;
    ve = D.visit_end[s] - 1;
    v1 = D.first_pos[s] - 1;
    int ls = D.L_start[s] - 1;
    L = D.L_end[s] - D.L_start[s] + 1;
    Q = D.gh_nodes.size();
    M = p.Delta.size();
    C = M * Q;
    own.resize(L);
    cols.kappa.resize(L);
    for (int l = 0; l < L; ++l) {
      own[l] = D.L_idx[ls + l] - 1;
      cols.kappa[l] = p.kappa[own[l]];
    }
    A_post_s.resize(M);
    a_pool.resize(M);
    for (int d = 0; d < M; ++d) {
      A_post_s[d].resize(L);
      for (int l = 0; l < L; ++l) A_post_s[d][l] = p.A_post[d][own[l]];
      a_pool[d] = p.a_all[d] - A_post_s[d].sum();
    }
    int nv = ve - vs + 1;
    lp0.resize(nv);
    for (int i = 0; i < nv; ++i) lp0[i] = p.alpha_0 + D.G.row(vs + i).dot(p.beta_g);
    idx_d.resize(C);
    cols.kk.resize(C);
    cols.group.assign(Q, {});
    cols.A_post.resize(L, C);
    cols.a_pool.resize(C);
    cols.log_A.resize(C);
    cols.delta.resize(C);
    cols.lw_d.resize(C);
    for (int c = 0; c < C; ++c) {
      cols.kk[c] = c % Q;
      cols.group[c % Q].push_back(c);
      idx_d[c] = c / Q;
      cols.A_post.col(c) = A_post_s[idx_d[c]];
      cols.a_pool[c] = a_pool[idx_d[c]];
      cols.log_A[c] = p.log_A[idx_d[c]];
      cols.delta[c] = p.Delta[idx_d[c]];
      cols.lw_d[c] = p.log_omega[idx_d[c]];
    }
    u = (p.sigma * D.gh_nodes).transpose();
    lk = D.gh_log_weights.transpose();
    for (int k = 0; k < Q; ++k) {
      double before = 0;
      for (int v = vs; v < v1; ++v) before += log1m_inv_logit(lp0[v - vs] + u[k]);
      lk[k] += before;
    }
    cols.phi_U.resize(2);
    for (int o = 0; o < 2; ++o) cols.phi_U[o] = inv_logit(p.beta_keep + p.gamma_U + clear[o]);
    MatD F_U = MatD::Zero(L, Q), F_D = MatD::Zero(L, Q);
    RowD m = RowD::Zero(Q);
    steps.reserve(ve - v1 + 1);
    for (int v = v1; v <= ve; ++v) {
      double base = D.X_psi.row(v).dot(p.beta_psi);
      VecD log_p_O(2);
      log_p_O << log1m_inv_logit(base), log_inv_logit(base);
      MatD phi_D(L, 2);
      for (int l = 0; l < L; ++l) {
        double x = p.beta_keep + p.beta_age * D.log_d[D.a_start[v] - 1 + l];
        for (int o = 0; o < 2; ++o) phi_D(l, o) = inv_logit(x + clear[o]);
      }
      RowD e = (lp0[v - vs] + u.array()).matrix();
      pres.emplace_back(D.p_loc.begin() + (D.p_start[v] - 1), D.p_loc.begin() + D.p_end[v]);
      lk_before.push_back(lk);
      steps.emplace_back(std::move(F_U), std::move(F_D), std::move(m), D.type[v], pres.back(), std::move(e),
                         std::move(phi_D), std::move(log_p_O), cols, -1);
      const Step& st = steps.back();
      if (stop_at_inf && st.tot.minCoeff() == NEG_INF) {
        value = NEG_INF;
        return;
      }
      lk += st.tot;
      F_U = st.oU;
      F_D = st.oD;
      m = st.om;
    }
    value = log_sum_exp_row(lk);
  }

  // Adds the gradient of value to g
  void backward(const Data& D, const Params& p, Params& g, StepWork& ws) const {
    if (value == NEG_INF) return;
    int nv = ve - vs + 1;
    RowD w = (lk.array() - value).exp().matrix();
    VecD g_lp0 = VecD::Zero(nv), g_phi_U = VecD::Zero(2), g_kappa_s = VecD::Zero(L), g_a_pool = VecD::Zero(M);
    RowD g_u = RowD::Zero(Q);
    std::vector<VecD> g_A_post_s(M, VecD::Zero(L));
    StepGrad next, sg;
    next.F_Uk = MatD::Zero(L, Q);
    next.F_Dk = MatD::Zero(L, Q);
    next.mk = RowD::Zero(Q);
    for (int i = static_cast<int>(steps.size()) - 1; i >= 0; --i) {
      int v = v1 + i;
      const Step& st = steps[i];
      st.backward(w, next.F_Uk, next.F_Dk, next.mk, sg, ws);
      for (int k = 0; k < Q; ++k) {
        g_lp0[v - vs] += sg.logit_pi[k];
        g_u[k] += sg.logit_pi[k];
      }
      g_phi_U += sg.phi_U;
      for (int o = 0; o < 2; ++o) {
        for (int l = 0; l < L; ++l) {
          double pd = st.phi_D(l, o);
          double gx = sg.phi_D(l, o) * pd * (1 - pd);
          g.beta_keep += gx;
          g.beta_age += gx * D.log_d[D.a_start[v] - 1 + l];
        }
      }
      double ib = inv_logit(D.X_psi.row(v).dot(p.beta_psi));
      double g_base = -sg.log_p_O[0] * ib + sg.log_p_O[1] * (1 - ib);
      g.beta_psi += g_base * D.X_psi.row(v).transpose();
      g_kappa_s += sg.kappa;
      for (int c = 0; c < C; ++c) {
        int d = idx_d[c];
        g.log_A[d] += sg.log_A[c];
        g.Delta[d] += sg.delta[c];
        g.log_omega[d] += sg.lw_d[c];
        g_a_pool[d] += sg.a_pool[c];
        g_A_post_s[d] += sg.A_post.col(c);
      }
      std::swap(next, sg);
    }
    for (int k = 0; k < Q; ++k) {
      for (int v = vs; v < v1; ++v) {
        double gx = -w[k] * inv_logit(lp0[v - vs] + u[k]);
        g_lp0[v - vs] += gx;
        g_u[k] += gx;
      }
      g.sigma += g_u[k] * D.gh_nodes[k];
    }
    for (int i = 0; i < nv; ++i) {
      g.alpha_0 += g_lp0[i];
      g.beta_g += g_lp0[i] * D.G.row(vs + i).transpose();
    }
    for (int o = 0; o < 2; ++o) {
      double gx = g_phi_U[o] * cols.phi_U[o] * (1 - cols.phi_U[o]);
      g.beta_keep += gx;
      g.gamma_U += gx;
    }
    for (int d = 0; d < M; ++d) {
      g.a_all[d] += g_a_pool[d];
      for (int l = 0; l < L; ++l) g.A_post[d][own[l]] += g_A_post_s[d][l] - g_a_pool[d];
    }
    for (int l = 0; l < L; ++l) g.kappa[own[l]] += g_kappa_s[l];
  }
};

// Subject s's visits' probabilities of a new infection (in p_event) and its detected alleles' probabilities of being
// new (in p_new)
inline void subject_probabilities(const Data& D, const Params& p, int s, VecD& p_event, VecD& p_new) {
  Subject subject(D, p, s, false);
  int n = subject.steps.size();
  int Q = subject.Q;
  for (int i = 0; i < n; ++i) {
    int v = subject.v1 + i;
    const Step& st = subject.steps[i];
    // Each detection's probability of being new, averaged over the components given the visit (Wc) and over the
    // nodes given the visits so far
    if (st.np > 0) {
      RowD l_upto = subject.lk_before[i] + st.tot;
      RowD w_k = (l_upto.array() - log_sum_exp_row(l_upto)).exp().matrix();
      MatD pc = MatD::Zero(st.np, Q);
      for (int c = 0; c < subject.C; ++c) {
        if (st.all_inf || st.tot[st.kk[c]] == Step::NEG_INF) continue;
        pc.col(st.kk[c]) += st.Wc[c] * p_clone(st, c);
      }
      p_new.segment(D.p_start[v] - 1, st.np) = pc * w_k.transpose();
    }
    // The probability of a new infection: rerun the filter from the visit with and without one
    if (D.type[v] == 1) {
      Eigen::Vector2d l_w;
      for (int w = 0; w < 2; ++w) {
        MatD F_U = st.F_Uk, F_D = st.F_Dk;
        RowD m = st.mk, lw = subject.lk_before[i];
        for (int i2 = i; i2 < n; ++i2) {
          const Step& s2 = subject.steps[i2];
          Step rerun(F_U, F_D, m, s2.typ, subject.pres[i2], s2.logit_pi, s2.phi_D, s2.log_p_O, subject.cols,
                     i2 == i ? w : -1);
          lw += rerun.tot;
          if (lw.maxCoeff() == Step::NEG_INF) break;
          F_U = rerun.oU;
          F_D = rerun.oD;
          m = rerun.om;
        }
        l_w[w] = log_sum_exp_row(lw);
      }
      p_event[v] = std::exp(l_w[1] - log_sum_exp_row(l_w.transpose()));
    }
  }
}

}  // namespace likelihood

#endif
