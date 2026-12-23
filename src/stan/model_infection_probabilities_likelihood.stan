// Names follow the paper. G has rows g_it; X_psi has rows [1, log w_it, c_it] and beta_psi = [beta_0, beta_w, beta_c];
// u = sigma * Gauss-Hermite nodes; log_d = log(d / 30); omega = (omega_0, omega_delta, omega_1); Delta takes 0 and 1
// as 1e-10 and 1 - 1e-10.
functions {
    matrix phi_D_of(real base, vector log_d, real beta_age, vector clear) {
        return inv_logit(rep_matrix(base + beta_age * log_d, rows(clear)) + rep_matrix(clear', rows(log_d)));
    }

    tuple(real, vector, vector, real, vector) red_step(vector f_U, vector f_D, real m, int typ, array[] int pres,
                                                       real logit_pi, vector phi_U, matrix phi_D, vector kappa,
                                                       real log_A, vector A_post, real a_pool,
                                                       vector log_p_O, real delta) {
        int L = rows(f_U);
        int Q = rows(phi_U);
        int np = size(pres);
        matrix[L, Q] A;
        for (o in 1:Q) A[:, o] = phi_U[o] * f_U + phi_D[:, o] .* f_D;
        matrix[L, Q] GU;
        matrix[L, Q] GD;
        vector[Q] S;
        vector[Q] g = phi_U * (1 - delta);
        matrix[L, Q] ND;
        for (o in 1:Q) {
            ND[:, o] = (1 - delta) + delta * fmax(1 - A[:, o], 0);
            S[o] = sum(log(ND[:, o])) - delta * phi_U[o] * m;
            GU[:, o] = phi_U[o] * (1 - delta) * inv(ND[:, o]);
            GD[:, o] = (1 - delta) * phi_D[:, o] .* inv(ND[:, o]);
        }
        vector[Q] lc0 = rep_vector(negative_infinity(), Q);
        vector[Q] lc1 = rep_vector(negative_infinity(), Q);
        real log1m_p_new = log1m_inv_logit(logit_pi);
        for (o in 1:Q) {
            vector[np] dF_p = delta * A[pres, o];
            if (np == 0 || min(dF_p) > 0) {
                lc0[o] = log1m_p_new + log_p_O[o] + S[o] - sum(log(ND[pres, o])) + sum(log(dF_p));
            }
        }
        if (typ == 1) {
            real log_p_new = log_inv_logit(logit_pi);
            vector[np] k_p = kappa[pres];
            real lw = log_p_new - log1m_exp(log_A) + log_A - sum(log1m(delta * k_p));
            for (o in 1:Q) {
                vector[np] o_p = A[pres, o];
                vector[np] m_p = ND[pres, o] .* (1 - delta * k_p);
                if (min(1 - m_p) <= 0) continue;
                real log1m_r = 0;
                if (min(o_p) > 0) {
                    vector[np] den = o_p + k_p - delta * k_p .* o_p;
                    vector[np] h = k_p ./ den;
                    if (max(h) >= 0.5) {
                        log1m_r = log1m(prod((1 - delta * k_p) .* o_p ./ den));
                    } else {
                        log1m_r = log1m_exp(sum(log1m(h)));
                    }
                }
                lc1[o] = lw + log_p_O[o] + S[o] - sum(log(ND[pres, o])) + sum(log1m(m_p)) + log1m_r;
            }
        }
        real total = log_sum_exp(append_row(lc0, lc1));
        vector[np] p_clone = rep_vector(0, np);
        if (total == negative_infinity()) return (total, rep_vector(0, L), rep_vector(0, L), 0, p_clone);
        vector[Q] P0 = exp(lc0 - total);
        vector[L] HU = GU * P0;
        vector[L] HD = GD * P0;
        real h_pool = dot_product(g, P0);
        vector[L] nU;
        real nm;
        if (typ == 1) {
            vector[Q] P1 = exp(lc1 - total);
            real w = sum(P1);
            HU += (1 - A_post) .* (GU * P1);
            HD += (1 - A_post) .* (GD * P1);
            h_pool += dot_product(g, P1);
            nU = f_U .* HU + A_post * w;
            nm = m * h_pool + a_pool * w;
            if (np > 0) {
                vector[np] k_p = kappa[pres];
                for (o in 1:Q) {
                    if (P1[o] == 0) continue;
                    vector[np] o_p = A[pres, o];
                    vector[np] oD_p = phi_D[pres, o] .* f_D[pres];
                    vector[np] m_p = ND[pres, o] .* (1 - delta * k_p);
                    vector[np] pc = 1 - (1 - k_p) .* oD_p * delta ./ (1 - m_p);
                    if (min(o_p) > 0) {
                        vector[np] den = o_p + k_p - delta * k_p .* o_p;
                        real r = prod((1 - delta * k_p) .* o_p ./ den);
                        vector[np] n_missed = k_p * (1 - delta) ./ (1 - delta * k_p);
                        pc = (pc - r * (1 - (1 - n_missed) .* oD_p ./ o_p)) / (1 - r);
                    }
                    p_clone += P1[o] * pc;
                }
            }
        } else {
            nU = f_U .* HU;
            nm = m * h_pool;
        }
        if (np > 0) {
            for (o in 1:Q) if (P0[o] > 0) p_clone += P0[o] * phi_U[o] * f_U[pres] ./ A[pres, o];
        }
        vector[L] nD = f_D .* HD;
        if (np > 0) {
            nU[pres] = rep_vector(0, np);
            nD[pres] = rep_vector(1, np);
        }
        return (total, nU, nD, nm, p_clone);
    }

    tuple(real, vector, vector, real, vector) det_step(vector f_U, vector f_D, real m, int typ, array[] int pres,
                                                       real logit_pi, vector phi_U, matrix phi_D, vector kappa,
                                                       vector log_A, array[] vector A_post,
                                                       vector a_pool, vector log_p_O, vector log_omega,
                                                       vector Delta) {
        int L = rows(f_U);
        int Q = rows(Delta);
        int np = size(pres);
        vector[Q] l;
        array[Q] vector[L] U;
        array[Q] vector[L] D;
        vector[Q] M;
        matrix[np, Q] pc;
        for (d in 1:Q) {
            tuple(real, vector[L], vector[L], real, vector[np]) st = red_step(f_U, f_D, m, typ, pres, logit_pi, phi_U,
                phi_D, kappa, log_A[d], A_post[d], a_pool[d], log_p_O, Delta[d]);
            l[d] = log_omega[d] + st.1;
            U[d] = st.2;
            D[d] = st.3;
            M[d] = st.4;
            pc[:, d] = st.5;
        }
        real total = log_sum_exp(l);
        vector[L] nU = rep_vector(0, L);
        vector[L] nD = rep_vector(0, L);
        real nm = 0;
        vector[np] p_clone = rep_vector(0, np);
        if (total == negative_infinity()) return (total, nU, nD, nm, p_clone);
        vector[Q] post = softmax(l);
        for (d in 1:Q) {
            if (post[d] == 0) continue;
            nU += post[d] * U[d];
            nD += post[d] * D[d];
            nm += post[d] * M[d];
            p_clone += post[d] * pc[:, d];
        }
        return (total, nU, nD, nm, p_clone);
    }

    tuple(row_vector, matrix, matrix, row_vector) batch_step(matrix F_Uk, matrix F_Dk, row_vector mk, int typ,
                                                             array[] int pres, row_vector logit_pi, vector phi_U,
                                                             matrix phi_D, vector kappa, row_vector log_A,
                                                             matrix A_post, row_vector a_pool,
                                                             vector log_p_O, row_vector delta, row_vector lw_d,
                                                             array[] int idx_k, int force) {
        int L = rows(F_Uk);
        int K = cols(F_Uk);
        int C = size(idx_k);
        int Q = rows(phi_U);
        int np = size(pres);
        matrix[L, C] F_U = F_Uk[:, idx_k];
        matrix[L, C] F_D = F_Dk[:, idx_k];
        row_vector[C] m = mk[idx_k];
        row_vector[C] e = logit_pi[idx_k];
        row_vector[L] ones_L = rep_row_vector(1, L);
        row_vector[np] ones_p = rep_row_vector(1, np);
        row_vector[C] one_m_delta = 1 - delta;
        array[Q] matrix[L, C] A;
        array[Q] matrix[L, C] GU;
        array[Q] matrix[L, C] GD;
        array[Q] matrix[L, C] ND;
        matrix[Q, C] S;
        for (o in 1:Q) {
            A[o] = phi_U[o] * F_U + diag_pre_multiply(phi_D[:, o], F_D);
            ND[o] = rep_matrix(one_m_delta, L) + diag_post_multiply(fmax(1 - A[o], 0), delta);
            S[o] = ones_L * log(ND[o]) - phi_U[o] * (delta .* m);
            matrix[L, C] R = diag_post_multiply(inv(ND[o]), one_m_delta);
            GU[o] = phi_U[o] * R;
            GD[o] = diag_pre_multiply(phi_D[:, o], R);
        }
        matrix[Q, C] lc0 = rep_matrix(negative_infinity(), Q, C);
        if (force != 1) {
            row_vector[C] base = log1m_inv_logit(e) + np * log(delta);
            for (o in 1:Q) {
                matrix[np, C] o_p = A[o][pres, :];
                matrix[np, C] o_log = o_p;
                array[C] int bad;
                for (c in 1:C) {
                    bad[c] = np > 0 && min(o_p[:, c]) < 1e-300;
                    if (bad[c]) o_log[:, c] = rep_vector(1, np);
                }
                lc0[o] = base + log_p_O[o] + S[o] + ones_p * log(o_log) - ones_p * log(ND[o][pres, :]);
                for (c in 1:C) if (bad[c]) lc0[o, c] = negative_infinity();
            }
        }
        int with_new = typ == 1 && force != 0;
        matrix[Q, C] lc1 = rep_matrix(negative_infinity(), Q, C);
        if (with_new) {
            row_vector[C] base = log_inv_logit(e);
            matrix[np, C] K_p = rep_matrix(kappa[pres], C);
            matrix[np, C] dk = kappa[pres] * delta;
            row_vector[C] lw = base - log1m_exp(log_A) + log_A - ones_p * log1m(dk);
            for (o in 1:Q) {
                matrix[np, C] o_p = A[o][pres, :];
                matrix[np, C] nd_p = ND[o][pres, :];
                matrix[np, C] m_p = nd_p .* (1 - dk);
                matrix[np, C] den = o_p + K_p - dk .* o_p;
                matrix[np, C] h = K_p ./ den;
                matrix[np, C] one_m_h = (1 - dk) .* o_p ./ den;
                row_vector[C] r = one_m_h[1];
                for (i in 2:np) r = r .* one_m_h[i];
                row_vector[C] form_r = log1m(fmin(r, 0.5));
                row_vector[C] form_h = log1m_exp(ones_p * log1m(fmin(h, 0.5)));
                row_vector[C] log1m_r = rep_row_vector(0, C);
                for (c in 1:C) {
                    if (min(o_p[:, c]) > 0) log1m_r[c] = max(h[:, c]) >= 0.5 ? form_r[c] : form_h[c];
                }
                lc1[o] = lw + log_p_O[o] + S[o] - ones_p * log(nd_p) + ones_p * log1m(m_p) + log1m_r;
                for (c in 1:C) if (max(m_p[:, c]) >= 1) lc1[o, c] = negative_infinity();
            }
        }
        matrix[2 * Q, C] LC = append_row(lc0, lc1);
        row_vector[C] total;
        row_vector[C] shift;
        for (c in 1:C) {
            total[c] = log_sum_exp(LC[:, c]);
            shift[c] = total[c] == negative_infinity() ? 0 : total[c];
        }
        if (max(total) == negative_infinity()) {
            return (rep_row_vector(negative_infinity(), K), rep_matrix(0, L, K), rep_matrix(0, L, K),
                    rep_row_vector(0, K));
        }
        matrix[2 * Q, C] P = exp(LC - rep_matrix(shift, 2 * Q));
        matrix[L, C] HU = diag_post_multiply(GU[1], P[1]);
        matrix[L, C] HD = diag_post_multiply(GD[1], P[1]);
        row_vector[C] h_pool = phi_U[1] * P[1];
        for (o in 2:Q) {
            HU += diag_post_multiply(GU[o], P[o]);
            HD += diag_post_multiply(GD[o], P[o]);
            h_pool += phi_U[o] * P[o];
        }
        matrix[L, C] nU;
        row_vector[C] nm;
        if (with_new) {
            matrix[L, C] GPU = diag_post_multiply(GU[1], P[Q + 1]);
            matrix[L, C] GPD = diag_post_multiply(GD[1], P[Q + 1]);
            row_vector[C] w = P[Q + 1];
            h_pool += phi_U[1] * P[Q + 1];
            for (o in 2:Q) {
                GPU += diag_post_multiply(GU[o], P[Q + o]);
                GPD += diag_post_multiply(GD[o], P[Q + o]);
                h_pool += phi_U[o] * P[Q + o];
                w += P[Q + o];
            }
            HU += (1 - A_post) .* GPU;
            HD += (1 - A_post) .* GPD;
            nU = F_U .* HU + diag_post_multiply(A_post, w);
            nm = m .* (one_m_delta .* h_pool) + a_pool .* w;
        } else {
            nU = F_U .* HU;
            nm = m .* (one_m_delta .* h_pool);
        }
        matrix[L, C] nD = F_D .* HD;
        if (np > 0) {
            nU[pres, :] = rep_matrix(0, np, C);
            nD[pres, :] = rep_matrix(1, np, C);
        }
        row_vector[C] l = lw_d + total;
        row_vector[K] tot_k;
        matrix[C, K] W = rep_matrix(0, C, K);
        int D = C %/% K;
        for (k in 1:K) {
            vector[D] lk;
            for (d in 1:D) lk[d] = l[(d - 1) * K + k];
            tot_k[k] = log_sum_exp(lk);
            if (tot_k[k] > negative_infinity()) for (d in 1:D) W[(d - 1) * K + k, k] = exp(lk[d] - tot_k[k]);
        }
        return (tot_k, nU * W, nD * W, nm * W);
    }

    real subject_log_lik(int s, array[] int visit_start, array[] int visit_end, array[] int first_pos,
                         array[] int type, matrix G, matrix X_psi, array[] int p_start, array[] int p_end,
                         array[] int p_loc, array[] int L_start, array[] int L_end, array[] int L_idx,
                         array[] int a_start, vector log_d, vector gh_nodes, vector gh_log_weights,
                         real alpha_0, vector beta_g, vector kappa,
                         vector log_A, array[] vector A_post, vector a_all, vector beta_psi,
                         real gamma_U, real beta_age, real beta_keep, real sigma, vector Delta,
                         vector log_omega) {
        int Q = rows(gh_nodes);
        array[L_end[s] - L_start[s] + 1] int own = L_idx[L_start[s]:L_end[s]];
        int L = size(own);
        vector[L] kappa_s = kappa[own];
        array[Q] vector[L] A_post_s;
        vector[Q] a_pool;
        for (d in 1:Q) {
            A_post_s[d] = A_post[d][own];
            a_pool[d] = a_all[d] - sum(A_post_s[d]);
        }
        int vs = visit_start[s];
        int ve = visit_end[s];
        int v1 = first_pos[s];
        vector[ve - vs + 1] logit_pi_0 = alpha_0 + G[vs:ve] * beta_g;
        // O = 0 (carriage clears) and O = 1
        vector[2] clear = [-100, 0]';
        int C = Q * Q;
        array[C] int idx_k;
        array[C] int idx_d;
        for (d in 1:Q) {
            for (k in 1:Q) {
                idx_k[(d - 1) * Q + k] = k;
                idx_d[(d - 1) * Q + k] = d;
            }
        }
        matrix[L, C] A_post_c;
        for (c in 1:C) A_post_c[:, c] = A_post_s[idx_d[c]];
        row_vector[C] a_pool_c = a_pool[idx_d]';
        row_vector[C] log_A_c = log_A[idx_d]';
        row_vector[C] delta_c = Delta[idx_d]';
        row_vector[C] lw_d = log_omega[idx_d]';
        row_vector[Q] u = sigma * gh_nodes';
        matrix[L, Q] F_U = rep_matrix(0, L, Q);
        matrix[L, Q] F_D = rep_matrix(0, L, Q);
        row_vector[Q] m = rep_row_vector(0, Q);
        row_vector[Q] lk = gh_log_weights';
        for (k in 1:Q) lk[k] += sum(log1m_inv_logit(logit_pi_0[1:(v1 - vs)] + u[k]));
        vector[2] phi_U = inv_logit(beta_keep + gamma_U + clear);
        for (v in v1:ve) {
            real base = X_psi[v] * beta_psi;
            vector[2] log_p_O = [log1m_inv_logit(base), log_inv_logit(base)]';
            tuple(row_vector[Q], matrix[L, Q], matrix[L, Q], row_vector[Q]) st = batch_step(F_U, F_D, m, type[v],
                p_loc[p_start[v]:p_end[v]], logit_pi_0[v - vs + 1] + u, phi_U,
                phi_D_of(beta_keep, segment(log_d, a_start[v], L), beta_age, clear), kappa_s, log_A_c, A_post_c,
                a_pool_c, log_p_O, delta_c, lw_d, idx_k, -1);
            if (min(st.1) == negative_infinity()) return negative_infinity();
            lk += st.1;
            F_U = st.2;
            F_D = st.3;
            m = st.4;
        }
        return log_sum_exp(lk);
    }

    real partial_log_lik(array[] int subjects, int start, int end, array[] int visit_start, array[] int visit_end,
                         array[] int first_pos, array[] int type, matrix G, matrix X_psi, array[] int p_start,
                         array[] int p_end, array[] int p_loc, array[] int L_start, array[] int L_end,
                         array[] int L_idx, array[] int a_start, vector log_d, vector gh_nodes,
                         vector gh_log_weights, real alpha_0, vector beta_g,
                         vector kappa, vector log_A, array[] vector A_post, vector a_all,
                         vector beta_psi, real gamma_U, real beta_age, real beta_keep, real sigma,
                         vector Delta, vector log_omega) {
        real ll = 0;
        for (s in start:end) {
            ll += subject_log_lik(s, visit_start, visit_end, first_pos, type, G, X_psi, p_start, p_end, p_loc,
                                  L_start, L_end, L_idx, a_start, log_d, gh_nodes, gh_log_weights,
                                  alpha_0, beta_g, kappa, log_A, A_post, a_all, beta_psi,
                                  gamma_U, beta_age, beta_keep, sigma, Delta, log_omega);
        }
        return ll;
    }
}

data {
    int<lower=1> N_subjects;
    int<lower=1> V;
    int<lower=1> J;
    int<lower=0> K_g;
    int<lower=2> K_psi;
    array[N_subjects] int<lower=1> visit_start;
    array[N_subjects] int<lower=1> visit_end;
    array[V] int<lower=0, upper=1> type;
    matrix[V, K_g] G;
    matrix[V, K_psi] X_psi;
    int<lower=0> P;
    array[V] int<lower=1> p_start;
    array[V] int<lower=0> p_end;
    int<lower=0> NL;
    array[N_subjects] int<lower=1> L_start;
    array[N_subjects] int<lower=0> L_end;
    array[NL] int<lower=1, upper=J> L_idx;
    array[P] int<lower=1> p_loc;
    int<lower=0> N_age;
    array[V] int<lower=1> a_start;
    vector[N_age] log_d;
    int<lower=1> Q;
    vector[Q] gh_nodes;
    vector[Q] gh_log_weights;
}

transformed data {
    if (Q != 3) reject("Q must be 3");
    array[N_subjects] int subjects;
    for (s in 1:N_subjects) subjects[s] = s;
    array[N_subjects] int first_pos;
    for (s in 1:N_subjects) {
        first_pos[s] = visit_end[s] + 1;
        for (v in visit_start[s]:visit_end[s]) {
            if (type[v] == 1) {
                first_pos[s] = v;
                break;
            }
        }
    }
}

parameters {
    vector[J] alpha_a;
    real alpha_0;
    vector[K_g] beta_g;
    real beta_0;
    real<upper=0> beta_w;
    vector[K_psi - 2] beta_c;
    real gamma_U;
    real beta_age;
    real beta_keep;
    real<lower=0> sigma;
    real<lower=0, upper=1> delta;
    simplex[3] omega;
}

transformed parameters {
    vector[K_psi] beta_psi = append_row([beta_0, beta_w]', beta_c);
}

model {
    vector[J] kappa = inv_logit(alpha_a);
    vector[Q] Delta = [1e-10, delta, 1 - 1e-10]';
    vector[Q] log_omega = log(omega);
    vector[Q] log_A;
    array[Q] vector[J] A_post;
    vector[Q] a_all;
    for (d in 1:Q) {
        log_A[d] = sum(log1m(Delta[d] * kappa));
        A_post[d] = kappa * (1 - Delta[d]) ./ (1 - Delta[d] * kappa);
        a_all[d] = sum(A_post[d]);
    }
    target += reduce_sum(partial_log_lik, subjects, 1, visit_start, visit_end, first_pos, type, G,
                         X_psi, p_start, p_end, p_loc, L_start, L_end, L_idx, a_start, log_d, gh_nodes,
                         gh_log_weights, alpha_0, beta_g, kappa, log_A, A_post, a_all,
                         beta_psi, gamma_U, beta_age, beta_keep, sigma, Delta, log_omega);
}

generated quantities {
    vector[V] p_event;
    vector[P] p_new;
    {
        vector[J] kappa = inv_logit(alpha_a);
        vector[Q] Delta = [1e-10, delta, 1 - 1e-10]';
        vector[Q] log_omega = log(omega);
        vector[Q] log_A;
        array[Q] vector[J] A_post;
        vector[Q] a_all;
        vector[2] clear = [-100, 0]';
        vector[2] phi_U = inv_logit(beta_keep + gamma_U + clear);
        int C = Q * Q;
        array[C] int idx_k;
        array[C] int idx_d;
        for (d in 1:Q) {
            log_A[d] = sum(log1m(Delta[d] * kappa));
            A_post[d] = kappa * (1 - Delta[d]) ./ (1 - Delta[d] * kappa);
            a_all[d] = sum(A_post[d]);
            for (k in 1:Q) {
                idx_k[(d - 1) * Q + k] = k;
                idx_d[(d - 1) * Q + k] = d;
            }
        }
        row_vector[C] log_A_c = log_A[idx_d]';
        row_vector[C] delta_c = Delta[idx_d]';
        row_vector[C] lw_d = log_omega[idx_d]';
        row_vector[Q] u = sigma * gh_nodes';
        for (s in 1:N_subjects) {
            int vs = visit_start[s];
            int ve = visit_end[s];
            int nv = ve - vs + 1;
            int p0 = p_start[vs];
            array[L_end[s] - L_start[s] + 1] int own = L_idx[L_start[s]:L_end[s]];
            int L = size(own);
            vector[L] kappa_s = kappa[own];
            array[Q] vector[L] A_post_s;
            vector[Q] a_pool;
            for (d in 1:Q) {
                A_post_s[d] = A_post[d][own];
                a_pool[d] = a_all[d] - sum(A_post_s[d]);
            }
            matrix[L, C] A_post_c;
            for (c in 1:C) A_post_c[:, c] = A_post_s[idx_d[c]];
            row_vector[C] a_pool_c = a_pool[idx_d]';
            array[nv] matrix[L, 2] phi_D;
            array[nv] vector[2] log_p_O;
            for (i in 1:nv) {
                int v = vs + i - 1;
                real base = X_psi[v] * beta_psi;
                log_p_O[i] = [log1m_inv_logit(base), log_inv_logit(base)]';
                if (L > 0) phi_D[i] = phi_D_of(beta_keep, segment(log_d, a_start[v], L), beta_age, clear);
            }
            array[nv] matrix[L, Q] F_U_at;
            array[nv] matrix[L, Q] F_D_at;
            matrix[nv, Q] m_at;
            matrix[nv, Q] l_before;
            matrix[nv, Q] l_upto;
            matrix[p_end[ve] - p0 + 1, Q] pc;
            for (k in 1:Q) {
                vector[L] f_U = rep_vector(0, L);
                vector[L] f_D = rep_vector(0, L);
                real m = 0;
                real pre = gh_log_weights[k];
                for (v in vs:ve) {
                    int i = v - vs + 1;
                    F_U_at[i][:, k] = f_U;
                    F_D_at[i][:, k] = f_D;
                    m_at[i, k] = m;
                    l_before[i, k] = pre;
                    tuple(real, vector[L], vector[L], real, vector[p_end[v] - p_start[v] + 1]) st = det_step(f_U, f_D, m,
                        type[v], p_loc[p_start[v]:p_end[v]], alpha_0 + G[v] * beta_g + u[k], phi_U, phi_D[i],
                        kappa_s, log_A, A_post_s, a_pool, log_p_O[i], log_omega, Delta);
                    pre += st.1;
                    l_upto[i, k] = pre;
                    if (p_end[v] >= p_start[v]) pc[(p_start[v] - p0 + 1):(p_end[v] - p0 + 1), k] = st.5;
                    f_U = st.2;
                    f_D = st.3;
                    m = st.4;
                }
            }
            for (i in 1:nv) {
                int v = vs + i - 1;
                p_event[v] = 0;
                if (type[v] == 1) {
                    vector[2] l_w;
                    for (w in 0:1) {
                        matrix[L, Q] g_U = F_U_at[i];
                        matrix[L, Q] g_D = F_D_at[i];
                        row_vector[Q] g_m = m_at[i];
                        row_vector[Q] lw = l_before[i];
                        for (v2 in v:ve) {
                            int i2 = v2 - vs + 1;
                            tuple(row_vector[Q], matrix[L, Q], matrix[L, Q], row_vector[Q]) st = batch_step(
                                g_U, g_D, g_m, type[v2], p_loc[p_start[v2]:p_end[v2]],
                                alpha_0 + G[v2] * beta_g + u, phi_U, phi_D[i2], kappa_s, log_A_c, A_post_c,
                                a_pool_c, log_p_O[i2], delta_c, lw_d, idx_k, v2 == v ? w : -1);
                            lw += st.1;
                            if (max(lw) == negative_infinity()) break;
                            g_U = st.2;
                            g_D = st.3;
                            g_m = st.4;
                        }
                        l_w[w + 1] = log_sum_exp(lw);
                    }
                    p_event[v] = exp(l_w[2] - log_sum_exp(l_w));
                }
                if (p_end[v] >= p_start[v]) {
                    p_new[p_start[v]:p_end[v]] = pc[(p_start[v] - p0 + 1):(p_end[v] - p0 + 1)] * softmax(l_upto[i]');
                }
            }
        }
    }
}
