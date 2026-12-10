data {
    int<lower=0> N_infection; // Number of unique infection covariate patterns
    int<lower=0> N; // Number of unique allele-covariate patterns with an infection present
    int<lower=0> K_infection_general;
    int<lower=0> K_infection_persistent; // Number of persistent covariates for infections
    int<lower=1> K_alleles_persistent; // Number of persistent covariates for alleles
    int<lower=1> J; // Number of alleles

    matrix[N_infection, K_infection_general] X_infection_general_z;
    matrix[N_infection, K_infection_persistent] X_infection_persistent_z;
    array[N_infection] int<lower=0> z_present; // Subject-times with an infection present
    array[N_infection] int<lower=0> z_total; // Subject-times

    matrix[N, K_infection_general] X_infection_general;
    matrix[N, K_infection_persistent] X_infection_persistent;
    matrix[N, K_alleles_persistent] X_alleles_persistent;
    array[N] int<lower=1,upper=J> group; // Alleles
    array[N] int<lower=0> y_present; // Subject-times with the allele present
    array[N] int<lower=0> y_total; // Subject-times with an infection present
}

transformed data {
    // Whether the allele has been observed before
    vector[N] has_history;
    for (n in 1:N) {
        has_history[n] = sum(abs(X_alleles_persistent[n])) > 0;
    }
}

parameters {
    real mu_alpha_alleles_new;
    real<lower=0> sigma_alpha_alleles_new;
    real<lower=0> a_drop_out;
    real<lower=0> b_drop_out;
    vector[K_alleles_persistent] mu_alleles_old;
    vector<lower=0>[K_alleles_persistent] sigma_alleles_old;

    real alpha_infection;
    vector[K_infection_general] beta_infection_general;
    vector<lower=0>[K_infection_persistent] beta_infection_persistent;

    vector<lower=0, upper=1>[J] drop_out;
    // Non-centered allele effects
    vector[J] alpha_alleles_new_z;
    matrix[J, K_alleles_persistent] beta_alleles_old_z;
}

transformed parameters {
    vector[J] alpha_alleles_new = mu_alpha_alleles_new + sigma_alpha_alleles_new * alpha_alleles_new_z;
    matrix[J, K_alleles_persistent] beta_alleles_old;
    for (k in 1:K_alleles_persistent) {
        beta_alleles_old[, k] = mu_alleles_old[k] + sigma_alleles_old[k] * beta_alleles_old_z[, k];
    }
}

model {
    mu_alpha_alleles_new ~ normal(-3, 10);
    sigma_alpha_alleles_new ~ cauchy(0, 10);
    a_drop_out ~ exponential(1);
    b_drop_out ~ exponential(1);
    mu_alleles_old ~ normal(0, 10);
    sigma_alleles_old ~ cauchy(0, 10);

    alpha_infection ~ normal(-3, 10);
    beta_infection_general ~ normal(0, 10);
    beta_infection_persistent ~ normal(0, 10);

    alpha_alleles_new_z ~ std_normal();
    to_vector(beta_alleles_old_z) ~ std_normal();
    drop_out ~ beta(a_drop_out, b_drop_out);

    z_present ~ binomial_logit(z_total, alpha_infection +
        X_infection_general_z * beta_infection_general +
        X_infection_persistent_z * beta_infection_persistent);

    vector[N] logit_p_new_infection = alpha_infection + X_infection_general * beta_infection_general;
    vector[N] logit_p_any_infection = logit_p_new_infection + X_infection_persistent * beta_infection_persistent;
    vector[N] p_any_infection = inv_logit(logit_p_any_infection);
    vector[N] p_old_infection = -expm1(log1m_inv_logit(logit_p_any_infection) - log1m_inv_logit(logit_p_new_infection));

    vector[N] p_allele_if_new = inv_logit(alpha_alleles_new[group]);
    vector[N] p_allele_if_old = has_history .* inv_logit(rows_dot_product(X_alleles_persistent, beta_alleles_old[group])) +
        (1 - has_history) .* p_allele_if_new .* drop_out[group];
    vector[N] p_allele_new = p_allele_if_new .* inv_logit(logit_p_new_infection);
    vector[N] p_allele_old = p_allele_if_old .* p_old_infection;

    y_present ~ binomial(y_total, (1 - (1 - p_allele_new) .* (1 - p_allele_old)) ./ p_any_infection);
}
