#' determine_probabilities_simple
#'
#' Determine whether an allele is new or persistent using a simple rule.
#' For each subject, an allele is counted as persistent if it has been observed
#' in both the `n_lags` most recent samples (e.g., visits) and the `t_lag` most
#' recent times (e.g., days). Otherwise, it is counted as new.
#'
#' @export
#' @param dataset A complete longitudinal dataset with columns `allele`,
#' `subject`, `time`, and `present.`
#' @param n_lags Number of most recent samples to check for a previous
#' observation of the allele.
#' @param t_lag Number of most recent times to check for a previous
#' observation of the allele.
#' @return A named list with (1) `probability_new` as a 0/1 vector of whether
#' the corresponding allele in the dataset was from a new infection (NA if not
#' present), (2) `probability_new_infection` as a 0/1 vector of whether any
#' allele at the row's subject and time was from a new infection, and (3)
#' `fit` as `NULL` (for consistency with the likelihood-based model).
#' @examples
#'
#' dataset <- data.frame(allele = rep(c('A', 'B', 'C', 'D', 'E'), 5),
#'     subject = rep('A', 25),
#'     time = rep(1:5, each = 5),
#'     present = c(0,0,0,0,0, 1,0,0,1,0, 1,0,0,0,0, 1,0,0,0,0, 0,0,0,0,0))
#'
#' probabilities_simple <- determine_probabilities_simple(dataset)
#' dataset$probability_new <- probabilities_simple$probability_new
#' dataset$probability_new_infection <-
#'     probabilities_simple$probability_new_infection
#'
#' @import dplyr
#'
determine_probabilities_simple <- function(dataset,
                                           n_lags = 3,
                                           t_lag = Inf) {
    if (any(!c("allele", "subject", "time", "present") %in%
            colnames(dataset))) {
        stop("dataset must contain the columns:
             allele, subject, time, present")
    }

    check_alleles_unique_across_loci(dataset)
    check_alleles_same_across_subject_times(dataset)

    if (n_lags < 1) {
        stop("n_lags must be >= 1")
    }

    if (t_lag < 0) {
        stop("t_lag must be >= 0")
    }

    if (any(!dataset$present %in% c(0,1))) {
        stop("present column must be 0/1")
    }

    if (nrow(dataset) == 0) {
        return(list(probability_new = numeric(0),
                    probability_new_infection = numeric(0),
                    fit = NULL))
    }

    group <- subject_allele_group(dplyr::ungroup(dataset))
    present <- dataset$present == 1

    # Present in any of the n_lags previous samples of the subject-allele
    ord <- order(group, dataset$time)
    sorted_group <- group[ord]
    sorted_present <- present[ord]
    recent_present_sorted <- logical(length(ord))
    for (k in seq_len(n_lags)) {
        previous <- seq_along(ord) - k
        has_previous <- previous >= 1
        previous <- pmax(previous, 1)
        recent_present_sorted <- recent_present_sorted |
            (has_previous & sorted_present[previous] &
                 sorted_group[previous] == sorted_group)
    }
    recent_present <- logical(length(ord))
    recent_present[ord] <- recent_present_sorted

    lag_present <- any_flagged_in_window(group, dataset$time, present, t_lag)

    probabilities <- ifelse(present,
                            ifelse(lag_present & recent_present, 0, 1), NA)
    probabilities_new_infection <- stats::ave(
        as.numeric(present & !(lag_present & recent_present)),
        dataset$subject, dataset$time, FUN = max)

    return(list(probability_new = probabilities,
                probability_new_infection = probabilities_new_infection,
                fit = NULL))
}

#' determine_probabilities_likelihood
#'
#' Determine whether an allele is new or persistent using the likelihood-based
#' model. The model follows which alleles each subject carries over time: at
#' each time point, existing carriage persists or clears, a new infection can
#' arrive, and each carried allele is detected or missed. The model is fit by
#' maximum likelihood with L-BFGS, and the fit gives the probability each
#' detected allele is new and the probability of a new infection at each time
#' point.
#'
#' @export
#' @param dataset A complete longitudinal dataset with columns `allele`,
#' `subject`, `time`, `present`, and `present_infection`. Positive time points
#' without genotyping (`present == 2`) must be imputed first.
#' @param general_covariates A character vector of column names in the dataset
#' corresponding to covariates that affect the probability of a new infection
#' (e.g., season).
#' @param persistence_covariates A character vector of column names in the
#' dataset corresponding to covariates that affect the probability that
#' existing carriage persists (e.g., treatment).
#' @param threads Number of threads used to compute the likelihood
#' @param iter Maximum number of optimizer iterations
#' @param tol_rel_obj The optimizer stops when the relative change in the
#' log-likelihood falls below `tol_rel_obj` times the machine precision
#' @param refresh Optimizer progress will be printed every `refresh` iterations
#' (0 for none)
#' @return A named list with (1) `probability_new` as a vector of the
#' probabilities the corresponding alleles in the dataset were from new
#' infections (NA if not present), (2) `probability_new_infection` as a vector
#' of the probabilities a new infection arrived at the row's subject and time,
#' and (3) `fit` as a list of the parameter `estimates`, the maximized
#' `log_likelihood`, the numbers of optimizer `iterations` and likelihood
#' `evaluations`, whether the optimizer `converged`, and its stopping
#' `message`.
#' @import dplyr
#'
determine_probabilities_likelihood <- function(dataset,
                                               general_covariates = NULL,
                                               persistence_covariates = NULL,
                                               threads = 1,
                                               iter = 10000,
                                               tol_rel_obj = 1e8,
                                               refresh = 0) {
    if (any(!c("allele", "subject", "time", "present", "present_infection") %in%
            colnames(dataset))) {
        stop("dataset must contain the columns:
             allele, subject, time, present, present_infection")
    }

    check_alleles_unique_across_loci(dataset)
    check_alleles_same_across_subject_times(dataset)

    if (any(!dataset$present %in% c(0,1))) {
        stop("present column must be 0/1 (impute positive time points without
             genotyping first)")
    }

    covariates <- c(general_covariates, persistence_covariates)
    if (!all(vapply(dataset[covariates], is.numeric, logical(1)))) {
        stop("general_covariates and persistence_covariates columns must be
             numeric")
    }

    if (!constant_within_groups(group_id(dataset, c("subject", "time")),
                                dataset[covariates])) {
        stop("dataset not valid: general_covariates and persistence_covariates
             should be the same at a subject-time")
    }

    if (!any(dataset$present == 1)) {
        return(list(probability_new = rep(NA_real_, nrow(dataset)),
                    probability_new_infection = rep(0, nrow(dataset)),
                    fit = NULL))
    }

    model_data <- likelihood_model_data(dataset, general_covariates,
                                        persistence_covariates)

    # Start with frequent samples that detect nothing and detected carriage
    # that survives, which avoids an optimum in which every sample detects
    # everything
    init <- list(
        alpha_a = rep(-4, model_data$model$J),
        alpha_0 = -2.5,
        beta_g = rep(0, length(general_covariates)),
        beta_0 = -1,
        beta_w = -1,
        beta_c = rep(0, length(persistence_covariates)),
        gamma_U = -2,
        beta_age = 1,
        beta_keep = 5,
        sigma = 0.8,
        delta = 0.8,
        omega = c(0.5, 0.45, 0.05))

    result <- fit_likelihood(model_data$model, init, iter, tol_rel_obj,
                             threads, refresh)
    # The line search fails when estimates run toward the edge of the
    # parameter space (e.g., an allele in every new infection), which is
    # common in small datasets
    if (!result$fit$converged) {
        warning("the optimizer stopped before converging (",
                result$fit$message, "), likely because some estimates are at ",
                "the edge of the parameter space; using its final estimates")
    }

    probabilities_new <- result$p_new[
        match_rows(dataset, model_data$detected, c("subject", "time", "allele"))]
    probabilities_new_infection <- result$p_event[
        match_rows(dataset, model_data$visits, c("subject", "time"))]

    return(list(probability_new = probabilities_new,
                probability_new_infection = probabilities_new_infection,
                fit = result$fit))
}

# Data for the likelihood-based model. Visits are ordered by subject and time,
# and detected alleles by visit and allele. Each subject's filter runs on the
# alleles it ever has detected, and only alleles detected in some subject are
# modeled.
likelihood_model_data <- function(dataset,
                                  general_covariates,
                                  persistence_covariates) {
    visit_id <- group_id(dataset, c("subject", "time"))
    visit_rows <- which(!duplicated(visit_id))
    visits <- dataset[visit_rows,
                      unique(c("subject", "time", "present_infection",
                               general_covariates, persistence_covariates))]
    visits$n_present <- tabulate(visit_id[dataset$present == 1],
                                 nbins = length(visit_rows))
    visits <- visits %>%
        dplyr::arrange(.data$subject, .data$time) %>%
        dplyr::group_by(.data$subject) %>%
        dplyr::mutate(log_gap = ifelse(dplyr::row_number() == 1, 0,
                                       log(.data$time -
                                               dplyr::lag(.data$time)))) %>%
        dplyr::ungroup() %>%
        dplyr::mutate(v = dplyr::row_number())

    if (any((visits$n_present > 0) != (visits$present_infection == 1))) {
        stop("present_infection must be 1 exactly at the subject-times with an
             allele present")
    }

    subject_index <- match(visits$subject, unique(visits$subject))
    n_subjects <- max(subject_index)
    visit_start <- match(seq_len(n_subjects), subject_index)
    visit_end <- length(subject_index) + 1L -
        match(seq_len(n_subjects), rev(subject_index))

    detected <- dataset %>%
        dplyr::filter(.data$present == 1) %>%
        dplyr::mutate(allele = as.character(.data$allele)) %>%
        dplyr::select("subject", "time", "allele") %>%
        dplyr::inner_join(visits %>% dplyr::select("subject", "time", "v"),
                          by = c("subject", "time"))
    alleles <- sort(unique(detected$allele))
    detected <- detected %>%
        dplyr::mutate(a = match(.data$allele, alleles)) %>%
        dplyr::arrange(.data$v, .data$a)
    J <- length(alleles)
    counts <- tabulate(detected$v, nbins = nrow(visits))
    p_end <- cumsum(counts)
    detected_subject <- subject_index[detected$v]

    # Time each allele was first detected in each subject
    first_time <- matrix(Inf, n_subjects, J)
    first_rows <- !duplicated(cbind(detected_subject, detected$a))
    first_time[cbind(detected_subject, detected$a)[first_rows, , drop = FALSE]] <-
        detected$time[first_rows]

    # Each subject's alleles and each detection's position among them
    own <- lapply(split(detected$a, factor(detected_subject,
                                           levels = seq_len(n_subjects))),
                  function(a) sort(unique(a)))
    n_own <- unname(lengths(own))
    own_position <- matrix(0L, n_subjects, J)
    own_position[cbind(rep(seq_len(n_subjects), n_own), unlist(own))] <-
        sequence(n_own)
    p_loc <- own_position[cbind(detected_subject, detected$a)]

    # log(days since first detection / 30) of the subject's alleles at each
    # visit, 0 for alleles not detected before the visit
    n_age <- n_own[subject_index]
    age_visit <- rep(seq_len(nrow(visits)), n_age)
    age <- visits$time[age_visit] -
        first_time[cbind(subject_index[age_visit],
                         unlist(own[subject_index]))]
    log_d <- numeric(length(age))
    log_d[age > 0] <- log(age[age > 0] / 30)

    # Five nodes integrate the subject effect accurately; with three, a large
    # sigma becomes a false optimum
    gh <- gauss_hermite(5)
    list(visits = visits,
         detected = detected,
         model = list(
             J = J,
             visit_start = visit_start,
             visit_end = visit_end,
             type = as.integer(visits$present_infection == 1),
             G = as.matrix(visits[general_covariates]),
             X_psi = cbind(1, visits$log_gap,
                           as.matrix(visits[persistence_covariates])),
             p_start = p_end - counts + 1L,
             p_end = p_end,
             L_start = cumsum(n_own) - n_own + 1L,
             L_end = cumsum(n_own),
             L_idx = unlist(own),
             p_loc = p_loc,
             a_start = cumsum(n_age) - n_age + 1L,
             log_d = log_d,
             gh_nodes = gh$nodes,
             gh_log_weights = gh$log_weights))
}

# Probabilists' Gauss-Hermite nodes and log weights for a standard normal
gauss_hermite <- function(Q) {
    jacobi <- matrix(0, Q, Q)
    off_diagonal <- sqrt(seq_len(Q - 1))
    jacobi[cbind(seq_len(Q - 1), 2:Q)] <- off_diagonal
    jacobi[cbind(2:Q, seq_len(Q - 1))] <- off_diagonal
    decomposition <- eigen(jacobi, symmetric = TRUE)
    list(nodes = decomposition$values,
         log_weights = log(decomposition$vectors[1, ]^2))
}

#' add_probability_new
#'
#' Add a column with the probability an allele is new by aggregating a
#' probability matrix.
#'
#' @export
#' @param dataset A complete longitudinal dataset with columns `allele`,
#' `subject`, `time`, and `present`
#' @param probability_mat A matrix with one column per result of
#' `determine_probabilities_*` on an imputed dataset.
#' @param column_name What to name the new column
#' @return The dataset with a new column given by `column_name`
#' giving the probability the allele was new if present.
#'
#' @examples
#' library(foreach)
#' library(doParallel)
#' dataset_in <- data.frame(allele = c('A', 'A', 'A', NA, NA, 'B', NA, 'B'),
#'     subject = rep('A', 8),
#'     time = c(1, 2, 3, 4, 5, 6, 7, 8))
#'
#' qpcr_times <- data.frame(subject = rep('A', 1), time = c(7))
#'
#' dataset <- fill_in_dataset(dataset_in)
#' dataset <- add_qpcr_times(dataset, qpcr_times)
#'
#' n_imputations <- 10
#' imputed_mat <- impute_dataset(dataset, n_imputations)
#'
#' probabilities_simple_mat <-
#'      foreach(i = 1:n_imputations,
#'          .combine = cbind,
#'          .packages = c('dinemites', 'dplyr')) %do% {
#'          dataset_tmp <- dataset
#'          dataset_tmp$present <- imputed_mat[,i]
#'          probabilities_simple <- determine_probabilities_simple(dataset_tmp)
#'          probabilities_simple$probability_new
#'      }
#'
#' dataset <- add_probability_new(dataset, probabilities_simple_mat)
#'
#' @import dplyr
add_probability_new <- function(dataset,
                                probability_mat,
                                column_name = "probability_new") {
    if (any(!c("allele", "subject", "time", "present") %in%
            colnames(dataset))) {
        stop("dataset must contain the columns:
             allele, subject, time, present")
    }

    if (any(c(column_name, 'probability_new_tmp') %in% colnames(dataset))) {
        stop(paste0("probability_new_tmp and ", column_name, " should not be ",
        "columns of the input dataset"))
    }

    check_alleles_unique_across_loci(dataset)
    check_alleles_same_across_subject_times(dataset)

    if (nrow(dataset) != nrow(probability_mat)) {
        stop(paste0("number of rows in dataset not equal to ",
                    "number of rows in probability_mat"))
    }

    dataset <- dataset %>%
        dplyr::mutate(
            probability_new_tmp = rowMeans(probability_mat, na.rm = T))

    if (any(is.na(dataset$probability_new_tmp)[dataset$present == 1])) {
        stop("probability_new is NA at an allele that was present")
    }

    colnames(dataset)[colnames(dataset) == 'probability_new_tmp'] <-
        column_name

    return(dataset)
}



