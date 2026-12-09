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
#' the corresponding allele in the dataset was from a new infection and (2)
#' `fit` as `NULL` (for consistency with the other models).
#' @examples
#'
#' dataset <- data.frame(allele = rep(c('A', 'B', 'C', 'D', 'E'), 5),
#'     subject = rep('A', 25),
#'     time = rep(1:5, each = 5),
#'     present = c(0,0,0,0,0, 1,0,0,1,0, 1,0,0,0,0, 1,0,0,0,0, 0,0,0,0,0))
#'
#' dataset$probability_new <-
#'     determine_probabilities_simple(dataset)$probability_new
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
        return(list(probability_new = numeric(0), fit = NULL))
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

    return(list(probability_new = probabilities, fit = NULL))
}

#' determine_probabilities_bayesian
#'
#' Determine whether an allele is new or persistent using a Bayesian model.
#' A Bayesian model is parameterized with general and persistence covariates
#' to model the probability an infection (overall and allele-specific) is
#' present. The model is fit in Stan, and the parameters are used to estimate
#' the probability each allele is new.
#'
#' @export
#' @param dataset A complete longitudinal dataset with columns `allele`,
#' `subject`, `time`, `present`, and `present_infection`.
#' @param infection_persistence_covariates A character vector of column names
#' in the dataset corresponding to covariates that increase only the
#' probability of an infection being present due to a persistent infection.
#' @param infection_general_covariates A character vector of column names
#' in the dataset corresponding to covariates that increase the
#' probability of a new infection being present
#' @param alleles_persistence_covariates A character vector of column names
#' in the dataset corresponding to covariates that increase only the
#' probability of an allele being present due to a persistent infection.
#' At least one is required.
#' @param chains Number of chains for the Stan model
#' @param parallel_chains Number of parallel chains for the Stan model
#' @param iter_warmup Number of warm-up steps for the Stan model
#' @param iter_sampling Number of sampling steps for the Stan model
#' @param refresh Stan updates will be printed every `refresh` steps
#' @param adapt_delta Stan's `adapt_delta` parameter
#' @param seed Random seed for Stan
#' @param drop_out Whether to use a model that allows alleles to be called
#' persistent despite having never been previously observed due to sequencing
#' drop-out. This is recommended if more than 50% of the alleles have dropped
#' out.
#' @return A named list with (1) `probability_new` as a vector of the
#' probabilities the corresponding alleles in the dataset were from new
#' infections and (2) `fit` as the Stan model output.
#' @import dplyr
#' @importFrom  stats plogis
#'
determine_probabilities_bayesian <- function(dataset,
                                    infection_persistence_covariates = NULL,
                                    infection_general_covariates = NULL,
                                    alleles_persistence_covariates = NULL,
                                    chains = 1,
                                    parallel_chains = 1,
                                    iter_warmup = 500,
                                    iter_sampling = 500,
                                    refresh = 100,
                                    adapt_delta = 0.99,
                                    seed = 1,
                                    drop_out = FALSE) {
    if (any(!c("allele", "subject", "time", "present", "present_infection") %in%
            colnames(dataset))) {
        stop("dataset must contain the columns:
             allele, subject, time, present, present_infection")
    }

    if (is.null(alleles_persistence_covariates)) {
        stop("alleles_persistence_covariates must contain at least one column")
    }

    check_alleles_unique_across_loci(dataset)
    check_alleles_same_across_subject_times(dataset)

    if (any(!dataset$present %in% c(0,1))) {
        stop("present column must be 0/1")
    }

    if (!is.null(infection_persistence_covariates) &&
        !is.numeric(c(unlist(dataset[infection_persistence_covariates])))) {
        stop("infection_persistence_covariates columns must be numeric")
    }

    if (!is.null(infection_general_covariates) &&
        !is.numeric(c(unlist(dataset[infection_general_covariates])))) {
        stop("infection_general_covariates columns must be numeric")
    }

    if (!is.null(alleles_persistence_covariates) &&
        !is.numeric(c(unlist(dataset[alleles_persistence_covariates])))) {
        stop("alleles_persistence_covariates columns must be numeric")
    }

    dataset <- dataset %>%
        dplyr::mutate(original_row_ordering = seq(nrow(dataset))) %>%
        dplyr::arrange(.data$time, .data$subject, .data$allele)

    infection_covariates <-
        c(infection_persistence_covariates, infection_general_covariates)
    if (nrow(dplyr::distinct(dataset[c("subject", "time",
                                       infection_covariates)])) !=
        nrow(dplyr::distinct(dataset[c("subject", "time")]))) {
        stop("dataset not valid: infection_persistence_covariates and
             infection_general_covariates should be the same
             at a subject-time")
    }

    if (nrow(dataset) == 0) {
        return(list(probability_new = numeric(0), fit = NULL))
    }

    dataset$allele <- factor(dataset$allele)

    stan_data <- bayesian_stan_data(dataset,
                                    infection_persistence_covariates,
                                    infection_general_covariates,
                                    alleles_persistence_covariates)

    # Compile the model
    if (!drop_out) {
        mod <- instantiate::stan_package_model(
            name = "model_infection_probabilities_bayesian",
            package = "dinemites")
    } else {
        mod <- instantiate::stan_package_model(
            name = "model_infection_probabilities_bayesian_drop_out",
            package = "dinemites")
    }


    # Fit the model
    fit <- mod$sample(
        data = stan_data,
        chains = chains,
        parallel_chains = parallel_chains,
        iter_warmup = iter_warmup,
        iter_sampling = iter_sampling,
        seed = seed,
        adapt_delta = adapt_delta,
        refresh = refresh
    )

    probabilities_new <- bayesian_probabilities_new(
        posterior::as_draws_matrix(fit$draws()),
        dataset,
        infection_persistence_covariates,
        infection_general_covariates,
        alleles_persistence_covariates,
        drop_out)
    probabilities_new <-
        probabilities_new[order(dataset$original_row_ordering)]

    return(list(probability_new = probabilities_new, fit = fit))
}

# Stan data with rows collapsed to unique covariate patterns. The infection
# term uses one row per pattern of infection covariates (counting
# subject-times), and the allele term uses one row per pattern of allele and
# covariates among subject-times with an infection (counting alleles present).
bayesian_stan_data <- function(dataset,
                               infection_persistence_covariates,
                               infection_general_covariates,
                               alleles_persistence_covariates) {
    infection_covariates <-
        c(infection_general_covariates, infection_persistence_covariates)

    infection_patterns <- dataset %>%
        dplyr::distinct(dplyr::across(all_of(
            c("subject", "time", "present_infection", infection_covariates)))) %>%
        dplyr::group_by(dplyr::across(all_of(infection_covariates))) %>%
        dplyr::summarise(z_present = sum(.data$present_infection),
                         z_total = dplyr::n(), .groups = "drop")

    allele_patterns <- dataset %>%
        dplyr::filter(.data$present_infection == 1) %>%
        dplyr::group_by(dplyr::across(all_of(
            c("allele", infection_covariates,
              alleles_persistence_covariates)))) %>%
        dplyr::summarise(y_present = sum(.data$present),
                         y_total = dplyr::n(), .groups = "drop")

    list(
        N_infection = nrow(infection_patterns),
        N = nrow(allele_patterns),
        K_infection_general = length(infection_general_covariates),
        K_infection_persistent = length(infection_persistence_covariates),
        K_alleles_persistent = length(alleles_persistence_covariates),
        J = nlevels(dataset$allele),
        X_infection_general_z =
            as.matrix(infection_patterns[infection_general_covariates]),
        X_infection_persistent_z =
            as.matrix(infection_patterns[infection_persistence_covariates]),
        z_present = infection_patterns$z_present,
        z_total = infection_patterns$z_total,
        X_infection_general =
            as.matrix(allele_patterns[infection_general_covariates]),
        X_infection_persistent =
            as.matrix(allele_patterns[infection_persistence_covariates]),
        X_alleles_persistent =
            as.matrix(allele_patterns[alleles_persistence_covariates]),
        group = as.numeric(allele_patterns$allele),
        y_present = allele_patterns$y_present,
        y_total = allele_patterns$y_total
    )
}

# Posterior mean probability each row of the dataset is from a new infection
# (NA if the allele is not present), computed once per unique covariate pattern
bayesian_probabilities_new <- function(draws,
                                       dataset,
                                       infection_persistence_covariates,
                                       infection_general_covariates,
                                       alleles_persistence_covariates,
                                       drop_out) {
    columns_for_reducing <-
        c("allele", infection_general_covariates,
          infection_persistence_covariates, alleles_persistence_covariates)
    dataset_reduced <- dataset %>%
        dplyr::filter(.data$present == 1) %>%
        dplyr::distinct(dplyr::across(all_of(columns_for_reducing)))

    n_draws <- nrow(draws)
    draw_block <- function(parameter_names) {
        matrix(as.vector(draws[, parameter_names, drop = FALSE]),
               nrow = n_draws, ncol = length(parameter_names))
    }
    vector_names <- function(name, n) {
        paste0(name, "[", seq_len(n), "]")[seq_len(n)]
    }
    J <- nlevels(dataset$allele)
    group <- as.numeric(dataset_reduced$allele)
    X_infection_general <-
        as.matrix(dataset_reduced[infection_general_covariates])
    X_infection_persistent <-
        as.matrix(dataset_reduced[infection_persistence_covariates])
    X_alleles_persistent <-
        as.matrix(dataset_reduced[alleles_persistence_covariates])

    logit_p_new_infection <- as.vector(draws[, "alpha_infection"]) +
        draw_block(vector_names("beta_infection_general",
                                length(infection_general_covariates))) %*%
        t(X_infection_general)
    logit_p_any_infection <- logit_p_new_infection +
        draw_block(vector_names("beta_infection_persistent",
                                length(infection_persistence_covariates))) %*%
        t(X_infection_persistent)
    p_new_infection <- plogis(logit_p_new_infection)
    # p_old_infection = 1 - (1 - p_any_infection) / (1 - p_new_infection)
    p_old_infection <- -expm1(
        plogis(logit_p_any_infection, lower.tail = FALSE, log.p = TRUE) -
            plogis(logit_p_new_infection, lower.tail = FALSE, log.p = TRUE))

    p_allele_if_new <- plogis(
        draw_block(vector_names("alpha_alleles_new", J))[, group, drop = FALSE])

    logit_p_allele_if_old <- 0
    for (k in seq_along(alleles_persistence_covariates)) {
        beta_k <- draw_block(paste0("beta_alleles_old[", seq_len(J), ",", k,
                                    "]"))
        logit_p_allele_if_old <- logit_p_allele_if_old +
            beta_k[, group, drop = FALSE] *
            rep(X_alleles_persistent[, k], each = n_draws)
    }
    has_history <- matrix(rep(rowSums(abs(X_alleles_persistent)) > 0,
                              each = n_draws), nrow = n_draws)
    if (drop_out) {
        p_allele_if_old_missed <- p_allele_if_new *
            draw_block(vector_names("drop_out", J))[, group, drop = FALSE]
    } else {
        p_allele_if_old_missed <- 0
    }
    p_allele_if_old <- ifelse(has_history, plogis(logit_p_allele_if_old),
                              p_allele_if_old_missed)

    p_allele_new <- p_allele_if_new * p_new_infection
    p_allele_old <- p_allele_if_old * p_old_infection
    probabilities_reduced <-
        colMeans(p_allele_new / (1 - (1 - p_allele_new) * (1 - p_allele_old)))

    dataset_reduced$probability_new <- probabilities_reduced
    probabilities_new <- dataset[columns_for_reducing] %>%
        dplyr::left_join(dataset_reduced, by = columns_for_reducing) %>%
        dplyr::pull(.data$probability_new)
    ifelse(dataset$present == 1, probabilities_new, NA)
}

#' determine_probabilities_clustering
#'
#' Determine whether an allele is new or persistent using a clustering model.
#' Alleles are clustered according to co-occurrence, and the probability of
#' each allele occurring in each cluster and each cluster occurring at each time
#' is found through a likelihood maximization procedure. These probabilities
#' are used to estimate the probability an infection is new.
#'
#' @export
#' @param dataset A complete longitudinal dataset with columns `allele`,
#' `subject`, `time`, and `present.`
#' @param refresh Stan updates will be printed every `refresh` steps
#' @param seed Random seed for Stan
#' @return A named list with (1) `probability_new` as a vector of the
#' probabilities the corresponding alleles in the dataset were from new
#' infections and (2) `fit` as `NULL` (for consistency with the other models).
#' @import dplyr
#' @importFrom utils combn
#'
determine_probabilities_clustering <- function(dataset,
                                               refresh = 100,
                                               seed = 1) {
    if (any(!c("allele", "subject", "time", "present") %in%
            colnames(dataset))) {
        stop("dataset must contain the columns:
             allele, subject, time, present")
    }

    check_alleles_unique_across_loci(dataset)
    check_alleles_same_across_subject_times(dataset)

    if (any(!dataset$present %in% c(0,1))) {
        stop("present column must be 0/1")
    }

    dataset <- dataset %>%
        dplyr::mutate(original_row_ordering = seq(nrow(dataset))) %>%
        dplyr::arrange(.data$time, .data$subject, .data$allele)

    if (nrow(dataset) == 0) {
        return(list(probability_new = numeric(0), fit = NULL))
    }

    dataset$allele <- factor(dataset$allele)

    mod <- instantiate::stan_package_model(
        name = "model_infection_probabilities_clusters",
        package = "dinemites")

    dataset$probabilities <- 0
    for (subject_name in unique(dataset$subject)) {
        present_df <- dataset[dataset$present == 1 &
                                  dataset$subject == subject_name,]
        if (nrow(present_df) == 0) {
            next
        }

        allele_counts <-
            table(interaction(present_df$subject, present_df$time),
                  present_df$allele)
        sample_allele_counts <- rowSums(allele_counts > 0)

        samples_with_2plus_alleles <-
            names(sample_allele_counts[sample_allele_counts >= 2])
        filtered_df <- present_df[
            interaction(present_df$subject, present_df$time) %in%
                samples_with_2plus_alleles, ]

        allele_pairs <- list()
        for (sample in unique(interaction(filtered_df$subject,
                                          filtered_df$time))) {
            alleles_in_sample <- filtered_df$allele[interaction(
                filtered_df$subject, filtered_df$time) == sample]
            if (length(alleles_in_sample) >= 2) {
                pairs <- combn(alleles_in_sample, 2, simplify = FALSE)
                allele_pairs <- c(allele_pairs, pairs)
            }
        }

        edges <- t(as.data.frame(allele_pairs))
        if (nrow(edges) == 0) {
            edges <- matrix(nrow = 0, ncol = 2)
        }
        colnames(edges) <- c("allele1", "allele2")

        counts <- as.data.frame(table(apply(edges, 1, paste, collapse = "_jOiNiNgStRiNg_")))
        counts_split <- do.call(rbind, strsplit(as.character(counts$Var1), "_jOiNiNgStRiNg_"))
        if (length(counts$Freq) > 0) {
            edges_with_counts <- cbind(counts_split, Freq = counts$Freq)
            colnames(edges_with_counts) <- c(colnames(edges), "Count")
            edges_with_counts <- as.data.frame(edges_with_counts)
            edges_with_counts$Count <-
                as.numeric(as.character(edges_with_counts$Count))
        } else {
            edges_with_counts <- matrix(nrow = 0, ncol = 3)
            colnames(edges_with_counts) <- c(colnames(edges), "Count")
            edges_with_counts <- as.data.frame(edges_with_counts)
            edges_with_counts$Count <-
                as.numeric(as.character(edges_with_counts$Count))
        }

        edges <- edges_with_counts

        if (nrow(edges) > 1) {
            if (!requireNamespace("linkcomm", quietly = TRUE)) {
                stop(paste0(
                    "The 'linkcomm' package is required by ",
                    "determine_probabilities_clustering() but is not installed. ",
                    "Install it with: ",
                    "install.packages('linkcomm', repos = 'https://cran.r-project.org')"))
            }
            lc <- tryCatch({
                linkcomm::getLinkCommunities(edges, plot = F, verbose = F)
            }, error = function(e) {
                if (grepl('no clusters were found in this network',
                          e$message)) {
                    lc <- list()
                    lc$nodeclusters <-
                        data.frame(node = (unique(unlist(edges[,c(1,2)]))))
                    lc$nodeclusters$cluster <- 1:nrow(lc$nodeclusters)
                    return(lc)
                }
                stop(e)
            })
        } else if (nrow(edges) == 1) {
            lc <- list()
            lc$nodeclusters <- data.frame(node = unlist(edges[1,c(1,2)]),
                                          cluster = 1)
        } else {
            lc <- list()
            lc$nodeclusters <- data.frame(matrix(nrow = 0, ncol = 2))
            colnames(lc$nodeclusters) <- c("node", "cluster")
        }

        lc$nodeclusters$cluster <- as.numeric(lc$nodeclusters$cluster)
        if (any(!present_df$allele %in% lc$nodeclusters$node)) {
            df_to_append <- data.frame(
                node = unique(present_df$allele)[
                    !unique(present_df$allele) %in% lc$nodeclusters$node])
            df_to_append$cluster <- (max(lc$nodeclusters$cluster, 0) + 1):(
                max(lc$nodeclusters$cluster, 0) + nrow(df_to_append))
            lc$nodeclusters <- rbind(lc$nodeclusters, df_to_append)
        }

        df_for_fit <- dataset[dataset$allele %in% lc$nodeclusters$node &
                                  dataset$subject == subject_name,]

        N = nrow(df_for_fit)
        J = length(unique(df_for_fit$allele))
        n_times = length(unique(df_for_fit$time))
        C = length(unique(lc$nodeclusters$cluster))

        df_for_fit$allele <- factor(as.character(df_for_fit$allele))
        alleles = as.numeric(df_for_fit$allele)
        y = df_for_fit$present
        times = as.numeric(factor(df_for_fit$time))

        a_levels <- unique(lc$nodeclusters[, 1])
        b_levels <- unique(lc$nodeclusters[, 2])

        alleles_in_clusters <- matrix(0, nrow = length(a_levels),
                                      ncol = length(b_levels),
                                      dimnames = list(a_levels, b_levels))

        for (i in 1:nrow(lc$nodeclusters)) {
            a <- lc$nodeclusters[i, 1]
            b <- lc$nodeclusters[i, 2]
            alleles_in_clusters[as.character(a), as.character(b)] <- 1
        }

        alleles_in_clusters <-
            alleles_in_clusters[match(levels(df_for_fit$allele),
                                      rownames(alleles_in_clusters)), , drop=F]

        # Prepare data for Stan
        stan_data <- list(
            N = N,
            J = J,
            n_times = n_times,
            C = C,
            alleles = alleles,
            y = y,
            times = times,
            alleles_in_clusters = alleles_in_clusters
        )

        # Fit the model
        fit <- mod$optimize(
            data = stan_data,
            seed = seed,
            refresh = refresh,
            show_messages = F
        )

        output_draws <- data.frame(posterior::as_draws_df(fit$draws()),
                                   check.names = F)

        prob_cluster_in_time =
            matrix(unlist(output_draws[grepl("prob_cluster_in_time",
                                             colnames(output_draws))]),
                                      nrow = n_times, ncol = C)
        prob_allele_in_cluster =
            matrix(unlist(output_draws[grepl("prob_allele_in_cluster",
                                             colnames(output_draws))]),
                                        nrow = J, ncol = C)

        prob_allele_in_cluster = prob_allele_in_cluster * alleles_in_clusters

        dataset$probabilities[dataset$allele %in% lc$nodeclusters$node &
                                  dataset$subject == subject_name] <-
            cluster_probabilities_new(prob_allele_in_cluster,
                                      prob_cluster_in_time, alleles, times, y)
    }

    dataset$probabilities <-
        ifelse(dataset$present == 1, dataset$probabilities, NA)

    dataset <- dataset %>%
        dplyr::arrange(.data$original_row_ordering) %>%
        dplyr::select(-.data$original_row_ordering)

    return(list(probability_new = dataset$probabilities, fit = NULL))
}

# Probability each subject-time-allele is new given the probabilities each
# allele is observed through each cluster (alleles x clusters) and each cluster
# is present at each time (times x clusters)
cluster_probabilities_new <- function(prob_allele_in_cluster,
                                      prob_cluster_in_time,
                                      alleles, times, y) {
    J <- nrow(prob_allele_in_cluster)
    C <- ncol(prob_allele_in_cluster)
    n_times <- nrow(prob_cluster_in_time)

    # alleles x times x clusters
    p_a_through_c_at_t <- array(NA, dim = c(J, n_times, C))
    for (cluster in seq_len(C)) {
        p_a_through_c_at_t[, , cluster] <- outer(
            prob_allele_in_cluster[, cluster], prob_cluster_in_time[, cluster])
    }

    # alleles x times
    p_a_present_at_t <- 1 - apply(1 - p_a_through_c_at_t, c(1, 2), prod)
    p_a_in_c_at_t_given_a_present <-
        pmin(p_a_through_c_at_t / as.vector(p_a_present_at_t), 1)

    a_present_at_t <- matrix(FALSE, nrow = J, ncol = n_times)
    a_present_at_t[cbind(alleles[y == 1], times[y == 1])] <- TRUE

    # Probability allele a was not observed through cluster c before time t
    p_a_not_in_c_before_t <- array(1, dim = c(J, n_times, C))
    for (time_point in seq_len(n_times - 1)) {
        p_a_not_in_c_before_t[, time_point + 1, ] <-
            matrix(p_a_not_in_c_before_t[, time_point, ], nrow = J, ncol = C) *
            ifelse(matrix(a_present_at_t[, time_point], nrow = J, ncol = C),
                   matrix(1 - p_a_in_c_at_t_given_a_present[, time_point, ],
                          nrow = J, ncol = C), 1)
    }

    p_a_present_and_new_at_t <- 1 - apply(
        1 - p_a_not_in_c_before_t * p_a_through_c_at_t, c(1, 2), prod)

    (p_a_present_and_new_at_t / p_a_present_at_t)[cbind(alleles, times)]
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



