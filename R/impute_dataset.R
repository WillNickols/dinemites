#' impute_dataset
#'
#' Impute alleles at time points that are only known to be qPCR positive using
#' the presence-absence patterns of the complete portions of the data.
#'
#' @export
#' @param dataset A complete longitudinal dataset with columns `allele`,
#' `subject`, `time`, and `present`.
#' @param n_imputations Number of imputed datasets to return
#' @param k Maximum window size to consider when evaluating presence/absence
#' patterns. `k`/2 time points on either side of the value to be imputed
#' are used to match the qPCR-only time point to complete data time points that
#' could have generated such a pattern. By default, `k` will be the minimum of 8
#' and the average number of time points per subject.
#' @param n_cores Number of cores to use when imputing datasets
#' @param n_min Minimum number of matching complete data patterns required
#' before a shorter window is used. The single time point window (no
#' neighbors) is only used if no longer window has any matches. If no window
#' has `n_min` matches, the longest window with any matches is used. If every
#' allele at a time point has probability zero, the maximum window is shortened
#' by one time point on each side until some allele has a non-zero probability.
#' @param verbose Whether to print updates during imputation
#' @return An `nrow(dataset)` by `n_imputations` matrix of 0s and 1s
#' corresponding to the imputed values, one column per imputed dataset
#'
#' @examples
#' dataset_in <- data.frame(allele = c('A', 'A', 'A', NA, NA, 'B', NA, 'B'),
#'     subject = rep('A', 8),
#'     time = c(1, 2, 3, 4, 5, 6, 7, 8))
#'
#' qpcr_times <- data.frame(subject = rep('A', 1), time = c(7))
#'
#' dataset <- fill_in_dataset(dataset_in)
#' dataset <- add_qpcr_times(dataset, qpcr_times)
#' imputed_mat <- impute_dataset(dataset)
#'
#' @import dplyr
#' @import doParallel
#' @import foreach
#' @import doRNG
#'
impute_dataset <- function(dataset,
                           n_imputations = 10,
                           k = NULL,
                           n_cores = 1,
                           n_min = 50,
                           verbose = TRUE) {
    if (any(!c("allele", "subject", "time", "present") %in%
            colnames(dataset))) {
        stop("dataset must contain the columns:
             allele, subject, time, present")
    }

    if (!inherits(dataset, 'data.frame')) {
        stop('dataset must be of type data.frame')
    }

    check_alleles_unique_across_loci(dataset)
    check_alleles_same_across_subject_times(dataset)

    dataset_check <- dataset %>%
        group_by(.data$time, .data$subject) %>%
        summarize(checked = all(.data$present == 2) == any(.data$present == 2),
                  .groups = "drop")
    if (any(!dataset_check$checked)) {
        stop(paste0("dataset not valid: all alleles should have",
            " present = 2 on a subject-time if any do"))
    }

    if (is.null(k)) {
        k <- min(8, floor(mean(table(dataset$subject, dataset$allele))))
    }

    if (k < 1) {
        stop("k < 1")
    }

    # 2 if qPCR positive only
    if (any(!dataset$present %in% c(0,1,2))) {
        stop("present column must be 0/1/2")
    }

    if (!any(dataset$present == 2)) {
        stop("No need to impute if no present columns are '2'")
    }

    subject_mats <- imputation_subject_matrices(
        as.character(dataset$subject),
        as.numeric(as.character(dataset$time)),
        as.character(dataset$allele),
        dataset$present)

    if (verbose) {
        message("Generating matches")
    }
    lookup <- imputation_lookup(imputation_tables(subject_mats, k))

    if (verbose) {
        message("Creating imputations")
    }
    cl <- parallel::makeCluster(n_cores)
    registerDoParallel(cl)

    results <- foreach(i = 1:n_imputations,
                       .packages = c('dinemites')) %dorng% {
        imputed_vals <- integer(nrow(dataset))
        for (subject_mat in subject_mats) {
            imputed_mat <- impute_subject(subject_mat$X, lookup, k, n_min)
            imputed_vals[subject_mat$rows] <-
                imputed_mat[cbind(subject_mat$allele_index,
                                  subject_mat$time_index)]
        }
        imputed_vals
    }

    parallel::stopCluster(cl)

    imputation_mat <- do.call(cbind, results)

    return(imputation_mat)
}

# One allele by time matrix of present values (0/1/2) per subject
imputation_subject_matrices <- function(subject, time, allele, present) {
    alleles <- sort(unique(allele))
    lapply(split(seq_along(subject), subject), function(rows) {
        times <- sort(unique(time[rows]))
        allele_index <- match(allele[rows], alleles)
        allele_rows <- sort(unique(allele_index))
        allele_index <- match(allele_index, allele_rows)
        time_index <- match(time[rows], times)
        X <- matrix(0L, length(allele_rows), length(times))
        X[cbind(allele_index, time_index)] <- as.integer(present[rows])
        list(X = X, rows = rows, allele_index = allele_index,
             time_index = time_index)
    })
}

# For each window length L, counts of complete data allele windows by
# presence bits, sequenced-positive bits, and missing (qPCR only) bits, where
# bit c corresponds to the c-th time point of the window
imputation_tables <- function(subject_mats, k) {
    lapply(seq_len(k + 1), function(L) {
        pow <- 2^(0:(L - 1))
        windows <- list()
        n <- 0
        for (subject_mat in subject_mats) {
            X <- subject_mat$X
            n_times <- ncol(X)
            col_missing <- X[1, ] == 2
            col_positive <- colSums(X == 1) > 0
            if (n_times < L || !any(col_positive)) next
            for (i in seq_len(n_times - L + 1)) {
                window <- i:(i + L - 1)
                if (!any(col_positive[window])) next
                presence <- as.vector((X[, window, drop = FALSE] == 1) %*% pow)
                presence_counts <- tabulate(presence + 1, nbins = 2^L)
                observed <- which(presence_counts > 0)
                n <- n + 1
                windows[[n]] <- cbind(
                    observed - 1 +
                        sum(pow[col_positive[window]]) * 2^L +
                        sum(pow[col_missing[window]]) * 2^(2 * L),
                    presence_counts[observed])
            }
        }
        if (n == 0) {
            return(list(presence = integer(0), positive = integer(0),
                        missing = integer(0), count = numeric(0)))
        }
        windows <- do.call(rbind, windows)
        keys <- unique(windows[, 1])
        counts <- as.vector(rowsum(windows[, 2], match(windows[, 1], keys),
                                   reorder = FALSE))
        list(presence = as.integer(keys %% 2^L),
             positive = as.integer((keys %/% 2^L) %% 2^L),
             missing = as.integer(keys %/% 2^(2 * L)),
             count = counts)
    })
}

# Returns a function giving c(probability present at position c_idx, number of
# matching complete data windows) for one allele's window. A complete data
# window matches if it agrees on presence and positivity wherever the query is
# observed, is positive wherever the query is missing, and has the position of
# interest sequenced and positive.
imputation_lookup <- function(tables) {
    cache <- new.env(hash = TRUE)
    function(pattern, positive, c_idx) {
        L <- length(pattern)
        pow <- as.integer(2^(0:(L - 1)))
        full <- as.integer(2^L - 1)
        missing_bits <- sum(pow[pattern == 2])
        presence_bits <- sum(pow[pattern == 1])
        positive_bits <- sum(pow[positive & pattern != 2])
        key <- paste(L, missing_bits, presence_bits, positive_bits, c_idx)
        cached <- cache[[key]]
        if (!is.null(cached)) {
            return(cached)
        }
        tab <- tables[[L]]
        observed_bits <- bitwAnd(bitwNot(missing_bits), full)
        other_missing_bits <- missing_bits - pow[c_idx]
        matches <- bitwAnd(tab$positive, pow[c_idx]) > 0 &
            bitwAnd(tab$missing, bitwAnd(bitwNot(other_missing_bits), full)) == 0 &
            bitwAnd(bitwOr(tab$positive, tab$missing), missing_bits) == missing_bits &
            bitwAnd(tab$presence, observed_bits) == presence_bits &
            bitwAnd(tab$positive, observed_bits) == positive_bits
        total <- sum(tab$count[matches])
        present <- sum(tab$count[matches & bitwAnd(tab$presence, pow[c_idx]) > 0])
        result <- c(if (total > 0) present / total else NA_real_, total)
        assign(key, result, envir = cache)
        result
    }
}

# Sample independent presences conditional on at least one being present
sample_at_least_one <- function(p) {
    first_probability <- cumprod(c(1, 1 - p))[seq_along(p)] * p
    if (sum(first_probability) <= 0) {
        stop("No allele can be imputed at a positive time point")
    }
    first <- sample.int(length(p), 1, prob = first_probability)
    x <- integer(length(p))
    x[first] <- 1L
    if (first < length(p)) {
        after <- (first + 1):length(p)
        x[after] <- as.integer(stats::runif(length(after)) < p[after])
    }
    x
}

# Impute each qPCR-only time point of one subject in time order
impute_subject <- function(X, lookup, k, n_min) {
    n_times <- ncol(X)
    positive <- colSums(X == 1) > 0 | X[1, ] == 2
    for (t in which(X[1, ] == 2)) {
        full_window <- max(1, t - floor(k / 2)):min(n_times, t + floor(k / 2))
        row_patterns <- apply(X[, full_window, drop = FALSE], 1, paste,
                              collapse = "")
        unique_patterns <- unique(row_patterns)
        # If every allele has probability zero, the maximum window is
        # shortened until some allele can be present
        for (k_top in k:1) {
            p_unique <- vapply(unique_patterns, function(pattern) {
                r <- which(row_patterns == pattern)[1]
                longest <- NA_real_
                for (current_k in k_top:1) {
                    window <- max(1, t - floor(current_k / 2)):
                        min(n_times, t + floor(current_k / 2))
                    result <- lookup(X[r, window], positive[window],
                                     which(window == t))
                    if (result[2] >= n_min && length(window) > 1) {
                        return(result[1])
                    }
                    if (is.na(longest) && result[2] > 0) {
                        longest <- result[1]
                    }
                }
                if (is.na(longest)) {
                    stop("No complete data time points match a qPCR-only time point")
                }
                longest
            }, numeric(1))
            p <- unname(p_unique[match(row_patterns, unique_patterns)])
            if (any(p > 0)) break
        }

        # Alleles never sequenced for the subject are only imputed alongside
        # an imputed allele that is first sequenced later (a new infection)
        # or if no alleles are sequenced nearby
        never_seen <- rowSums(X == 1) == 0
        neighbors <- any(X[, full_window, drop = FALSE] == 1)
        x <- integer(length(p))
        if (neighbors && any(p[!never_seen] > 0)) {
            x[!never_seen] <- sample_at_least_one(p[!never_seen])
            first_seen <- apply(X == 1, 1, function(row)
                if (any(row)) which.max(row) else Inf)
            if (any(x == 1 & first_seen > t)) {
                x[never_seen] <-
                    as.integer(stats::runif(sum(never_seen)) < p[never_seen])
            }
        } else {
            x <- sample_at_least_one(p)
        }
        X[, t] <- x
    }
    X
}

#' add_probability_present
#'
#' Add a column with the probability an allele was present based on the
#' imputations.
#'
#' @export
#' @param dataset A complete longitudinal dataset with columns `allele`,
#' `subject`, `time`, and `present`
#' @param imputation_mat The output of the function `impute_dataset`
#' @return The dataset with a new column `probability_present`
#' giving the proportion of imputations in which the allele was present.
#'
#' @examples
#' dataset_in <- data.frame(allele = c('A', 'A', 'A', NA, NA, 'B', NA, 'B'),
#'     subject = rep('A', 8),
#'     time = c(1, 2, 3, 4, 5, 6, 7, 8))
#'
#' qpcr_times <- data.frame(subject = rep('A', 1), time = c(7))
#'
#' dataset <- fill_in_dataset(dataset_in)
#' dataset <- add_qpcr_times(dataset, qpcr_times)
#' imputed_mat <- impute_dataset(dataset)
#' dataset <- add_probability_present(dataset, imputed_mat)
#'
#' @import dplyr
add_probability_present <- function(dataset, imputation_mat) {
    if (any(!c("allele", "subject", "time", "present") %in%
            colnames(dataset))) {
        stop("dataset must contain the columns:
             allele, subject, time, present")
    }

    if ('probability_present' %in% colnames(dataset)) {
        stop("probability_present should not be a column of the input dataset")
    }

    check_alleles_unique_across_loci(dataset)
    check_alleles_same_across_subject_times(dataset)

    if (nrow(dataset) != nrow(imputation_mat)) {
        stop(paste0("number of rows in dataset not equal to ",
                    "number of rows in imputation_mat"))
    }
    if (any(!(dataset$present == imputation_mat)[dataset$present == 1,])) {
        stop(paste0("imputation_mat is 0 at a position at which ",
                    "dataset$present == 1. Check that the row ",
                    "order of dataset has not",
                    " changed since imputation."))
    }
    if (any(!(dataset$present == imputation_mat)[dataset$present == 0,])) {
        stop(paste0("imputation_mat is 1 at a position at which ",
                    "dataset$present == 1. Check that the row ",
                    "order of dataset has not",
                    " changed since imputation."))
    }

    dataset <- dataset %>%
        dplyr::mutate(probability_present = rowMeans(imputation_mat))

    return(dataset)
}

