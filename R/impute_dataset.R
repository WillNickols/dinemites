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
#' has `n_min` matches, the window with the most matches is used.
#'
#' Windows match only if they also agree on whether the allele is sequenced
#' for the subject outside the window and, if so, whether it is present at the
#' nearest sequenced positive time point beyond the window. qPCR-only time
#' points are imputed in time order, and each imputed time point is treated as
#' observed when imputing the later ones. Alleles present for the subject so
#' far, sequenced or imputed, use their window probabilities. Alleles not yet
#' present enter together as one option, with the probability that a
#' sequenced time point with the same neighbor statuses has alleles sequenced
#' nowhere else for its subject. When that option is drawn, the number of new
#' alleles at each locus comes from one such sequenced time point, and they
#' are drawn from that locus in proportion to their population frequency. At
#' a locus that already has kept alleles, new alleles are only added up to
#' the number of alleles at that locus of a randomly chosen sequenced time
#' point with at least as many alleles there as are kept.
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
    alleles <- sort(unique(as.character(dataset$allele)))
    allele_locus <- if ("locus" %in% colnames(dataset)) {
        match(as.character(dataset$locus[match(alleles, as.character(dataset$allele))]),
              unique(as.character(dataset$locus)))
    } else {
        rep(1L, length(alleles))
    }
    singletons <- imputation_singletons(subject_mats, allele_locus)
    visit_sizes <- imputation_visit_sizes(subject_mats, allele_locus)
    allele_frequency <- tabulate(
        match(as.character(dataset$allele[dataset$present == 1]), alleles),
        length(alleles))

    if (verbose) {
        message("Creating imputations")
    }
    cl <- parallel::makeCluster(n_cores)
    registerDoParallel(cl)

    results <- foreach(i = 1:n_imputations,
                       .packages = c('dinemites')) %dorng% {
        imputed_vals <- integer(nrow(dataset))
        for (subject_mat in subject_mats) {
            imputed_mat <- impute_subject(
                subject_mat$X, lookup, k, n_min, singletons, visit_sizes,
                allele_frequency[subject_mat$alleles] + 1,
                allele_locus[subject_mat$alleles])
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
             time_index = time_index, alleles = allele_rows)
    })
}

# Status of the two neighbors of each time point of a subject: sequenced
# positive, negative, qPCR-only, or none
imputation_neighbor_keys <- function(X) {
    status <- ifelse(X[1, ] == 2, "missing",
                     ifelse(colSums(X == 1) > 0, "positive", "negative"))
    paste(c("none", status[-length(status)]), c(status[-1], "none"))
}

# Probability that a sequenced time point has alleles sequenced nowhere else
# for the subject, by the status of its two neighbors and overall, and the
# numbers of such alleles at each locus (one row per time point) when it does
imputation_singletons <- function(subject_mats, allele_locus) {
    n_loci <- max(allele_locus)
    complete <- lapply(subject_mats, function(subject_mat) {
        X <- subject_mat$X
        sequenced <- which(colSums(X == 1) > 0)
        only_here <- (X == 1) & (rowSums(X == 1) == 1)
        locus <- allele_locus[subject_mat$alleles]
        list(key = imputation_neighbor_keys(X)[sequenced],
             counts = t(vapply(sequenced, function(t) {
                 tabulate(locus[only_here[, t]], n_loci)
             }, numeric(n_loci))))
    })
    key <- unlist(lapply(complete, `[[`, "key"))
    counts <- do.call(rbind, lapply(complete, function(x) {
        matrix(x$counts, ncol = n_loci)
    }))
    has_single <- rowSums(counts) > 0
    list(probability = tapply(has_single, key, mean),
         n = table(key),
         overall = mean(has_single),
         counts = counts[has_single, , drop = FALSE])
}

# Sample presences with marginal probabilities p conditional on at least one
# being present. The probabilities are already conditional on the time point
# being positive, so they are shrunk by the factor c solving
# c = 1 - prod(1 - c * p) to keep the marginals at p after conditioning. When
# sum(p) <= 1, c goes to 0 and exactly one option is chosen proportional to p.
sample_at_least_one <- function(p) {
    if (sum(p) <= 0) {
        stop("No allele can be imputed at a positive time point")
    }
    if (sum(p) <= 1 + 1e-6) {
        x <- integer(length(p))
        x[sample.int(length(p), 1, prob = p)] <- 1L
        return(x)
    }
    shrink <- stats::uniroot(function(c) 1 - prod(1 - c * p) - c,
                             c(1e-8, 1), tol = 1e-10)$root
    p <- shrink * p
    first_probability <- cumprod(c(1, 1 - p))[seq_along(p)] * p
    first <- sample.int(length(p), 1, prob = first_probability)
    x <- integer(length(p))
    x[first] <- 1L
    if (first < length(p)) {
        after <- (first + 1):length(p)
        x[after] <- as.integer(stats::runif(length(after)) < p[after])
    }
    x
}

# Number of alleles present at each locus (columns) at every sequenced time
# point (rows)
imputation_visit_sizes <- function(subject_mats, allele_locus) {
    n_loci <- max(allele_locus)
    do.call(rbind, lapply(subject_mats, function(subject_mat) {
        X <- subject_mat$X
        locus <- allele_locus[subject_mat$alleles]
        sequenced <- which(colSums(X == 1) > 0)
        matrix(vapply(sequenced, function(t) tabulate(locus[X[, t] == 1], n_loci),
                      numeric(n_loci)), ncol = n_loci, byrow = TRUE)
    }))
}

# Per allele: 0 if not sequenced for the subject outside the window, 2 if
# present at the nearest sequenced positive time point before or after the
# window, and 1 otherwise
imputation_outside <- function(X, window) {
    sequenced <- which(colSums(X == 1) > 0)
    before <- sequenced[sequenced < min(window)]
    after <- sequenced[sequenced > max(window)]
    adjacent <- logical(nrow(X))
    if (length(before) > 0) adjacent <- adjacent | X[, max(before)] == 1
    if (length(after) > 0) adjacent <- adjacent | X[, min(after)] == 1
    as.integer(rowSums(X[, -window, drop = FALSE] == 1) > 0) +
        as.integer(adjacent)
}

# For each window length L, counts of complete data allele windows by
# presence bits, outside state (imputation_outside), sequenced-positive bits,
# and missing (qPCR only) bits, where bit c corresponds to the c-th time point
# of the window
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
                in_window <- X[, window, drop = FALSE] == 1
                code <- as.vector(in_window %*% pow) +
                    imputation_outside(X, window) * 2^L
                code_counts <- tabulate(code + 1, nbins = 3 * 2^L)
                observed <- which(code_counts > 0)
                n <- n + 1
                windows[[n]] <- cbind(
                    observed - 1 + 3 * 2^L *
                        (sum(pow[col_positive[window]]) +
                             2^L * sum(pow[col_missing[window]])),
                    code_counts[observed])
            }
        }
        if (n == 0) {
            return(list(presence = integer(0), outside = integer(0),
                        positive = integer(0), missing = integer(0),
                        count = numeric(0)))
        }
        windows <- do.call(rbind, windows)
        keys <- unique(windows[, 1])
        counts <- as.vector(rowsum(windows[, 2], match(windows[, 1], keys),
                                   reorder = FALSE))
        rest <- keys %/% (3 * 2^L)
        list(presence = as.integer(keys %% 2^L),
             outside = as.integer((keys %/% 2^L) %% 3),
             positive = as.integer(rest %% 2^L),
             missing = as.integer(rest %/% 2^L),
             count = counts)
    })
}

# Returns a function giving c(probability present at position c_idx, number of
# matching complete data windows) for one allele's window. A complete data
# window matches if it agrees on presence and positivity wherever the query is
# observed, has the position of interest sequenced and positive, and agrees
# on the outside state.
imputation_lookup <- function(tables) {
    cache <- new.env(hash = TRUE)
    function(pattern, positive, c_idx, outside) {
        L <- length(pattern)
        pow <- as.integer(2^(0:(L - 1)))
        full <- as.integer(2^L - 1)
        missing_bits <- sum(pow[pattern == 2])
        presence_bits <- sum(pow[pattern == 1])
        positive_bits <- sum(pow[positive & pattern != 2])
        key <- paste(L, missing_bits, presence_bits, positive_bits, c_idx,
                     outside)
        cached <- cache[[key]]
        if (!is.null(cached)) {
            return(cached)
        }
        tab <- tables[[L]]
        observed_bits <- bitwAnd(bitwNot(missing_bits), full)
        other_missing_bits <- missing_bits - pow[c_idx]
        matches <- tab$outside == outside &
            bitwAnd(tab$positive, pow[c_idx]) > 0 &
            bitwAnd(tab$missing, bitwAnd(bitwNot(other_missing_bits), full)) == 0 &
            bitwAnd(tab$presence, observed_bits) == presence_bits &
            bitwAnd(tab$positive, observed_bits) == positive_bits
        total <- sum(tab$count[matches])
        present <- sum(tab$count[matches & bitwAnd(tab$presence, pow[c_idx]) > 0])
        result <- c(if (total > 0) present / total else NA_real_, total)
        assign(key, result, envir = cache)
        result
    }
}

# Impute each qPCR-only time point of one subject in time order, treating every
# earlier time point, imputed or sequenced, as observed. Alleles present at
# any time point so far use their window probabilities; the remaining alleles
# enter together as one option with the complete data singleton probability
# for time points with the same neighbor statuses. When that option is drawn,
# the number of such alleles at each locus comes from one complete data time
# point with alleles sequenced nowhere else, and each locus's alleles are drawn
# from that locus in proportion to their population frequency. At a locus that
# already has kept alleles, new alleles are added only up to that locus's
# number of alleles at a randomly chosen sequenced time point with at least as
# many alleles there as are kept.
impute_subject <- function(X, lookup, k, n_min, singletons, visit_sizes,
                           allele_weight, allele_locus) {
    n_times <- ncol(X)
    positive <- colSums(X == 1) > 0 | X[1, ] == 2
    for (t in which(X[1, ] == 2)) {
        keys <- imputation_neighbor_keys(X)
        candidates <- which(rowSums(X == 1) > 0)
        windows <- lapply(k:1, function(current_k) {
            max(1, t - floor(current_k / 2)):
                min(n_times, t + floor(current_k / 2))
        })
        outsides <- lapply(windows, function(window) {
            imputation_outside(X, window)
        })
        p_seen <- vapply(candidates, function(r) {
            best <- c(NA_real_, 0)
            for (i in seq_along(windows)) {
                window <- windows[[i]]
                result <- lookup(X[r, window], positive[window],
                                 which(window == t), outsides[[i]][r])
                if (length(window) > 1) {
                    if (result[2] >= n_min) {
                        return(result[1])
                    }
                    if (result[2] > best[2]) {
                        best <- result
                    }
                } else if (best[2] == 0) {
                    best <- result
                }
            }
            if (best[2] == 0) {
                stop("No complete data time points match a qPCR-only time point")
            }
            best[1]
        }, numeric(1))
        # Complete data time points that add an allele at a locus with alleles
        # not yet present for the subject
        pool <- setdiff(seq_len(nrow(X)), candidates)
        donors <- which(rowSums(singletons$counts[
            , unique(allele_locus[pool]), drop = FALSE]) > 0)
        p_single <- 0
        if (length(donors) > 0) {
            p_single <- if (keys[t] %in% names(singletons$n) &&
                            singletons$n[[keys[t]]] >= n_min) {
                singletons$probability[[keys[t]]]
            } else {
                singletons$overall
            }
        }
        draw <- sample_at_least_one(c(p_seen, p_single))

        x <- integer(nrow(X))
        x[candidates] <- draw[seq_along(p_seen)]
        if (draw[length(draw)] == 1) {
            n_new <- singletons$counts[donors[sample.int(length(donors), 1)], ]
            kept <- tabulate(allele_locus[x == 1], length(n_new))
            for (l in which(kept > 0 & n_new > 0)) {
                sizes <- visit_sizes[visit_sizes[, l] >= kept[l], l]
                n_new[l] <- if (length(sizes) == 0) 0 else
                    min(n_new[l], sizes[sample.int(length(sizes), 1)] - kept[l])
            }
            for (l in which(n_new > 0)) {
                locus_pool <- pool[allele_locus[pool] == l]
                if (length(locus_pool) == 0) next
                chosen <- locus_pool[sample.int(
                    length(locus_pool), min(length(locus_pool), n_new[l]),
                    prob = allele_weight[locus_pool])]
                x[chosen] <- 1L
            }
        }
        if (sum(x) == 0) {
            stop("No allele can be imputed at a positive time point")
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

