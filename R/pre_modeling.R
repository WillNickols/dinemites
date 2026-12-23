#' @useDynLib dinemites, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL

# Id (1, 2, ... in order of first appearance) of each row's combination of the
# columns `by`
group_id <- function(data, by) {
    group_ids(lapply(by, function(column) data[[column]]))
}

# Row of `table` matching each row of `x` on the columns `by` (NA if none).
# Columns of different types are compared as numbers when both are numeric
# and as strings otherwise.
match_rows <- function(x, table, by) {
    x_columns <- lapply(by, function(column) x[[column]])
    table_columns <- lapply(by, function(column) table[[column]])
    for (i in seq_along(by)) {
        a <- x_columns[[i]]
        b <- table_columns[[i]]
        if (is.factor(a) || is.factor(b) || typeof(a) != typeof(b)) {
            convert <- if (is.numeric(a) && is.numeric(b)) {
                as.double
            } else {
                as.character
            }
            x_columns[[i]] <- convert(a)
            table_columns[[i]] <- convert(b)
        }
    }
    match_groups(x_columns, table_columns)
}

check_alleles_unique_across_loci <- function(dataset) {
    if ('locus' %in% colnames(dataset) &&
        alleles_share_loci(dataset$allele, dataset$locus)) {
        stop(paste0("alleles at different loci must not share names,",
                    " consider appending the locus name to the allele"))
    }
}

# For each query (query_group, query_time), count the flagged data rows in the
# same group with time strictly less than query_time and return the latest
# such time (-Inf if none). Queries sort before data at equal times so ties
# are excluded.
prior_flagged <- function(group, time, flag, query_group, query_time) {
    n_data <- length(group)
    n_query <- length(query_group)
    all_group <- c(group, query_group)
    all_time <- c(time, query_time)
    is_data <- c(rep(1L, n_data), rep(0L, n_query))
    ord <- order(all_group, all_time, is_data)

    sorted_group <- all_group[ord]
    sorted_flag <- c(as.numeric(flag), rep(0, n_query))[ord]
    group_start <- match(sorted_group, sorted_group)

    flag_cumsum <- cumsum(sorted_flag)
    count_sorted <- flag_cumsum - c(0, flag_cumsum)[group_start]

    position <- seq_along(ord)
    last_flagged <- cummax(ifelse(sorted_flag == 1, position, 0L))
    last_time_sorted <- ifelse(last_flagged >= group_start,
                               all_time[ord][pmax(last_flagged, 1L)], -Inf)

    query_positions <- order(ord)[n_data + seq_len(n_query)]
    list(count = count_sorted[query_positions],
         last_time = last_time_sorted[query_positions])
}

subject_allele_group <- function(dataset) {
    dplyr::group_indices(
        dplyr::group_by(dataset, .data$subject, .data$allele))
}

# Whether any flagged row in the same group has time in [time - window, time)
any_flagged_in_window <- function(group, time, flag, window) {
    prior_flagged(group, time, flag, group, time)$count -
        prior_flagged(group, time, flag, group, time - window)$count > 0
}

# Present before and either treated within
# [treatment_acute_start, treatment_longitudinal_start) times ago, or treated
# at least treatment_longitudinal_start times ago and not present since the
# treatment + treatment_longitudinal_start.
treatment_indicator <- function(group, subject, time, present_flag, treatments,
                                treatment_acute_start,
                                treatment_longitudinal_start) {
    prior_present <- prior_flagged(group, time, present_flag, group, time)

    subject_ids <- unique(subject)
    treatment_kept <- treatments$subject %in% subject_ids
    recent_treatment <- prior_flagged(
        match(treatments$subject[treatment_kept], subject_ids),
        treatments$time[treatment_kept],
        rep(1, sum(treatment_kept)),
        match(subject, subject_ids),
        time)$last_time

    time_since_treatment <- time - recent_treatment
    present_before <- prior_present$count > 0
    acute <- present_before &
        time_since_treatment >= treatment_acute_start &
        time_since_treatment < treatment_longitudinal_start
    longitudinal <- present_before &
        time_since_treatment >= treatment_longitudinal_start &
        prior_present$last_time <
            recent_treatment + treatment_longitudinal_start

    ifelse(acute | longitudinal, 1, 0)
}

# Every time and every subject must have rows for the same set of alleles
check_alleles_same_across_subject_times <- function(dataset) {
    if (!every_group_has_all_alleles(dataset$time, dataset$allele) ||
        !every_group_has_all_alleles(dataset$subject, dataset$allele)) {
        stop("All subject-times must have the same set of alleles")
    }
}

#' fill_in_dataset
#'
#' Fill in zeros for a dataset that contains only alleles that were present.
#'
#' @export
#' @param dataset A longitudinal dataset with columns `subject`, `time`,
#' `allele.`
#' One row should be present for each allele sequenced at the subject-time.
#' All other subject-times should be included with allele as `NA`. A `locus`
#' column can also be specified to give each allele's locus.
#' @return A data.frame with columns `subject`, `time`, `allele`, and `present`
#' with `present` as 1 if the allele is present and 0 otherwise.
#' @examples
#'
#' dataset_in <- data.frame(allele = c('A', 'B', NA, NA, NA),
#'     subject = rep('A', 5),
#'     time = c(1, 1, 2, 3, 4))
#'
#' dataset <- fill_in_dataset(dataset_in)
#'
#' @import dplyr
fill_in_dataset <- function(dataset) {
    if (any(!c('subject', 'time', 'allele') %in% colnames(dataset))) {
        stop("dataset must contain subject, time, allele as columns")
    }

    if ('present' %in% colnames(dataset)) {
        stop("present should not be a column of the input dataset")
    }

    check_alleles_unique_across_loci(dataset)

    expanded_df <- dataset %>%
        dplyr::group_by(.data$subject) %>%
        tidyr::expand(allele = unique(dataset$allele[!is.na(dataset$allele)]),
                      time = unique(.data$time),
                      present = 0) %>%
        dplyr::ungroup()

    unique_dataset <- dataset %>%
        dplyr::distinct(.data$subject, .data$time, .keep_all = TRUE) %>%
        dplyr::select(-.data$allele)

    if ('locus' %in% colnames(dataset)) {
        expanded_df <- expanded_df %>%
            mutate(locus = plyr::mapvalues(expanded_df$allele,
                                           dataset$allele,
                                           dataset$locus,
                                           warn_missing = FALSE))

        unique_dataset <- unique_dataset %>%
            dplyr::select(-.data$locus)
    }

    expanded_df <- expanded_df %>%
        dplyr::left_join(unique_dataset, by = c("subject", "time"))

    dataset <- dataset %>%
        dplyr::ungroup() %>%
        dplyr::mutate(present = ifelse(is.na(.data$allele), 0, 1)) %>%
        dplyr::filter(!is.na(.data$allele))

    dataset <- rbind(dataset, expanded_df)
    dataset <- dataset[!duplicated(paste0(dataset$allele, '-',
                                          dataset$time, '-',
                                          dataset$subject)),]
    dataset <- dataset %>%
        dplyr::arrange(.data$time, .data$subject, .data$allele)

    return(dataset)
}

#' add_qpcr_times
#'
#' Add times that were only qPCR positive (without sequencing information) as
#' 2s in the `present` column. Times marked as qPCR positive that already
#' have sequencing information will be disregarded and left with their
#' sequencing values.
#'
#' @export
#' @param dataset A complete longitudinal dataset with columns `subject`,
#' `time`, `allele`, and `present`. Times that are qPCR positive only should
#' already be included in the dataset with `present = 0`.
#' @param qpcr_times A data.frame of qPCR positive only samples with columns
#' `subject` and `time`
#' @return The `dataset` with `present` set to 2 for subject times in
#' `qpcr_times` if there was not already an `allele` with `present == 1`
#' @examples
#'
#' dataset_in <- data.frame(allele = c('A', 'B', NA, NA, NA),
#' subject = rep('A', 5),
#' time = c(1, 1, 2, 3, 4))
#'
#' qpcr_times <- data.frame(subject = rep('A', 2),
#'                          time = c(1, 4))
#'
#' dataset <- fill_in_dataset(dataset_in)
#' dataset <- add_qpcr_times(dataset, qpcr_times)
#'
#' @import dplyr
add_qpcr_times <- function(dataset, qpcr_times) {
    if (any(!c("allele", "subject", "time", "present") %in%
            colnames(dataset))) {
        stop("dataset must contain the columns:
             allele, subject, time, present")
    }

    if (any(!c("subject", "time") %in%
            colnames(qpcr_times))) {
        stop("qpcr_times must contain the columns: subject, time")
    }

    check_alleles_unique_across_loci(dataset)
    check_alleles_same_across_subject_times(dataset)

    qpcr_times <- qpcr_times %>%
        dplyr::group_by(.data$subject) %>%
        tidyr::expand(allele = unique(dataset$allele),
                      time = unique(.data$time),
                      present = 2) %>%
        dplyr::ungroup()

    if ('locus' %in% colnames(dataset)) {
        qpcr_times <- qpcr_times %>%
            mutate(locus = plyr::mapvalues(qpcr_times$allele,
                                           dataset$allele,
                                           dataset$locus,
                                           warn_missing = FALSE))
    }

    qpcr_times <- qpcr_times %>%
        dplyr::mutate(
            subject_time = as.character(interaction(.data$subject, .data$time)))

    dataset <- dataset %>%
        dplyr::mutate(
            subject_time = as.character(interaction(.data$subject, .data$time)))

    if (any(!qpcr_times$subject_time %in% dataset$subject_time)) {
        stop("All qpcr_times subject times must be in the dataset")
    }

    any_present_df <- dataset %>%
        dplyr::group_by(.data$subject_time) %>%
        dplyr::filter(any(.data$present == 1)) %>%
        dplyr::ungroup()

    qpcr_times <- qpcr_times %>%
        dplyr::filter(!.data$subject_time %in% any_present_df$subject_time)

    if ('locus' %in% colnames(dataset)) {
        dataset <- left_join(dataset, qpcr_times,
            by = c("time", "subject", "allele", "locus", "subject_time"))
    } else {
        dataset <- left_join(dataset, qpcr_times,
            by = c("time", "subject", "allele", "subject_time"))
    }
    dataset <- dataset %>%
        dplyr::mutate(
            present = pmax(.data$present.x, .data$present.y, na.rm = T)) %>%
        dplyr::select(
            -.data$present.x, -.data$present.y, -.data$subject_time) %>%
        dplyr::arrange(.data$time, .data$subject, .data$allele)

    return(dataset)
}

#' add_present_infection
#'
#' Add a column with an indicator of whether an infection is present at the
#' time.
#'
#' @export
#' @param dataset A complete longitudinal dataset with columns `allele`,
#' `subject`, `time`, and `present.`
#' @return The dataset with a new column `present_infection` (0/1) indicating
#' whether an infection is present at the time.
#' @examples
#'
#' dataset_in <- data.frame(allele = c('A', 'B', NA, NA, NA),
#'     subject = rep('A', 5),
#'     time = c(1, 1, 2, 3, 4))
#'
#' dataset <- fill_in_dataset(dataset_in)
#' dataset <- add_present_infection(dataset)
#'
#' @import dplyr
add_present_infection <- function(dataset) {
    if (any(!c("allele", "subject", "time", "present") %in%
            colnames(dataset))) {
        stop("dataset must contain the columns:
             allele, subject, time, present")
    }

    if ('present_infection' %in% colnames(dataset)) {
        stop("present_infection should not be a column of the input dataset")
    }

    check_alleles_unique_across_loci(dataset)
    check_alleles_same_across_subject_times(dataset)

    dataset <- dataset %>%
        dplyr::group_by(.data$subject, .data$time) %>%
        dplyr::mutate(present_infection =
                          ifelse(any(.data$present != 0), 1, 0)) %>%
        dplyr::ungroup()

    return(dataset)
}

#' add_treatment_infection
#'
#' Add a column with an indicator of whether recent treatment may have cleared
#' existing infections, for use as a persistence covariate of the
#' likelihood-based model.
#'
#' @export
#' @param dataset A complete longitudinal dataset with columns `allele`,
#' `subject`, `time`, and `present_infection`
#' @param treatments A data.frame of treatments with columns `subject` and
#' `time`
#' @param treatment_acute_start Number of days after the treatment at which
#' to mark the start of the acute treatment phase, corresponding to when
#' variants are being cleared but might still be detected.
#' @param treatment_longitudinal_start Number of days after the treatment
#' at which to mark the end of the acute treatment phase, corresponding
#' to when cleared variants will no longer be detected.
#' @return The dataset with a new column `treatment` (0/1) indicating that the
#' subject had an infection at an earlier time and its most recent treatment
#' was either between `treatment_acute_start` (inclusive) and
#' `treatment_longitudinal_start` (exclusive) times ago or earlier with no
#' infection since the end of the acute phase.
#' @examples
#'
#' dataset_in <- data.frame(allele = c('A', NA, NA, NA, 'B'),
#'                          subject = rep('A', 5),
#'                          time = c(1, 29, 30, 39, 50))
#' treatments <- data.frame(subject = c('A'),
#'                          time = c(29))
#'
#' dataset <- fill_in_dataset(dataset_in)
#' dataset <- add_present_infection(dataset)
#' dataset <- add_treatment_infection(dataset, treatments)
#'
#' @import dplyr
add_treatment_infection <- function(dataset,
                                    treatments,
                                    treatment_acute_start = 1,
                                    treatment_longitudinal_start = 10) {
    if (any(!c("allele", "subject", "time", "present_infection") %in%
            colnames(dataset))) {
        stop("dataset must contain the columns:
             allele, subject, time, present_infection")
    }

    if (any(!c("subject", "time") %in%
            colnames(treatments))) {
        stop("treatments must contain the columns: subject, time")
    }

    if ('treatment' %in% colnames(dataset)) {
        stop("treatment should not be a column of the input dataset")
    }

    check_alleles_unique_across_loci(dataset)
    check_alleles_same_across_subject_times(dataset)

    group <- match(dataset$subject, unique(dataset$subject))
    dataset$treatment <- treatment_indicator(
        group, dataset$subject, dataset$time, dataset$present_infection == 1,
        treatments, treatment_acute_start, treatment_longitudinal_start)

    return(dataset)
}
