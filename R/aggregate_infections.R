#' merge_probability_columns
#'
#' Take two columns of probabilities in the dataset and merge them by taking
#' the average if they are close or manually selecting when the probabilities
#' are discordant. Probabilities can be selected manually by typing "f" (first
#' probability), "s" (second probability), or a numeric value between 0 and 1.
#' This function should only be run in an interactive session since it
#' prompts for input.
#'
#' @export
#' @param dataset A complete longitudinal dataset with columns `allele`,
#' `subject`, `time`, `present`, and `probability_present` if using imputed
#' data. This dataset should also contain columns with names given by
#' `cols_to_merge`.
#' @param cols_to_merge Which columns of probabilities in `dataset` to merge.
#' @param threshold Probabilities within `threshold` will be averaged
#' rather than manually selected.
#' @return The `dataset` with the column `probability_new` given by
#' the average of the two columns when the two
#' columns are within `threshold` of each other and the manually chosen value
#' otherwise.
#'
merge_probability_columns <- function(dataset, cols_to_merge, threshold = 0.3) {
    if (length(cols_to_merge) != 2) {
        stop("cols_to_merge must have length 2")
    }

    check_alleles_unique_across_loci(dataset)
    check_alleles_same_across_subject_times(dataset)

    dataset <- dataset %>%
        dplyr::mutate(original_row_ordering = seq(nrow(dataset))) %>%
        dplyr::arrange(.data$subject, .data$allele, .data$time)

    first_probs <- dataset[[cols_to_merge[1]]]
    second_probs <- dataset[[cols_to_merge[2]]]

    prob_abs_diffs <- abs(first_probs - second_probs)

    if (!all(is.na(first_probs) == is.na(second_probs))) {
        warning(paste0("The two probability columns do not have",
                       " NAs in the same positions"))
    }

    message(paste0(sum(prob_abs_diffs > threshold & !is.na(prob_abs_diffs)),
                   " discordant probabilities to be chosen manually."))

    prob_merged <- (first_probs + second_probs) / 2

    # For plotting
    dataset$probability_new <- prob_merged
    dataset$probability_new[
        which(prob_abs_diffs > threshold & !is.na(prob_abs_diffs))] <- NA

    freq_df <- dataset %>%
        dplyr::group_by(.data$subject, .data$time) %>%
        dplyr::filter(any(.data$present == 1)) %>%
        dplyr::ungroup() %>%
        dplyr::group_by(.data$allele) %>%
        dplyr::summarise(mean(.data$present == 1),
                         .groups = "drop")

    colnames(freq_df) <- c("allele", "prevalence")

    freq_table <- freq_df$prevalence
    names(freq_table) <- freq_df$allele

    dataset <- dataset %>%
        mutate(prevalence =
                   paste0(round(freq_table[as.character(.data$allele)] * 100, 1),
                          "%")) %>%
        mutate(prevalence =
                   ifelse(.data$prevalence == 'NA%', "", .data$prevalence)) %>%
        ungroup()

    parse_choice <- function(read_val, index) {
        if (read_val == 'f') {
            return(first_probs[index])
        }
        if (read_val == 's') {
            return(second_probs[index])
        }
        if (grepl("^\\s*[0-9]*\\.?[0-9]+\\s*$", read_val)) {
            return(as.numeric(read_val))
        }
        return(NA_real_)
    }

    is_valid_probability <- function(x) {
        !is.na(x) && x >= 0 && x <= 1
    }

    # Run manual selection
    for (index in which(prob_abs_diffs > threshold & !is.na(prob_abs_diffs))) {
        plot_out <-
            plot_single_subject(dataset$subject[index],
                                dataset,
                                highlight_index = index)
        print(plot_out)
        print(dataset[index,])
        read_val <- readline(prompt =
            paste0("Choose the probability the allele is new: ",
            cols_to_merge[1],
            " (",
            round(first_probs[index], 3),
            ") (f), ",
            cols_to_merge[2],
            " (",
            round(second_probs[index], 3),
            ") (s), ",
            "other (value 0-1): "))
        prob_merged[index] <- parse_choice(read_val, index)
        counter <- 1
        while (!is_valid_probability(prob_merged[index]) && counter <= 3) {
            read_val <-
                readline(prompt =
                    "Choose again: first (f), second (s), other (value 0-1): ")
            prob_merged[index] <- parse_choice(read_val, index)
            counter <- counter + 1
        }
        if (!is_valid_probability(prob_merged[index])) {
            prob_merged[index] <- NA
            warning(
                "valid probability was not entered in 3 tries, moving on...")
        }
    }

    dataset$probability_new <- prob_merged

    dataset <- dataset %>%
        dplyr::arrange(.data$original_row_ordering) %>%
        dplyr::select(-.data$original_row_ordering)

    return(dataset)
}

#' compute_molFOI
#'
#' Compute the total molecular force of infection (molFOI, number of new unique
#' genetic variants) deduplicated across loci for each subject by
#' either summing across the loci and taking the maximum or maximizing the
#' diversity on each day over the loci and then summing the maxima.
#'
#' @export
#' @param dataset A complete longitudinal dataset with columns `allele`,
#' `subject`, `time`, `present`, `locus`, `probability_new`, and
#' `probability_present` if using imputed data.
#' @param method Whether to sum the per-locus molFOI across all time points for
#' each locus and then take the maximum (`sum_then_max`) or take the maximum
#' per-locus new complexity at each time point across the loci and then sum
#' the maxima
#' (`max_then_sum`).
#' @return A dataframe with a `subject` column and a `molFOI` column.
#' @examples
#'
#' library(dplyr)
#' dataset_in <- data.frame(
#'     locus = rep(c(1, 2), each = 5),
#'     allele = c('A', 'B', 'B', NA, NA, 'A', 'A', 'B', NA, NA),
#'     subject = rep('A', 10),
#'     time = rep(c(1, 1, 5, 15, 44), 2)) %>%
#'     mutate(allele = interaction(allele, locus))
#'
#' dataset <- fill_in_dataset(dataset_in)
#'
#' dataset$probability_new <-
#'     determine_probabilities_simple(dataset)$probability_new
#'
#' compute_molFOI(dataset, method = 'sum_then_max')
#' compute_molFOI(dataset, method = 'max_then_sum')
#'
#' @import dplyr
#'
compute_molFOI <- function(dataset, method = 'sum_then_max') {
    if (any(!c("allele", "subject",
               "time", "present", "probability_new") %in%
            colnames(dataset))) {
        stop(paste0("dataset must contain the columns:",
             " allele, subject, time, present, probability_new"))
    }

    check_alleles_unique_across_loci(dataset)
    check_alleles_same_across_subject_times(dataset)

    if (!'probability_present' %in% colnames(dataset)) {
        message(paste0("probability_present not in colnames(dataset), ",
                       "using present == 1"))
        dataset$probability_present <- ifelse(dataset$present == 1, 1, 0)
    }

    if (!method %in% c("sum_then_max", "max_then_sum")) {
        stop("method must be sum_then_max or max_then_sum")
    }

    if (any(is.na(dataset$probability_new) & dataset$probability_present > 0)) {
        stop("probability_new is NA at a row in which probability_present > 0")
    }

    # Only rows with a nonzero contribution affect the sums and maxima (which
    # are at least 0); subjects without any get a molFOI of 0
    contribution <- dataset$probability_present * dataset$probability_new
    contributing <- dataset[!is.na(contribution) & contribution != 0,
                            intersect(c("subject", "locus", "time"),
                                      colnames(dataset))]
    contributing$contribution <-
        contribution[!is.na(contribution) & contribution != 0]

    if (!'locus' %in% colnames(dataset)) {
        compute_molFOI_out <- contributing %>%
            dplyr::group_by(.data$subject) %>%
            dplyr::summarise(molFOI = sum(.data$contribution),
                             .groups = "drop")
    } else if (method == 'sum_then_max') {
        compute_molFOI_out <- contributing %>%
            dplyr::group_by(.data$subject, .data$locus, .data$time) %>%
            dplyr::summarise(sum_first = sum(.data$contribution),
                             .groups = "drop") %>%
            dplyr::group_by(.data$subject, .data$locus) %>%
            dplyr::summarise(sum_second = sum(.data$sum_first, na.rm = T),
                             .groups = "drop") %>%
            dplyr::group_by(.data$subject) %>%
            dplyr::summarise(molFOI = max(.data$sum_second, 0, na.rm=T),
                             .groups = "drop")
    } else if (method == 'max_then_sum') {
        compute_molFOI_out <- contributing %>%
            dplyr::group_by(.data$subject, .data$locus, .data$time) %>%
            dplyr::summarise(sum_first = sum(.data$contribution),
                             .groups = "drop") %>%
            dplyr::group_by(.data$subject, .data$time) %>%
            dplyr::summarise(
                max_second = max(.data$sum_first, 0, na.rm = T),
                .groups = "drop") %>%
            dplyr::group_by(.data$subject) %>%
            dplyr::summarise(molFOI = sum(.data$max_second, na.rm=T),
                             .groups = "drop")
    }

    compute_molFOI_out <- dplyr::tibble(subject = unique(dataset$subject)) %>%
        dplyr::left_join(compute_molFOI_out, by = "subject") %>%
        dplyr::mutate(molFOI = dplyr::coalesce(.data$molFOI, 0)) %>%
        dplyr::arrange(.data$subject)

    return(compute_molFOI_out)
}

#' estimate_new_infections
#'
#' Compute the total new infection events for each subject as the sum of the
#' probabilities of a new infection at its time points.
#'
#' @export
#' @param dataset A complete longitudinal dataset with columns `subject` and
#' `time`.
#' @param new_infection_mat The probabilities of a new infection at each row's
#' subject and time (`probability_new_infection` from
#' `determine_probabilities_likelihood` or `determine_probabilities_simple`),
#' as a vector or as a matrix with one column per imputed dataset.
#' @return A data frame with row names corresponding to the subjects and
#' one column per imputed dataset (or a single column if not using
#' imputations).
#' @examples
#'
#' library(dplyr)
#' dataset_in <- data.frame(
#'     locus = rep(c(1, 2), each = 5),
#'     allele = c('A', 'B', 'B', NA, NA, 'A', 'A', 'B', NA, NA),
#'     subject = rep('A', 10),
#'     time = rep(c(1, 1, 5, 15, 44), 2)) %>%
#'     mutate(allele = interaction(allele, locus))
#'
#' dataset <- fill_in_dataset(dataset_in)
#'
#' estimate_new_infections(dataset,
#'     determine_probabilities_simple(dataset)$probability_new_infection)
#'
estimate_new_infections <- function(dataset, new_infection_mat) {
    if (any(!c("subject", "time") %in% colnames(dataset))) {
        stop("dataset must contain the columns: subject, time")
    }

    new_infection_mat <- as.matrix(new_infection_mat)
    if (nrow(new_infection_mat) != nrow(dataset)) {
        stop(paste0("new_infection_mat and dataset must have the same",
                    " number of rows"))
    }

    if (any(is.na(new_infection_mat))) {
        stop("new_infection_mat must not contain NAs")
    }

    first_rows <- !duplicated(group_id(dataset, c("subject", "time")))
    new_infections <- data.frame(
        rowsum(new_infection_mat[first_rows, , drop = FALSE],
               dataset$subject[first_rows]))

    if (ncol(new_infections) == 1) {
        colnames(new_infections) <- 'new_infections'
    } else {
        colnames(new_infections) <-
            paste0('imputation_', seq(ncol(new_infections)))
    }

    return(new_infections)
}
