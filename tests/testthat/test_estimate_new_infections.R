library(dinemites)
library(dplyr)

dataset_in <- data.frame(
    locus = rep(c(1, 2), each = 5),
    allele = c('A', 'B', 'B', NA, NA, 'A', 'A', 'B', NA, NA),
    subject = rep('A', 10),
    time = rep(c(1, 1, 5, 15, 44), 2)) %>%
    mutate(allele = interaction(allele, locus))

dataset <- fill_in_dataset(dataset_in)

new_infection_vec <-
    determine_probabilities_simple(dataset)$probability_new_infection

expect_that(unname(unlist(estimate_new_infections(dataset, new_infection_vec)[,'new_infections'])),
            equals(2))

new_infection_mat <- cbind(new_infection_vec, new_infection_vec / 2)
expect_that(unname(unlist(estimate_new_infections(dataset, new_infection_mat)[1, ])),
            equals(c(2, 1)))
