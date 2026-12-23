library(dinemites)

dataset_in <- data.frame(allele = c('A', NA, NA, NA, 'B', 'A', NA),
     subject = rep('A', 7),
     time = c(1, 29, 30, 39, 50, 70, 100))
treatments <- data.frame(subject = c('A'),
                         time = c(29))

dataset <- fill_in_dataset(dataset_in)
dataset <- add_present_infection(dataset)
dataset <- add_treatment_infection(dataset, treatments)

expect_that(dataset$treatment,
            equals(c(0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0)))
