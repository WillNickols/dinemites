library(dinemites)

dataset <- data.frame(allele = rep(c('A', 'B', 'C', 'D', 'E'), 5),
    subject = rep('A', 25),
    time = rep(1:5, each = 5),
    present = c(0,0,0,0,0, 1,0,0,1,0, 1,0,0,0,0, 1,0,0,0,0, 0,0,0,0,0))

probabilities_simple <- determine_probabilities_simple(dataset)

expect_that(probabilities_simple$probability_new,
            equals(c(rep(NA, 5), 1,NA,NA,1,NA, 0,NA,NA,NA,NA, 0,NA,NA,NA,NA, rep(NA, 5))))
expect_that(probabilities_simple$probability_new_infection,
            equals(rep(c(0, 1, 0, 0, 0), each = 5)))
