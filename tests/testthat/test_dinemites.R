library(testthat)
library(dinemites)
library(dplyr)
library(doParallel)
library(foreach)
library(doRNG)

set.seed(1)

##############################################################
# Run all of this to ensure there are no errors              #
# Seeds will vary across machines, so only check simple rule #
##############################################################

dataset <- read.csv(system.file(package="dinemites","extdata","dataset.tsv"), header = TRUE, sep="\t")
treatments <- read.csv(system.file(package="dinemites","extdata","treatments.tsv"), header = TRUE, sep="\t")
qPCR_only <- read.csv(system.file(package="dinemites","extdata","qPCR_only.tsv"), header = TRUE, sep="\t")

dataset <- fill_in_dataset(dataset)
dataset <- add_qpcr_times(dataset, qpcr_times = qPCR_only)

estimate_drop_out(dataset)

n_imputations <- 2
imputed_datasets <- impute_dataset(dataset, n_imputations = n_imputations)
dataset <- add_probability_present(dataset, imputed_datasets)
expect_that(rowMeans(imputed_datasets), equals(dataset$probability_present))

plot_dataset(dataset, treatments)

n_cores <- ifelse(detectCores() > 1, 2, 1)
cl <- makeCluster(n_cores)
registerDoParallel(cl)

probabilities_simple <-
    foreach(i = 1:n_imputations, .packages = c('dinemites', 'dplyr')) %dorng% {
    dataset_tmp <- dataset
    dataset_tmp$present <- imputed_datasets[,i]

    determine_probabilities_simple(dataset_tmp)
}
probabilities_simple_mat <-
    sapply(probabilities_simple, `[[`, "probability_new")
new_infection_simple_mat <-
    sapply(probabilities_simple, `[[`, "probability_new_infection")

if (instantiate::stan_cmdstan_exists()) {
    probabilities_likelihood <-
        foreach(i = 1:n_imputations, .packages = c('dinemites', 'dplyr')) %dorng% {
        dataset_tmp <- dataset
        dataset_tmp$present <- imputed_datasets[,i]

        dataset_tmp <- dataset_tmp %>%
            add_present_infection() %>%
            add_treatment_infection(treatments = treatments)

        determine_probabilities_likelihood(
            dataset = dataset_tmp,
            general_covariates = c("season"),
            persistence_covariates = c("treatment"))
    }
    probabilities_likelihood_mat <-
        sapply(probabilities_likelihood, `[[`, "probability_new")
    new_infection_mat <-
        sapply(probabilities_likelihood, `[[`, "probability_new_infection")
    expect_true(all(!is.na(probabilities_likelihood_mat[imputed_datasets == 1])))
    estimate_new_infections(dataset, new_infection_mat)
}

stopCluster(cl)

dataset <- add_probability_new(dataset, probabilities_simple_mat)
expect_that(rowMeans(probabilities_simple_mat, na.rm = T),
            equals(dataset$probability_new))

compute_molFOI(dataset, method = 'sum_then_max')
compute_molFOI(dataset, method = 'max_then_sum')

estimated_new_infections <-
    estimate_new_infections(dataset, new_infection_simple_mat)

dataset$probability_new_infection <- rowMeans(new_infection_simple_mat)
plot_dataset(dataset, treatments, estimated_new_infections)






