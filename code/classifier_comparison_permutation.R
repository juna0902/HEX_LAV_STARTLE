# permutation test of the interaction

source("code/setup.R")
source("code/classifier_functions.R")
n_shuffles <- 10000
cores <- 4

accuracies <- function(data, seeds = TRUE) {
  run <- function(name, j) { if (seeds) set.seed(j); accuracy(CLASSIFIERS[[name]](PAIRS[[j]][1], PAIRS[[j]][2], data = data)) }
  c(ratings_HEX = run("ratings", 1), ratings_lavender = run("ratings", 2), physiology_HEX = run("physiology", 1), physiology_lavender = run("physiology", 2))
}
D_stat <- function(a) (a[["physiology_HEX"]] - a[["physiology_lavender"]]) - (a[["ratings_HEX"]] - a[["ratings_lavender"]])

observed <- accuracies(d); print(round(100 * observed, 1)); D_obs <- D_stat(observed)

swap_hex_lavender <- function(data, swapped) {
  s <- data$participant %in% swapped & data$odor %in% c("HEX", "Lavender")
  data$odor[s] <- ifelse(data$odor[s] == "HEX", "Lavender", "HEX"); data
}
null <- unlist(mclapply(seq_len(n_shuffles), function(i) {
  set.seed(9000 + i); swapped <- participants[runif(length(participants)) < .5]
  D_stat(accuracies(swap_hex_lavender(d, swapped), seeds = FALSE)) }, mc.cores = cores))
P <- (1 + sum(abs(null) >= abs(D_obs) - 1e-12)) / (1 + n_shuffles)
cat(sprintf("  D = %.3f, permutation P = %.3f (%d shuffles)\n", D_obs, P, n_shuffles))
