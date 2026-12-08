# random forest classifiers, ratings and physiology

source("code/setup.R")
source("code/classifier_functions.R")
n_shuffles <- 10000
cores <- 4
cat("participants:", length(participants), "\n")

predictions <- list()
for (name in names(CLASSIFIERS)) {
  cat("\n", name, "classifier\n")
  results <- lapply(seq_along(PAIRS), function(j) { set.seed(j); CLASSIFIERS[[name]](PAIRS[[j]][1], PAIRS[[j]][2]) })
  acc <- sapply(results, accuracy)
  if (n_shuffles > 0) {
    null <- do.call(rbind, mclapply(seq_len(n_shuffles), function(i) {
      set.seed(7000 + i); swapped <- participants[runif(length(participants)) < .5]
      sapply(PAIRS, function(q) accuracy(CLASSIFIERS[[name]](q[1], q[2], swapped))) }, mc.cores = cores))
    P <- sapply(1:3, function(j) (1 + sum(null[, j] >= acc[j] - 1e-12)) / (1 + n_shuffles))
  } else P <- rep(NA, 3)
  for (j in seq_along(PAIRS)) {
    r <- results[[j]]; a <- PAIRS[[j]][1]; b <- PAIRS[[j]][2]
    cat(sprintf("  %s vs. %s: %d of %d %s and %d of %d %s sessions correct, accuracy = %.1f%%, AUC = %.2f, permutation P = %s\n",
                a, b, sum(r$truth == 1 & r$pred == 1), sum(r$truth == 1), a, sum(r$truth == 0 & r$pred == 0), sum(r$truth == 0), b,
                100 * acc[j], auc(r), if (is.na(P[j])) "not run" else sprintf("%.3f", P[j])))
    predictions[[length(predictions) + 1]] <- cbind(classifier = name, pair = paste(a, "vs.", b), r)
  }
}
dir.create("results", showWarnings = FALSE)
write.csv(do.call(rbind, predictions), "results/classifier_predictions.csv", row.names = FALSE)
