# Spearman correlations, rating vs physiology

source("code/setup.R")

d <- read_data("session_measures.csv")

RATINGS <- c("intensity", "pleasantness", "familiarity")
PHYSIOLOGY <- c("RMSSD_change", "SDNN_change", "pNN50_change", "NSEDA_STD_change",
                "ER_EDA_sirens", "ER_EDA_probes", "startle_probability", "startle_amplitude")
WITH_SESSION <- c(RATINGS, "ER_EDA_sirens", "ER_EDA_probes")

tested <- function(measure) {
  x <- one_measure(d, measure)
  if (measure %in% c(RATINGS, "startle_probability")) return(x)
  invisible(capture.output(x <- remove_outliers(x)))
  x
}

wide <- function(measure, participants_of_main_analysis = FALSE) {
  x <- if (participants_of_main_analysis) tested(measure) else one_measure(d, measure)
  if (measure %in% WITH_SESSION) {
    e <- session_effects(tested(measure))
    x$y <- x$y - e[as.integer(x$session)]
  }
  w <- tapply(x$y, list(x$participant, x$odor), mean)
  w[complete.cases(w), , drop = FALSE]
}

scale_sd <- function(measure) {
  w <- wide(measure, participants_of_main_analysis = TRUE)
  sqrt(mean(apply(w, 2, var)))
}

results <- NULL
for (odor in c("HEX", "Lavender")) {
  for (rating in RATINGS) {
    r <- wide(rating, participants_of_main_analysis = TRUE)
    for (measure in PHYSIOLOGY) {
      p <- wide(measure)
      ids <- intersect(rownames(p), rownames(r))
      x <- (r[ids, odor] - r[ids, "Control"]) / scale_sd(rating)
      y <- (p[ids, odor] - p[ids, "Control"]) / scale_sd(measure)
      keep <- abs(y - mean(y)) <= 3 * sd(y)
      test <- cor.test(round(x[keep], 6), round(y[keep], 6), method = "spearman", exact = FALSE)
      results <- rbind(results, data.frame(odor, rating, measure, n = sum(keep), excluded = sum(!keep),
                                           rho = unname(test$estimate), P = test$p.value))
    }
  }
}

dir.create("results", showWarnings = FALSE)
write.csv(results, "results/perception_correlations.csv", row.names = FALSE)

cat("Spearman's rho, odor - control rating vs. odor - control physiological change\n")
for (i in seq_len(nrow(results))) with(results[i, ], cat(sprintf("  %-8s %-12s %-20s rho(%d) = %5.2f, %s%s\n",
  odor, rating, measure, n - 2, rho, fmt_p(P), if (P < 0.05) "  *" else "")))
