# NS-EDA and ER-EDA

source("code/setup.R")
d_all <- read_data("session_measures.csv")

for (measure in c("NSEDA_STD_change", "ER_EDA_sirens", "ER_EDA_probes")) {
  d <- one_measure(d_all, measure)
  cat("\n", measure, "\n"); d <- remove_outliers(d); cat(" ", sample_size(d), "\n")
  sw <- normality(d); cat(sprintf("  Shapiro-Wilk W = %.2f, %s\n", sw$statistic, fmt_p(sw$p.value)))

  f <- if (measure == "NSEDA_STD_change") y ~ odor * sex + (1 | participant) else y ~ odor * sex + session + (1 | participant)
  model <- mixed(f, d, method = "KR", type = 3, check_contrasts = FALSE, progress = FALSE)
  print_anova(model$anova_table)
  cat(" ", odor_means(d, if (measure == "NSEDA_STD_change") 3 else 2), "\n")
  print_comparisons(contrast(suppressMessages(emmeans(model, ~ odor)), COMPARISONS, adjust = "none"))

  if (measure == "NSEDA_STD_change") {
    m <- tapply(d$y, d$participant, mean); s <- tapply(as.character(d$sex), d$participant, `[`, 1)
    cat(sprintf("  females = %.3f ± %.3f μS, males = %.3f ± %.3f μS\n", mean(m[s == "female"]), sd(m[s == "female"]), mean(m[s == "male"]), sd(m[s == "male"])))
  }
}
