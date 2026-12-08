# RMSSD, SDNN, heart rate, pNN50, baselines

source("code/setup.R")
d_all <- read_data("session_measures.csv")

cat("\nheart rate variability\n")
for (measure in c("RMSSD_change", "SDNN_change")) {
  d <- one_measure(d_all, measure)
  cat("\n", measure, "\n"); d <- remove_outliers(d); cat(" ", sample_size(d), "\n")
  sw <- normality(d); cat(sprintf("  Shapiro-Wilk W = %.2f, %s\n", sw$statistic, fmt_p(sw$p.value)))
  model <- aov_ez("participant", "y", d, within = "odor", between = "sex", type = 3, include_aov = TRUE, anova_table = list(correction = "none"))
  print_anova(model$anova_table)
  cat(" ", odor_means(d, 1), "(%)\n")
  print_comparisons(contrast(emmeans(model, ~ odor), COMPARISONS, adjust = "none"))
}

cat("\nheart rate and pNN50\n")
for (measure in c("heart_rate_change", "pNN50_change")) {
  d <- one_measure(d_all, measure)
  cat("\n", measure, "\n"); d <- remove_outliers(d); cat(" ", sample_size(d), "\n")
  if (measure == "heart_rate_change") {
    participant_mean <- tapply(d$baseline_heart_rate, d$participant, mean)
    d$baseline_within  <- d$baseline_heart_rate - participant_mean[as.character(d$participant)]
    d$baseline_between <- participant_mean[as.character(d$participant)] - mean(participant_mean)
    model <- mixed(y ~ odor * sex + baseline_within + baseline_between + (1 | participant), d, method = "KR", type = 3, check_contrasts = FALSE, progress = FALSE)
    print_anova(model$anova_table, skip = c("baseline_within", "baseline_between"))
  } else {
    model <- aov_ez("participant", "y", d, within = "odor", between = "sex", type = 3, include_aov = TRUE, anova_table = list(correction = "none"))
    print_anova(model$anova_table)
    cat(" ", sex_means(d, 1), "\n")
  }
}

cat("\nbaselines (before the odor), on each measure's analyzed participants\n")
baselines <- c(baseline_RMSSD = "RMSSD_change", baseline_SDNN = "SDNN_change", baseline_heart_rate = "heart_rate_change",
               baseline_pNN50 = "pNN50_change", baseline_NSEDA_STD = "NSEDA_STD_change")
for (b in names(baselines)) {
  analyzed <- levels(remove_outliers(one_measure(d_all, baselines[[b]]))$participant)
  d <- one_measure(d_all[d_all$participant %in% analyzed, ], b)
  cat("\n", b, sample_size(d), "\n")
  f <- if (b == "baseline_pNN50") y ~ odor * sex + session + (1 | participant) else y ~ odor * sex + (1 | participant)
  model <- mixed(f, d, method = "KR", type = 3, check_contrasts = FALSE, progress = FALSE)
  print_anova(model$anova_table, skip = "session")
  if (b == "baseline_heart_rate") {
    cat(" ", odor_means(d, 1), "\n ", sex_means(d, 1), "\n")
    print_comparisons(contrast(suppressMessages(emmeans(model, ~ odor)), COMPARISONS, adjust = "none"), only = "HEX vs. control")
  }
  if (b == "baseline_NSEDA_STD") cat(" ", sex_means(d, 2), "\n")
}
