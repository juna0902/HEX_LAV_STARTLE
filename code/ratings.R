# odor ratings

source("code/setup.R")
d_all <- read_data("session_measures.csv")

for (rating in c("intensity", "pleasantness", "familiarity")) {
  d <- one_measure(d_all, rating)
  cat("\n", toupper(rating), sample_size(d), "\n")

  sw <- normality(d)
  cat(sprintf("  Shapiro-Wilk W = %.2f, %s\n", sw$statistic, fmt_p(sw$p.value)))

  model <- mixed(y ~ odor * sex + session + (1 | participant), d, method = "KR", type = 3, check_contrasts = FALSE, progress = FALSE)
  print_anova(model$anova_table)
  cat(" ", odor_means(d), "\n")

  comparisons <- contrast(emmeans(model, ~ odor), COMPARISONS, adjust = "bonferroni")
  print_comparisons(comparisons)

  print_comparisons(contrast(emmeans(model, ~ odor | sex), COMPARISONS, adjust = "bonferroni"))

  if (rating == "pleasantness") cat(" ", sex_means(d), "\n")
}
