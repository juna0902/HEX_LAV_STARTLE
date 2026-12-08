# settings and helper functions (sourced by every script)

suppressPackageStartupMessages({
  library(lme4)
  library(afex)
  library(emmeans)
})
options(contrasts = c("contr.sum", "contr.poly"), width = 160)
emm_options(lmer.df = "satterthwaite")
afex_options(emmeans_model = "univariate")

ODORS <- c("Control", "HEX", "Lavender")

COMPARISONS <- list("HEX vs. control"      = c(-1, 1, 0),
                    "Lavender vs. control" = c(-1, 0, 1),
                    "HEX vs. lavender"     = c(0, 1, -1))

read_data <- function(file) {
  d <- read.csv(file.path("data_processed", file), stringsAsFactors = FALSE)
  d$odor <- factor(d$odor, ODORS)
  d$sex <- factor(d$sex, c("female", "male"))
  if ("session" %in% names(d)) d$session <- factor(d$session)
  d$participant <- factor(d$participant, unique(d$participant))
  d
}

one_measure <- function(d, measure) {
  d$y <- d[[measure]]
  d <- d[!is.na(d$y), ]
  complete <- names(which(table(droplevels(d$participant)) == 3))
  droplevels(d[d$participant %in% complete, ])
}

remove_outliers <- function(d) {
  m <- tapply(d$y, d$participant, mean)
  out <- names(m)[abs(m - mean(m)) > 3 * sd(m)]
  if (length(out)) cat("  excluded as outlier (>3 SD):", out, "\n")
  droplevels(d[!d$participant %in% out, ])
}

normality <- function(d) shapiro.test(tapply(d$y, d$participant, mean))

sample_size <- function(d) {
  s <- tapply(as.character(d$sex), d$participant, `[`, 1)
  sprintf("n = %d (%d females, %d males)", length(s), sum(s == "female"), sum(s == "male"))
}

odor_means <- function(d, digits = 2) {
  f <- paste0("%.", digits, "f ± %.", digits, "f")
  paste(sprintf(paste("%s =", f), ODORS, tapply(d$y, d$odor, mean), tapply(d$y, d$odor, sd)), collapse = ", ")
}

sex_means <- function(d, digits = 2) {
  m <- tapply(d$y, d$participant, mean); s <- tapply(as.character(d$sex), d$participant, `[`, 1)
  f <- paste0("%.", digits, "f ± %.", digits, "f")
  sprintf(paste0("females = ", f, ", males = ", f), mean(m[s == "female"]), sd(m[s == "female"]), mean(m[s == "male"]), sd(m[s == "male"]))
}

session_effects <- function(d) {
  b <- coef(lm(y ~ participant + odor + session, d))
  e <- c(b[["session1"]], b[["session2"]]); c(e, -sum(e))
}

fmt_p <- function(p) if (p < 0.001) "P < 0.001" else if (p > 0.999) "P > 0.999" else sprintf("P = %.3f", p)
print_anova <- function(a, skip = NULL) {
  for (term in setdiff(rownames(a), skip)) cat(sprintf("  %-16s F(%g, %.0f) = %.2f, %s\n", term, a[term, "num Df"], a[term, "den Df"], a[term, "F"], fmt_p(a[term, "Pr(>F)"])))
}
print_comparisons <- function(ct, stat = "t", only = NULL) {
  ct <- as.data.frame(ct)
  if (!is.null(only)) ct <- ct[ct$contrast %in% only, ]
  for (i in seq_len(nrow(ct))) {
    by <- if ("sex" %in% names(ct)) paste0(ct$sex[i], ", ") else ""
    if (stat == "t") cat(sprintf("  %s%-22s t(%.0f) = %.2f, %s\n", by, ct$contrast[i], ct$df[i], ct$t.ratio[i], fmt_p(ct$p.value[i])))
    else cat(sprintf("  %s%-22s Z = %.2f, %s\n", by, ct$contrast[i], ct$z.ratio[i], fmt_p(ct$p.value[i])))
  }
}
