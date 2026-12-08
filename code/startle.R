# startle probability and amplitude

source("code/setup.R")

cat("\nStartle probability\n")
p <- read_data("startle_probes.csv")
p$session_id <- factor(paste(p$participant, p$session))
contrasts(p$sex) <- contr.sum(2)
cat(" ", sample_size(p), ",", nrow(p), "probes\n")

fit <- function(f) glmer(as.formula(paste(f, "+ (1 | participant) + (1 | session_id)")), p, family = binomial,
                         control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
m_sex  <- fit("blink ~ sex")
m_odor <- fit("blink ~ odor")
m_main <- fit("blink ~ odor + sex")
m_full <- fit("blink ~ odor * sex")
lrt <- function(a, b) { x <- anova(a, b); sprintf("χ²(%d) = %.2f, %s", x$Df[2], x$Chisq[2], fmt_p(x$`Pr(>Chisq)`[2])) }
cat("  odor:", lrt(m_sex, m_main), "\n")
z_sex <- summary(m_main)$coefficients["sex1", ]
cat(sprintf("  sex: Z = %.2f, %s\n", z_sex["z value"], fmt_p(z_sex["Pr(>|z|)"])))
cat("  Odor x Sex:", lrt(m_main, m_full), "\n")

prop <- aggregate(blink ~ participant + sex + odor, p, mean)
for (s in c("female", "male")) {
  x <- prop[prop$sex == s, ]
  cat(sprintf("  %s: %s\n", s, paste(sprintf("%s = %.2f ± %.2f", ODORS, tapply(x$blink, droplevels(x$odor), mean), tapply(x$blink, droplevels(x$odor), sd)), collapse = ", ")))
}
pm <- tapply(prop$blink, prop$participant, mean); ps <- tapply(as.character(prop$sex), prop$participant, `[`, 1)
cat(sprintf("  all odors: females = %.2f ± %.2f, males = %.2f ± %.2f\n", mean(pm[ps == "female"]), sd(pm[ps == "female"]), mean(pm[ps == "male"]), sd(pm[ps == "male"])))

cat(" comparisons within each sex:\n");      print_comparisons(contrast(emmeans(m_full, ~ odor | sex), COMPARISONS, adjust = "none"), "z")
cat(" females vs. males in each comparison:\n")
print_comparisons(pairs(contrast(emmeans(m_full, ~ odor | sex), COMPARISONS), by = "contrast"), "z", only = c("HEX vs. control", "Lavender vs. control"))

w <- reshape(prop, idvar = c("participant", "sex"), timevar = "odor", direction = "wide")
change <- w$blink.HEX - w$blink.Control; f <- change[w$sex == "female"]; m <- change[w$sex == "male"]
d_prime <- (mean(f) - mean(m)) / sqrt(((length(f) - 1) * var(f) + (length(m) - 1) * var(m)) / (length(f) + length(m) - 2))
cat(sprintf("  Cohen's d', females vs. males in HEX - control = %.2f\n", d_prime))

cat("\nStartle amplitude\n")
d <- one_measure(read_data("session_measures.csv"), "startle_amplitude")
d <- remove_outliers(d); cat(" ", sample_size(d), "\n")
sw <- normality(d); cat(sprintf("  Shapiro-Wilk W = %.2f, %s\n", sw$statistic, fmt_p(sw$p.value)))
model <- aov_ez("participant", "y", d, within = "odor", between = "sex", type = 3, include_aov = TRUE, anova_table = list(correction = "none"))
print_anova(model$anova_table)
for (s in c("female", "male")) { x <- d[d$sex == s, ]
  cat(sprintf("  %s: %s\n", s, paste(sprintf("%s = %.2f ± %.2f", ODORS, tapply(x$y, x$odor, mean), tapply(x$y, x$odor, sd)), collapse = ", "))) }
m <- tapply(d$y, d$participant, mean); s <- tapply(as.character(d$sex), d$participant, `[`, 1)
cat(sprintf("  all odors: females = %.2f ± %.2f, males = %.2f ± %.2f\n", mean(m[s == "female"]), sd(m[s == "female"]), mean(m[s == "male"]), sd(m[s == "male"])))
cat(" comparisons within each sex:\n"); print_comparisons(suppressMessages(contrast(emmeans(model, ~ odor | sex), COMPARISONS, adjust = "none")), only = c("HEX vs. control", "Lavender vs. control"))
cat(" females vs. males in each comparison:\n"); print_comparisons(suppressMessages(pairs(contrast(emmeans(model, ~ odor | sex), COMPARISONS), by = "contrast")), only = c("HEX vs. control", "Lavender vs. control"))
w <- reshape(d[, c("participant", "sex", "odor", "y")], idvar = c("participant", "sex"), timevar = "odor", direction = "wide")
change <- w$y.HEX - w$y.Control; f <- change[w$sex == "female"]; m <- change[w$sex == "male"]
d_prime <- (mean(f) - mean(m)) / sqrt(((length(f) - 1) * var(f) + (length(m) - 1) * var(m)) / (length(f) + length(m) - 2))
cat(sprintf("  Cohen's d', females vs. males in HEX - control = %.2f\n", d_prime))
