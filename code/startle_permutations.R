# permutation tests, startle probability

source("code/setup.R")
library(parallel)
n_shuffles <- 10000
cores <- 4

p <- read_data("startle_probes.csv")
p$session_id <- factor(paste(p$participant, p$session))

refit <- function(d) {
  d$sex <- factor(d$sex, c("female", "male")); contrasts(d$sex) <- contr.sum(2)
  suppressMessages(suppressWarnings(glmer(blink ~ odor * sex + (1 | participant) + (1 | session_id), d, family = binomial,
                                          control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))))
}
within_sex <- function(m) {
  ct <- as.data.frame(contrast(emmeans(m, ~ odor | sex), COMPARISONS[1:2]))
  c(females_HEX_vs_control = ct$z.ratio[ct$sex == "female" & ct$contrast == "HEX vs. control"],
    males_lavender_vs_control = ct$z.ratio[ct$sex == "male" & ct$contrast == "Lavender vs. control"])
}
females_vs_males <- function(m) {
  ct <- as.data.frame(pairs(contrast(emmeans(m, ~ odor | sex), COMPARISONS[1]), by = "contrast"))
  c(females_vs_males_HEX_vs_control = ct$z.ratio)
}
perm_p <- function(null, observed) sapply(names(observed), function(k) {
  x <- null[, k][!is.na(null[, k])]; (1 + sum(abs(x) >= abs(observed[k]) - 1e-12)) / (1 + length(x)) })

real <- refit(p)
obs1 <- within_sex(real); obs2 <- females_vs_males(real)

sessions <- unique(p[, c("participant", "session", "odor")])
shuffle_odors <- function(i) {
  set.seed(20261014 + i)
  new <- do.call(rbind, lapply(split(sessions, sessions$participant), function(x) transform(x, new_odor = sample(x$odor))))
  d <- p; d$odor <- new$new_odor[match(paste(d$participant, d$session), paste(new$participant, new$session))]
  tryCatch(within_sex(refit(d)), error = function(e) c(NA, NA))
}
null1 <- do.call(rbind, mclapply(seq_len(n_shuffles), shuffle_odors, mc.cores = cores))

sexes <- unique(p[, c("participant", "sex")])
shuffle_sexes <- function(i) {
  set.seed(20261015 + i)
  new_sex <- setNames(sample(as.character(sexes$sex)), sexes$participant)
  d <- p; d$sex <- new_sex[as.character(d$participant)]
  tryCatch(females_vs_males(refit(d)), error = function(e) NA)
}
null2 <- matrix(unlist(mclapply(seq_len(n_shuffles), shuffle_sexes, mc.cores = cores)), ncol = 1, dimnames = list(NULL, names(obs2)))

P <- c(perm_p(null1, obs1), perm_p(null2, obs2)); obs <- c(obs1, obs2)
for (k in names(obs)) cat(sprintf("  %-34s Z = %.2f, permutation P = %.3f (%d shuffles)\n", k, obs[k], P[k], n_shuffles))
