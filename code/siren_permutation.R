# permutation test, ER-EDA sirens

source("code/setup.R")
n_shuffles <- 10000

d <- one_measure(read_data("session_measures.csv"), "ER_EDA_sirens")
values   <- t(sapply(levels(d$participant), function(p) d$y[d$participant == p][match(ODORS, d$odor[d$participant == p])]))
sessions <- t(sapply(levels(d$participant), function(p) as.character(d$session[d$participant == p])[match(ODORS, d$odor[d$participant == p])]))
sex <- sapply(levels(d$participant), function(p) as.character(d$sex[d$participant == p][1]))
n <- nrow(values); cat("participants:", n, "\n")

long <- data.frame(participant = factor(rep(seq_len(n), 3)), odor = factor(rep(ODORS, each = n), ODORS), sex = factor(rep(sex, 3), c("female", "male")))
contrasts(long$odor) <- contr.treatment(3); contrasts(long$sex) <- contr.sum(2)
L <- rbind(c(1, 0), c(0, 1), c(1, -1))
t_values <- function(v, s) {
  long$y <- c(v); long$session <- factor(c(s))
  m <- suppressMessages(lmer(y ~ odor * sex + session + (1 | participant), long))
  b <- fixef(m)[c("odor2", "odor3")]; V <- as.matrix(vcov(m))[c("odor2", "odor3"), c("odor2", "odor3")]
  setNames(as.vector(L %*% b) / sqrt(diag(L %*% V %*% t(L))), names(COMPARISONS))
}
observed <- t_values(values, sessions); print(round(observed, 2))

set.seed(20261201)
null <- t(sapply(seq_len(n_shuffles), function(i) {
  shuffled <- t(apply(cbind(values, sessions), 1, function(r) { k <- sample(3); c(r[1:3][k], r[4:6][k]) }))
  t_values(matrix(as.numeric(shuffled[, 1:3]), n), shuffled[, 4:6])
}))
p <- sapply(1:3, function(j) (1 + sum(abs(null[, j]) >= abs(observed[j]) - 1e-12)) / (1 + n_shuffles))
for (j in 1:3) cat(sprintf("  %-22s t = %.2f, permutation P = %.3f (%d shuffles)\n", names(COMPARISONS)[j], observed[j], p[j], n_shuffles))
