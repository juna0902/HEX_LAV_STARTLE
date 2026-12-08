# classifier functions (used by classifiers.R and classifier_comparison_permutation.R)

suppressMessages(library(randomForest)); library(parallel)

RATINGS <- c("pleasantness", "intensity", "familiarity")
PHYSIOLOGY <- c("RMSSD_change", "SDNN_change", "NSEDA_STD_change", "ER_EDA_sirens", "ER_EDA_probes", "pNN50_change", "startle_amplitude", "startle_probability")
PAIRS <- list(c("HEX", "Control"), c("Lavender", "Control"), c("HEX", "Lavender"))

d <- read.csv("data_processed/classifier_table.csv", stringsAsFactors = FALSE)
d <- d[complete.cases(d[, RATINGS]), ]
participants <- unique(d$participant)

session_effect <- function(rows, measure) {
  rows <- rows[!is.na(rows[[measure]]), ]
  rows$participant <- factor(rows$participant, unique(rows$participant)); rows$odor <- factor(rows$odor); rows$session <- factor(rows$session)
  X <- model.matrix(~ participant + odor + session, rows, contrasts.arg = list(participant = "contr.treatment", odor = "contr.treatment", session = "contr.treatment"))
  b <- lm.fit(X, rows[[measure]])$coefficients
  c(0, b[["session2"]], b[["session3"]])
}

classify <- function(data, features, adjust, use_sex, a, b, swapped = character(0)) {
  s <- data$participant %in% swapped & data$odor %in% c(a, b)
  data$odor[s] <- ifelse(data$odor[s] == a, b, a)
  out <- list()
  for (p in participants) {
    v <- data
    for (m in adjust) { e <- session_effect(v[v$participant != p, ], m); v[[m]] <- v[[m]] - e[v$session] }
    v <- v[v$odor %in% c(a, b), ]
    for (f in features) v[[f]] <- v[[f]] - ave(v[[f]], v$participant)
    test <- v[v$participant == p, ]
    have <- features[colSums(is.na(test[, features, drop = FALSE])) == 0]
    train <- v[v$participant != p, ]; train <- train[complete.cases(train[, have, drop = FALSE]), ]
    X <- function(w) { x <- as.matrix(w[, have, drop = FALSE]); if (use_sex) cbind(x, sex_female = as.numeric(w$sex == "female")) else x }
    forest <- randomForest(X(train), factor(as.integer(train$odor == a), levels = 0:1), ntree = 500)
    prob <- predict(forest, X(test), type = "prob")[, "1"]
    out[[p]] <- data.frame(participant = p, odor = test$odor, truth = as.integer(test$odor == a), prob = prob, pred = as.integer(prob > .5))
  }
  do.call(rbind, out)
}
accuracy <- function(r) mean(r$truth == r$pred)
auc <- function(r) { k <- rank(r$prob); n1 <- sum(r$truth == 1); n0 <- sum(r$truth == 0); (sum(k[r$truth == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }

CLASSIFIERS <- list(
  ratings    = function(a, b, swapped = character(0), data = d) classify(data, RATINGS, adjust = c("intensity", "familiarity", "pleasantness"), use_sex = FALSE, a, b, swapped),
  physiology = function(a, b, swapped = character(0), data = d) classify(data, PHYSIOLOGY, adjust = c("ER_EDA_sirens", "ER_EDA_probes"), use_sex = TRUE, a, b, swapped))
