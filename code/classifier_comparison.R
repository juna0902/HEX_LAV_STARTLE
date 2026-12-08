# ratings vs physiology classifiers, GLMM. run classifiers.R first

source("code/setup.R")
pred <- read.csv("results/classifier_predictions.csv", stringsAsFactors = FALSE)

pairs_used <- c("HEX vs. Control", "Lavender vs. Control")
told <- do.call(rbind, lapply(split(pred[pred$pair %in% pairs_used, ], ~ classifier + pair + participant, drop = TRUE), function(x)
  data.frame(participant = x$participant[1], measure = x$classifier[1], pair = x$pair[1],
             told_apart = as.integer(x$prob[x$truth == 1] > x$prob[x$truth == 0]))))
told$measure <- factor(told$measure, c("ratings", "physiology")); told$pair <- factor(told$pair, pairs_used)
cat("participants told apart (of", length(unique(told$participant)), "):\n"); print(with(told, tapply(told_apart, list(measure, pair), sum)))

model <- glmer(told_apart ~ measure * pair + (1 | participant), told, family = binomial, control = glmerControl(optimizer = "bobyqa"))
z <- summary(model)$coefficients
labels <- c(measure1 = "measure", pair1 = "odor pair", "measure1:pair1" = "measure x odor pair")
for (term in names(labels)) cat(sprintf("  %-20s Z = %.2f, %s\n", labels[[term]], z[term, "z value"], fmt_p(z[term, "Pr(>|z|)"])))

cat(" within each measure, HEX vs. control minus lavender vs. control (log odds; Bonferroni over the 2 measures):\n")
w <- summary(pairs(emmeans(model, ~ pair | measure), type = "response"), adjust = "bonferroni", by = NULL)
for (i in seq_len(nrow(w))) cat(sprintf("  %-10s Z = %.2f, %s\n", w$measure[i], w$z.ratio[i], fmt_p(w$p.value[i])))
