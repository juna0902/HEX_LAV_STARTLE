# mood

source("code/setup.R")
CATEGORIES <- list(positive = c("Calm", "Safe", "Amused", "Pleased", "Happy", "Interested"),
                   high_arousal_negative = c("Fear", "Anxious", "Stressed", "Worried", "Angry", "Disgust", "Embarrassed", "Contempt"),
                   low_arousal_negative = c("Sad", "Bored"))

mood <- read.csv("data_processed/mood_ratings.csv", stringsAsFactors = FALSE)

long <- rbind(data.frame(mood[, 1:5], time = "pre", v = mood$pre), data.frame(mood[, 1:5], time = "post", v = mood$post))
long <- long[!is.na(long$v), ]
long$z <- ave(long$v, long$participant, FUN = function(x) (x - mean(x)) / sd(x))
pre  <- long[long$time == "pre", ];  post <- long[long$time == "post", ]
items <- merge(pre[, c("participant", "sex", "odor", "session", "emotion", "z")], post[, c("participant", "session", "emotion", "z")],
               by = c("participant", "session", "emotion"), suffixes = c("_pre", "_post"))

d <- do.call(rbind, lapply(names(CATEGORIES), function(cat) {
  x <- items[items$emotion %in% CATEGORIES[[cat]], ]
  y <- aggregate(cbind(z_post, z_pre) ~ participant + sex + odor + session, x, mean)
  y$y <- y$z_post - y$z_pre; y$category <- cat
  y[ave(as.integer(factor(y$odor)), y$participant, FUN = function(v) length(unique(v))) == 3, ]
}))
d$odor <- factor(d$odor, ODORS); d$sex <- factor(d$sex, c("female", "male")); d$session <- factor(d$session)
d$participant <- factor(d$participant); d$category <- factor(d$category, names(CATEGORIES))

for (cat in names(CATEGORIES)) { x <- droplevels(d[d$category == cat, ]); m <- tapply(x$y, x$participant, mean)
  out <- names(m)[abs(m - mean(m)) > 3 * sd(m)]; if (length(out)) { cat("excluded:", out, "\n"); d <- d[!d$participant %in% out, ] } }
cat(" ", sample_size(d), "\n")

model <- mixed(y ~ odor * sex * category + session + (1 | participant), d, method = "KR", type = 3, check_contrasts = FALSE, progress = FALSE)
print_anova(model$anova_table)
print(round(with(d, tapply(y, list(category, odor), mean)), 3))
