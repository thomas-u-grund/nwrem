# Generator of the reference values of cscripts/test_nwrem_sampled.do. R 4.x with dream 2.1.5, remify 4.1.0, remstats 4.1.0, survival.
# Run from the repository root:  Rscript cscripts/ref/sampled_gen.R
# It writes cscripts/ref/sampled_events.csv (800 events, 15 actors) and prints the reference numbers that the test contains.
# The tests do not need R. Statistics: inertia and reciprocity as counts of past events (nwrem: inertia, reciprocity; dream: repetition and
# reciprocity with counts = TRUE; remstats: inertia(), reciprocity() with the default full memory and no scaling).
suppressWarnings({library(dream); library(survival); library(remify); library(remstats)})
set.seed(42)
n <- 15; m <- 800
ev <- data.frame(time = 1:m, sender = NA_integer_, receiver = NA_integer_)
H <- matrix(0, n, n)
for (i in 1:m) {
  eta <- 0.35 * log1p(H) + 0.5 * log1p(t(H)); diag(eta) <- -Inf
  p <- exp(eta); p <- p / sum(p)
  k <- sample(length(p), 1, prob = as.vector(p)); s <- (k - 1) %% n + 1; r <- (k - 1) %/% n + 1
  ev$sender[i] <- s; ev$receiver[i] <- r; H[s, r] <- H[s, r] + 1
}
write.csv(ev, "cscripts/ref/sampled_events.csv", row.names = FALSE)
cat("events written\n")

# 1. the full risk set: remify + remstats statistics, conditional logit (ordinal likelihood)
evc <- data.frame(time = ev$time, actor1 = as.character(ev$sender), actor2 = as.character(ev$receiver))
reh <- remify(evc, model = "tie", directed = TRUE, ordinal = TRUE, actors = as.character(1:n))
st <- remstats(reh, tie_effects = ~ inertia() + reciprocity())
rs <- attr(st, "riskset"); sub <- attr(st, "subset")
cat("subset", unlist(sub), " riskset columns", names(rs), "\n")
rows <- list()
for (i in sub$start:sub$stop) {
  X <- st[i - sub$start + 1, , ]
  y <- as.numeric(rs[[1]] == as.character(ev$sender[i]) & rs[[2]] == as.character(ev$receiver[i]))
  rows[[length(rows) + 1]] <- data.frame(ev = i, X, y = y)
}
D <- do.call(rbind, rows)
f0 <- clogit(y ~ inertia + reciprocity + strata(ev), data = D)
cat(sprintf("FULL_remstats_clogit %.10f %.10f ll %.8f\n", coef(f0)[1], coef(f0)[2], f0$loglik[2]))

# 2. dream: the sample that holds every control (n_controls = R - 1) and sampled sets
fitdream <- function(nc, seed) {
  es <- create_res(type = "one-mode", ordinal = TRUE, riskset = "fixed", case_control = TRUE, time = ev$time,
                   sender = as.character(ev$sender), receiver = as.character(ev$receiver), p_samplingobserved = 1,
                   n_controls = nc, seed = seed)
  es <- dreamstats_repetition(es, counts = TRUE)
  es <- dreamstats_reciprocity(es, counts = TRUE)
  d <- as.data.frame(es)
  nm <- grep("repetition|reciprocity", names(d), value = TRUE)
  fit <- estimate_rem(as.formula(paste("~", paste(nm, collapse = "+"))), data = es)
  coef(fit)
}
fa <- fitdream(n * (n - 1) - 1, 1)
cat(sprintf("FULL_dream %.10f %.10f\n", fa[1], fa[2]))
for (nc in c(5, 20)) {
  U <- t(sapply(1:60, function(s) fitdream(nc, s)))
  cat(sprintf("DREAM_nc%d_mean %.8f %.8f sd %.8f %.8f (60 seeds)\n", nc, colMeans(U)[1], colMeans(U)[2], apply(U, 2, sd)[1], apply(U, 2, sd)[2]))
}
