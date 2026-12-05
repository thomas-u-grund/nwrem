# Typed events: remstats 4.1.0 (consider_type, FEtype) maximum likelihood on the extended risk set; run from the repository root.
# The types of dev/rem_remstats_types.csv are the codes of the factor levels x, y, z (set.seed(9)).
.libPaths(c("rlib_rem", .libPaths()))
suppressMessages({library(remify); library(remstats)})
d <- read.csv("dev/rem_remstats_events.csv"); n <- 6; acts <- paste0("a", 1:n)
ev <- data.frame(time = d$time, actor1 = paste0("a", d$sender), actor2 = paste0("a", d$receiver))
set.seed(9); ev$type <- sample(c("x","y","z"), nrow(ev), replace = TRUE)
mle <- function(ef, tag, interval = FALSE) {
  reh <- remify(ev, model = "tie", directed = TRUE, ordinal = !interval, actors = acts, extend_riskset_by_type = TRUE)
  st <- remstats(reh = reh, tie_effects = ef)
  rsk <- attr(st, "riskset")
  nm <- dimnames(st)[[3]]; nm <- setdiff(nm, "baseline"); X <- st[, , nm, drop = FALSE]
  me <- dim(st)[1]; off <- nrow(ev) - me
  ob <- match(paste(ev$actor1, ev$actor2, ev$type)[(off + 1):nrow(ev)], paste(rsk$sender, rsk$receiver, rsk$type))
  dt <- diff(c(0, ev$time))[(off + 1):nrow(ev)]
  nll <- function(th) {
    ll <- 0
    for (e in 1:me) {
      lp <- as.vector(X[e, , , drop = TRUE] %*% th); if (length(nm) == 1) lp <- as.vector(X[e, , ] * th)
      if (!interval) ll <- ll + lp[ob[e]] - log(sum(exp(lp))) else ll <- ll + lp[ob[e]] - dt[e] * sum(exp(lp))
    }
    -ll
  }
  o <- optim(rep(0, length(nm)), nll, method = "BFGS", control = list(reltol = 1e-15, maxit = 1000))
  o2 <- optim(o$par, nll, method = "BFGS", control = list(reltol = 1e-15, maxit = 1000))
  cat(sprintf("%s ll=%.10f\n", tag, -o2$value)); cat(nm, "\n"); cat(paste(sprintf("%.10f", o2$par), collapse = " "), "\n")
}
write.csv(data.frame(type = ev$type), "dev/rem_remstats_types_check.csv", row.names = FALSE)
mle(~ FEtype() + inertia() + reciprocity(), "ignore_fe")
mle(~ inertia(consider_type = "separate") + FEtype(), "separate_fe")
mle(~ inertia(consider_type = "interact"), "interact")
mle(~ FEtype() + inertia() + otp(), "ignore_otp")
mle(~ FEtype() + inertia(), "interval_fe", interval = TRUE)
