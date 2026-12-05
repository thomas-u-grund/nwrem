.libPaths(c("rlib_rem", .libPaths()))
suppressMessages({library(remify); library(remstats)})
d <- read.csv("remref/ev7.csv"); n <- 6; acts <- paste0("a", 1:n)
ev <- data.frame(time = d$time, actor1 = paste0("a", d$sender), actor2 = paste0("a", d$receiver))
obsdyad <- NULL
mle <- function(ef, tag, interval = FALSE, ...) {
  reh <- remify(ev, model = "tie", directed = TRUE, ordinal = !interval, actors = acts)
  st <- remstats(reh = reh, tie_effects = ef, ...)
  rsk <- attr(st, "riskset")
  nm <- if (interval) dimnames(st)[[3]] else setdiff(dimnames(st)[[3]], "baseline"); X <- st[, , nm, drop = FALSE]
  me <- dim(st)[1]; off <- nrow(ev) - me
  ob <- match(paste(ev$actor1, ev$actor2)[(off + 1):nrow(ev)], paste(rsk$sender, rsk$receiver))
  dt <- diff(c(0, ev$time))[(off + 1):nrow(ev)]
  nll <- function(th) {
    ll <- 0
    for (e in 1:me) {
      lp <- as.vector(X[e, , , drop = TRUE] %*% th); if (length(nm) == 1) lp <- as.vector(X[e, , ] * th)
      if (!interval) ll <- ll + lp[ob[e]] - log(sum(exp(lp)))
      else ll <- ll + lp[ob[e]] - dt[e] * sum(exp(lp))
    }
    -ll
  }
  o <- optim(rep(0, length(nm)), nll, method = "BFGS", control = list(reltol = 1e-15, maxit = 500))
  o2 <- optim(o$par, nll, method = "BFGS", control = list(reltol = 1e-15, maxit = 500))
  cat(sprintf("%s ll=%.10f\n", tag, -o2$value)); cat(paste(sprintf("%.10f", o2$par), collapse = " "), "\n")
}
mle(~ inertia() + reciprocity() + outdegreeSender() + indegreeReceiver(), "base")
mle(~ recencyContinue() + recencySendSender() + recencyReceiveReceiver() + otp() + isp(), "rec")
mle(~ inertia() + reciprocity() + totaldegreeSender(), "decay", memory = "decay", memory_value = 15)
mle(~ inertia() + otp(), "window", memory = "window", memory_value = 12)
mle(~ inertia(scaling = "prop") + outdegreeSender(scaling = "std") + reciprocity(scaling = "std"), "scal")
mle(~ inertia() + reciprocity() + outdegreeSender(), "interval", interval = TRUE)
mle(~ recencyContinue() + recencySendSender() + inertia(), "interval_rec", interval = TRUE)
mle(~ inertia() + reciprocity() + otp(), "interval_decay", interval = TRUE, memory = "decay", memory_value = 4)
mle(~ inertia() + indegreeReceiver(), "interval_int", interval = TRUE, memory = "interval", memory_value = c(1, 6))
