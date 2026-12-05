.libPaths(c("rlib_rem", .libPaths()))
suppressMessages({library(remify); library(remstats)})
d <- read.csv("remref/ev7.csv"); n <- 6; acts <- paste0("a", 1:n)
ev <- data.frame(time = d$time, actor1 = paste0("a", d$sender), actor2 = paste0("a", d$receiver))
set.seed(5); ev$weight <- sample(1:3, nrow(ev), replace = TRUE)
write.csv(data.frame(w = ev$weight), "remref/evw.csv", row.names = FALSE)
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


mle(~ inertia() + otp() + outdegreeSender(), "weights")
ev$weight <- NULL
set.seed(11)
m <- nrow(ev)
# dyad attribute with two time points per dyad (time 0 and a random time)
rs <- expand.grid(r = acts, s = acts, stringsAsFactors = FALSE); rs <- rs[rs$s != rs$r, ]
tmax <- max(ev$time)
ad <- rbind(data.frame(actor1 = rs$s, actor2 = rs$r, time = 0, w = round(rnorm(nrow(rs)), 3)),
            data.frame(actor1 = rs$s, actor2 = rs$r, time = round(runif(nrow(rs), 0, m), 2), w = round(rnorm(nrow(rs)), 3)))
write.csv(data.frame(s = as.integer(sub("a", "", ad$actor1)), r = as.integer(sub("a", "", ad$actor2)), time = ad$time, w = ad$w), "remref/tiedat.csv", row.names = FALSE)
U <- matrix(round(rnorm(m * nrow(rs)), 3), m, nrow(rs))
write.csv(U, "remref/usermat.csv", row.names = FALSE)
mle(~ tie("w", attr_dyads = ad) + inertia(), "tie"); cat("names:", "\n")
mle(~ userStat(x = U, variableName = "u") + reciprocity(), "user")
mle(~ inertia() + userStat(x = U, variableName = "u") + inertia():userStat(x = U, variableName = "u"), "interaction")
mle(~ inertia() + reciprocity() + inertia():reciprocity(), "interaction2")
