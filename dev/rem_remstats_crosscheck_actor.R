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


reh <- remify(ev, model = "actor", directed = TRUE, ordinal = TRUE, actors = acts)
st <- remstats(reh = reh, sender_effects = ~ outdegreeSender() + indegreeSender() + recencySendSender(), receiver_effects = ~ inertia() + reciprocity() + indegreeReceiver() + otp())
cat(names(st), "\n"); cat(dim(st$sender_stats), "|", dim(st$receiver_stats), "\n"); print(dimnames(st$sender_stats)[[3]]); print(dimnames(st$receiver_stats)[[3]])
me <- dim(st$sender_stats)[1]; off <- nrow(ev) - me
sidx <- match(ev$actor1[(off+1):nrow(ev)], acts); ridx <- match(ev$actor2[(off+1):nrow(ev)], acts)
fit1 <- function(X, ob, valid) {
  nll <- function(th) { ll <- 0; for (e in 1:dim(X)[1]) { lp <- as.vector(X[e,,,drop=TRUE] %*% th); if (is.null(dim(X[e,,,drop=TRUE]))) lp <- as.vector(X[e,,] * th); v <- valid[[e]]; ll <- ll + lp[ob[e]] - log(sum(exp(lp[v]))) }; -ll }
  o <- optim(rep(0, dim(X)[3]), nll, method = "BFGS", control = list(reltol = 1e-15, maxit = 500)); o <- optim(o$par, nll, method="BFGS", control=list(reltol=1e-15,maxit=500)); list(ll = -o$value, par = o$par)
}
vs <- lapply(1:me, function(e) 1:6)
f1 <- fit1(st$sender_stats, sidx, vs); cat(sprintf("sender ll=%.10f\n", f1$ll)); cat(paste(sprintf("%.10f", f1$par), collapse=" "), "\n")
vr <- lapply(1:me, function(e) setdiff(1:6, sidx[e]))
f2 <- fit1(st$receiver_stats, ridx, vr); cat(sprintf("receiver ll=%.10f\n", f2$ll)); cat(paste(sprintf("%.10f", f2$par), collapse=" "), "\n")

# waiting-time (interval) sender model: lambda_i = exp(x_i' theta); ll = sum_e [ lp_s - dt_e * sum_i exp(lp_i) ]
reh2 <- remify(ev, model = "actor", directed = TRUE, ordinal = FALSE, actors = acts)
st2 <- remstats(reh = reh2, sender_effects = ~ outdegreeSender() + indegreeSender())
print(dimnames(st2$sender_stats)[[3]])
X <- st2$sender_stats; me2 <- dim(X)[1]; off2 <- nrow(ev) - me2
sidx2 <- match(ev$actor1[(off2+1):nrow(ev)], acts); dt <- diff(c(0, ev$time))[(off2+1):nrow(ev)]
nll <- function(th) { ll <- 0; for (e in 1:me2) { lp <- as.vector(X[e,,] %*% th); ll <- ll + lp[sidx2[e]] - dt[e] * sum(exp(lp)) }; -ll }
o <- optim(rep(0, dim(X)[3]), nll, method = "BFGS", control = list(reltol = 1e-15, maxit = 500)); o <- optim(o$par, nll, method="BFGS", control=list(reltol=1e-15,maxit=500))
cat(sprintf("sender interval ll=%.10f\n", -o$value)); cat(paste(sprintf("%.10f", o$par), collapse=" "), "\n")
