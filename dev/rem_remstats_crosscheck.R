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

set.seed(77)
tmax <- max(ev$time)
rows <- list()
for (a in 1:6) { tms <- c(0, sort(runif(3, 0, tmax))); rows[[a]] <- data.frame(id = a, name = paste0("a", a), time = tms, x = round(rnorm(4), 3), z = round(rnorm(4), 3)) }
att <- do.call(rbind, rows)
write.csv(att[, c("id", "time", "x", "z")], "remref/att7.csv", row.names = FALSE)
mle(~ send("x", attr_actors = att) + receive("x", attr_actors = att), "tvsendreceive")
mle(~ same("z", attr_actors = att) + difference("x", attr_actors = att) + inertia(), "tvsame_diff")
mle(~ average("x", attr_actors = att) + minimum("z", attr_actors = att) + maximum("z", attr_actors = att), "tvavgminmax")
mle(~ send("x", attr_actors = att, scaling = "std") + difference("z", attr_actors = att, absolute = FALSE), "tvstd_signed")
