.libPaths(c("rlib_rem", .libPaths()))
suppressMessages({library(remify); library(remstats)})
d <- read.csv("dev/rem_remstats_types.csv"); n <- 6; acts <- paste0("a", 1:n)
ev <- data.frame(time = d$time, actor1 = paste0("a", d$sender), actor2 = paste0("a", d$receiver), type = c("x","y","z")[d$type])
# the statistics come from remstats on the full risk set; the candidates of the likelihood are restricted to the risk set at each event
mlex <- function(ef, tag, keep) {
  reh <- remify(ev, model = "tie", directed = TRUE, ordinal = TRUE, actors = acts, extend_riskset_by_type = TRUE)
  st <- remstats(reh = reh, tie_effects = ef); rsk <- attr(st, "riskset")
  nm <- dimnames(st)[[3]]; X <- st; me <- dim(st)[1]; off <- nrow(ev) - me
  ob <- match(paste(ev$actor1, ev$actor2, ev$type)[(off + 1):nrow(ev)], paste(rsk$sender, rsk$receiver, rsk$type))
  nll <- function(th) {
    ll <- 0
    for (e in 1:me) {
      lp <- as.vector(X[e, , , drop = TRUE] %*% th)
      k <- keep(off + e, rsk)
      ll <- ll + lp[ob[e]] - log(sum(exp(lp[k])))
    }
    -ll
  }
  o <- optim(rep(0, length(nm)), nll, method = "BFGS", control = list(reltol = 1e-15, maxit = 1000))
  o2 <- optim(o$par, nll, method = "BFGS", control = list(reltol = 1e-15, maxit = 1000))
  cat(sprintf("%s ll=%.10f\n", tag, -o2$value)); cat(nm, "\n"); cat(paste(sprintf("%.10f", o2$par), collapse = " "), "\n")
}
ef <- ~ FEtype() + inertia(consider_type = "separate")
entry <- c(a2 = 11.67); exit <- c(a3 = 188.96)
active <- function(e, rsk) {
  t <- ev$time[e]; ok <- rep(TRUE, nrow(rsk))
  for (a in names(entry)) ok <- ok & !((rsk$sender == a | rsk$receiver == a) & t < entry[[a]])
  for (a in names(exit)) ok <- ok & !((rsk$sender == a | rsk$receiver == a) & t > exit[[a]])
  ok
}
mlex(ef, "entryexit", active)
mlex(ef, "mask", function(e, rsk) !(rsk$sender == "a5" & rsk$receiver == "a1"))
