.libPaths(c("rlib_rem", .libPaths()))
suppressMessages({library(remify); library(remstats)})
d <- read.csv("dev/rem_remstats_types.csv"); n <- 6; acts <- paste0("a", 1:n)
ev <- data.frame(time = d$time, actor1 = paste0("a", d$sender), actor2 = paste0("a", d$receiver), type = c("x","y","z")[d$type])
att <- read.csv("dev/rem_remstats_attributes.csv"); att$name <- paste0("a", att$id)
att <- data.frame(name = att$name, time = att$time, x = att$x, z = att$z)
mle <- function(ef, tag, interval = FALSE, directed = TRUE, evd = ev, ...) {
  reh <- remify(evd, model = "tie", directed = directed, ordinal = !interval, actors = acts, extend_riskset_by_type = TRUE)
  st <- remstats(reh = reh, tie_effects = ef, ...)
  rsk <- attr(st, "riskset")
  nm <- if (interval) dimnames(st)[[3]] else setdiff(dimnames(st)[[3]], "baseline"); X <- st[, , nm, drop = FALSE]
  me <- dim(st)[1]; off <- nrow(evd) - me
  if (directed) ob <- match(paste(evd$actor1, evd$actor2, evd$type)[(off + 1):nrow(evd)], paste(rsk$sender, rsk$receiver, rsk$type))
  else ob <- match(paste(pmin(evd$actor1, evd$actor2), pmax(evd$actor1, evd$actor2), evd$type)[(off + 1):nrow(evd)], paste(rsk$actor1, rsk$actor2, rsk$type))
  dt <- diff(c(0, evd$time))[(off + 1):nrow(evd)]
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
tr <- function(tag, expr) { r <- try(expr, silent = TRUE); if (inherits(r, "try-error")) cat(tag, "ERROR", conditionMessage(attr(r, "condition")), "\n") }
tr("per_effect", mle(~ FEtype() + inertia(consider_type = "separate") + otp(), "per_effect"))
tr("tv", mle(~ FEtype() + send("x", attr_actors = att) + same("z", attr_actors = att) + inertia(), "tv"))
tr("win_sep", mle(~ inertia(consider_type = "separate"), "win_sep", memory = "window", memory_value = 15))
tr("decay", mle(~ FEtype() + inertia() + outdegreeSender(), "decay", memory = "decay", memory_value = 20))
tr("decay_sep", mle(~ inertia(consider_type = "separate") + FEtype(), "decay_sep", memory = "decay", memory_value = 20))
tr("prop_sep", mle(~ inertia(scaling = "prop", consider_type = "separate") + FEtype(), "prop_sep"))
tr("prop_ign", mle(~ inertia(scaling = "prop") + outdegreeSender(scaling = "prop") + FEtype(), "prop_ign"))
tr("std", mle(~ inertia(scaling = "std") + FEtype(), "std"))
tr("std_sep", mle(~ inertia(scaling = "std", consider_type = "separate") + FEtype(), "std_sep"))
evw <- ev; set.seed(5); evw$weight <- sample(1:3, nrow(ev), replace = TRUE)
tr("weights", mle(~ FEtype() + inertia() + otp(), "weights", evd = evw))
set.seed(11); rs <- expand.grid(r = acts, s = acts, stringsAsFactors = FALSE); rs <- rs[rs$s != rs$r, ]
m <- nrow(ev)
ad <- read.csv("dev/tiedat.csv"); ad <- data.frame(actor1 = paste0("a", ad$s), actor2 = paste0("a", ad$r), time = ad$time, w = ad$w)
tr("tie", mle(~ FEtype() + tie("w", attr_dyads = ad) + inertia(), "tie"))
U <- as.matrix(read.csv("dev/usermat.csv"))
U90 <- cbind(U, U, U)
tr("user", mle(~ FEtype() + userStat(x = U90, variableName = "u") + reciprocity(), "user"))
tr("inter", mle(~ FEtype() + inertia() + reciprocity() + inertia():reciprocity(), "inter"))
tr("interval_tv_win", mle(~ FEtype() + send("x", attr_actors = att) + inertia(consider_type = "separate"), "interval_tv_win", interval = TRUE, memory = "window", memory_value = 15))
tr("undir", mle(~ FEtype() + inertia(consider_type = "separate"), "undir", directed = FALSE))
tr("undir_deg", mle(~ FEtype() + inertia() + degreeMin() + degreeMax(), "undir_deg", directed = FALSE))
