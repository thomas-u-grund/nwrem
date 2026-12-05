cscript
* nwrem: Bayesian estimation, bayes(mcmc) and bayes(sir): the posterior mean is close to the posterior mode, draws are reproducible with seed()
capture program drop nwinstall
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set NWCORE"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `"`nwcore'/lib"'
adopath ++ `"`c(pwd)'"'
adopath ++ `"`c(pwd)'/lib"'
adopath ++ `"`c(pwd)'/lib/plugins/macos"'
quietly do `"`nwcore'/unw_core.do"'
do unw_rem.do
set linesize 250
clear
import delimited using "dev/rem_remstats_events.csv", clear
nwset sender receiver, eventtime(time) directed name(ev)
nwrem ev, inertia reciprocity outdegsender condition(1) postmode priorscale(10)
matrix bm = e(b)
nwrem ev, inertia reciprocity outdegsender condition(1) bayes(mcmc) draws(1500) burnin(500) seed(3) priorscale(10)
assert e(accept) > 0.05 & e(accept) < 0.8
assert rowsof(e(draws)) == 1500
assert abs(_b[inertia] - bm[1,1]) < 0.1 & abs(_b[reciprocity] - bm[1,2]) < 0.1
assert abs(e(ci_post)[1,1]) < 1 & e(ci_post)[1,1] < e(ci_post)[2,1]
matrix b1 = e(b)
nwrem ev, inertia reciprocity outdegsender condition(1) bayes(mcmc) draws(1500) burnin(500) seed(3) priorscale(10)
assert mreldif(e(b), b1) == 0
di "PASS MCMC"
nwrem ev, inertia reciprocity outdegsender condition(1) bayes(sir) draws(1000) seed(5) priorscale(10)
assert e(ess) > 20
assert abs(_b[inertia] - bm[1,1]) < 0.1 & abs(_b[reciprocity] - bm[1,2]) < 0.1
di "PASS SIR"
capture nwrem ev, inertia bayes(gibbs)
assert _rc == 198
capture nwrem ev, inertia priorscale(5)
assert _rc == 198
di "PASS nwrem bayes"
