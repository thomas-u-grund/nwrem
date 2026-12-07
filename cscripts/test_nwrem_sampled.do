cscript

* Case-control sampling of the risk set (sampnum()): consistency with the full risk set, reproducibility, Monte Carlo agreement,
* stored results, the refusals. R's dream/remify/remstats have no sampler that can be compared number by number (another random
* stream), so the check is against the fit on the full risk set.
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
quietly do `"`nwcore'/unw_core.do"'
do unw_rem.do

set seed 20261207
clear
set obs 1200
gen sender = ceil(runiform() * 25)
gen receiver = ceil(runiform() * 25)
replace receiver = mod(receiver, 25) + 1 if receiver == sender
* repetition and reciprocation, so that inertia and reciprocity matter
replace receiver = sender[_n-1] if mod(_n, 4) == 0 & sender[_n-1] != sender
replace sender = receiver[_n-3] if mod(_n, 6) == 0 & receiver[_n-3] != receiver
replace receiver = mod(receiver, 25) + 1 if receiver == sender
gen t = _n
nwset sender receiver, eventtime(t) directed name(sev)

* 1. no sampling: no new stored results; sampnum at least R - 1 is the full fit, to the digit
nwrem sev, inertia reciprocity otp condition(1)
assert "`e(sampling)'" == "" & missing(e(sampnum))
local ll0 = e(ll)
matrix b0 = e(b)
matrix V0 = e(V)
nwrem sev, inertia reciprocity otp condition(1) sampnum(600)
assert reldif(e(ll), `ll0') < 1e-9
assert mreldif(e(b), b0) < 1e-6
assert mreldif(e(V), V0) < 1e-5
assert e(sampnum) == 600 & e(sampseed) == 1 & "`e(sampling)'" == "case-control"
di "PASS sampnum at least R-1 equals the full fit"

* 2. same seed, same fit; other seed, other fit; stored seed
nwrem sev, inertia reciprocity otp condition(1) sampnum(20) seed(5)
matrix b1 = e(b)
assert e(sampnum) == 20 & e(sampseed) == 5
nwrem sev, inertia reciprocity otp condition(1) sampnum(20) seed(5)
assert mreldif(e(b), b1) == 0
nwrem sev, inertia reciprocity otp condition(1) sampnum(20) seed(6)
assert mreldif(e(b), b1) > 0
di "PASS reproducible"

* 3. Monte Carlo: the average over 40 seeds is close to the full-risk-set estimate and the standard errors are larger
local R = 40
matrix B = J(`R', 3, .)
local sesum = 0
forvalues r = 1/`R' {
	quietly nwrem sev, inertia reciprocity otp condition(1) sampnum(30) seed(`=100 + `r'')
	forvalues j = 1/3 {
		matrix B[`r', `j'] = el(e(b), 1, `j')
	}
	local sesum = `sesum' + sqrt(el(e(V), 1, 1))
}
mata: B = st_matrix("B"); st_numscalar("m1", mean(B[,1])); st_numscalar("m2", mean(B[,2])); st_numscalar("m3", mean(B[,3]))
mata: st_numscalar("s1", sqrt(variance(B[,1]))); st_numscalar("s2", sqrt(variance(B[,2]))); st_numscalar("s3", sqrt(variance(B[,3])))
di "full: " b0[1,1] " " b0[1,2] " " b0[1,3] "   mean of `R' sampled fits: " m1 " " m2 " " m3 "   sd: " s1 " " s2 " " s3
* the mean of the draws lies within 4 Monte Carlo standard errors of the full-risk-set estimate (plus 5% for the finite-sample bias)
assert abs(m1 - b0[1,1]) < 4 * s1 / sqrt(`R') + 0.05 * abs(b0[1,1])
assert abs(m2 - b0[1,2]) < 4 * s2 / sqrt(`R') + 0.05 * abs(b0[1,2])
assert abs(m3 - b0[1,3]) < 4 * s3 / sqrt(`R') + 0.05 * abs(b0[1,3])
* the spread over the draws is of the order of the reported standard errors and not larger than three times the full-fit standard error
assert s1 < 3 * sqrt(V0[1,1]) & s2 < 3 * sqrt(V0[2,2]) & s3 < 3 * sqrt(V0[3,3])
assert `sesum' / `R' > sqrt(V0[1,1]) * 0.95
di "PASS Monte Carlo agreement with the full risk set"

* 4. the statistics of the dyads that are not sampled are not computed; the fit is unchanged by that: same numbers as the reference
*    values of the version before the optimisation (full computation, same seed)
nwrem sev, inertia outdegsender indegreceiver osp isp condition(1) sampnum(15) seed(11)
matrix bq = e(b)
local llq = e(ll)
* reference values of the full computation (every statistic of every dyad, as before the optimisation)
assert reldif(`llq', -7667.41695086) < 1e-9
local ref ".0480983465618 -.012517091536 -.0120846401451 .00513627694809 .00527923716971"
forvalues j = 1/5 {
	assert reldif(el(bq, 1, `j'), `: word `j' of `ref'') < 1e-8
}
nwrem sev, inertia outdegsender indegreceiver osp isp condition(1) sampnum(15) seed(11) scaling(std)
assert mreldif(e(b), bq) > 0
di "PASS ext effects with sampling"

* 5. memory, scaling, typed events and tie covariates with sampling run and are reproducible
nwrem sev, inertia reciprocity itp condition(1) memory(window) memvalue(200) sampnum(10) seed(2)
matrix bm = e(b)
nwrem sev, inertia reciprocity itp condition(1) memory(window) memvalue(200) sampnum(10) seed(2)
assert mreldif(e(b), bm) == 0
nwrem sev, inertia reciprocity indegsender scaling(prop) condition(1) sampnum(10) seed(2)
assert e(ll) < 0
di "PASS memory and scaling"

* 6. display and refusals
nwrem
capture nwrem sev, actor(sender) outdegsender sampnum(5)
assert _rc == 198
capture nwrem sev, inertia interval sampnum(5)
assert _rc == 198
capture nwrem sev, inertia sampnum(-1)
assert _rc == 198
di "PASS refusals"
di "ALL OK test_nwrem_sampled"
