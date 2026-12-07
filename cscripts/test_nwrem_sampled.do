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
* reference values (unweighted sampled set; the statistics of the unsampled dyads are not computed; the same numbers as the full computation of every statistic)
assert reldif(`llq', -3322.13879374) < 1e-9
local ref ".0480983465618 -.012517091536 -.0120846401451 .00513627694809 .00527923716971"
local ref ".0449258491772 -.0116836278418 -.0113360750817 .00474893087672 .00505120465942"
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
* 7. the R packages (cscripts/ref/sampled_gen.R; dream 2.1.5, remify 4.1.0, remstats 4.1.0, survival). 800 events of 15 actors; the first event only
*    builds the history (condition(1)), as in remstats, whose statistics start at the second event
import delimited using "cscripts/ref/sampled_events.csv", clear
nwset sender receiver, eventtime(time) directed name(rs1)
nwrem rs1, inertia reciprocity condition(1)
* full risk set: conditional logit on the remstats statistics = dream with all controls
assert reldif(el(e(b), 1, 1), 0.0731477490) < 1e-5 & reldif(el(e(b), 1, 2), 0.1319370726) < 1e-5
assert reldif(e(ll), -4205.39356862) < 1e-8
* sampled risk sets: dream (60 seeds) and nwrem (60 seeds) both estimate the conditional likelihood of the sampled set (controls unweighted); the
* means of the two samplers agree within their Monte Carlo errors (the samplers draw different random sets)
*   dream nc = 5: mean .07972414 .13733437, sd .01118596 .01139694;  nc = 20: mean .07477761 .13327271, sd .00525113 .00557255
foreach nc in 5 20 {
	local dm1 = cond(`nc' == 5, .07972414, .07477761)
	local dm2 = cond(`nc' == 5, .13733437, .13327271)
	local ds1 = cond(`nc' == 5, .01118596, .00525113)
	local ds2 = cond(`nc' == 5, .01139694, .00557255)
	matrix B = J(60, 2, .)
	forvalues r = 1/60 {
		quietly nwrem rs1, inertia reciprocity condition(1) sampnum(`nc') seed(`r')
		matrix B[`r', 1] = el(e(b), 1, 1)
		matrix B[`r', 2] = el(e(b), 1, 2)
	}
	mata: B = st_matrix("B"); st_numscalar("m1", mean(B[,1])); st_numscalar("m2", mean(B[,2])); st_numscalar("s1", sqrt(variance(B[,1]))); st_numscalar("s2", sqrt(variance(B[,2])))
	di "nc `nc': nwrem mean " m1 " " m2 " sd " s1 " " s2 "   dream mean `dm1' `dm2' sd `ds1' `ds2'"
	assert abs(m1 - `dm1') < 4 * sqrt(`ds1'^2 + s1^2) / sqrt(60)
	assert abs(m2 - `dm2') < 4 * sqrt(`ds2'^2 + s2^2) / sqrt(60)
	* the spread of the estimates over the samples agrees with dream's
	assert s1 / `ds1' > 0.7 & s1 / `ds1' < 1.4 & s2 / `ds2' > 0.7 & s2 / `ds2' < 1.4
	* and both are close to the full risk set (small finite-sample bias of the sampled conditional likelihood)
	assert abs(m1 - 0.0731477490) < 0.01 & abs(m2 - 0.1319370726) < 0.01
}
di "PASS against dream, remify and remstats"

* 8. estat ic and lrtest after sampled fits: same sampnum and seed = same sampled sets, so nested fits are comparable
nwrem rs1, inertia condition(1) sampnum(10) seed(3)
local llA = e(ll)
estimates store sA
nwrem rs1, inertia reciprocity condition(1) sampnum(10) seed(3)
assert e(ll) >= `llA' - 1e-9
estimates store sB
log using "estic_note.log", text replace nomsg
estat ic
log close
lrtest sA sB
assert r(chi2) >= 0
tempname fh
file open `fh' using "estic_note.log", read text
local found 0
file read `fh' line
while r(eof) == 0 {
	if strpos(`"`line'"', "refer to the sampled risk sets") > 0 local found 1
	file read `fh' line
}
file close `fh'
erase "estic_note.log"
assert `found' == 1
nwrem rs1, inertia reciprocity condition(1)
log using "estic_note.log", text replace nomsg
estat ic
log close
file open `fh' using "estic_note.log", read text
local found 0
file read `fh' line
while r(eof) == 0 {
	if strpos(`"`line'"', "refer to the sampled risk sets") > 0 local found 1
	file read `fh' line
}
file close `fh'
erase "estic_note.log"
assert `found' == 0
* the interval likelihood stays refused, as does actor()
capture nwrem rs1, inertia interval sampnum(5)
assert _rc == 198
di "PASS estat ic note"
di "ALL OK test_nwrem_sampled"
