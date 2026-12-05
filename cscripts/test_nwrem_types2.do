cscript
* nwrem: typed events together with per-effect considertype(), covariates, memory, scaling, event weights, tie and user statistics,
* interactions, undirected events and the waiting-time likelihood, against remstats 4.1.0 (extend_riskset_by_type = TRUE).
* Reference script: dev/rem_remstats_crosscheck_types2.R. The first event is conditioned (condition(1)). Run from the repository root with NWCORE set.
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
import delimited using "dev/rem_remstats_types.csv", clear
nwset sender receiver, eventtime(time) directed name(ev) dropvars
* the event types live in their own frame (typeframe()), so that the current dataset can hold covariates
capture frame drop tf
frame create tf
frame tf: import delimited using "dev/rem_remstats_types.csv", clear

program define chk
	gettoken tol 0 : 0
	gettoken ll 0 : 0
	assert reldif(e(ll), `ll') < `tol'
	while `"`0'"' != "" {
		gettoken nm 0 : 0
		gettoken v 0 : 0
		assert abs(_b[`nm'] - (`v')) < `tol' * max(1, abs(`v'))
	}
end

nwrem ev, type(type) typeframe(tf) fetype inertia otp considertype(inertia=separate) condition(1)
chk 1e-5 -533.3502283515 fetype_t2 -0.2795849904 fetype_t3 0.1365754448 inertia_t1 -0.0907809419 inertia_t2 0.0216362932 inertia_t3 -0.0622834081 otp -0.0141675677
di "PASS typed: considertype effect by effect"

nwrem ev, type(type) typeframe(tf) inertia considertype(separate) memory(window) memvalue(15) condition(1)
chk 1e-5 -534.9000893254 inertia_t1 -0.1123052387 inertia_t2 0.2337317960 inertia_t3 -0.0404512672
di "PASS typed: window memory"
nwrem ev, type(type) typeframe(tf) fetype inertia outdegsender memory(decay) memvalue(20) condition(1)
chk 1e-5 -533.6154714195 fetype_t2 -0.2795849689 fetype_t3 0.1365754315 inertia -0.0745350021 outdegsender 0.0367890363
nwrem ev, type(type) typeframe(tf) fetype inertia considertype(separate) memory(decay) memvalue(20) condition(1)
chk 1e-5 -533.3246106184 inertia_t1 -0.1546167557 inertia_t2 0.1728138828 inertia_t3 -0.0849285673 fetype_t2 -0.2795849821 fetype_t3 0.1365754473
di "PASS typed: decay memory"

nwrem ev, type(type) typeframe(tf) fetype inertia considertype(separate) scaling(prop) condition(1)
chk 1e-5 -531.9599373348 inertia_t1 -0.7618781150 inertia_t2 0.0186699974 inertia_t3 -0.4969041010 fetype_t2 -0.2795850055 fetype_t3 0.1365753939
nwrem ev, type(type) typeframe(tf) fetype inertia outdegsender scaling(prop) condition(1)
chk 1e-5 -533.6670304588 inertia -0.1167660279 outdegsender 0.4813814242 fetype_t2 -0.2795850730 fetype_t3 0.1365755085
di "PASS typed: scaling(prop)"
nwrem ev, type(type) typeframe(tf) fetype inertia scaling(std) condition(1)
chk 1e-5 -533.7761077789 inertia -0.0160520675 fetype_t2 -0.2795848676 fetype_t3 0.1365756018
nwrem ev, type(type) typeframe(tf) fetype inertia considertype(separate) scaling(std) condition(1)
chk 1e-5 -532.9379361118 inertia_t1 -0.0736597688 inertia_t2 0.0629293188 inertia_t3 -0.0873647092 fetype_t2 -0.2795850039 fetype_t3 0.1365754499
di "PASS typed: scaling(std)"

* time-varying actor covariates (current dataset), types from the frame
import delimited using "dev/rem_remstats_attributes.csv", clear
gen str3 actor = "n" + string(id)
nwrem ev, type(type) typeframe(tf) fetype tvsend(x) tvdifference(z) inertia tvid(actor) tvtime(time) condition(1)
chk 1e-4 -532.4499373775 fetype_t2 -0.2795849898 fetype_t3 0.1365754455 tvsend_x -0.1016207562 tvdifference_z -0.0728584850 inertia -0.0625817571
di "PASS typed: time-varying covariates"
nwrem ev, type(type) typeframe(tf) fetype baseline tvsend(x) inertia considertype(separate) memory(window) memvalue(15) interval tvid(actor) tvtime(time) condition(1)
chk 1e-4 -723.5929130416 baseline -5.1488027598 fetype_t2 -0.2795848434 fetype_t3 0.1365755783 tvsend_x -0.1399060980 inertia_t1 0.2018343099 inertia_t2 0.4749520122 inertia_t3 0.0674889773
di "PASS typed: waiting-time likelihood with covariate and window memory"

* tie covariates, user statistics, interactions
import delimited using "dev/tiedat.csv", clear
gen str3 s1 = "n" + string(s)
gen str3 r1 = "n" + string(r)
nwrem ev, type(type) typeframe(tf) fetype tieid1(s1) tieid2(r1) tietime(time) tiecov(w) inertia condition(1)
chk 1e-4 -529.8083556758 fetype_t2 -0.2795849663 fetype_t3 0.1365754219 tie_w 0.2820690956 inertia -0.0811153846
di "PASS typed: tie covariates"
import delimited using "dev/usermat.csv", clear
mata:
X = st_data(., .)
UM = J(rows(X), 36, 0)
c = 0
for (j = 1; j <= 6; j++) {
	for (k = 1; k <= 6; k++) {
		if (j != k) {
			c = c + 1
			UM[., (j - 1) * 6 + k] = X[., c]
		}
	}
}
end
nwrem ev, type(type) typeframe(tf) fetype userstat(UM) reciprocity condition(1)
chk 1e-4 -533.1060729210 fetype_t2 -0.2795850083 fetype_t3 0.1365755478 user_UM -0.0065009970 reciprocity -0.0807105193
di "PASS typed: user statistics"
nwrem ev, type(type) typeframe(tf) fetype inertia reciprocity interactions(inertia*reciprocity) condition(1)
chk 1e-5 -532.0810108768 fetype_t2 -0.2795849903 fetype_t3 0.1365754452 inertia 0.0180620220 reciprocity -0.0088601022 inertia#reciprocity -0.0444422896
di "PASS typed: interactions"

* event weights
import delimited using "dev/rem_remstats_types.csv", clear
gen long evno = _n
preserve
import delimited using "dev/evw.csv", clear
gen long evno = _n
tempfile evw
save `evw'
restore
merge 1:1 evno using `evw', nogenerate
drop evno type
nwset sender receiver w, eventtime(time) directed name(evw) dropvars
nwrem evw, type(type) typeframe(tf) fetype inertia otp evweight condition(1)
chk 1e-5 -533.4127324352 fetype_t2 -0.2795849828 fetype_t3 0.1365754524 inertia -0.0184878768 otp -0.0147818993
di "PASS typed: event weights"

* undirected typed events
nwrem ev, type(type) typeframe(tf) undirected fetype inertia considertype(separate) condition(1)
chk 1e-5 -447.5443073377 fetype_t2 -0.2795850616 fetype_t3 0.1365755157 inertia_t1 -0.3009785582 inertia_t2 0.0042490452 inertia_t3 -0.0857355183
nwrem ev, type(type) typeframe(tf) undirected fetype inertia degreemin degreemax condition(1)
chk 1e-5 -449.6199366821 fetype_t2 -0.2795849906 fetype_t3 0.1365754481 inertia -0.0822866953 degreemin -0.0710875124 degreemax 0.0205577179
di "PASS typed: undirected events"

* risk set, entry and exit: the candidates are the (type, sender, receiver) triples of the actors that are at risk at the event
* (statistics from remstats, risk set restriction applied to the softmax; reference dev/rem_remstats_crosscheck_types3.R)
clear
set obs 6
generate double entry = .
generate double exit = .
replace entry = 11.66 in 2
replace exit = 188.97 in 3
nwrem ev, type(type) typeframe(tf) fetype inertia considertype(separate) entry(entry) exit(exit) condition(1)
chk 1e-5 -528.1439716751 fetype_t2 -0.2795849733 fetype_t3 0.1365753609 inertia_t1 -0.0775499883 inertia_t2 0.0153038288 inertia_t3 -0.0648258473
di "PASS typed: entry and exit"
mata: M = J(6, 6, 1) - I(6)
mata: M[5, 1] = 0
nwset, mat(M) directed name(allowed) labs(n1,n2,n3,n4,n5,n6)
nwrem ev, type(type) typeframe(tf) fetype inertia considertype(separate) riskset(allowed) condition(1)
chk 1e-5 -528.7789508585 fetype_t2 -0.2795850054 fetype_t3 0.1365754514 inertia_t1 -0.1394826737 inertia_t2 -0.0229092318 inertia_t3 -0.1005226244
di "PASS typed: riskset"

* case-control sampling: all other candidates = the full likelihood, fewer = a reproducible approximation
nwrem ev, type(type) typeframe(tf) fetype inertia considertype(separate) sampnum(89) condition(1)
chk 1e-5 -533.3941291023 inertia_t1 -0.0924303227 inertia_t2 0.0204488550 inertia_t3 -0.0538020793 fetype_t2 -0.2795850074 fetype_t3 0.1365754590
nwrem ev, type(type) typeframe(tf) fetype inertia sampnum(20) seed(3) condition(1)
local ll1 = e(ll)
nwrem ev, type(type) typeframe(tf) fetype inertia sampnum(20) seed(3) condition(1)
assert reldif(e(ll), `ll1') < 1e-12
di "PASS typed: sampnum"

* residuals: the Schoenfeld residuals of a fitted model sum to zero (score equations); simulation draws typed events
nwrem ev, type(type) typeframe(tf) fetype inertia reciprocity condition(1)
estat residuals, noplot frame(rs)
frame rs {
	foreach v in res_inertia res_reciprocity res_fetype_t2 res_fetype_t3 {
		quietly summarize `v'
		assert r(N) == 119
		assert abs(r(sum)) < 1e-6
	}
}
di "PASS typed: residuals"
nwrem ev, type(type) typeframe(tf) fetype condition(1)
matrix bb = e(b)
local e2 = exp(bb[1, 1])
local e3 = exp(bb[1, 2])
local p2 = `e2' / (1 + `e2' + `e3')
local p3 = `e3' / (1 + `e2' + `e3')
estat simulate, nsim(300) nstart(1) seed(5) frame(sm)
frame sm {
	count
	local N = r(N)
	assert `N' == 300 * 119
	count if type == 2
	assert abs(r(N) / `N' - `p2') < 4 * sqrt(`p2' * (1 - `p2') / `N')
	count if type == 3
	assert abs(r(N) / `N' - `p3') < 4 * sqrt(`p3' * (1 - `p3') / `N')
	assert inlist(type, 1, 2, 3)
	assert sender != receiver
}
di "PASS typed: simulate"
