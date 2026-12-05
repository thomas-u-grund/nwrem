cscript
* nwrem: the tie statistics of the R package remstats (inertia, reciprocity, degree, two-path, recency effects; memory and
* scaling) against remstats 4.1.0 / remstimate 3.1.0 (maximum likelihood, ordinal and waiting-time likelihood).
* Reference script: dev/rem_remstats_crosscheck.R. The first event is conditioned (condition(1)): remstats leaves it out.
* Run from the repository root with NWCORE set.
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

program define chk
	* chk tol ll name value name value ... : e(ll) and coefficients by name against the reference
	gettoken tol 0 : 0
	gettoken ll 0 : 0
	assert reldif(e(ll), `ll') < `tol'
	while `"`0'"' != "" {
		gettoken nm 0 : 0
		gettoken v 0 : 0
		assert abs(_b[`nm'] - (`v')) < `tol' * max(1, abs(`v'))
	}
end

* maximum of the likelihood from the remstats statistics (dev/rem_remstats_crosscheck.R, BFGS to 1e-15)
nwrem ev, inertia reciprocity outdegsender indegreceiver condition(1)
chk 1e-5 -403.3564671720 inertia -0.1006487717 reciprocity -0.0950236085 outdegsender 0.0178003872 indegreceiver 0.0128928944
di "PASS inertia, reciprocity, degrees"
nwrem ev, recencycontinue recencysendsender recencyreceivereceiver otp isp condition(1)
chk 1e-5 -403.3810429577 recencycontinue 1.0012156068 recencysendsender 0.0690805042 recencyreceivereceiver 0.0856417596 otp -0.0111118529 isp 0.0453793603
di "PASS recency, two-path"
nwrem ev, inertia reciprocity totaldegsender memory(decay) memvalue(15) condition(1)
chk 1e-5 -403.9764098700 inertia -0.0627531444 reciprocity -0.2085699055 totaldegsender 0.0081969963
di "PASS decay memory"
nwrem ev, inertia otp memory(window) memvalue(12) condition(1)
chk 1e-5 -404.4528918319 inertia -0.0092516152 otp -0.1218505062
di "PASS window memory"
nwrem ev, inertia outdegsender reciprocity scaling(inertia=prop outdegsender=std reciprocity=std) condition(1)
chk 1e-5 -403.3702939322 inertia -0.3385482069 outdegsender 0.0085160979 reciprocity -0.1596773153
di "PASS scaling"
* (the reference optimiser uses numerical derivatives: its waiting-time estimates agree to about 1e-4, its log likelihood to 1e-7)
* waiting-time likelihood (the times of the events are the time of memory and recency effects); baseline = remstats' intercept
nwrem ev, baseline inertia reciprocity outdegsender interval condition(1)
chk 3e-4 -594.6305794567 baseline -3.7476448040 inertia -0.0971187391 reciprocity -0.1076110948 outdegsender 0.0136822227
di "PASS interval likelihood"
nwrem ev, baseline recencycontinue recencysendsender inertia interval condition(1)
chk 3e-4 -575.0500857242 baseline -4.3025531443 recencycontinue 1.9494863298 recencysendsender 2.5837145066 inertia -0.1162690151
di "PASS interval likelihood, recency"
nwrem ev, baseline inertia reciprocity otp interval condition(1) memory(decay) memvalue(4)
chk 3e-4 -596.8373795470 baseline -4.0518231390 inertia 0.3148145724 reciprocity -0.1155298195 otp -0.0243775764
di "PASS interval likelihood, decay"
nwrem ev, baseline inertia indegreceiver interval condition(1) memory(interval) memvalue(1 6)
chk 3e-4 -592.4128014437 baseline -4.1941710107 inertia 0.0000002659 indegreceiver 0.4282256171
di "PASS interval likelihood, interval memory"
* the ordinal likelihood with the event times as the time of the memory (an extension of remstats): the same model as the
* waiting-time fit's statistics; the estimates differ from the order-based ones
nwrem ev, inertia reciprocity otp condition(1) memory(decay) memvalue(4) memtime(actual)
assert e(ll) < 0
di "PASS memtime(actual)"
* errors
capture nwrem ev, inertia scaling(banana)
assert _rc == 198
capture nwrem ev, inertia memory(window)
assert _rc == 198
capture nwrem ev, inertia memory(interval) memvalue(5 2)
assert _rc == 198
capture nwrem ev, otp scaling(prop)
assert _rc == 198
capture nwrem ev, nodsnd unique
assert _rc == 198
capture nwrem ev, nodsnd scaling(std)
assert _rc == 198

* time-varying actor covariates (long dataset: actor, time from which the value holds, values), as send(), receive(), same(), ...
* of remstats with attr_actors; the value at the time of the event is the last one at or before it
import delimited using "dev/rem_remstats_attributes.csv", clear
gen str3 actor = "n" + string(id)
nwrem ev, tvsend(x) tvreceive(x) tvid(actor) tvtime(time) condition(1)
chk 1e-4 -404.2345031821 tvsend_x -0.0943663084 tvreceive_x -0.0369961364
di "PASS time-varying send, receive"
nwrem ev, tvsame(z) tvdifference(x) inertia tvid(actor) tvtime(time) condition(1)
chk 1e-4 -402.7637102281 tvdifference_x 0.2067725778 inertia -0.0614967495
di "PASS time-varying difference"
nwrem ev, tvaverage(x) tvminimum(z) tvmaximum(z) tvid(actor) tvtime(time) condition(1)
chk 1e-4 -403.5818626677 tvaverage_x -0.1463948387 tvminimum_z 0.1168579088 tvmaximum_z -0.0467209954
di "PASS time-varying average, minimum, maximum"
nwrem ev, tvsend(x) tvsigneddifference(z) tvid(actor) tvtime(time) condition(1) scaling(tvsend=std)
chk 1e-4 -403.9144638213 tvsend_x -0.0525441143 tvsigneddifference_z 0.0470769777
di "PASS time-varying scaling, signed difference"
capture nwrem ev, tvsend(x) condition(1)
assert _rc == 198
capture nwrem ev, tvsend(x) tvid(actor) tvtime(time) scaling(prop)
assert _rc == 198
replace x = . in 2
capture nwrem ev, tvsend(x) tvid(actor) tvtime(time)
assert _rc == 416
di "PASS nwrem remstats effects"

* rrankSend() and rrankReceive() of remstats are the effects rsndsnd and rrecsnd (relevent's RSndSnd, RRecSnd)
import delimited using "dev/rem_remstats_events.csv", clear
nwset sender receiver, eventtime(time) directed name(ev2)
nwrem ev2, rsndsnd rrecsnd condition(1)
chk 1e-5 -404.4205988446 rsndsnd 0.1631177946 rrecsnd -0.1365124244
di "PASS rrank effects equal rsndsnd and rrecsnd"

* event weights (the value of the events weights the history, remify's weight column), tie covariates, user statistics and interactions
import delimited using "dev/rem_remstats_events.csv", clear
gen long evno = _n
preserve
import delimited using "dev/evw.csv", clear
gen long evno = _n
tempfile evw
save `evw'
restore
merge 1:1 evno using `evw', nogenerate
drop evno
nwset sender receiver w, eventtime(time) directed name(evw)
nwrem evw, inertia otp outdegsender evweight condition(1)
chk 1e-5 -403.5050543973 inertia -0.0489052195 otp -0.0371304669 outdegsender 0.0228531535
di "PASS event weights"
import delimited using "dev/tiedat.csv", clear
gen str3 s1 = "n" + string(s)
gen str3 r1 = "n" + string(r)
nwrem ev, tieid1(s1) tieid2(r1) tietime(time) tiecov(w) inertia condition(1)
chk 1e-4 -400.7596553499 tie_w 0.2820690970 inertia -0.0811154218
di "PASS tie covariates"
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
nwrem ev, userstat(UM) reciprocity condition(1)
chk 1e-4 -404.0573725951 user_UM -0.0065010047 reciprocity -0.0807105361
di "PASS user statistics"
nwrem ev, inertia userstat(UM) interactions(inertia*user_UM) condition(1)
assert reldif(e(ll), -403.9004923338) < 1e-5
matrix bb = e(b)
assert abs(bb[1,1] - (-0.0462885169)) < 1e-4 & abs(bb[1,2] - (-0.1285022431)) < 1e-4 & abs(bb[1,3] - 0.0620562518) < 1e-4
di "PASS interaction with a user statistic"
nwrem ev, inertia reciprocity interactions(inertia*reciprocity) condition(1)
assert reldif(e(ll), -403.0323105508) < 1e-5
matrix bb = e(b)
assert abs(bb[1,1] - (0.0180620081)) < 1e-4 & abs(bb[1,2] - (-0.0088601452)) < 1e-4 & abs(bb[1,3] - (-0.0444422901)) < 1e-4
di "PASS interaction"
capture nwrem ev, inertia interactions(inertia*nothing)
assert _rc == 198
capture nwrem ev, evweight inertia sampnum(3) interval
assert _rc == 198
di "PASS weights, tie, user statistics, interactions"

* case-control sampling of the risk set (sampnum()): all non-events = the full likelihood; fewer = a reproducible approximation
import delimited using "dev/rem_remstats_events.csv", clear
nwset sender receiver, eventtime(time) directed name(ev3)
nwrem ev3, inertia reciprocity outdegsender condition(1)
local ll0 = e(ll)
matrix b0 = e(b)
nwrem ev3, inertia reciprocity outdegsender condition(1) sampnum(29)
assert reldif(e(ll), `ll0') < 1e-9
nwrem ev3, inertia reciprocity outdegsender condition(1) sampnum(15) seed(7)
local ll1 = e(ll)
matrix b1 = e(b)
nwrem ev3, inertia reciprocity outdegsender condition(1) sampnum(15) seed(7)
assert e(ll) == `ll1'
assert mreldif(e(b), b1) == 0
assert abs(b1[1,1] - b0[1,1]) < 0.3 & abs(b1[1,2] - b0[1,2]) < 0.3
nwrem ev3, inertia reciprocity outdegsender condition(1) sampnum(15) seed(8)
assert e(ll) != `ll1'
nwrem ev3, nodsnd nidrec condition(1) sampnum(10)
assert e(ll) < 0
di "PASS case-control sampling"

* actor-oriented model (remstats model = "actor"): the sender stage and the receiver stage are fitted separately
import delimited using "dev/rem_remstats_events.csv", clear
nwset sender receiver, eventtime(time) directed name(ev4)
nwrem ev4, actor(sender) outdegsender indegsender recencysendsender condition(1)
chk 1e-5 -212.4973296790 outdegsender -0.0189806288 indegsender -0.0551181846 recencysendsender 0.3325236020
di "PASS actor-oriented sender stage"
nwrem ev4, actor(receiver) inertia reciprocity indegreceiver otp condition(1)
chk 1e-5 -188.0474696837 inertia -0.3283529568 reciprocity -0.0701038587 indegreceiver 0.1104472953 otp -0.2160990610
di "PASS actor-oriented receiver stage"
nwrem ev4, actor(sender) baseline outdegsender indegsender interval condition(1)
chk 3e-4 -404.0400096595 baseline -2.1101579982 outdegsender -0.0004989335 indegsender -0.0285642529
di "PASS actor-oriented sender stage, waiting-time likelihood"
capture nwrem ev4, actor(receiver) inertia interval
assert _rc == 198
capture nwrem ev4, actor(both) inertia
assert _rc == 198
di "PASS actor-oriented model"

* undirected events (remstats directed = FALSE): inertia, degreeMin, degreeMax, degreeDiff, totaldegreeDyad, sp
import delimited using "dev/rem_remstats_events.csv", clear
nwset sender receiver, eventtime(time) directed name(ev5)
nwrem ev5, undirected inertia degreemin degreemax condition(1)
chk 1e-5 -320.5712363561 inertia -0.0822867444 degreemin -0.0710873748 degreemax 0.0205576852
di "PASS undirected degrees"
nwrem ev5, undirected inertia totaldegreedyad degreediff condition(1)
chk 1e-5 -320.5712363560 inertia -0.0822873516 totaldegreedyad -0.0252646074 degreediff 0.0458225898
nwrem ev5, undirected inertia sp condition(1)
chk 1e-5 -320.6445426691 inertia -0.1202684223 sp -0.0472410231
nwrem ev5, undirected inertia sp unique condition(1)
chk 1e-5 -320.3367192560 inertia -0.0848439301 sp 0.4714896775
nwrem ev5, undirected inertia degreemin sp memory(decay) memvalue(20) condition(1)
chk 1e-5 -321.4702479234 inertia -0.1188480514 degreemin -0.0293353658 sp -0.0168809897
di "PASS undirected sp and totals"
capture nwrem ev5, undirected reciprocity condition(1)
assert _rc == 198
capture nwrem ev5, degreemin condition(1)
assert _rc == 198
capture nwrem ev5, undirected nodsnd condition(1)
assert _rc == 198
di "PASS undirected events"
