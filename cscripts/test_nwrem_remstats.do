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
