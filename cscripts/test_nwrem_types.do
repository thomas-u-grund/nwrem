cscript
* nwrem: typed events (type(), considertype(), fetype) against remstats 4.1.0 (consider_type, FEtype; remify with
* extend_riskset_by_type = TRUE; maximum likelihood, ordinal and waiting-time likelihood). Reference script: dev/rem_remstats_crosscheck_types.R.
* The first event is conditioned (condition(1)): remstats leaves it out. Run from the repository root with NWCORE set.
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
* the event types are a variable of the current dataset, one row per event, in the order of the events given to nwset
import delimited using "dev/rem_remstats_types.csv", clear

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

nwrem ev, type(type) fetype inertia reciprocity condition(1)
chk 1e-5 -532.5882185139 fetype_t2 -0.2795849904 fetype_t3 0.1365754457 inertia -0.0718584978 reciprocity -0.1012717221
di "PASS typed events: fetype and statistics that ignore the type"
nwrem ev, type(type) fetype inertia considertype(separate) condition(1)
chk 1e-5 -533.3941291023 inertia_t1 -0.0924303227 inertia_t2 0.0204488550 inertia_t3 -0.0538020793 fetype_t2 -0.2795850074 fetype_t3 0.1365754590
di "PASS typed events: considertype(separate)"
nwrem ev, type(type) inertia considertype(interact) condition(1)
chk 1e-5 -532.6585261315 inertia_t1_t1 0.0103886072 inertia_t1_t2 -0.2420036650 inertia_t1_t3 -0.0999596727 inertia_t2_t1 0.1128148133 inertia_t2_t2 -0.1594993082 inertia_t2_t3 0.0415360699 inertia_t3_t1 -0.1400766015 inertia_t3_t2 -0.1052556180 inertia_t3_t3 0.0575519268
di "PASS typed events: considertype(interact)"
nwrem ev, type(type) fetype inertia otp condition(1)
chk 1e-5 -533.5603920943 fetype_t2 -0.2795849967 fetype_t3 0.1365754515 inertia -0.0446457307 otp -0.0132590669
di "PASS typed events: two-path statistic"
nwrem ev, type(type) fetype inertia interval condition(1)
chk 1e-4 -2578.3512155817 fetype_t2 -4.0362369378 fetype_t3 -3.6200765405 inertia -1.9654347924
di "PASS typed events: waiting-time likelihood"

* events given in a shuffled row order (the types travel with their events when the events are sorted by time)
import delimited using "dev/rem_remstats_types.csv", clear
set seed 4711
generate double u = runiform()
sort u
drop u
tempfile shuf
save `shuf'
nwset sender receiver, eventtime(time) directed name(evs) dropvars
use `shuf', clear
nwrem evs, type(type) fetype inertia reciprocity condition(1)
chk 1e-5 -532.5882185139 fetype_t2 -0.2795849904 fetype_t3 0.1365754457 inertia -0.0718584978 reciprocity -0.1012717221
di "PASS typed events: unsorted events"

* errors
use `shuf', clear
capture nwrem evs, fetype inertia
assert _rc == 198
capture nwrem evs, type(type) nodsnd
assert _rc == 198
capture nwrem evs, type(type) inertia actor(sender)
assert _rc == 198
capture nwrem evs, type(type) inertia considertype(inertia=both)
assert _rc == 198
capture nwrem evs, type(type) inertia typeframe(nosuchframe)
assert _rc == 111
capture nwrem evs, type(nosuchvar) inertia
assert _rc == 198
capture nwrem evs, considertype(separate) inertia
assert _rc == 198
capture nwrem evs, type(type) inertia considertype(both)
assert _rc == 198
preserve
drop in 1
capture nwrem evs, type(type) inertia
assert _rc == 198
restore
di "PASS typed events: errors"
