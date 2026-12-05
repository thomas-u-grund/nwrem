cscript
* nwrem: estat simulate: events drawn from the fitted model reproduce its structure (a popular sender stays popular), seeds make the draws reproducible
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
set seed 17
set obs 400
gen double time = _n
gen int sender = cond(runiform() < 0.5, 1, ceil(runiform() * 5) + 1)
gen int receiver = ceil(runiform() * 6)
replace receiver = mod(receiver, 6) + 1 if receiver == sender
nwset sender receiver, eventtime(time) directed name(sm)
nwrem sm, nodsnd nidrec condition(1)
estat simulate, nsim(30) nstart(1) seed(5)
frame nwrem_sim {
	assert _N == 30 * 399
	quietly count if sender == "n1"
	local share = r(N) / _N
	quietly summarize rep
	assert r(min) == 1 & r(max) == 30
	quietly count if sender == receiver
	assert r(N) == 0
}
assert `share' > 0.3
frame nwrem_sim: quietly keep if rep == 1
estat simulate, nsim(30) nstart(1) seed(5) frame(again)
frame again: quietly count if sender == "n1"
assert r(N) / (30 * 399) == `share'
estat simulate, nsim(30) nstart(1) seed(6) frame(other)
frame other: quietly count if sender == "n1"
assert r(N) != `share' * 30 * 399
di "PASS ordinal simulation"
nwrem sm, nodsnd nidrec interval condition(1)
estat simulate, nsim(5) nstart(10) seed(2) frame(wt)
frame wt {
	quietly count
	assert r(N) == 5 * 390
	quietly bysort rep (time): assert time > time[_n-1] if _n > 1
}
di "PASS waiting-time simulation"
nwrem sm, inertia reciprocity outdegsender condition(1)
estat simulate, nsim(3) nstart(0) seed(1) frame(ext)
frame ext: quietly count
assert r(N) == 3 * 400
di "PASS nwrem simulate"
