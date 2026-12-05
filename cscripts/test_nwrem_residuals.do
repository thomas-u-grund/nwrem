cscript
* nwrem: Schoenfeld residuals (estat residuals): they sum to zero at the maximum, standardised ones have unit scale; works with extended effects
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
nwrem ev, inertia reciprocity outdegsender condition(1)
estat residuals, noplot frame(rs)
matrix T = r(table)
forvalues k = 1/3 {
	assert T[`k', 1] == 119
	assert abs(T[`k', 2]) < 1e-5
	assert T[`k', 3] > 0.5 & T[`k', 3] < 1.5
}
frame rs {
	quietly summarize std_inertia
	assert r(N) == 119
	quietly summarize res_reciprocity
	assert abs(r(sum)) < 1e-4
}
nwrem ev, rsndsnd rrecsnd otpsnd condition(1)
estat residuals, noplot
matrix T = r(table)
assert abs(T[1, 2]) < 1e-5 & abs(T[3, 2]) < 1e-5
nwrem ev, baseline inertia reciprocity interval condition(1)
estat residuals, noplot coef(inertia)
matrix T = r(table)
assert rowsof(T) == 3 & T[2, 1] == 119
di "PASS nwrem residuals"
