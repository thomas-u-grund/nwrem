cscript
* nwrem: dyadic covariates made from per-actor variables: same(), difference() (absolute, as remstats), signeddifference(),
* average(), minimum(), maximum(). Each must give exactly the fit of the same matrix passed as a covevent() network.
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
set seed 20261205
set obs 400
gen str1 s = char(96 + ceil(8 * runiform()))
gen str1 r = char(96 + ceil(8 * runiform()))
drop if s == r
gen t = _n
nwset s r, eventtime(t) directed name(ev)

* the per-actor variables sit in the dataset of the actors (labels a..h): one row per actor
preserve
clear
set obs 8
gen str1 _nwnode = char(96 + _n)
gen double x = (_n - 1) * 1.5 + mod(_n, 3)
gen double w = 5 - _n * 0.5 + (_n == 4)
mata: x = st_data(., "x"); w = st_data(., "w")
mata: nm = ("a","b","c","d","e","f","g","h")
mata: A = x * J(1, 8, 1); B = J(8, 1, 1) * x'
tempname Ms
foreach sc in same difference signeddifference average minimum maximum {
	if "`sc'" == "same" mata: st_matrix("`Ms'", (A :== B))
	if "`sc'" == "difference" mata: st_matrix("`Ms'", abs(A - B))
	if "`sc'" == "signeddifference" mata: st_matrix("`Ms'", A - B)
	if "`sc'" == "average" mata: st_matrix("`Ms'", (A + B) / 2)
	if "`sc'" == "minimum" mata: st_matrix("`Ms'", (A :< B) :* A + (A :>= B) :* B)
	if "`sc'" == "maximum" mata: st_matrix("`Ms'", (A :> B) :* A + (A :<= B) :* B)
	nwset, mat(`Ms') name(cv_`sc') nodenames(nm)
}
* fits of the matrices as covevent() networks and of the shortcuts, same dataset of actors
foreach sc in same difference signeddifference average minimum maximum {
	nwrem ev, nodsnd covevent(cv_`sc')
	tempname b1
	matrix `b1' = e(b)
	local ll1 = e(ll)
	nwrem ev, nodsnd `sc'(x)
	assert mreldif(e(b), `b1') < 1e-9
	assert reldif(e(ll), `ll1') < 1e-10
	local nm : colnames e(b)
	assert "`nm'" == "nodsnd `sc'_x"
	di "PASS `sc'(x) equals covevent()"
}
* several variables and combinations: the order of the coefficients is covevent networks first, then same, difference, ...
nwrem ev, nodsnd covevent(cv_same) same(x w) average(x)
local nm : colnames e(b)
assert "`nm'" == "nodsnd covevent_cv_same same_x same_w average_x"
* the shortcut alone (no other effect)
nwrem ev, minimum(w)
assert e(k) == 1 | colsof(e(b)) == 1
* the interval likelihood
nwrem ev, interval same(x)
* a missing value in the variable is refused
replace x = . in 3
capture nwrem ev, same(x)
assert _rc == 416
restore
display "PASS nwrem shortcuts"
