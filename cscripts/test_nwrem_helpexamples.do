cscript
* nwrem: the examples of the help file for the extended features run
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
nwclear
clear
input sender receiver t
1 2 1
1 3 2
2 1 3
1 2 4
3 2 5
2 3 6
1 3 7
3 1 8
2 1 9
1 3 10
end
nwset sender receiver, eventtime(t) name(chat)
nwrem chat, inertia reciprocity outdegsender condition(1)
nwrem chat, inertia otp memory(window) memvalue(5) condition(1)
nwrem chat, nodsnd nidrec sampnum(3) condition(1)
nwrem chat, actor(sender) outdegsender indegsender condition(1)
nwrem chat, actor(receiver) inertia reciprocity condition(1)
nwrem chat, inertia reciprocity condition(1) bayes(mcmc) draws(500) burnin(200) priorscale(5)
nwrem chat, inertia reciprocity condition(1)
estat residuals, noplot
estat simulate, nsim(10) nstart(1)
di "PASS help examples"

* typed events (example of the help file)
clear
input sender receiver t type
1 2 1 1
1 3 2 2
2 1 3 1
1 2 4 2
3 2 5 1
2 3 6 2
1 3 7 1
3 1 8 2
2 1 9 1
1 3 10 2
3 2 11 1
2 3 12 2
end
tempfile typedevents
save `typedevents'
nwset sender receiver, eventtime(t) directed name(typed) dropvars
use `typedevents', clear
nwrem typed, type(type) fetype inertia reciprocity condition(1)
nwrem typed, type(type) fetype inertia considertype(separate) condition(1)
di "PASS help example: typed events"
