*! version 1.9.4  10dec2026 nwrem
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwrem, a Stata package derived from the R package 'relevent' (Carter T. Butts; GPL (>= 2)).
* nwrem is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.

capture program drop nwrem
program nwrem, eclass
	version 14
	if word(`"`0'"', 1) == "version" {
		nwrem_version
		exit
	}
	// replay: nwrem with no arguments, or with display options only (ci, level(), noci, nopvalues, cformat() and the
	// other options of Stata's ereturn display), after an nwrem fit; also what estimates replay runs
	if replay() {
		capture _nwrem_tabopts __t check `0'
		if !_rc {
			if "`e(cmd)'" != "nwrem" error 301
			_nwrem_display `0'
			exit
		}
	}
	syntax [anything(name=netname)] [, NODSND NIDREC NIDSND NODREC NTDEGSND NTDEGREC FRPSNDSND FRRECSND COVSND(varlist numeric) COVREC(varlist numeric) COVINT(varlist numeric) COVEVENT(string) COVMATch(string) SAME(varlist numeric) DIFFerence(varlist numeric) SIGNEDDIFFerence(varlist numeric) AVErage(varlist numeric) MINimum(varlist numeric) MAXimum(varlist numeric) RSNDSND RRECSND ///
		OTPSND ITPSND OSPSND ISPSND FESND FEREC FEINT PSABBA PSABBY PSABXA PSABXB PSABXY PSABAY ///
		INERTIA RECIPROCITY INDEGSENDER INDEGRECEIVER OUTDEGSENDER OUTDEGRECEIVER TOTALDEGSENDER TOTALDEGRECEIVER OTP ITP OSP ISP ///
		RECENCYCONTINUE RECENCYSENDSENDER RECENCYSENDRECEIVER RECENCYRECEIVESENDER RECENCYRECEIVERECEIVER BASELINE ///
		TVID(varname) TVTIME(varname numeric) TVSEND(varlist numeric) TVRECEIVE(varlist numeric) TVSAME(varlist numeric) TVDIFFERENCE(varlist numeric) TVSIGNEDDIFFERENCE(varlist numeric) TVAVERAGE(varlist numeric) TVMINIMUM(varlist numeric) TVMAXIMUM(varlist numeric) ///
		TIEID1(varname) TIEID2(varname) TIETIME(varname numeric) TIECOV(varlist numeric) USERstat(string) INTERACTions(string) EVWeight SAMPNum(integer 0) ACTOR(string) UNDirected DEGREEMIN DEGREEMAX DEGREEDIFF TOTALDEGREEDYAD SP ///
		TYPE(string) TYPEFrame(string) CONSIDERtype(string) FETYPE ///
		MEMory(string) MEMValue(numlist min=1 max=2) MEMTime(string) SCALing(string) UNIQue ///
		INTerval STARTtime(string) ENDtime(string) CONDition(string) RISKset(string) ENTRY(varname numeric) EXIT(varname numeric) ///
		BAYES(string) DRAWS(integer 2000) BURNin(integer 500) THIN(integer 1) POSTmode PRIORMean(string) PRIORScale(string) PRIORDf(string) SEED(string) NWXDIAG(string) NWXSIM(string) *]
	// display options of the coefficient table (ci, level(), noci, nopvalues, cformat(), ...); any other option is
	// refused here with Stata's usual message
	local __tabopts `"`options'"'
	_nwrem_tabopts __chk check, `__tabopts'
	if `"`seed'"' != "" {
		capture confirm integer number `seed'
		if _rc | real(`"`seed'"') < 0 | real(`"`seed'"') > 2147483647 {
			di as error "seed() must be an integer between 0 and 2147483647"
			error 198
		}
	}
	// how covevent() and riskset() networks are matched to the event network: by position (default) or by node label
	local __nwrem_cmatch "position"
	if `"`covmatch'"' != "" {
		if inlist(strlower(`"`covmatch'"'), "label", "position") local __nwrem_cmatch = strlower(`"`covmatch'"')
		else {
			di as error "covmatch() must be {bf:position} or {bf:label}"
			error 198
		}
		if `"`covevent'"' == "" & `"`riskset'"' == "" {
			di as error "{p 0 0 2}covmatch() belongs to covevent() and riskset(): give one of them.{p_end}"
			error 198
		}
	}
	// likelihood, conditioning, prior
	local __nwrem_interval = ("`interval'" != "")
	if !`__nwrem_interval' & (`"`starttime'"' != "" | `"`endtime'"' != "") {
		di as error "{p 0 0 2}starttime() and endtime() belong to the waiting-time likelihood: add the option {bf:interval}.{p_end}"
		error 198
	}
	local __nwrem_start = 0
	if `"`starttime'"' != "" {
		capture confirm number `starttime'
		if _rc {
			di as error "starttime() must be a number"
			error 198
		}
		local __nwrem_start = `starttime'
	}
	local __nwrem_end = .
	if `"`endtime'"' != "" {
		capture confirm number `endtime'
		if _rc {
			di as error "endtime() must be a number"
			error 198
		}
		local __nwrem_end = `endtime'
	}
	local __nwrem_cond = 0
	if `"`condition'"' != "" {
		capture confirm integer number `condition'
		if _rc | real(`"`condition'"') < 0 {
			di as error "condition() must be a non-negative integer (the number of leading events that only build the history)"
			error 198
		}
		local __nwrem_cond = `condition'
	}
	local __nwrem_bayes = 0
	if `"`bayes'"' != "" {
		local bayes = strlower(`"`bayes'"')
		if !inlist("`bayes'", "mcmc", "sir") {
			di as error "bayes() must be {bf:mcmc} or {bf:sir}"
			error 198
		}
		if `draws' < 10 | `burnin' < 0 | `thin' < 1 {
			di as error "draws() must be at least 10, burnin() at least 0 and thin() at least 1"
			error 198
		}
		local __nwrem_bayes = cond("`bayes'" == "mcmc", 1, 2)
	}
	local __nwrem_prior = ("`postmode'" != "" | `__nwrem_bayes' > 0)
	if !`__nwrem_prior' & (`"`priormean'"' != "" | `"`priorscale'"' != "" | `"`priordf'"' != "") {
		di as error "{p 0 0 2}priormean(), priorscale() and priordf() belong to posterior-mode and Bayesian estimation: add the option {bf:postmode} or {bf:bayes()}.{p_end}"
		error 198
	}
	local __nwrem_pmean = 0
	local __nwrem_pscale = 100
	local __nwrem_pdf = 4
	if `"`priormean'"' != "" {
		capture confirm number `priormean'
		if _rc {
			di as error "priormean() must be a number"
			error 198
		}
		local __nwrem_pmean = `priormean'
	}
	if `"`priorscale'"' != "" {
		capture confirm number `priorscale'
		if _rc | real(`"`priorscale'"') <= 0 {
			di as error "priorscale() must be a positive number"
			error 198
		}
		local __nwrem_pscale = `priorscale'
	}
	if `"`priordf'"' != "" {
		if `"`priordf'"' == "." local __nwrem_pdf = .
		else {
			capture confirm number `priordf'
			if _rc | real(`"`priordf'"') <= 0 {
				di as error "priordf() must be a positive number, or . for a normal prior"
				error 198
			}
			local __nwrem_pdf = `priordf'
		}
	}
	set more off
	_nwrem_libcheck

	_nwsyntax `netname', max(1)

	if "`istemporal'" != "true" | "`temporaltype'" != "event" {
		di as error "{p 0 0 2}nwrem requires a network declared via nwset's eventtime() option (an event-type temporal network) - see {help nwset##temporal:nwset}.{p_end}"
		error 198
	}
	// nwset accepts eventtime() together with twomode; nwrem's effects are defined on one-mode data only
	if "`is2mode'" == "true" {
		di as error "nwrem does not support two-mode (bipartite) networks; {bf:`netname'} is two-mode."
		error 198
	}

	// Fixed effect order of RemFitX() (unw_rem.do); the covariate effects stand for one parameter per variable (network), the
	// fixed effects for one parameter per actor from the second on. At least one effect must be selected; no default is
	// silently assumed.
	local __nwrem_effnames "nodsnd nidrec nidsnd nodrec ntdegsnd ntdegrec frpsndsnd frrecsnd covsnd covrec covint covevent rsndsnd rrecsnd otpsnd itpsnd ospsnd ispsnd fesnd ferec feint psabba psabby psabxa psabxb psabxy psabay"
	local __nwrem_active ""
	local __nwrem_sep ""
	local __nwrem_collabs ""
	local __nwrem_nactive = 0
	local __nwrem_nfe = 0
	// dyadic covariates built from per-actor variables (same, difference, ...) are columns of covevent
	local __nwrem_cvshort `"`same'`difference'`signeddifference'`average'`minimum'`maximum'"'
	foreach __nwrem_e of local __nwrem_effnames {
		if "``__nwrem_e''" != "" | ("`__nwrem_e'" == "covevent" & `"`__nwrem_cvshort'"' != "") {
			local __nwrem_active "`__nwrem_active'`__nwrem_sep'1"
			local __nwrem_nactive = `__nwrem_nactive' + 1
			if inlist("`__nwrem_e'", "fesnd", "ferec", "feint") local __nwrem_nfe = `__nwrem_nfe' + 1
		}
		else {
			local __nwrem_active "`__nwrem_active'`__nwrem_sep'0"
		}
		local __nwrem_sep ","
	}

	// extended effects: the tie statistics of the R package remstats for directed events (history of weighted event counts,
	// recency); the memory (memory(), memvalue()), the scaling and unique apply to all of them. They are evaluated by the dense
	// evaluator of the plugin and come after the effects above in the coefficient table.
	local __nwrem_xnames "inertia reciprocity indegsender indegreceiver outdegsender outdegreceiver totaldegsender totaldegreceiver otp itp osp isp recencycontinue recencysendsender recencysendreceiver recencyreceivesender recencyreceivereceiver baseline tvsend tvreceive tvsame tvdifference tvsigneddifference tvaverage tvminimum tvmaximum xus xint fetype"
	local __nwrem_xlabs ""
	local __nwrem_xflags ""
	local __nwrem_xscal ""
	local __nwrem_xuniq ""
	local __nwrem_nx = 0
	local __nwrem_tvvars ""
	local __nwrem_xq = 0
	// scaling(none|prop|std) for all of them, or scaling(inertia=prop outdegsender=std ...) effect by effect (the others: none)
	local __nwrem_scalall "none"
	if `"`scaling'"' != "" {
		if strpos(`"`scaling'"', "=") > 0 {
			foreach __nwrem_t of local scaling {
				gettoken __nwrem_tn __nwrem_tv : __nwrem_t, parse("=")
				local __nwrem_tv = strlower(substr("`__nwrem_tv'", 2, .))
				local __nwrem_tn = strlower("`__nwrem_tn'")
				if !`: list __nwrem_tn in __nwrem_xnames' | !inlist("`__nwrem_tv'", "none", "prop", "std") {
					di as error "{p 0 0 2}scaling(): {bf:`__nwrem_t'} is not {it:effect}{bf:=none}, {bf:=prop} or {bf:=std} of an extended effect.{p_end}"
					error 198
				}
				local __nwrem_sc_`__nwrem_tn' "`__nwrem_tv'"
			}
		}
		else {
			local __nwrem_scalall = strlower(`"`scaling'"')
			if !inlist("`__nwrem_scalall'", "none", "prop", "std") {
				di as error "scaling() must be {bf:none}, {bf:prop} or {bf:std}, or a list such as {bf:inertia=prop outdegsender=std}"
				error 198
			}
		}
	}
	local __nwrem_memmode = cond(`"`memory'"' == "", "full", strlower(`"`memory'"'))
	if !inlist("`__nwrem_memmode'", "full", "window", "decay", "interval") {
		di as error "memory() must be {bf:full}, {bf:window}, {bf:decay} or {bf:interval}"
		error 198
	}
	local __nwrem_nmv : word count `memvalue'
	if "`__nwrem_memmode'" == "full" & `__nwrem_nmv' > 0 {
		di as error "memvalue() belongs to memory(window), memory(decay) or memory(interval)"
		error 198
	}
	if inlist("`__nwrem_memmode'", "window", "decay") & `__nwrem_nmv' != 1 {
		di as error "memory(`__nwrem_memmode') needs one value in memvalue()"
		error 198
	}
	if "`__nwrem_memmode'" == "interval" & `__nwrem_nmv' != 2 {
		di as error "memory(interval) needs two values in memvalue(): the lower and the upper limit"
		error 198
	}
	local __nwrem_mv1 = 0
	local __nwrem_mv2 = 0
	if `__nwrem_nmv' >= 1 local __nwrem_mv1 : word 1 of `memvalue'
	if `__nwrem_nmv' == 2 local __nwrem_mv2 : word 2 of `memvalue'
	if "`__nwrem_memmode'" == "interval" {
		if `__nwrem_mv1' < 0 | `__nwrem_mv2' <= `__nwrem_mv1' {
			di as error "memvalue() for memory(interval) must satisfy 0 <= lower < upper"
			error 198
		}
	}
	else if `__nwrem_nmv' == 1 {
		if `__nwrem_mv1' <= 0 {
			di as error "memvalue() must be positive"
			error 198
		}
	}
	// the time of the memory and recency effects: with the ordinal likelihood remstats counts events (the order of the events is the
	// time), with the waiting-time likelihood it uses the event times; memtime(actual) uses the event times also with the ordinal likelihood
	local __nwrem_tflag = `__nwrem_interval'
	if `"`memtime'"' != "" {
		if !inlist(strlower(`"`memtime'"'), "order", "actual") {
			di as error "memtime() must be {bf:order} or {bf:actual}"
			error 198
		}
		local __nwrem_tflag = (strlower(`"`memtime'"') == "actual")
	}
	local __nwrem_mmode = cond("`__nwrem_memmode'" == "full", 0, cond("`__nwrem_memmode'" == "window", 1, cond("`__nwrem_memmode'" == "decay", 2, 3)))
	local __nwrem_undir = ("`undirected'" != "")
	if !`__nwrem_undir' & "`degreemin'`degreemax'`degreediff'`totaldegreedyad'`sp'" != "" {
		di as error "{p 0 0 2}degreemin, degreemax, degreediff, totaldegreedyad and sp are statistics of undirected events: add the option {bf:undirected}.{p_end}"
		error 198
	}
	if `__nwrem_undir' {
		if `__nwrem_nactive' > 0 {
			di as error "{p 0 0 2}undirected events use the extended effects only (the 27 effects of relevent are defined for directed events).{p_end}"
			error 198
		}
		if "`actor'" != "" {
			di as error "undirected and actor() cannot be combined"
			error 198
		}
		foreach __nwrem_xv in reciprocity indegsender indegreceiver outdegsender outdegreceiver totaldegsender totaldegreceiver otp itp isp osp recencysendsender recencysendreceiver recencyreceivesender recencyreceivereceiver {
			if "``__nwrem_xv''" != "" {
				di as error "{p 0 0 2}{bf:`__nwrem_xv'} is an effect of directed events; undirected events have {bf:inertia}, {bf:degreemin}, {bf:degreemax}, {bf:degreediff}, {bf:totaldegreedyad}, {bf:sp} (with {bf:unique}), {bf:recencycontinue} and {bf:baseline}.{p_end}"
				error 198
			}
		}
		if `"`scaling'"' != "" & strpos(strlower(`"`scaling'"'), "prop") > 0 {
			di as error "scaling(prop) is not defined for undirected events"
			error 198
		}
		if "`degreemin'" != "" local indegsender "1"
		if "`degreemax'" != "" local indegreceiver "1"
		if "`degreediff'" != "" local outdegsender "1"
		if "`totaldegreedyad'" != "" local outdegreceiver "1"
		if "`sp'" != "" local osp "1"
		local __nwrem_ul_indegsender "degreemin"
		local __nwrem_ul_indegreceiver "degreemax"
		local __nwrem_ul_outdegsender "degreediff"
		local __nwrem_ul_outdegreceiver "totaldegreedyad"
		local __nwrem_ul_osp "sp"
	}
	// typed events (remstats consider_type and FEtype): type() names a variable of the current dataset with one row per event (the
	// events in the order in which they were given to nwset); the statistics of the history are then computed per event type
	local __nwrem_ntype = 0
	local __nwrem_tdesc ""
	local __nwrem_tmode = 0
	local __nwrem_tnames ""
	local __nwrem_tfr "`c(frame)'"
	if "`typeframe'" != "" {
		capture confirm frame `typeframe'
		if _rc {
			di as error "typeframe(): frame {bf:`typeframe'} does not exist"
			error 111
		}
		local __nwrem_tfr "`typeframe'"
		if "`type'" == "" {
			di as error "{p 0 0 2}typeframe() belongs to {bf:type()}.{p_end}"
			error 198
		}
	}
	if "`type'" != "" {
		frame `__nwrem_tfr' {
			capture confirm numeric variable `type'
		}
		if _rc {
			di as error "{p 0 0 2}type(): {bf:`type'} is not a numeric variable of the dataset (frame {bf:`__nwrem_tfr'}).{p_end}"
			error 198
		}
		frame `__nwrem_tfr': quietly count if missing(`type')
		if r(N) > 0 {
			di as error "{p 0 0 2}type() has `r(N)' missing value(s).{p_end}"
			error 416
		}
		frame `__nwrem_tfr': quietly levelsof `type', local(__nwrem_tlev)
		local __nwrem_ntype : word count `__nwrem_tlev'
		if `__nwrem_ntype' < 2 {
			di as error "{p 0 0 2}type() needs at least two different event types.{p_end}"
			error 198
		}
		foreach __nwrem_lv of local __nwrem_tlev {
			local __nwrem_tnames "`__nwrem_tnames' `=strtoname("t`__nwrem_lv'")'"
		}
		local __nwrem_tnames = trim("`__nwrem_tnames'")
		if `"`considertype'"' != "" {
			// considertype(separate) for all history statistics, or considertype(inertia=separate otp=interact ...) effect by effect
			if strpos(`"`considertype'"', "=") > 0 {
				foreach __nwrem_t of local considertype {
					gettoken __nwrem_tn __nwrem_tv : __nwrem_t, parse("=")
					local __nwrem_tv = strlower(substr("`__nwrem_tv'", 2, .))
					local __nwrem_tn = strlower("`__nwrem_tn'")
					if !`: list __nwrem_tn in __nwrem_xnames' | !inlist("`__nwrem_tv'", "ignore", "separate", "interact") {
						di as error "{p 0 0 2}considertype(): {bf:`__nwrem_t'} is not {it:effect}{bf:=ignore}, {bf:=separate} or {bf:=interact} of a history statistic.{p_end}"
						error 198
					}
					local __nwrem_ctm_`__nwrem_tn' = cond("`__nwrem_tv'" == "ignore", 0, cond("`__nwrem_tv'" == "separate", 1, 2))
				}
			}
			else {
				local considertype = strlower(`"`considertype'"')
				if !inlist("`considertype'", "ignore", "separate", "interact") {
					di as error "considertype() must be {bf:ignore}, {bf:separate} or {bf:interact}, or a list such as {bf:inertia=separate otp=interact}"
					error 198
				}
				local __nwrem_tmode = cond("`considertype'" == "ignore", 0, cond("`considertype'" == "separate", 1, 2))
			}
		}
		if `__nwrem_nactive' > 0 | "`actor'" != "" {
			di as error "{p 0 0 2}type() works with the statistics of remstats ({bf:inertia}, {bf:reciprocity}, degrees, {bf:otp}, {bf:itp}, {bf:osp}, {bf:isp}, recency, {bf:baseline}, covariates, tie and user statistics, interactions) and {bf:fetype}; remstats has no typed version of the 27 effects of relevent or of the actor-oriented model, so these cannot be combined with {bf:type()}.{p_end}"
			error 198
		}
	}
	else if `"`considertype'"' != "" | "`fetype'" != "" {
		di as error "{p 0 0 2}considertype() and fetype belong to {bf:type()}.{p_end}"
		error 198
	}
	local xus ""
	local xint ""
	local __nwrem_tiecov ""
	if `"`tiecov'"' != "" {
		if "`tieid1'" == "" | "`tieid2'" == "" | "`tietime'" == "" {
			di as error "{p 0 0 2}tiecov() needs {bf:tieid1()} (sender), {bf:tieid2()} (receiver) and {bf:tietime()} (the time from which the value holds).{p_end}"
			error 198
		}
		foreach __nwrem_xv of local tiecov {
			local xus "`xus' `=substr("tie_`__nwrem_xv'", 1, 32)'"
			local __nwrem_tiecov "`__nwrem_tiecov' `__nwrem_xv'"
		}
	}
	else if `"`tieid1'`tieid2'`tietime'"' != "" {
		di as error "{p 0 0 2}tieid1(), tieid2() and tietime() belong to {bf:tiecov()}.{p_end}"
		error 198
	}
	local __nwrem_userm ""
	foreach __nwrem_xv of local userstat {
		local xus "`xus' `=substr("user_`__nwrem_xv'", 1, 32)'"
		local __nwrem_userm "`__nwrem_userm' `__nwrem_xv'"
	}
	local xus = trim("`xus'")
	local xint "`interactions'"
	local __nwrem_intord ""
	foreach __nwrem_xe of local __nwrem_xnames {
		local __nwrem_xfl : word count ``__nwrem_xe''
		local __nwrem_tme = `__nwrem_tmode'
		if "`__nwrem_ctm_`__nwrem_xe''" != "" local __nwrem_tme = `__nwrem_ctm_`__nwrem_xe''
		if `__nwrem_ntype' > 0 & `__nwrem_xq' <= 16 & `__nwrem_xfl' > 0 local __nwrem_xfl = cond(`__nwrem_tme' == 0, 1, cond(`__nwrem_tme' == 1, `__nwrem_ntype', `__nwrem_ntype'^2))
		if `__nwrem_xq' == 28 & `__nwrem_xfl' > 0 {
			if `__nwrem_ntype' == 0 {
				di as error "{p 0 0 2}fetype belongs to {bf:type()}.{p_end}"
				error 198
			}
			local __nwrem_xfl = `__nwrem_ntype' - 1
		}
		local __nwrem_xflags "`__nwrem_xflags'`=cond(`__nwrem_xq' > 0, ",", "")'`__nwrem_xfl'"
		local __nwrem_xsc = 0
		local __nwrem_xun = 0
		local __nwrem_scal = cond("`__nwrem_sc_`__nwrem_xe''" != "", "`__nwrem_sc_`__nwrem_xe''", "`__nwrem_scalall'")
		if `__nwrem_xfl' {
			local __nwrem_nx = `__nwrem_nx' + `__nwrem_xfl'
			if `__nwrem_xq' == 27 {
				foreach __nwrem_xv of local xint {
					local __nwrem_ia = ""
					local __nwrem_ib = ""
					gettoken __nwrem_ca __nwrem_cb : __nwrem_xv, parse("*")
					local __nwrem_cb = substr("`__nwrem_cb'", 2, .)
					local __nwrem_ia : list posof "`__nwrem_ca'" in __nwrem_xlabs
					local __nwrem_ib : list posof "`__nwrem_cb'" in __nwrem_xlabs
					if `__nwrem_ia' == 0 | `__nwrem_ib' == 0 {
						di as error "{p 0 0 2}interactions(): {bf:`__nwrem_xv'} must name two extended coefficients of the model (as in the coefficient table), written {it:a}{bf:*}{it:b}.{p_end}"
						error 198
					}
					local __nwrem_intord "`__nwrem_intord'`=cond("`__nwrem_intord'" == "", "", ",")'`=`__nwrem_ia'-1',`=`__nwrem_ib'-1'"
					local __nwrem_xlabs "`__nwrem_xlabs' `=substr(subinstr("`__nwrem_xv'", "*", "#", 1), 1, 32)'"
				}
			}
			else if `__nwrem_xq' == 26 {
				local __nwrem_xlabs "`__nwrem_xlabs' `xus'"
			}
			else if `__nwrem_xq' == 28 {
				local __nwrem_tw = 0
				foreach __nwrem_ta of local __nwrem_tnames {
					local __nwrem_tw = `__nwrem_tw' + 1
					if `__nwrem_tw' > 1 local __nwrem_xlabs "`__nwrem_xlabs' `=substr("fetype_`__nwrem_ta'", 1, 32)'"
				}
			}
			else if `__nwrem_ntype' > 0 & `__nwrem_xq' <= 16 {
				local __nwrem_tb = cond("`__nwrem_ul_`__nwrem_xe''" != "", "`__nwrem_ul_`__nwrem_xe''", "`__nwrem_xe'")
				if `__nwrem_tme' == 0 local __nwrem_xlabs "`__nwrem_xlabs' `__nwrem_tb'"
				else if `__nwrem_tme' == 1 {
					foreach __nwrem_ta of local __nwrem_tnames {
						local __nwrem_xlabs "`__nwrem_xlabs' `=substr("`__nwrem_tb'_`__nwrem_ta'", 1, 32)'"
					}
				}
				else {
					foreach __nwrem_ta of local __nwrem_tnames {
						foreach __nwrem_tc of local __nwrem_tnames {
							local __nwrem_xlabs "`__nwrem_xlabs' `=substr("`__nwrem_tb'_`__nwrem_ta'_`__nwrem_tc'", 1, 32)'"
						}
					}
				}
			}
			else if `__nwrem_xq' >= 18 {
				foreach __nwrem_xv of local `__nwrem_xe' {
					local __nwrem_xlabs "`__nwrem_xlabs' `=substr("`__nwrem_xe'_`__nwrem_xv'", 1, 32)'"
					local __nwrem_tvvars "`__nwrem_tvvars' `__nwrem_xv'"
				}
			}
			else local __nwrem_xlabs "`__nwrem_xlabs' `=cond("`__nwrem_ul_`__nwrem_xe''" != "", "`__nwrem_ul_`__nwrem_xe''", "`__nwrem_xe'")'"
			if `__nwrem_xq' <= 7 local __nwrem_xsc = cond("`__nwrem_scal'" == "prop", 1, cond("`__nwrem_scal'" == "std", 2, 0))
			else if `__nwrem_xq' <= 11 {
				if "`__nwrem_scal'" == "prop" {
					di as error "{p 0 0 2}scaling(prop) is not defined for {bf:`__nwrem_xe'}; use scaling(none) or scaling(std).{p_end}"
					error 198
				}
				local __nwrem_xsc = cond("`__nwrem_scal'" == "std", 2, 0)
				local __nwrem_xun = ("`unique'" != "")
			}
			else if `__nwrem_xq' == 27 | `__nwrem_xq' == 28 {
			}
			else if `__nwrem_xq' >= 18 {
				if "`__nwrem_scal'" == "prop" {
					di as error "{p 0 0 2}scaling(prop) is not defined for {bf:`__nwrem_xe'}; use scaling(none) or scaling(std).{p_end}"
					error 198
				}
				local __nwrem_xsc = cond("`__nwrem_scal'" == "std", 2, 0)
			}
			else {
				if "`__nwrem_scal'" != "none" & `__nwrem_xfl' {
					di as error "{p 0 0 2}scaling() is not defined for {bf:`__nwrem_xe'} (recency statistics have no scaling).{p_end}"
					error 198
				}
			}
		}
		if `__nwrem_ntype' > 0 & `__nwrem_xfl' > 0 {
			// typed events: per coefficient the history (0 = all events, 1 + t = events of type t) and the candidate type (-1 = any)
			if `__nwrem_xq' <= 16 & `__nwrem_tme' == 1 {
				forvalues __nwrem_ta = 1/`__nwrem_ntype' {
					local __nwrem_tdesc "`__nwrem_tdesc'`=cond("`__nwrem_tdesc'" == "", "", ",")'`__nwrem_ta',-1"
				}
			}
			else if `__nwrem_xq' <= 16 & `__nwrem_tme' == 2 {
				forvalues __nwrem_ta = 1/`__nwrem_ntype' {
					forvalues __nwrem_tc = 1/`__nwrem_ntype' {
						local __nwrem_tdesc "`__nwrem_tdesc'`=cond("`__nwrem_tdesc'" == "", "", ",")'`__nwrem_ta',`=`__nwrem_tc'-1'"
					}
				}
			}
			else {
				forvalues __nwrem_ta = 1/`__nwrem_xfl' {
					local __nwrem_tdesc "`__nwrem_tdesc'`=cond("`__nwrem_tdesc'" == "", "", ",")'0,-1"
				}
			}
		}
		local __nwrem_xscal "`__nwrem_xscal'`=cond(`__nwrem_xq' > 0, ",", "")'`__nwrem_xsc'"
		local __nwrem_xuniq "`__nwrem_xuniq'`=cond(`__nwrem_xq' > 0, ",", "")'`__nwrem_xun'"
		local __nwrem_xq = `__nwrem_xq' + 1
	}
	if `__nwrem_nx' == 0 & (`"`memory'`memvalue'`scaling'`memtime'"' != "" | "`unique'" != "") {
		di as error "{p 0 0 2}memory(), memvalue(), scaling() and unique belong to the extended effects ({bf:inertia}, {bf:reciprocity}, the degree, two-path and recency effects of the remstats family); none is selected.{p_end}"
		error 198
	}
	if "`unique'" != "" & `"`otp'`itp'`osp'`isp'"' == "" {
		di as error "unique applies to otp, itp, osp and isp"
		error 198
	}
	local __nwrem_nactive = `__nwrem_nactive' + `__nwrem_nx'
	if `"`tvsend'`tvreceive'`tvsame'`tvdifference'`tvsigneddifference'`tvaverage'`tvminimum'`tvmaximum'"' != "" {
		if "`tvid'" == "" | "`tvtime'" == "" {
			di as error "{p 0 0 2}the time-varying covariates need {bf:tvid()} (the actor of each row) and {bf:tvtime()} (the time from which the value holds).{p_end}"
			error 198
		}
	}
	else if `"`tvid'`tvtime'"' != "" {
		di as error "{p 0 0 2}tvid() and tvtime() belong to {bf:tvsend()}, {bf:tvreceive()}, {bf:tvsame()}, {bf:tvdifference()}, {bf:tvsigneddifference()}, {bf:tvaverage()}, {bf:tvminimum()} and {bf:tvmaximum()}.{p_end}"
		error 198
	}
	local __nwrem_extset "REM_EXT = J(1, 0, .)"
	local __nwrem_evw = ("`evweight'" != "")
	local __nwrem_sampn = `sampnum'
	local __nwrem_sampseed = 1
	if `"`seed'"' != "" capture local __nwrem_sampseed = real("`seed'")
	if missing(`__nwrem_sampseed') local __nwrem_sampseed = 1
	if `__nwrem_evw' & `__nwrem_nx' == 0 {
		di as error "evweight applies to the extended effects (the weighted history of remstats)"
		error 198
	}
	if `__nwrem_sampn' < 0 | (`__nwrem_sampn' > 0 & "`interval'" != "") {
		di as error "sampnum() must be a positive integer and belongs to the ordinal likelihood (not {bf:interval})"
		error 198
	}
	if `__nwrem_sampn' > 0 & `"`actor'"' != "" {
		di as error "{p 0 0 2}sampnum() belongs to the relational event model and is not available with {bf:actor()}.{p_end}"
		error 198
	}
	local __nwrem_aom = 0
	if `"`actor'"' != "" {
		local actor = strlower(`"`actor'"')
		if !inlist("`actor'", "sender", "receiver") {
			di as error "actor() must be {bf:sender} or {bf:receiver}"
			error 198
		}
		if "`actor'" == "receiver" & "`interval'" != "" {
			di as error "the receiver stage of the actor-oriented model has the ordinal likelihood only (no {bf:interval})"
			error 198
		}
		local __nwrem_aom = cond("`actor'" == "sender", 1, 2)
	}
	if `__nwrem_nx' > 0 | `__nwrem_sampn' > 0 | `__nwrem_aom' > 0 | `__nwrem_undir' local __nwrem_extset "REM_EXT = (`__nwrem_mmode', `__nwrem_mv1', `__nwrem_mv2', (`__nwrem_xflags', J(1, `=32-`__nwrem_xq'', 0)), (`__nwrem_xscal', J(1, `=32-`__nwrem_xq'', 0)), (`__nwrem_xuniq', J(1, `=32-`__nwrem_xq'', 0)), `__nwrem_tflag', `__nwrem_evw', `__nwrem_sampn', `__nwrem_sampseed', `__nwrem_aom', `__nwrem_undir')"
	if `__nwrem_nactive' == 0 {
		di as error "{p 0 0 2}nwrem requires at least one effect: {bf:nodsnd} {bf:nidrec} {bf:nidsnd} {bf:nodrec} {bf:ntdegsnd} {bf:ntdegrec} {bf:frpsndsnd} {bf:frrecsnd} {bf:covsnd()} {bf:covrec()} {bf:covint()} {bf:covevent()} {bf:rsndsnd} {bf:rrecsnd} {bf:otpsnd} {bf:itpsnd} {bf:ospsnd} {bf:ispsnd} {bf:fesnd} {bf:ferec} {bf:feint} {bf:psabba} {bf:psabby} {bf:psabxa} {bf:psabxb} {bf:psabxy} {bf:psabay} (see {help nwrem} for what each computes).{p_end}"
		error 198
	}
	if `__nwrem_nfe' > 0 & `nodes' * `__nwrem_nfe' > 600 {
		di as error "{p 0 0 2}the fixed effects add `=`nodes'-1' parameters per effect; with `nodes' actors that is too many (at most about 600 parameters in all).{p_end}"
		error 198
	}
	if `__nwrem_cond' >= . | `__nwrem_cond' < 0 {
		error 198
	}

	// Per-actor variables (covariates, entry and exit times) are read from the current dataset. When it carries the node
	// labels (variable _nwnode, as after nwload, xvars), every actor of the network is matched to its row by label, whatever the
	// sort order; otherwise the data must have one row per actor, in actor order.
	tempname __nwrem_rows __nwrem_CS __nwrem_CR __nwrem_CI __nwrem_entry __nwrem_exit
	if "`covsnd'`covrec'`covint'`entry'`exit'`__nwrem_cvshort'" != "" {
		unw_defs
		capture confirm string variable `nw_nodename'
		if !_rc {
			mata: `__nwrem_rows' = rem_node_rows(`netobj'->get_nodenames(), st_sdata(., "`nw_nodename'"))
			mata: st_local("__nwrem_nf", strofreal(sum(`__nwrem_rows' :== 0)))
			mata: st_local("__nwrem_nd", strofreal(sum(`__nwrem_rows' :< 0)))
			if `__nwrem_nf' > 0 {
				mata: st_local("__nwrem_lab", select(`netobj'->get_nodenames(), (`__nwrem_rows' :== 0)')[1])
				capture mata: mata drop `__nwrem_rows'
				di as error "{p 0 0 2}`__nwrem_nf' actor(s) of `netname' (first: {bf:`__nwrem_lab'}) have no row in the current dataset (variable `nw_nodename'); covariates need one row per actor (see {help nwload}'s {bf:xvars} option).{p_end}"
				error 198
			}
			if `__nwrem_nd' > 0 {
				mata: st_local("__nwrem_lab", select(`netobj'->get_nodenames(), (`__nwrem_rows' :< 0)')[1])
				capture mata: mata drop `__nwrem_rows'
				di as error "{p 0 0 2}`__nwrem_nd' actor(s) of `netname' (first: {bf:`__nwrem_lab'}) have more than one row in the current dataset (variable `nw_nodename'); covariates need exactly one row per actor.{p_end}"
				error 198
			}
		}
		else {
			if _N != `nodes' {
				di as error "{p 0 0 2}the current dataset has `=_N' observations but `netname' has `nodes' actors and no node labels (variable `nw_nodename'); covariates need one row per actor, in actor order (see {help nwload}'s {bf:xvars} option).{p_end}"
				error 198
			}
			mata: `__nwrem_rows' = (1::`nodes')
		}
	}
	else {
		mata: `__nwrem_rows' = (1::`nodes')
	}
	mata: `__nwrem_CS' = J(0, `nodes', .)
	mata: `__nwrem_CR' = J(0, `nodes', .)
	mata: `__nwrem_CI' = J(0, `nodes', .)
	foreach __nwrem_cvset in "covsnd:CS" "covrec:CR" "covint:CI" {
		gettoken __nwrem_cv __nwrem_cvm : __nwrem_cvset, parse(":")
		local __nwrem_cvm = substr("`__nwrem_cvm'", 2, .)
		foreach __nwrem_var of local `__nwrem_cv' {
			mata: `__nwrem_`__nwrem_cvm'' = (`__nwrem_`__nwrem_cvm'' \ st_data(`__nwrem_rows', "`__nwrem_var'")')
			mata: st_local("__nwrem_nmiss", strofreal(missing(st_data(`__nwrem_rows', "`__nwrem_var'"))))
			if `__nwrem_nmiss' > 0 {
				capture mata: mata drop `__nwrem_rows' `__nwrem_CS' `__nwrem_CR' `__nwrem_CI'
				di as error "{p 0 0 2}`__nwrem_cv'(`__nwrem_var'): `__nwrem_nmiss' actor(s) of `netname' have a missing value; the covariate must be defined for every actor.{p_end}"
				error 416
			}
			local __nwrem_collabs "`__nwrem_collabs' `=substr("`__nwrem_cv'_`__nwrem_var'", 1, 32)'"
		}
	}
	mata: `__nwrem_entry' = J(0, 1, .)
	mata: `__nwrem_exit' = J(0, 1, .)
	if "`entry'`exit'" != "" {
		if "`entry'" != "" mata: `__nwrem_entry' = st_data(`__nwrem_rows', "`entry'")
		else mata: `__nwrem_entry' = J(`nodes', 1, .)
		if "`exit'" != "" mata: `__nwrem_exit' = st_data(`__nwrem_rows', "`exit'")
		else mata: `__nwrem_exit' = J(`nodes', 1, .)
	}
	// same(), difference() (absolute), signeddifference(), average(), minimum(), maximum(): pairwise covariates made from per-actor
	// variables (the dyad (j,k) of the sender j and the receiver k); they enter as columns of covevent
	tempname __nwrem_covevmat __nwrem_mask __nwrem_pv __nwrem_pa __nwrem_pb
	mata: `__nwrem_covevmat' = J(`nodes', 0, .)
	local __nwrem_shortlabs ""
	foreach __nwrem_sc in same difference signeddifference average minimum maximum {
		foreach __nwrem_var of local `__nwrem_sc' {
			mata: st_local("__nwrem_nmiss", strofreal(missing(st_data(`__nwrem_rows', "`__nwrem_var'"))))
			if `__nwrem_nmiss' > 0 {
				capture mata: mata drop `__nwrem_rows' `__nwrem_CS' `__nwrem_CR' `__nwrem_CI' `__nwrem_covevmat'
				di as error "{p 0 0 2}`__nwrem_sc'(`__nwrem_var'): `__nwrem_nmiss' actor(s) of `netname' have a missing value; the covariate must be defined for every actor.{p_end}"
				error 416
			}
			mata: `__nwrem_pv' = st_data(`__nwrem_rows', "`__nwrem_var'")
			mata: `__nwrem_pa' = `__nwrem_pv' * J(1, `nodes', 1)
			mata: `__nwrem_pb' = J(`nodes', 1, 1) * `__nwrem_pv''
			if "`__nwrem_sc'" == "same" mata: `__nwrem_covevmat' = (`__nwrem_covevmat', (`__nwrem_pa' :== `__nwrem_pb'))
			else if "`__nwrem_sc'" == "difference" mata: `__nwrem_covevmat' = (`__nwrem_covevmat', abs(`__nwrem_pa' - `__nwrem_pb'))
			else if "`__nwrem_sc'" == "signeddifference" mata: `__nwrem_covevmat' = (`__nwrem_covevmat', `__nwrem_pa' - `__nwrem_pb')
			else if "`__nwrem_sc'" == "average" mata: `__nwrem_covevmat' = (`__nwrem_covevmat', (`__nwrem_pa' + `__nwrem_pb') / 2)
			else if "`__nwrem_sc'" == "minimum" mata: `__nwrem_covevmat' = (`__nwrem_covevmat', (`__nwrem_pa' :< `__nwrem_pb') :* `__nwrem_pa' + (`__nwrem_pa' :>= `__nwrem_pb') :* `__nwrem_pb')
			else mata: `__nwrem_covevmat' = (`__nwrem_covevmat', (`__nwrem_pa' :> `__nwrem_pb') :* `__nwrem_pa' + (`__nwrem_pa' :<= `__nwrem_pb') :* `__nwrem_pb')
			capture mata: mata drop `__nwrem_pv' `__nwrem_pa' `__nwrem_pb'
			local __nwrem_shortlabs "`__nwrem_shortlabs' `=substr("`__nwrem_sc'_`__nwrem_var'", 1, 32)'"
		}
	}
	capture mata: mata drop `__nwrem_rows'

	// covevent() and riskset() reference ANOTHER already-loaded network (a pairwise, not per-actor, covariate) - resolved via
	// _nwsyntax exactly as nwergm's own edgecov()/hamming() do (nwergm.ado's dyadic-covariate block), using other() so its
	// locals (covevnetobj/covevnodes) don't clobber `netobj'/`nodes' from the primary network above.
	mata: `__nwrem_mask' = J(0, 0, .)
	foreach __nwrem_cvn of local covevent {
		_nwsyntax `__nwrem_cvn', max(1) other(covev)
		// a two-mode covariate network has missing cells between nodes of the same mode (core >= 3.6.0 rule: refused with error 6088)
		_nw2guard `__nwrem_cvn', cmd(nwrem covevent())
		if `covevnodes' != `nodes' {
			di as error "{p 0 0 2}covevent() network `__nwrem_cvn' has `covevnodes' actors but `netname' has `nodes' - covevent() requires the same actors as `netname'.{p_end}"
			error 198
		}
		tempname __nwrem_cm
		mata: `__nwrem_cm' = *(`covevnetobj'->get_matrix_mod(1,1))
		_nwrem_matchnote `netobj' `covevnetobj' `__nwrem_cm' `nodes', what(covevent(`__nwrem_cvn')) how(`__nwrem_cmatch') quiet(`nwxdiag')
		mata: `__nwrem_covevmat' = (`__nwrem_covevmat', `__nwrem_cm')
		capture mata: mata drop `__nwrem_cm'
		mata: st_local("__nwrem_covmiss", strofreal(missing(`__nwrem_covevmat'[., (cols(`__nwrem_covevmat') - `nodes' + 1)..cols(`__nwrem_covevmat')]) - missing(diagonal(`__nwrem_covevmat'[., (cols(`__nwrem_covevmat') - `nodes' + 1)..cols(`__nwrem_covevmat')]))))
		if `__nwrem_covmiss' > 0 {
			di as error "{p 0 0 2}covevent() network `__nwrem_cvn' has `__nwrem_covmiss' missing tie values; the covariate must be defined for every ordered pair of actors.{p_end}"
			error 416
		}
		local __nwrem_collabs "`__nwrem_collabs' `=substr("covevent_`__nwrem_cvn'", 1, 32)'"
	}
	if `"`riskset'"' != "" {
		_nwsyntax `riskset', max(1) other(covev)
		_nw2guard `riskset', cmd(nwrem riskset())
		if `covevnodes' != `nodes' {
			di as error "{p 0 0 2}riskset() network `riskset' has `covevnodes' actors but `netname' has `nodes' - riskset() requires the same actors as `netname'.{p_end}"
			error 198
		}
		mata: `__nwrem_mask' = *(`covevnetobj'->get_matrix_mod(1,1))
		_nwrem_matchnote `netobj' `covevnetobj' `__nwrem_mask' `nodes', what(riskset(`riskset')) how(`__nwrem_cmatch') quiet(`nwxdiag')
		mata: st_local("__nwrem_covmiss", strofreal(missing(`__nwrem_mask') - missing(diagonal(`__nwrem_mask'))))
		if `__nwrem_covmiss' > 0 {
			di as error "{p 0 0 2}riskset() network `riskset' has `__nwrem_covmiss' missing tie values; every ordered pair of actors must be 0 (cannot occur) or non-zero (can occur).{p_end}"
			error 416
		}
		mata: `__nwrem_mask' = (`__nwrem_mask' :!= 0)
	}

	// the coefficient labels, in the order of the parameters
	local __nwrem_labs ""
	foreach __nwrem_e of local __nwrem_effnames {
		if "``__nwrem_e''" == "" & !("`__nwrem_e'" == "covevent" & `"`__nwrem_cvshort'"' != "") continue
		if inlist("`__nwrem_e'", "covsnd", "covrec", "covint") {
			foreach __nwrem_var of local `__nwrem_e' {
				local __nwrem_labs "`__nwrem_labs' `=substr("`__nwrem_e'_`__nwrem_var'", 1, 32)'"
			}
		}
		else if "`__nwrem_e'" == "covevent" {
			foreach __nwrem_cvn of local covevent {
				local __nwrem_labs "`__nwrem_labs' `=substr("covevent_`__nwrem_cvn'", 1, 32)'"
			}
			local __nwrem_labs "`__nwrem_labs'`__nwrem_shortlabs'"
		}
		else if inlist("`__nwrem_e'", "fesnd", "ferec", "feint") {
			forvalues __nwrem_a = 2/`nodes' {
				local __nwrem_labs "`__nwrem_labs' `__nwrem_e'_`__nwrem_a'"
			}
		}
		else local __nwrem_labs "`__nwrem_labs' `__nwrem_e'"
	}
	local __nwrem_labs "`__nwrem_labs'`__nwrem_xlabs'"
	local __nwrem_collabs "`__nwrem_labs'"

	if `"`seed'"' != "" {
		set seed `seed'
	}

	tempname __nwrem_events
	mata: `__nwrem_events' = *(`netobj'->get_eventlist())
	mata: st_numscalar("__nwrem_nevents", rows(`__nwrem_events'))
	local nevents = __nwrem_nevents
	capture mata: mata drop REM_TYPM REM_TYPD REM_TYPV
	if `__nwrem_ntype' > 0 {
		frame `__nwrem_tfr': local __nwrem_tN = _N
		if `__nwrem_tN' != `nevents' {
			di as error "{p 0 0 2}type() needs one row per event: the dataset has `__nwrem_tN' observations and `netname' has `nevents' events (row i of the dataset is event i, in the order in which the events were given to nwset).{p_end}"
			error 198
		}
		frame `__nwrem_tfr': mata: REM_TYPC = rem_type_codes(st_data(., "`type'"))
		mata: `__nwrem_events' = (`__nwrem_events'[., 1..4], REM_TYPC)
		capture mata: mata drop REM_TYPC
		mata: REM_TYPM = (`__nwrem_ntype', 0, ("`fetype'" != ""))
		mata: REM_TYPD = (`__nwrem_tdesc')
		mata: REM_TYPV = (`=subinstr("`__nwrem_tlev'", " ", ",", .)')
	}
	else mata: REM_TYPM = J(1, 0, .)
	scalar drop __nwrem_nevents

	// events whose sender or receiver is not an actor of the network (a missing or unmatched id; actor index 0) or
	// that have no time cannot be placed in the event sequence: refuse them
	mata: st_local("__nwrem_bad0", strofreal(sum((`__nwrem_events'[., 1] :< 1) :| (`__nwrem_events'[., 2] :< 1) :| missing(`__nwrem_events'[., 1]) :| missing(`__nwrem_events'[., 2]))))
	mata: st_local("__nwrem_badt", strofreal(missing(`__nwrem_events'[., 3])))
	if `__nwrem_bad0' > 0 | `__nwrem_badt' > 0 {
		capture mata: mata drop `__nwrem_events' `__nwrem_CS' `__nwrem_CR' `__nwrem_CI' `__nwrem_covevmat' `__nwrem_mask' `__nwrem_entry' `__nwrem_exit'
		if `__nwrem_bad0' > 0 {
			di as error "{p 0 0 2}`__nwrem_bad0' event(s) of `netname' have a sender or receiver that is not an actor of the network (a missing actor id, or an id that does not match a node label); drop these events before {cmd:nwset}.{p_end}"
		}
		if `__nwrem_badt' > 0 {
			di as error "{p 0 0 2}`__nwrem_badt' event(s) of `netname' have a missing event time; drop these events before {cmd:nwset}.{p_end}"
		}
		error 416
	}

	if `nevents' < 2 {
		capture mata: mata drop `__nwrem_events' `__nwrem_CS' `__nwrem_CR' `__nwrem_CI' `__nwrem_covevmat' `__nwrem_mask' `__nwrem_entry' `__nwrem_exit'
		di as error "nwrem needs at least 2 events to fit a model; `netname' has `nevents'."
		error 2001
	}
	if `__nwrem_cond' >= `nevents' {
		capture mata: mata drop `__nwrem_events' `__nwrem_CS' `__nwrem_CR' `__nwrem_CI' `__nwrem_covevmat' `__nwrem_mask' `__nwrem_entry' `__nwrem_exit'
		di as error "condition() must be smaller than the number of events (`nevents')."
		error 198
	}

	// Hidden option nwxdiag(#): used by estat (nwrem_estat.ado) to re-run the data preparation of this fit and evaluate the
	// diagnostics at the stored coefficients (matrix __nwrem_dgb) instead of fitting; # is the size of the top-k set. The results
	// are left in the matrices __nwrem_dgdg, __nwrem_dgact and the scalars __nwrem_dgfinal, __nwrem_dgncond; e() is not touched.
	mata: `__nwrem_extset'
	capture mata: mata drop REM_TVA REM_TVT REM_TVV REM_TIE REM_UM REM_INT
	if `"`__nwrem_tvvars'"' != "" {
		unw_defs
		foreach __nwrem_xv of local __nwrem_tvvars {
			quietly count if missing(`__nwrem_xv')
			if r(N) > 0 {
				di as error "{p 0 0 2}the time-varying covariate `__nwrem_xv' has `r(N)' missing value(s); every row needs a value.{p_end}"
				error 416
			}
		}
		quietly count if missing(`tvtime') | missing(`tvid')
		if r(N) > 0 {
			di as error "{p 0 0 2}tvid() and tvtime() have `r(N)' missing value(s).{p_end}"
			error 416
		}
		capture noisily mata: REM_TVA = rem_tv_actor(`netobj'->get_nodenames(), "`tvid'")
		if _rc {
			capture mata: mata drop REM_TVA
			exit 198
		}
		mata: REM_TVT = st_data(., "`tvtime'")
		mata: REM_TVV = st_data(., "`__nwrem_tvvars'")
	}
	if `__nwrem_nx' > 0 | `__nwrem_sampn' > 0 | `__nwrem_aom' > 0 | `__nwrem_undir' {
		if `__nwrem_nx' == 0 {
			local __nwrem_extset "REM_EXT = (0, 0, 0, J(1, 96, 0), 0, 0, `__nwrem_sampn', `__nwrem_sampseed', `__nwrem_aom', `__nwrem_undir')"
			mata: `__nwrem_extset'
		}
	}
	capture mata: mata drop REM_TIE REM_UM REM_INT
	if "`__nwrem_intord'" != "" mata: REM_INT = (`__nwrem_intord')
	else mata: REM_INT = J(1, 0, .)
	if `"`__nwrem_tiecov'"' != "" {
		foreach __nwrem_xv of varlist `tieid1' `tieid2' `tietime' `__nwrem_tiecov' {
			quietly count if missing(`__nwrem_xv')
			if r(N) > 0 {
				di as error "{p 0 0 2}tieid1(), tieid2(), tietime() and tiecov() have missing values in `__nwrem_xv'.{p_end}"
				error 416
			}
		}
		capture noisily mata: REM_TIE = (rem_tv_actor(`netobj'->get_nodenames(), "`tieid1'"), rem_tv_actor(`netobj'->get_nodenames(), "`tieid2'"), st_data(., "`tietime'"), st_data(., "`__nwrem_tiecov'"))
		if _rc exit 198
	}
	if `"`__nwrem_userm'"' != "" {
		local __nwrem_ucat ""
		foreach __nwrem_xv of local __nwrem_userm {
			capture mata: _tmpum = `__nwrem_xv'
			if _rc {
				di as error "{p 0 0 2}userstat(): the Mata matrix {bf:`__nwrem_xv'} does not exist.{p_end}"
				error 3499
			}
			local __nwrem_ucat "`__nwrem_ucat'`=cond("`__nwrem_ucat'" == "", "", ",")'`__nwrem_xv'"
		}
		capture mata: mata drop _tmpum
		mata: REM_UM = (`__nwrem_ucat')
	}
	if `"`nwxdiag'"' != "" {
		local __nwrem_frame = c(frame)
		capture noisily mata: RemDiag(`__nwrem_events', `nodes', (`__nwrem_active'), `__nwrem_CS', `__nwrem_CR', `__nwrem_CI', `__nwrem_covevmat', `__nwrem_mask', `__nwrem_entry', `__nwrem_exit', (`__nwrem_interval', `__nwrem_cond', `__nwrem_start', `__nwrem_end', 0, 0, 100, 4), st_matrix("__nwrem_dgb"), `nwxdiag', "__nwrem_dg")
		local __nwrem_rc = _rc
		if "`c(frame)'" != "`__nwrem_frame'" quietly frame change `__nwrem_frame'
		capture frame drop __nwrem_native
		capture mata: mata drop `__nwrem_events' `__nwrem_CS' `__nwrem_CR' `__nwrem_CI' `__nwrem_covevmat' `__nwrem_mask' `__nwrem_entry' `__nwrem_exit'
		capture mata: REM_EXT = J(1, 0, .)
	capture mata: REM_TYPM = J(1, 0, .)
	capture mata: mata drop REM_TYPD REM_TYPV
		capture mata: mata drop REM_TVA REM_TVT REM_TVV REM_TIE REM_UM REM_INT
		exit `__nwrem_rc'
	}
	if `"`nwxsim'"' != "" {
		local __nwrem_frame = c(frame)
		capture noisily mata: RemSim(`__nwrem_events', `nodes', (`__nwrem_active'), `__nwrem_CS', `__nwrem_CR', `__nwrem_CI', `__nwrem_covevmat', `__nwrem_mask', `__nwrem_entry', `__nwrem_exit', (`__nwrem_interval', `__nwrem_cond', `__nwrem_start', `__nwrem_end', 0, 0, 100, 4), st_matrix("__nwrem_dgb"), (`nwxsim'), `netobj'->get_nodenames(), "__nwrem_sm")
		local __nwrem_rc = _rc
		if "`c(frame)'" != "`__nwrem_frame'" quietly frame change `__nwrem_frame'
		capture frame drop __nwrem_native
		capture mata: mata drop `__nwrem_events' `__nwrem_CS' `__nwrem_CR' `__nwrem_CI' `__nwrem_covevmat' `__nwrem_mask' `__nwrem_entry' `__nwrem_exit'
		capture mata: REM_EXT = J(1, 0, .)
	capture mata: REM_TYPM = J(1, 0, .)
	capture mata: mata drop REM_TYPD REM_TYPV
		capture mata: mata drop REM_TVA REM_TVT REM_TVV REM_TIE REM_UM REM_INT
		exit `__nwrem_rc'
	}

	// the fit runs in the compiled plugin (it writes the model into the frame __nwrem_native and leaves the current frame
	// as it was); an error inside the fit must not leave that frame behind
	local __nwrem_frame = c(frame)
	local __nwrem_bseed = 1
	if `"`seed'"' != "" capture local __nwrem_bseed = real("`seed'")
	if missing(`__nwrem_bseed') local __nwrem_bseed = 1
	if `__nwrem_bayes' > 0 mata: REM_BAYES = (`__nwrem_bayes', `draws', `burnin', `thin', `__nwrem_bseed')
	else mata: REM_BAYES = J(1, 0, .)
	capture noisily mata: RemFitX(`__nwrem_events', `nodes', (`__nwrem_active'), `__nwrem_CS', `__nwrem_CR', `__nwrem_CI', `__nwrem_covevmat', `__nwrem_mask', `__nwrem_entry', `__nwrem_exit', (`__nwrem_interval', `__nwrem_cond', `__nwrem_start', `__nwrem_end', `__nwrem_prior', `__nwrem_pmean', `__nwrem_pscale', `__nwrem_pdf'), "__nwrem_")
	local __nwrem_rc = _rc
	if "`c(frame)'" != "`__nwrem_frame'" quietly frame change `__nwrem_frame'
	capture frame drop __nwrem_native
	capture mata: mata drop `__nwrem_events' `__nwrem_CS' `__nwrem_CR' `__nwrem_CI' `__nwrem_covevmat' `__nwrem_mask' `__nwrem_entry' `__nwrem_exit'
	capture mata: REM_EXT = J(1, 0, .)
	capture mata: REM_TYPM = J(1, 0, .)
	capture mata: mata drop REM_TYPD REM_TYPV
	capture mata: REM_BAYES = J(1, 0, .)
	capture mata: mata drop REM_TVA REM_TVT REM_TVV REM_TIE REM_UM REM_INT
	if `__nwrem_rc' {
		capture matrix drop __nwrem_b
		capture matrix drop __nwrem_V
		capture scalar drop __nwrem_ll
		capture scalar drop __nwrem_ll0
		capture scalar drop __nwrem_df
		exit `__nwrem_rc'
	}

	tempname b V
	matrix `b' = __nwrem_b
	matrix `V' = __nwrem_V
	matrix colnames `b' = `__nwrem_collabs'
	matrix colnames `V' = `__nwrem_collabs'
	matrix rownames `V' = `__nwrem_collabs'
	local __nwrem_ll = __nwrem_ll
	local __nwrem_ll0 = __nwrem_ll0
	local __nwrem_df = __nwrem_df
	matrix drop __nwrem_b __nwrem_V
	scalar drop __nwrem_ll __nwrem_ll0 __nwrem_df

	// the number of events that enter the likelihood (conditioned events only build the history)
	local __nwrem_meff = `nevents' - `__nwrem_cond'
	local __nwrem_kpar = colsof(`b')
	local __nwrem_dev = -2 * `__nwrem_ll'

	ereturn post `b' `V', obs(`nevents')
	ereturn local cmd "nwrem"
	ereturn local cmdline `"nwrem `0'"'
	ereturn local estat_cmd "nwrem_estat"
	if `"`covevent'`riskset'"' != "" ereturn local covmatch "`__nwrem_cmatch'"
	ereturn local version "1.9.4"
	if `__nwrem_interval' local __nwrem_lik "waiting-time likelihood"
	else local __nwrem_lik "ordinal partial likelihood"
	if `__nwrem_bayes' == 1 local __nwrem_meth "Bayesian, posterior mean of `draws' MCMC draws"
	else if `__nwrem_bayes' == 2 local __nwrem_meth "Bayesian, posterior mean of `draws' SIR draws"
	else if `__nwrem_prior' local __nwrem_meth "posterior mode"
	else local __nwrem_meth "MLE"
	if `__nwrem_aom' > 0 {
		ereturn local title "Actor-oriented relational event model, `actor' stage (`__nwrem_lik', `__nwrem_meth')"
		ereturn local actor "`actor'"
	}
	else if `__nwrem_undir' {
		ereturn local title "Relational event model for undirected events (`__nwrem_lik', `__nwrem_meth')"
		ereturn local undirected "1"
	}
	else ereturn local title "Relational event model (`__nwrem_lik', `__nwrem_meth')"
	ereturn local lik = cond(`__nwrem_interval', "interval", "ordinal")
	ereturn local depvar "`netname'"
	ereturn scalar N = `nevents'
	ereturn scalar nodes = `nodes'
	ereturn scalar ll = `__nwrem_ll'
	ereturn scalar deviance = `__nwrem_dev'
	if !missing(`__nwrem_ll0') {
		ereturn scalar ll_0 = `__nwrem_ll0'
	}
	ereturn scalar df_m = `__nwrem_df'
	ereturn scalar N_cond = `__nwrem_cond'
	if `__nwrem_sampn' > 0 {
		ereturn scalar sampnum = `__nwrem_sampn'
		ereturn scalar sampseed = `__nwrem_sampseed'
		ereturn local sampling "case-control"
	}
	ereturn scalar aic = `__nwrem_dev' + 2 * `__nwrem_df'
	local __nwrem_meff2 = `__nwrem_meff' - `__nwrem_interval'
	if `__nwrem_meff2' - `__nwrem_df' - 1 > 0 {
		ereturn scalar aicc = e(aic) + 2 * `__nwrem_df' * (`__nwrem_df' + 1) / (`__nwrem_meff2' - `__nwrem_df' - 1)
	}
	if `__nwrem_meff2' > 0 {
		ereturn scalar bic = `__nwrem_dev' + `__nwrem_df' * ln(`__nwrem_meff2')
	}
	if `__nwrem_interval' {
		ereturn scalar starttime = `__nwrem_start'
		if !missing(`__nwrem_end') ereturn scalar endtime = `__nwrem_end'
	}
	if `__nwrem_bayes' > 0 {
		tempname bdr bci
		matrix `bdr' = __nwrem_draws
		matrix `bci' = __nwrem_ci
		matrix colnames `bdr' = `__nwrem_collabs'
		matrix colnames `bci' = `__nwrem_collabs'
		matrix rownames `bci' = lower upper
		ereturn matrix draws = `bdr'
		ereturn matrix ci_post = `bci'
		ereturn scalar accept = __nwrem_acc
		ereturn scalar ess = __nwrem_ess
		ereturn local bayes "`bayes'"
		capture matrix drop __nwrem_draws __nwrem_ci
		capture scalar drop __nwrem_acc __nwrem_ess
	}
	if `__nwrem_prior' {
		ereturn scalar priormean = `__nwrem_pmean'
		ereturn scalar priorscale = `__nwrem_pscale'
		ereturn scalar priordf = `__nwrem_pdf'
	}

	// effects without a usable standard error: exactly collinear with other effects in the model (for example the
	// total-degree share ntdegsnd = (nodsnd + nidsnd)/2), or not identified by the data
	// copies of e(b) and e(V): a caller under version 15 or older refuses colsof(e(b)) and el(e(V),...) (r(509))
	local __nwrem_bad ""
	tempname __nwrem_eb __nwrem_eV
	matrix `__nwrem_eb' = e(b)
	matrix `__nwrem_eV' = e(V)
	local __nwrem_k = colsof(`__nwrem_eb')
	forvalues __nwrem_j = 1/`__nwrem_k' {
		local __nwrem_v = el(`__nwrem_eV', `__nwrem_j', `__nwrem_j')
		if missing(`__nwrem_v') | `__nwrem_v' <= 0 {
			local __nwrem_bad "`__nwrem_bad' `: word `__nwrem_j' of `__nwrem_collabs''"
		}
		else if sqrt(`__nwrem_v') > 100 {
			local __nwrem_bad "`__nwrem_bad' `: word `__nwrem_j' of `__nwrem_collabs''"
		}
	}
	ereturn local unidentified "`=trim("`__nwrem_bad'")'"
	_nwrem_display, `__tabopts'
end

capture program drop _nwrem_display
program _nwrem_display
	syntax [, *]
	di as text "{hline 60}"
	di as text "`e(title)'"
	di as text "Network: " as result "`e(depvar)'" _col(40) as text "Actors: " as result e(nodes)
	di as text "Events: " as result e(N) _col(40) as text "Log likelihood: " as result %9.4f e(ll)
	if "`e(sampling)'" != "" di as text "Case-control sampling: " as result e(sampnum) as text " non-events per event, seed " as result e(sampseed) _col(40) as text "(log likelihood and ic are for the sampled sets)"
	di as text "{hline 60}"
	_nwrem_tabopts __t, `options'
	ereturn display, `__t'
	if "`e(unidentified)'" != "" {
		di as text "{p 0 6 2}Note: no usable standard error for " as result "`e(unidentified)'" as text ".{p_end}"
		di as text "{p 6 6 2}These effects are not identified: typically an effect is an exact function of others in the model"   ///
			" (the total-degree share ntdegsnd is half the sum of nodsnd and nidsnd). Its estimate is arbitrary;"   ///
			" drop one of the effects.{p_end}"
	}
end

// the options of ereturn display for the coefficient table. The coefficient names are shown in full: the
// confidence intervals are left out (noci) at a linesize below 100, where names of up to 32 characters do not fit next
// to them. ci, or level(#) given explicitly, shows the intervals (long names are then cut, e.g. nodematch_o~e); noci,
// nopvalues, cformat() and the other display options of Stata's estimation commands are passed on. With check, only
// the options are checked (before a fit).
// Use: _nwrem_tabopts <local> [check] [, options]; the options for ereturn display are returned in <local>.
capture program drop _nwrem_tabopts
program _nwrem_tabopts
	version 14
	gettoken __mac 0 : 0, parse(" ,")
	gettoken __chk : 0, parse(" ,")
	if `"`__chk'"' == "check" gettoken __chk 0 : 0, parse(" ,")
	else local __chk
	syntax [, Level(string) *]
	local __lev `"`level'"'
	// ci is picked out by hand: declared to syntax, ci would also take noci (as its negation)
	local ci
	local __rest
	while `"`options'"' != "" {
		gettoken __o options : options, bind
		if strlower(`"`__o'"') == "ci" local ci ci
		else local __rest `"`__rest' `__o'"'
	}
	_get_diopts __di, `__rest'
	local __noci : list posof "noci" in __di
	local __nopv : list posof "nopvalues" in __di
	if "`ci'" != "" & `__noci' {
		di as err "only one of options ci or noci is allowed"
		exit 198
	}
	local __show = ("`ci'" != "" | `"`__lev'"' != "")
	if `"`__lev'"' != "" {
		local 0 , level(`__lev')
		syntax [, Level(cilevel)]
		local __lev `level'
	}
	else local __lev = c(level)
	if "`__chk'" != "" exit
	local __add
	if !`__show' & !`__noci' & !`__nopv' {
		// full names: at a linesize below 100 (or with lstretch off) the names of up to 32 characters do not fit next
		// to the intervals; from 100 on both fit
		if c(linesize) < 100 | c(lstretch) == "off" | `: list posof "nolstretch" in __di' local __add noci
	}
	c_local `__mac' `"level(`__lev') `__di' `__add'"'
end

// Matches a pairwise network (covevent(), riskset()) to the event network and says how it was done. Use:
// _nwrem_matchnote <event netobj> <other netobj> <mata matrix name (reordered in place)> <nodes>, what() how(position|label) [quiet()].
// position: row i of the matrix is actor i of the event network; the note says whether the node labels agree. label: the matrix is
// reordered so that its row and column for each actor are those of the node with the same label (r(459) if the label sets differ or
// a label occurs twice).
capture program drop _nwrem_matchnote
program _nwrem_matchnote
	version 14
	args evobj otobj mat nodes
	syntax [anything] , WHAT(string) HOW(string) [QUIET(string)]
	tempname A B P
	mata: `A' = colshape(`evobj'->get_nodenames(), 1)
	mata: `B' = colshape(`otobj'->get_nodenames(), 1)
	mata: st_local("__same", strofreal(rows(`A') == rows(`B') & all(`A' :== `B')))
	mata: st_local("__sameset", strofreal(rows(`A') == rows(`B') & all(sort(`A', 1) :== sort(`B', 1))))
	mata: st_local("__dupe", strofreal(rows(uniqrows(`A')) < rows(`A') | rows(uniqrows(`B')) < rows(`B')))
	if "`how'" == "label" {
		if !`__sameset' | `__dupe' {
			capture mata: mata drop `A' `B'
			if `__dupe' di as error "{p 0 0 2}`what': matching by label needs every node label to occur once in both networks.{p_end}"
			else di as error "{p 0 0 2}`what': the node labels of the network differ from those of the event network, so it cannot be matched by label (use {bf:covmatch(position)} if the actors are in the same order).{p_end}"
			error 459
		}
		mata: `P' = J(rows(`A'), 1, .); `P'[order(`A', 1)] = order(`B', 1); `mat' = `mat'[`P', `P']
		if "`quiet'" == "" di as text "{p 0 6 2}Note: `what' matched to the event network by label.{p_end}"
	}
	else if "`quiet'" == "" {
		if `__same' di as text "{p 0 6 2}Note: `what' matched to the event network by position (labels agree).{p_end}"
		else if `__sameset' & !`__dupe' di as error "{p 0 6 2}Warning: `what' matched to the event network by position, but the node labels are in a DIFFERENT ORDER: position matching is probably wrong; use {bf:covmatch(label)}.{p_end}"
		else di as error "{p 0 6 2}Warning: `what' matched to the event network by position (labels DIFFER: position matching may be wrong; use {bf:covmatch(label)} if the labels identify the same actors).{p_end}"
	}
	capture mata: mata drop `A' `B' `P'
end
