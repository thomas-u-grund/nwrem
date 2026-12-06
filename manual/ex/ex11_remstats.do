do setup.doh
do buildnet.doh
quietly nwwebuse manufacturing, nwclear
quietly keep if t < 5
* the 12 most active employees (senders and receivers together) and the e-mails among them
preserve
quietly contract sender, freq(ns)
rename sender actor
tempfile osend
quietly save `osend'
restore
preserve
quietly contract receiver, freq(nr)
rename receiver actor
quietly merge 1:1 actor using `osend', nogenerate
quietly replace ns = 0 if ns == .
quietly replace nr = 0 if nr == .
gen tot = ns + nr
gsort -tot actor
quietly keep in 1/12
quietly levelsof actor, local(top) clean
global allact "`top'"
restore
quietly gen byte ok = 0
quietly gen byte ok2 = 0
foreach x of local top {
    quietly replace ok = ok + (sender == "`x'")
    quietly replace ok2 = ok2 + (receiver == "`x'")
}
quietly keep if ok & ok2
gen byte type = 1 + (mod(t, 1) >= .5)
frame copy default evt
nwbuild core12
*# rs_effects
nwrem core12, inertia reciprocity outdegsender indegreceiver condition(1)
*# rs_memory
nwrem core12, inertia reciprocity memory(window) memvalue(1) condition(1)
*# rs_decay
nwrem core12, inertia reciprocity memory(decay) memvalue(0.5) condition(1)
*# rs_scaling
nwrem core12, inertia reciprocity outdegsender scaling(prop) condition(1)
*# rs_scaling2
nwrem core12, inertia outdegsender scaling(inertia=prop outdegsender=std) condition(1)
*# rs_inter
nwrem core12, inertia reciprocity interactions(inertia*reciprocity) condition(1)
*# rs_interval
nwrem core12, baseline inertia reciprocity interval condition(1)
*# rs_types
frame evt: tabulate type
nwrem core12, type(type) typeframe(evt) fetype inertia reciprocity condition(1)
*# rs_types2
nwrem core12, type(type) typeframe(evt) fetype inertia considertype(separate) condition(1)
*# rs_types3
nwrem core12, type(type) typeframe(evt) fetype inertia reciprocity considertype(inertia=interact) condition(1)
*# rs_sampnum
nwrem core12, inertia reciprocity sampnum(20) seed(1) condition(1)
*# rs_actor
nwrem core12, actor(sender) outdegsender indegsender condition(1)
nwrem core12, actor(receiver) inertia reciprocity condition(1)
*# rs_undir
nwrem core12, undirected inertia degreemin degreemax condition(1)
*# rs_bayes
nwrem core12, inertia reciprocity condition(1) bayes(sir) draws(1000) seed(7)
*# rs_resid
nwrem core12, inertia reciprocity outdegsender condition(1)
estat residuals, noplot
*# rs_sim
estat simulate, nsim(5) nstart(1) seed(3) frame(sim)
frame sim: summarize time
frame sim: tabulate rep
*# end
