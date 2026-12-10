# nwrem

<!--version-->**Version 1.9.4** (released 10 December 2026)<!--/version-->

Relational event models (REM) for Stata, written from Butts (2008) and cross-checked with the R package `relevent`. Part of the [nwcommands](https://nwcommands.org) family of Stata packages for network analysis.

## What it does

`nwrem` fits relational event models to a sequence of timed events between actors (who sent what to whom, and when). At each event the model asks which of all possible ordered pairs was going to interact, and estimates which effects make the observed pair more likely than the others. The events are declared as an event network with `nwset ..., eventtime()`.

- Effects: degrees, inertia, reciprocity of receipt, recency, covariates of actors and pairs, triadic and shared-partner effects, fixed effects and participation shifts; the statistics of the R package `remstats`; each with `memory()` and `scaling()`.
- Ordinal partial likelihood or, with `interval`, the waiting-time likelihood; maximum likelihood or Bayesian estimation (`bayes(mcmc)`, `bayes(sir)`).
- Restricted risk sets (dyads that cannot occur, actors that enter and leave), case-control sampling, typed and undirected events, time-varying covariates, user statistics.
- Postestimation: `estat residuals`, `estat simulate`, `estat rank`, `estat actors`, `estat time`.
- The likelihood, gradient and exact Hessian are evaluated in a native plugin.

## Install

Install the core package first, then nwrem (Stata 17 or later; Stata/BE is enough):

```stata
. net install nwcommands, from(https://nwcommands.org/net/) replace
. net install nwrem, from(https://raw.githubusercontent.com/thomas-u-grund/nwrem/main/) replace
```

`nwrem` needs nwcommands (core) version 3.52.0 or later. `nwinstall, modelpkg(nwrem)` installs it from within the core, and `nwinstall, everything` installs the core and all seven model packages. For a given release, point `from()` at its tag, for example `from(https://raw.githubusercontent.com/thomas-u-grund/nwrem/vX.Y.Z/)` (the tags are listed under Releases). `nwrem version` shows the package, core and plugin versions. The package ships compiled plugins for macOS, Linux and Windows, with the C source in `native/`; if a plugin or the Mata library does not load in your Stata, `nwinstall, buildplugin(nwrem)` and `nwinstall, buildmata(nwrem)` rebuild them.

## Example

Emails in a manufacturing company (Michalski 2020, CC0; shipped with the core): the first five days of the log. Do busy senders and popular receivers keep their roles? Do people write to those they wrote to before, or who wrote to them?

```stata
. nwwebuse manufacturing, nwclear
. keep if t < 5
. nwset sender receiver, directed eventtime(t) name(mail)
. nwrem mail, nodsnd nidrec
. nwrem mail, frpsndsnd frrecsnd
```

```
------------------------------------------------------------
Relational event model (ordinal partial likelihood, MLE)
Network: mail                          Actors: 102
Events: 631                            Log likelihood: -5.39e+03
------------------------------------------------------------
-----------------------------------------------------
        mail | Coefficient  Std. err.      z    P>|z|
-------------+---------------------------------------
   frpsndsnd |   2.770691   .1881698    14.72   0.000
    frrecsnd |    3.06249   .1773233    17.27   0.000
-----------------------------------------------------
```

(Output of the second fit; the first, with the activity effects, gives log likelihood -5.65e+03.) Only the 102 employees who appear in these five days are actors here; the website tutorial adds the others as isolates.

## Compared with relevent

`nwrem` follows `relevent` 1.2-1 and is not a replacement for it. Coefficients and log likelihoods are compared with `rem.dyad()` on identical simulated event sequences; the results agree with the exact maximum, computed from the same statistics, to at least five digits. The shared out-partner statistic `ospsnd` is the intended symmetric statistic, not the asymmetric one of relevent 1.2-1. The statistics, likelihoods and estimators of `remstats` 4.1.0 and `remstimate` 3.1.0 are checked against maximum likelihood on the same statistics. Not implemented: the HMC sampler of remstimate (`nwrem` uses random-walk Metropolis and SIR); typed events cannot be combined with the effects of `relevent` or with `actor()`. In the speed comparison on simulated streams of 200 to 20,000 events, `nwrem` was faster than `relevent` in every cell in which both finished; the [speed page](https://nwcommands.org/nwrem/speed/) has the method and the times. The page [nwrem and relevent](https://nwcommands.org/nwrem/r-relevent/) is a guide for relevent users.

## Documentation

- Manual (PDF with the worked examples): `manual/nwrem_manual.pdf` in this repository, and archived at Zenodo, <https://doi.org/10.5281/zenodo.24398012>.
- Help in Stata: `help nwrem` once installed.
- Website: <https://nwcommands.org/nwrem/> (what it is, install, tutorials, how to cite)
- Tutorials: <https://nwcommands.org/tutorials/nwrem/>
- The nwcommands family of packages: <https://nwcommands.org> and the core repository <https://github.com/thomas-u-grund/nwcommands>.

## How to cite

See `CITATION.cff` (GitHub shows a "Cite this repository" box). Cite the manual by its all-versions DOI, <https://doi.org/10.5281/zenodo.24398012>, together with the package version printed by `nwrem version`.

## Tests

The tests are Stata do-files in `cscripts/`. Point `NWCORE` at a checkout or installed copy of the core package (the directory with `unw_core.do`) and run from the root of this repository:

    NWCORE=/path/to/nwcommands cscripts/run_tests.sh

Each test runs in its own Stata process (`-e`); the runner prints the number of `PASS` lines and any Stata error per test. Comparisons with the R package `relevent` are in `dev/`.

## Contributing and issues

Bug reports, questions and suggestions are welcome as [GitHub issues](https://github.com/thomas-u-grund/nwrem/issues). Please include the output of `nwrem version` and a small example that reproduces the problem.

## License and author

GNU General Public License, version 3 (see `LICENSE`; `NOTICE.md` says what the package is derived from). Author: Thomas U. Grund, RWTH Aachen University, <https://www.grund.co.uk>.
