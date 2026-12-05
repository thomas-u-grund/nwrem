/*
 * Copyright (C) 2026 Thomas U. Grund
 * This file is part of nwrem, a Stata package derived from the R package 'relevent' (Carter T. Butts; GPL (>= 2)).
 * nwrem is free software: you can redistribute it and/or modify it under the terms of the GNU General
 * Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
 * that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
 * or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
 */
/*
	rem_sim.c -- native (C) log likelihood, gradient and Hessian of the relational event model of nwrem (Butts 2008): the
	ordinal partial likelihood and the waiting-time (interval) likelihood, for the effects listed below.

	Every fit of nwrem runs here: Stata's Mata drives the outer loop (a damped Newton iteration on the exact Hessian, with
	optimize() as the fall-back) and calls this plugin once per evaluation at a given theta. The plugin carries no state between
	calls. The model (events, covariates, risk set) is written ONCE per fit as a block of numbers into the first variable of a
	frame (the "blob", layout below); each call passes the length of the blob, the parameter count and theta in the argument
	string and gets the result in the second variable.

	Argument string: "<code> <L> <todo> <P> <theta_1> ... <theta_P>"
	  code 20  evaluate (fast evaluator; when it gives up, the dense one)
	  code 21  evaluate with the dense evaluator only (tests)
	  code 22  evaluate with the fast evaluator only; log likelihood missing when it gives up (tests)
	  code 30  collinearity check: all parameters of the model (the drop mask of the blob is ignored), theta = 0, Hessian and
	           uncentred second moments
	  code 40  diagnostics (nwrem's estat rank / actors / time): dense evaluation at theta; the argument "todo" is k, the size of
           the top-k set of the hit measure. Result: row 1 = log likelihood; then 6 values per event (the last row set is the
           final interval): strictly more likely dyads than the observed one, tied dyads (observed one included), risk set
           size, log probability of the observed dyad, rate integral dt * sum of the rates (interval likelihood), probability
           mass of the k most likely dyads; then n expected sender counts and n expected receiver counts (ordinal: summed
           probabilities; interval: summed rate integrals). Conditioned events are missing.
  code 98  report the diagnostics level (1 = code 40 exists); older plugins stop with "unknown algorithm code"
  code 99  report the protocol number (row 1 of variable 2)
	Result (variable 2): row 1 = log likelihood (missing when no evaluator gives a finite value), rows 2..P+1 = gradient,
	then the P x P Hessian by rows (todo = 2), then P values E[X_p^2] summed over the events (used by code 30), then a flag
	(0 = fast evaluator, 1 = dense evaluator) in the last row of the result block: row 2 + P + P*P + P.

	Blob (doubles; L = total length):
	  [0] protocol  [1] n (actors)  [2] m (events)  [3] likelihood (0 ordinal, 1 interval)  [4] conditioned events k  [5] length
	  of the final (censored) interval  [6..9] number of columns of covsnd, covrec, covint, covevent  [10] a risk set mask
	  follows  [11] actor windows follow  [12] a drop mask follows  [13..15] reserved  [16..16+NEFF) active flags of the effects
	  (HDR = 48 numbers),
	  then the events: m rows of (sender, receiver, time since the previous event), 1-based actors, sorted by time (the caller
	  sorts; the order of events with equal time is the order in which they are listed; the third column is used by the interval
	  likelihood only),
	  then covsnd, covrec, covint (n values per column) and covevent (an n x n matrix per column), then (when flagged) the risk
	  set mask (n x n, 0 = the dyad cannot occur), the actor windows (first and last event number, 1-based, at which an actor
	  is in the risk set; event number m+1 is the end of the observation) and the drop mask (one flag per parameter of the
	  full model: 1 = the parameter is left out of the model).

	The effects, in this order (this is also the order of theta; the covariate effects 9 to 12 and the fixed effects 19 to 21
	have several parameters, in the order of their columns / of the actors 2..n):
	   1 nodsnd 2 nidrec 3 nidsnd 4 nodrec 5 ntdegsnd 6 ntdegrec 7 frpsndsnd 8 frrecsnd 9 covsnd 10 covrec 11 covint
	  12 covevent 13 rsndsnd 14 rrecsnd 15 otpsnd 16 itpsnd 17 ospsnd 18 ispsnd 19 fesnd 20 ferec 21 feint
	  22 psabba 23 psabby 24 psabxa 25 psabxb 26 psabxy 27 psabay
	with the statistics of R's relevent (cscripts/ref_rem_mata.do holds the Mata reference of effects 1 to 14, the tests of the
	others compare with relevent itself). The one exception is ospsnd: relevent (1.2-1) adds the shared out-partners of a pair
	twice to the first actor of the pair and never to the second; the plugin uses the symmetric statistic documented there.

	The log rate of the dyad (j,k), j != k, at an event is the sum over the effects of theta_e X_e(j,k). The ordinal likelihood is
	the softmax probability of the observed dyad over the dyads of the risk set; the interval likelihood is the sum over the
	events of  log rate(observed) - dt * sum of the rates of the risk set  plus the survival term of the final interval.
	Every statistic is a sum X_e(j,k) = U_e[j] + W_e[k] + S_e(j,k) of a part of the sender, a part of the receiver and a sparse
	dyadic part S that is non-zero only for dyads in contact so far (frpsndsnd, frrecsnd, rsndsnd, rrecsnd, the triadic effects),
	for non-zero cells of covevent, or for the dyads of the previous event (participation shifts). The normaliser is then
	Z = (sum_j e^a_j)(sum_k e^b_k) minus the diagonal, plus a correction over the sparse dyads only: O(n + number of dyads in
	contact) per event instead of O(n^2). Dyads that are not in the risk set (the mask) are sparse dyads whose weight is zero.
	The sums that leave out the diagonal are formed from prefix and suffix sums (no cancellation). The fast evaluator gives up
	(and the dense O(n^2) evaluator with one global shift is used) when exp() overflows, a normaliser underflows, or the
	correction cancels more than six digits; the fixed effects are always evaluated densely.
	Counts, the recency ranks of rsndsnd / rrecsnd (move-to-front lists), the weighted two-path and shared-partner counts and
	the list of dyads in contact are updated after every event; none of it depends on theta.
*/

#include "stplugin.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

typedef int64_t nwint;

#ifndef REM_PROTOCOL
#define REM_PROTOCOL 3   /* raise together with REM_PROTOCOL_NEEDED() in unw_rem.do; the tests build a plugin with another number */
#endif
#define HDR 160
#define NEFF 27
#define NXMAX 32          /* extended effects (remstats-style statistics evaluated by the dense evaluator): numbers 28 .. 28+NXMAX-1 */
#define XE0 28
#define XUS 26            /* extended effect 26: user statistics; 27: interactions of two extended parameters */
#define XINT 27
#define XTV0 18           /* extended effects 18 .. 25: send, receive, same, difference, signed difference, average, minimum, maximum of a time-varying actor covariate */
#define XH_MEM 48         /* header cells (0-based): memory mode (0 full, 1 window, 2 decay, 3 interval), its values */
#define XH_NTV 52         /* number of time-varying actor covariates (blocks of (m+1) x n values after the event times) */
#define XH_HASW 53        /* 1 = a block of m event weights follows the user statistics */
#define XH_NUS 54         /* number of user statistics (blocks of (m+1) x n x n values after the time-varying covariates) */
#define XH_NINT 55        /* number of interactions (pairs of extended parameters, after the event weights) */
#define XH_UNDIR 155      /* 1 = undirected events: the history is symmetric, the risk set holds the pairs j < k */
#define XH_AOM 154        /* actor-oriented model: 0 = dyad model, 1 = sender stage (the sender is chosen), 2 = receiver stage (the receiver is chosen given the sender) */
#define XH_SAMP 152       /* sampling of the risk set: number of non-events per event (0 = none), then the seed */
#define XH_NTYPE 156      /* number of event types C (0 = untyped events); a block of m type codes 1..C follows the events */
#define XH_TMODE 157      /* typed events: 0 = ignore (one statistic per effect), 1 = separate (C per effect), 2 = interact (C*C per effect) */
#define XH_FETYPE 158     /* 1 = fixed effects of the event types (extended effect 28: C-1 parameters) */
#define XFET 28
#define XH_HAST 51        /* 1 = a block of m absolute event times follows the events */
#define XH_FLAG 56        /* NXMAX flags of the extended effects, then NXMAX scaling codes (0 none, 1 prop, 2 std), then NXMAX unique flags */

typedef struct { int eff, col; } Par;

typedef struct {
	nwint n, m;
	int mode, ncond;
	double dtc;
	int ncs, ncr, nci, nce;
	int act[NEFF];
	int hasmask, haswin, hasdrop;
	int memmode, hast, ntv, xact[NXMAX], xscal[NXMAX], xuniq[NXMAX];
	int hasw, nus, nint, sampnum, aom, undir, nextb, *extq, *extc;
	int ntype, tmode, fetype;
	const double *etype;              /* m type codes 1..ntype or NULL */
	double sampseed;
	const double *usx, *evw, *intab;   /* nus blocks of (m+1) x n x n; m event weights; 2 * nint ordinals of extended parameters */
	const double *tvx;                /* ntv blocks of (m+1) x n values of time-varying actor covariates (extended effects 18 ..) */
	double mv1, mv2;
	const double *abst;               /* m absolute event times (extended effects) or NULL */
	const double *ev;                 /* m x 3 */
	const double *cs, *cr, *ci;       /* ncs*n, ncr*n, nci*n */
	const double *C;                  /* nce * n * n */
	const double *mask;               /* n x n or NULL */
	const double *lo, *hi;            /* n each or NULL */
	const double *drop;               /* Pall flags or NULL */
	int Pall;
	Par *pall;
	int P;
	Par *par;                         /* the parameters of the model that is evaluated */
	double *blob;
} Spec;

typedef struct {
	nwint len, cap;
	int32_t *k;
	double *sig, *ex, *e1;
	double *sv;                       /* len * NS: statistics of the S-type parameters */
	unsigned char *excl, *tch;
} Row;

typedef struct {
	nwint n;
	int has7, has8, has12, has13, has14, has15, has16, has17, has18, hasps, transient, hasmask;
	double *ocnt, *icnt;
	int32_t *cij, *rk13, *rk14, *outl, *inl, *outlen, *inlen, *top, *sop, *sip;
	int32_t *pidx;                    /* n*n: index of the dyad in its row of sparse dyads, -1 = not in the list */
	Row *row;
	nwint np, nbig;                   /* number of sparse dyads; number with sigma > 700 */
	int hasprev; nwint pa, pb;        /* the previous event (participation shifts) */
	nwint *tj, *tix; nwint nt, tcap;  /* dyads touched by the last event (to be refreshed) */
	int NS, P;
	int *sidx;                        /* parameter index of the s-th S-type parameter */
	const Spec *sp;
	const double *theta;
} State;


/* ------------------------------------------------------------------
   Extended effects (28 ..): the statistics of the R package remstats for directed events, evaluated by the dense evaluator.
   All of them are functions of a weighted history H[j][k] (events j -> k so far, weighted by the memory) and of event times.
   ext 0 inertia, 1 reciprocity, 2 indegsender, 3 indegreceiver, 4 outdegsender, 5 outdegreceiver, 6 totaldegsender,
   7 totaldegreceiver, 8 otp, 9 itp, 10 osp, 11 isp, 12 recencycontinue, 13 recencysendsender, 14 recencysendreceiver,
   15 recencyreceivesender, 16 recencyreceivereceiver, 17 baseline.
   Memory (remstats' memory = "full" / "window" / "decay" / "interval"): window: events with t - t_k <= L; interval: lo < t - t_k <= hi
   (t = time of the event at which the statistic is evaluated); decay: weight exp(-(t_prev - t_k) log(2) / L) where t_prev is the time of
   the previous event (remstats' convention). Scaling 1 = prop (remstats: degrees divided by the sum of the weights, total degrees by twice
   that; inertia by the out-degree of the sender, reciprocity by the in-degree of the sender; 1/(n-1) when that is 0), 2 = std (z-score over
   the dyads of the risk set with the sd of n-1). unique: the two-path counts count partners, not the minimum of the weights.
   Recency: 1 / (t - t_last + 1), 0 when there is no earlier event. The statistics do not depend on theta.
   ------------------------------------------------------------------ */
typedef struct {
	nwint n, nadd, p1, p2;
	int mode, undir;
	double v1, v2, tH, wsum;
	int tsel;                         /* typed events: only the events of the type tsel (0-based) enter the history; -1 = all */
	double *H, *outd, *ind, *lastd, *lsend, *lrecv, *X, *X2;
} Ext;

static void ext_free(Ext *x) {
	free(x->H); free(x->outd); free(x->ind); free(x->lastd); free(x->lsend); free(x->lrecv); free(x->X); free(x->X2);
	memset(x, 0, sizeof(Ext));
}

static int ext_init(Ext *x, const Spec *sp) {
	nwint n = sp->n, c;
	size_t nn = (size_t)n * (size_t)n;
	memset(x, 0, sizeof(Ext));
	x->n = n; x->undir = sp->undir; x->mode = sp->memmode; x->v1 = sp->mv1; x->v2 = sp->mv2;
	x->H = (double *)calloc(nn, sizeof(double)); x->lastd = (double *)calloc(nn, sizeof(double)); x->X = (double *)calloc(nn, sizeof(double)); x->X2 = (double *)calloc(nn, sizeof(double));
	x->outd = (double *)calloc((size_t)n, sizeof(double)); x->ind = (double *)calloc((size_t)n, sizeof(double));
	x->lsend = (double *)calloc((size_t)n, sizeof(double)); x->lrecv = (double *)calloc((size_t)n, sizeof(double));
	if (!x->H || !x->lastd || !x->X || !x->X2 || !x->outd || !x->ind || !x->lsend || !x->lrecv) { ext_free(x); return 909; }
	for (c = 0; c < (nwint)nn; c++) x->lastd[c] = -1e300;
	for (c = 0; c < n; c++) { x->lsend[c] = -1e300; x->lrecv[c] = -1e300; }
	return 0;
}

/* bring H to the events 0 .. i-1 as seen from the event i (time tcur) */
static void hadd(Ext *x, const Spec *sp, nwint s, nwint r, double w) {
	x->H[s * x->n + r] += w;
	if (sp->undir) x->H[r * x->n + s] += w;
}

static void ext_advance(Ext *x, const Spec *sp, nwint i, double tcur) {
	nwint n = x->n, k, j, c;
	const double *T = sp->abst;
	for (k = x->nadd; k < i; k++) {
		nwint s, r;
		double wk = sp->evw ? sp->evw[k] : 1.0;
		if (sp->etype && x->tsel >= 0 && (int)sp->etype[k] - 1 != x->tsel) continue;
		s = (nwint)sp->ev[3 * k] - 1; r = (nwint)sp->ev[3 * k + 1] - 1;
		x->lastd[s * n + r] = T[k]; x->lsend[s] = T[k]; x->lrecv[r] = T[k];
		if (sp->undir) { x->lastd[r * n + s] = T[k]; x->lsend[r] = T[k]; x->lrecv[s] = T[k]; }
		if (x->mode == 0) hadd(x, sp, s, r, wk);
		else if (x->mode == 2) {
			if (k > 0) {
				double f = exp(-(T[k] - x->tH) * 0.6931471805599453 / x->v1);
				for (c = 0; c < n * n; c++) x->H[c] *= f;
			}
			x->tH = T[k];
			hadd(x, sp, s, r, wk);
		}
		else if (x->mode == 1) hadd(x, sp, s, r, wk);
	}
	x->nadd = i > x->nadd ? i : x->nadd;
	if (x->mode == 1) {
		while (x->p2 < i && T[x->p2] < tcur - x->v1) {
			nwint s = (nwint)sp->ev[3 * x->p2] - 1, r = (nwint)sp->ev[3 * x->p2 + 1] - 1;
			hadd(x, sp, s, r, -(sp->evw ? sp->evw[x->p2] : 1.0)); x->p2++;
		}
	}
	else if (x->mode == 3) {
		while (x->p1 < i && T[x->p1] < tcur - x->v1) {
			nwint s = (nwint)sp->ev[3 * x->p1] - 1, r = (nwint)sp->ev[3 * x->p1 + 1] - 1;
			hadd(x, sp, s, r, (sp->evw ? sp->evw[x->p1] : 1.0)); x->p1++;
		}
		while (x->p2 < x->p1 && T[x->p2] < tcur - x->v2) {
			nwint s = (nwint)sp->ev[3 * x->p2] - 1, r = (nwint)sp->ev[3 * x->p2 + 1] - 1;
			hadd(x, sp, s, r, -(sp->evw ? sp->evw[x->p2] : 1.0)); x->p2++;
		}
	}
	x->wsum = 0.0;
	for (j = 0; j < n; j++) { x->outd[j] = 0.0; x->ind[j] = 0.0; }
	for (j = 0; j < n; j++) for (k = 0; k < n; k++) { double h = x->H[j * n + k]; x->outd[j] += h; x->ind[k] += h; x->wsum += h; }
}

/* statistic of kind kq (0 send, 1 receive, 2 same, 3 |difference|, 4 signed difference, 5 average, 6 minimum, 7 maximum) of the actor covariate xv */
static void ext_fill_tv(Ext *x, int kq, const double *xv, int scal, const State *st, const char *actS);

static int ext_inrs(const State *st, const char *actS, nwint j, nwint k) {
	int32_t ps;
	if (j == k || !actS[j] || !actS[k]) return 0;
	ps = st->pidx ? st->pidx[j * st->n + k] : -1;
	if (ps >= 0 && st->row[j].excl[ps]) return 0;
	return 1;
}

static void ext_std(Ext *x, const State *st, const char *actS) {
	nwint n = x->n, j, k;
	double *X = x->X, sum = 0.0, ss = 0.0, mean, sd;
	nwint cnt = 0;
	for (j = 0; j < n; j++) for (k = 0; k < n; k++) if (ext_inrs(st, actS, j, k)) { sum += X[j * n + k]; cnt++; }
	if (cnt > 1) {
		mean = sum / (double)cnt;
		for (j = 0; j < n; j++) for (k = 0; k < n; k++) if (ext_inrs(st, actS, j, k)) { double d = X[j * n + k] - mean; ss += d * d; }
		sd = sqrt(ss / (double)(cnt - 1));
		for (j = 0; j < n; j++) for (k = 0; k < n; k++) X[j * n + k] = (sd > 0.0 && j != k) ? (X[j * n + k] - mean) / sd : 0.0;
	}
	else for (j = 0; j < n * n; j++) X[j] = 0.0;
}

static void ext_fill_tv(Ext *x, int kq, const double *xv, int scal, const State *st, const char *actS) {
	nwint n = x->n, j, k;
	for (j = 0; j < n; j++) for (k = 0; k < n; k++) {
		double v = 0.0, a = xv[j], b = xv[k];
		if (j != k) switch (kq) {
		case 0: v = a; break;
		case 1: v = b; break;
		case 2: v = (a == b) ? 1.0 : 0.0; break;
		case 3: v = fabs(a - b); break;
		case 4: v = a - b; break;
		case 5: v = (a + b) / 2.0; break;
		case 6: v = a < b ? a : b; break;
		case 7: v = a > b ? a : b; break;
		}
		x->X[j * n + k] = v;
	}
	if (scal == 2) ext_std(x, st, actS);
}

/* the statistic q for every dyad (j,k) at time tcur into x->X (the diagonal 0) */
static void ext_fill(Ext *x, int q, int scal, int uniq, double tcur, const State *st, const char *actS) {
	nwint n = x->n, j, k, h;
	double *X = x->X, w = x->wsum, fb = 1.0 / (double)(n - 1);
	for (j = 0; j < n; j++) for (k = 0; k < n; k++) {
		double v = 0.0;
		if (j != k && x->undir && q >= 2 && q <= 5) {
			double dj = x->outd[j], dk = x->outd[k];
			v = q == 2 ? (dj < dk ? dj : dk) : (q == 3 ? (dj > dk ? dj : dk) : (q == 4 ? fabs(dj - dk) : dj + dk));
		}
		else if (j != k) switch (q) {
		case 0: v = x->H[j * n + k]; if (scal == 1) v = x->outd[j] > 0.0 ? v / x->outd[j] : fb; break;
		case 1: v = x->H[k * n + j]; if (scal == 1) v = x->ind[j] > 0.0 ? v / x->ind[j] : fb; break;
		case 2: v = x->ind[j]; if (scal == 1) v = w > 0.0 ? v / w : 0.0; break;
		case 3: v = x->ind[k]; if (scal == 1) v = w > 0.0 ? v / w : 0.0; break;
		case 4: v = x->outd[j]; if (scal == 1) v = w > 0.0 ? v / w : 0.0; break;
		case 5: v = x->outd[k]; if (scal == 1) v = w > 0.0 ? v / w : 0.0; break;
		case 6: v = x->outd[j] + x->ind[j]; if (scal == 1) v = w > 0.0 ? v / (2.0 * w) : 0.0; break;
		case 7: v = x->outd[k] + x->ind[k]; if (scal == 1) v = w > 0.0 ? v / (2.0 * w) : 0.0; break;
		case 8: case 9: case 10: case 11:
			for (h = 0; h < n; h++) {
				double a, b;
				if (h == j || h == k) continue;
				if (q == 8) { a = x->H[j * n + h]; b = x->H[h * n + k]; }
				else if (q == 9) { a = x->H[h * n + j]; b = x->H[k * n + h]; }
				else if (q == 10) { a = x->H[j * n + h]; b = x->H[k * n + h]; }
				else { a = x->H[h * n + j]; b = x->H[h * n + k]; }
				if (uniq) v += (a > 0.0 && b > 0.0) ? 1.0 : 0.0;
				else v += a < b ? a : b;
			}
			break;
		case 12: v = x->lastd[j * n + k] > -1e299 ? 1.0 / (tcur - x->lastd[j * n + k] + 1.0) : 0.0; break;
		case 13: v = x->lsend[j] > -1e299 ? 1.0 / (tcur - x->lsend[j] + 1.0) : 0.0; break;
		case 14: v = x->lsend[k] > -1e299 ? 1.0 / (tcur - x->lsend[k] + 1.0) : 0.0; break;
		case 15: v = x->lrecv[j] > -1e299 ? 1.0 / (tcur - x->lrecv[j] + 1.0) : 0.0; break;
		case 16: v = x->lrecv[k] > -1e299 ? 1.0 / (tcur - x->lrecv[k] + 1.0) : 0.0; break;
		case 17: v = 1.0; break;   /* baseline: a constant (identified by the waiting-time likelihood only) */
		}
		X[j * n + k] = v;
	}
	if (scal == 2) {
		double sum = 0.0, ss = 0.0, mean, sd;
		nwint cnt = 0;
		for (j = 0; j < n; j++) for (k = 0; k < n; k++) if (ext_inrs(st, actS, j, k)) { sum += X[j * n + k]; cnt++; }
		if (cnt > 1) {
			mean = sum / (double)cnt;
			for (j = 0; j < n; j++) for (k = 0; k < n; k++) if (ext_inrs(st, actS, j, k)) { double d = X[j * n + k] - mean; ss += d * d; }
			sd = sqrt(ss / (double)(cnt - 1));
			for (j = 0; j < n; j++) for (k = 0; k < n; k++) X[j * n + k] = (sd > 0.0 && j != k) ? (X[j * n + k] - mean) / sd : 0.0;
		}
		else for (j = 0; j < n * n; j++) X[j] = 0.0;
	}
}

/* the statistic of the extended effect q (column col) at the event i: tv covariates, user statistics, the history effects */
static void ext_fill_qc(Ext *x, const Spec *sp, int q, int col, nwint i, double tcur, const State *st, const char *actS) {
	nwint n = x->n, m = sp->m, c;
	if (q >= XTV0 && q <= 25) ext_fill_tv(x, q - XTV0, sp->tvx + ((size_t)col * (size_t)(m + 1) + (size_t)i) * (size_t)n, sp->xscal[q], st, actS);
	else if (q == XUS) {
		const double *u = sp->usx + ((size_t)col * (size_t)(m + 1) + (size_t)i) * (size_t)n * (size_t)n;
		for (c = 0; c < n * n; c++) x->X[c] = u[c];
		for (c = 0; c < n; c++) x->X[c * n + c] = 0.0;
		if (sp->xscal[q] == 2) ext_std(x, st, actS);
	}
	else ext_fill(x, q, sp->xscal[q], sp->xuniq[q], tcur, st, actS);
}

static void ext_fill_par(Ext *x, const Spec *sp, int q, int col, nwint i, double tcur, const State *st, const char *actS) {
	nwint n = x->n, c;
	if (q == XINT) {
		int ia = (int)sp->intab[2 * col], ib = (int)sp->intab[2 * col + 1];
		ext_fill_qc(x, sp, sp->extq[ia], sp->extc[ia], i, tcur, st, actS);
		memcpy(x->X2, x->X, (size_t)n * (size_t)n * sizeof(double));
		ext_fill_qc(x, sp, sp->extq[ib], sp->extc[ib], i, tcur, st, actS);
		for (c = 0; c < n * n; c++) x->X[c] *= x->X2[c];
	}
	else ext_fill_qc(x, sp, q, col, i, tcur, st, actS);
}

static int is_A(int e) { return e == 1 || e == 3 || e == 5 || e == 7 || e == 8 || e == 9 || e == 11 || e == 23 || e == 26 || e == 27; }
static int is_B(int e) { return e == 2 || e == 4 || e == 6 || e == 10 || e == 11 || e == 24 || e == 25 || e == 26; }
static int is_S(int e) { return e == 7 || e == 8 || (e >= 12 && e <= 18) || (e >= 22 && e <= 27); }

static void row_free(Row *r) {
	free(r->k); free(r->sig); free(r->ex); free(r->e1); free(r->sv); free(r->excl); free(r->tch);
	memset(r, 0, sizeof(Row));
}

static void state_free(State *st) {
	nwint j;
	if (st->row) for (j = 0; j < st->n; j++) row_free(&st->row[j]);
	free(st->row);
	free(st->ocnt); free(st->icnt); free(st->cij); free(st->rk13); free(st->rk14); free(st->outl); free(st->inl);
	free(st->outlen); free(st->inlen); free(st->top); free(st->sop); free(st->sip); free(st->pidx); free(st->tj); free(st->tix);
	free(st->sidx);
	memset(st, 0, sizeof(State));
}

/* append the dyad (j,k) to the list of sparse dyads (when it is not in it); *ix = its index in the row */
static int row_add(State *st, nwint j, nwint k, nwint *ix) {
	int32_t *slot = &st->pidx[j * st->n + k];
	Row *r;
	if (*slot >= 0) { *ix = *slot; return 0; }
	r = &st->row[j];
	if (r->len >= r->cap) {
		nwint nc = r->cap < 8 ? 8 : r->cap * 2;
		void *t;
		t = realloc(r->k, (size_t)nc * sizeof(int32_t)); if (!t) return 909; r->k = (int32_t *)t;
		t = realloc(r->sig, (size_t)nc * sizeof(double)); if (!t) return 909; r->sig = (double *)t;
		t = realloc(r->ex, (size_t)nc * sizeof(double)); if (!t) return 909; r->ex = (double *)t;
		t = realloc(r->e1, (size_t)nc * sizeof(double)); if (!t) return 909; r->e1 = (double *)t;
		t = realloc(r->excl, (size_t)nc); if (!t) return 909; r->excl = (unsigned char *)t;
		t = realloc(r->tch, (size_t)nc); if (!t) return 909; r->tch = (unsigned char *)t;
		if (st->NS > 0) { t = realloc(r->sv, (size_t)nc * (size_t)st->NS * sizeof(double)); if (!t) return 909; r->sv = (double *)t; }
		r->cap = nc;
	}
	r->k[r->len] = (int32_t)k;
	r->sig[r->len] = 0.0; r->ex[r->len] = 1.0; r->e1[r->len] = 0.0;
	r->excl[r->len] = (unsigned char)(st->hasmask && st->sp->mask[j * st->n + k] == 0.0);
	r->tch[r->len] = 0;
	if (st->NS > 0) memset(r->sv + (size_t)r->len * (size_t)st->NS, 0, (size_t)st->NS * sizeof(double));
	*slot = (int32_t)r->len;
	*ix = r->len;
	r->len++;
	st->np++;
	return 0;
}

static int touch(State *st, nwint j, nwint k) {
	nwint ix;
	Row *r;
	if (row_add(st, j, k, &ix)) return 909;
	r = &st->row[j];
	if (!r->tch[ix]) {
		r->tch[ix] = 1;
		if (st->nt >= st->tcap) {
			nwint nc = st->tcap < 64 ? 64 : st->tcap * 2;
			nwint *a = (nwint *)realloc(st->tj, (size_t)nc * sizeof(nwint));
			nwint *b;
			if (!a) return 909;
			st->tj = a;
			b = (nwint *)realloc(st->tix, (size_t)nc * sizeof(nwint));
			if (!b) return 909;
			st->tix = b;
			st->tcap = nc;
		}
		st->tj[st->nt] = j; st->tix[st->nt] = ix; st->nt++;
	}
	return 0;
}

static void list_clear(State *st) {
	nwint j, c;
	for (j = 0; j < st->n; j++) {
		Row *r = &st->row[j];
		for (c = 0; c < r->len; c++) st->pidx[j * st->n + r->k[c]] = -1;
		r->len = 0;
	}
	st->np = 0; st->nbig = 0; st->nt = 0;
}

static int state_init(const Spec *sp, State *st, const double *theta) {
	nwint n = sp->n;
	size_t nn = (size_t)n * (size_t)n, un = (size_t)n;
	int p, e, needsparse = 0, persistent = 0;
	memset(st, 0, sizeof(State));
	st->n = n;
	st->P = sp->P;
	st->sp = sp;
	st->theta = theta;
	st->sidx = (int *)calloc((size_t)(sp->P > 0 ? sp->P : 1), sizeof(int));
	if (!st->sidx) return 909;
	for (p = 0; p < sp->P; p++) {
		e = sp->par[p].eff;
		if (is_S(e)) { st->sidx[st->NS++] = p; needsparse = 1; }
		if (e == 7) st->has7 = 1;
		if (e == 8) st->has8 = 1;
		if (e == 12) st->has12 = 1;
		if (e == 13) st->has13 = 1;
		if (e == 14) st->has14 = 1;
		if (e == 15) st->has15 = 1;
		if (e == 16) st->has16 = 1;
		if (e == 17) st->has17 = 1;
		if (e == 18) st->has18 = 1;
		if (e >= 22 && e <= 27) st->hasps = 1;
		if (is_S(e) && !(e >= 22 && e <= 27)) persistent = 1;
	}
	st->hasmask = sp->hasmask;
	if (sp->hasmask) needsparse = 1;
	st->transient = (st->hasps && !persistent && !sp->hasmask);
	st->ocnt = (double *)calloc(un, sizeof(double));
	st->icnt = (double *)calloc(un, sizeof(double));
	if (!st->ocnt || !st->icnt) return 909;
	if (st->has7 || st->has8 || st->has15 || st->has16 || st->has17 || st->has18) {
		st->cij = (int32_t *)calloc(nn, sizeof(int32_t));
		if (!st->cij) return 909;
	}
	if (st->has15 || st->has16) { st->top = (int32_t *)calloc(nn, sizeof(int32_t)); if (!st->top) return 909; }
	if (st->has17) { st->sop = (int32_t *)calloc(nn, sizeof(int32_t)); if (!st->sop) return 909; }
	if (st->has18) { st->sip = (int32_t *)calloc(nn, sizeof(int32_t)); if (!st->sip) return 909; }
	if (st->has13) {
		st->rk13 = (int32_t *)calloc(nn, sizeof(int32_t)); st->outl = (int32_t *)calloc(nn, sizeof(int32_t));
		st->outlen = (int32_t *)calloc(un, sizeof(int32_t));
		if (!st->rk13 || !st->outl || !st->outlen) return 909;
	}
	if (st->has14) {
		st->rk14 = (int32_t *)calloc(nn, sizeof(int32_t)); st->inl = (int32_t *)calloc(nn, sizeof(int32_t));
		st->inlen = (int32_t *)calloc(un, sizeof(int32_t));
		if (!st->rk14 || !st->inl || !st->inlen) return 909;
	}
	if (needsparse) {
		size_t q;
		st->pidx = (int32_t *)malloc(nn * sizeof(int32_t));
		st->row = (Row *)calloc(un, sizeof(Row));
		if (!st->pidx || !st->row) return 909;
		for (q = 0; q < nn; q++) st->pidx[q] = -1;
		if (st->has12) {
			nwint j, k;
			int c;
			for (j = 0; j < n; j++) for (k = 0; k < n; k++) {
				int any = 0;
				if (j == k) continue;
				for (c = 0; c < sp->nce; c++) if (sp->C[(size_t)c * nn + (size_t)(j * n + k)] != 0.0) any = 1;
				if (any) { nwint ix; if (row_add(st, j, k, &ix)) return 909; }
			}
		}
		if (sp->hasmask) {
			nwint j, k;
			for (j = 0; j < n; j++) for (k = 0; k < n; k++) {
				if (j != k && sp->mask[j * n + k] == 0.0) { nwint ix; if (row_add(st, j, k, &ix)) return 909; }
			}
		}
	}
	return 0;
}

static void list_front(int32_t *list, int32_t *len, int32_t *rk, int32_t partner) {
	int32_t old = rk[partner], upto, p;
	if (old == 0) {
		memmove(list + 1, list, (size_t)(*len) * sizeof(int32_t));
		(*len)++;
		upto = *len - 1;
	} else {
		memmove(list + 1, list, (size_t)(old - 1) * sizeof(int32_t));
		upto = old - 1;
	}
	list[0] = partner;
	for (p = 0; p <= upto; p++) rk[list[p]] = p + 1;
}

/* state after the event (s,r); the dyads whose statistics changed outside the rows of s and r are touched */
static int state_update(State *st, nwint s, nwint r) {
	nwint n = st->n, l;
	int32_t cnew = st->cij ? st->cij[s * n + r] + 1 : 0;
	st->nt = 0;
	if (st->has15 || st->has16) {
		/* weighted outbound two-paths top[j][l] = sum_k min(c[j][k], c[k][l]), l != j */
		for (l = 0; l < n; l++) {
			if (l != s && st->cij[r * n + l] >= cnew) {
				st->top[s * n + l]++;
				if (st->has15) if (touch(st, s, l)) return 909;
				if (st->has16) if (touch(st, l, s)) return 909;
			}
			if (l != r && st->cij[l * n + s] >= cnew) {
				st->top[l * n + r]++;
				if (st->has15) if (touch(st, l, r)) return 909;
				if (st->has16) if (touch(st, r, l)) return 909;
			}
		}
	}
	if (st->has17) {
		for (l = 0; l < n; l++) if (l != s && st->cij[l * n + r] >= cnew) {
			st->sop[s * n + l]++; st->sop[l * n + s]++;
			if (touch(st, s, l)) return 909;
			if (touch(st, l, s)) return 909;
		}
	}
	if (st->has18) {
		for (l = 0; l < n; l++) if (l != r && st->cij[s * n + l] >= cnew) {
			st->sip[r * n + l]++; st->sip[l * n + r]++;
			if (touch(st, r, l)) return 909;
			if (touch(st, l, r)) return 909;
		}
	}
	st->ocnt[s] += 1.0;
	st->icnt[r] += 1.0;
	if (st->cij) st->cij[s * n + r]++;
	if (st->has13) list_front(st->outl + s * n, &st->outlen[s], st->rk13 + s * n, (int32_t)r);
	if (st->has14) list_front(st->inl + r * n, &st->inlen[r], st->rk14 + r * n, (int32_t)s);
	if (st->has7 || st->has13) if (touch(st, s, r)) return 909;
	if (st->has8 || st->has14) if (touch(st, r, s)) return 909;
	if (st->hasps) {
		if (st->transient) {
			list_clear(st);
		}
		else if (st->hasprev) {
			if (touch(st, st->pa, st->pb)) return 909;
			if (touch(st, st->pb, st->pa)) return 909;
		}
		st->hasprev = 1; st->pa = s; st->pb = r;
		if (touch(st, s, r)) return 909;
		if (touch(st, r, s)) return 909;
	}
	return 0;
}

/* the sparse statistic of the parameter with effect e and column col at the dyad (j,k) in the current state */
static double sval_one(const Spec *sp, const State *st, int e, int col, nwint j, nwint k) {
	nwint n = st->n;
	switch (e) {
	case 7: return st->ocnt[j] > 0.0 ? (double)st->cij[j * n + k] / st->ocnt[j] : 0.0;
	case 8: return st->icnt[j] > 0.0 ? (double)st->cij[k * n + j] / st->icnt[j] : 0.0;
	case 12: return sp->C[(size_t)col * (size_t)n * (size_t)n + (size_t)(j * n + k)];
	case 13: return st->rk13[j * n + k] > 0 ? 1.0 / (double)st->rk13[j * n + k] : 0.0;
	case 14: return st->rk14[j * n + k] > 0 ? 1.0 / (double)st->rk14[j * n + k] : 0.0;
	case 15: return (double)st->top[j * n + k];
	case 16: return (double)st->top[k * n + j];
	case 17: return (double)st->sop[j * n + k];
	case 18: return (double)st->sip[j * n + k];
	}
	if (e >= 22 && e <= 27 && st->hasprev) {
		nwint a = st->pa, b = st->pb;
		switch (e) {
		case 22: return (j == b && k == a) ? 1.0 : 0.0;                    /* AB-BA */
		case 23: return (j == b && k == a) ? -1.0 : 0.0;                   /* AB-BY: sender B, receiver not A */
		case 24: return (j == b && k == a) ? -1.0 : 0.0;                   /* AB-XA: receiver A, sender not B */
		case 25: return (j == a && k == b) ? -1.0 : 0.0;                   /* AB-XB: receiver B, sender not A */
		case 26: return ((j == a && k == b) || (j == b && k == a)) ? 1.0 : 0.0;   /* AB-XY */
		case 27: return (j == a && k == b) ? -1.0 : 0.0;                   /* AB-AY: sender A, receiver not B */
		}
	}
	return 0.0;
}

static void refresh_cell(State *st, nwint j, nwint ix) {
	Row *r = &st->row[j];
	nwint k = r->k[ix];
	double sg = 0.0, *sv = r->sv + (size_t)ix * (size_t)st->NS;
	int q;
	if (r->sig[ix] > 700.0) st->nbig--;
	for (q = 0; q < st->NS; q++) {
		int p = st->sidx[q];
		double v = sval_one(st->sp, st, st->sp->par[p].eff, st->sp->par[p].col, j, k);
		sv[q] = v;
		sg += st->theta[p] * v;
	}
	r->tch[ix] = 0;
	if (r->excl[ix]) { r->sig[ix] = 0.0; r->ex[ix] = 0.0; r->e1[ix] = -1.0; return; }
	r->sig[ix] = sg;
	if (sg > 700.0) { r->ex[ix] = 0.0; r->e1[ix] = 0.0; st->nbig++; }   /* the fast evaluator gives up when it meets sigma > 700 */
	else { double e1 = expm1(sg); r->e1[ix] = e1; r->ex[ix] = 1.0 + e1; }
}

static void refresh_row(State *st, nwint j) {
	nwint c;
	for (c = 0; c < st->row[j].len; c++) refresh_cell(st, j, c);
}

static void refresh_touched(State *st) {
	nwint t;
	for (t = 0; t < st->nt; t++) refresh_cell(st, st->tj[t], st->tix[t]);
	st->nt = 0;
}

/* out[j] = sum over k != j of x[k] (prefix and suffix sums, no subtraction) */
static void excl_sum(const double *x, double *out, nwint n) {
	nwint j;
	double run = 0.0;
	for (j = 0; j < n; j++) { out[j] = run; run += x[j]; }
	run = 0.0;
	for (j = n - 1; j >= 0; j--) { out[j] += run; run += x[j]; }
}

/* ------------------------------------------------------------------
   One evaluation. dense = 0: fast evaluator (returns 1 when it gives up), dense = 1: dense evaluator.
   needE2 = 1: the second moments are computed (Hessian, or the uncentred moments of the dependence check).
   ------------------------------------------------------------------ */
/* diagnostics (code 40): per-event output buffer filled by the dense evaluator; NULL = off. Layout of DG_out: 6 doubles per event
   (0..m, the last one is the final interval): strictly greater dyads, tied dyads (observed one included), risk set size,
   log probability of the observed dyad, rate integral dt * sum of the rates (interval likelihood), probability mass of the DG_k
   most likely dyads; then n expected sender counts, n expected receiver counts. DG_v, DG_w: n*n scratch. */
static double *DG_out = NULL, *DG_v = NULL, *DG_w = NULL, *DG_res = NULL;   /* DG_res: per event P residuals (observed minus expected statistic) and P variances */
static int DG_k = 1;
/* simulation (code 42): the events from index SIM_n0 on are drawn from the model (written into the blob) instead of read from it */
static int SIM_on = 0, SIM_n0 = 0;
static uint64_t SIM_z = 0;
static double sim_u01(void) {
	uint64_t u;
	SIM_z += 0x9E3779B97F4A7C15ULL; u = SIM_z;
	u = (u ^ (u >> 30)) * 0xBF58476D1CE4E5B9ULL; u = (u ^ (u >> 27)) * 0x94D049BB133111EBULL; u ^= u >> 31;
	return ((double)(u >> 11) + 0.5) / 9007199254740992.0;
}

static int cmp_desc(const void *x, const void *y) {
	double a = *(const double *)x, b = *(const double *)y;
	return (a < b) - (a > b);
}

static int run(const Spec *sp, const double *theta, int todo, int dense, int wantexx, double *ll, double *g, double *H, double *Exx) {
	nwint n = sp->n, m = sp->m, i, j, k, c;
	int P = sp->P, p, q, rc = 0, nFE = 0, needE2 = (todo >= 2 || wantexx), interval = (sp->mode == 1);
	char *hA, *hB, *hS, *hD;
	Ext ex;
	double *Dv = NULL, *dsum = NULL, *swt = NULL;
	int32_t *scand = NULL;
	int nD = 0, *dpar = NULL, dpos;
	int *fesnd, *ferec, *feint;       /* parameter index of the fixed effect of an actor, -1 = none */
	int *bl, *sl, nb = 0, ns = 0;     /* compact lists: B-type and S-type parameters */
	int *bpos, *spos;
	State st;
	double *ws = NULL, *wsd = NULL;
	const double **A, **B;
	double *od, *idg, *td, *buf7, *buf8;
	double *a, *b, *ea, *eb, *XB1, *XA1, *tmp, *zero, *XBw, *IBt;
	double *Esep, *Esup, *xs, *Ea, *gacc, *Esep2, *Hsup, *E2, *ys, *psbuf;
	char *actS;
	double fb = 1.0 / (double)(n - 1), lltot = 0.0;
	int needshare = 0, haveA = 0;
	size_t unn = (size_t)n, uP = (size_t)P, wsn, uP2 = (size_t)P * (size_t)P;
	double *mb, *mbb, *ms, *msb, *mss, *iaF, *mbF, *msF;
	size_t nbb, nss, nsb;

	memset(&ex, 0, sizeof(Ext));
	hA = (char *)calloc(uP + 1, 1); hB = (char *)calloc(uP + 1, 1); hS = (char *)calloc(uP + 1, 1); hD = (char *)calloc(uP + 1, 1);
	dpar = (int *)calloc(uP + 1, sizeof(int));
	bl = (int *)calloc(uP + 1, sizeof(int)); sl = (int *)calloc(uP + 1, sizeof(int));
	bpos = (int *)calloc(uP + 1, sizeof(int)); spos = (int *)calloc(uP + 1, sizeof(int));
	fesnd = (int *)malloc(unn * sizeof(int)); ferec = (int *)malloc(unn * sizeof(int)); feint = (int *)malloc(unn * sizeof(int));
	A = (const double **)calloc(uP + 1, sizeof(double *)); B = (const double **)calloc(uP + 1, sizeof(double *));
	if (!hA || !hB || !hS || !hD || !dpar || !bl || !sl || !bpos || !spos || !fesnd || !ferec || !feint || !A || !B) {
		free(hA); free(hB); free(hS); free(hD); free(dpar); free(bl); free(sl); free(bpos); free(spos); free(fesnd); free(ferec); free(feint); free(A); free(B);
		return 909;
	}
	for (j = 0; j < n; j++) { fesnd[j] = -1; ferec[j] = -1; feint[j] = -1; }
	for (p = 0; p < P; p++) {
		int e = sp->par[p].eff;
		hA[p] = (char)is_A(e); hB[p] = (char)is_B(e); hS[p] = (char)is_S(e); hD[p] = (char)(e >= XE0);
		if (hD[p]) dpar[nD++] = p;
		bpos[p] = -1; spos[p] = -1;
		if (hB[p]) { bpos[p] = nb; bl[nb++] = p; }
		if (hS[p]) { spos[p] = ns; sl[ns++] = p; }
		if (hA[p]) haveA = 1;
		if (e == 19) { fesnd[sp->par[p].col] = p; nFE++; }
		if (e == 20) { ferec[sp->par[p].col] = p; nFE++; }
		if (e == 21) { feint[sp->par[p].col] = p; nFE++; }
		if (e >= 1 && e <= 6) needshare = 1;
	}
	(void)haveA;
	nbb = (size_t)nb * (size_t)(nb + 1) / 2; nss = (size_t)ns * (size_t)(ns + 1) / 2; nsb = (size_t)ns * (size_t)nb;
	memset(&st, 0, sizeof(State));
	if (state_init(sp, &st, theta)) { state_free(&st); rc = 909; goto fin; }
	if (st.row) for (j = 0; j < n; j++) refresh_row(&st, j);
	if ((nFE > 0 || nD > 0 || (sp->sampnum > 0 && !DG_out) || sp->aom > 0) && !dense) { rc = 1; goto fin; }       /* the fast evaluator does not do the fixed effects or the extended effects */
	if (sp->sampnum > 0 && !DG_out) {
		swt = (double *)calloc(unn * unn, sizeof(double)); scand = (int32_t *)calloc(unn * unn, sizeof(int32_t));
		if (!swt || !scand) { rc = 909; goto fin; }
	}
	if (nD > 0) {
		Dv = (double *)calloc((size_t)nD * unn * unn, sizeof(double));
		dsum = (double *)calloc(unn * unn, sizeof(double));
		if (!Dv || !dsum || ext_init(&ex, sp)) { free(Dv); free(dsum); ext_free(&ex); rc = 909; goto fin; }
	}
	/* one workspace: shares, fallback vectors, a, b, ea, eb, XB1, XA1, tmp, zero, XBw (P vectors), small arrays */
	wsn = unn * 16 + unn * uP * 2 + unn * (size_t)(nb + 1) + uP * 12 + uP2 * 4 + (size_t)nbb + (size_t)nss + nsb + 64 + unn * 8;
	ws = (double *)calloc(wsn, sizeof(double));
	psbuf = (double *)calloc(unn * uP * 2 + 1, sizeof(double));      /* participation-shift vectors: A and B part of each parameter */
	actS = (char *)calloc(unn + 1, 1);
	if (!ws || !psbuf || !actS) { free(ws); free(psbuf); free(actS); rc = 909; goto fin; }
	od = ws; idg = od + n; td = idg + n; buf7 = td + n; buf8 = buf7 + n;
	a = buf8 + n; b = a + n; ea = b + n; eb = ea + n; XB1 = eb + n; XA1 = XB1 + n; tmp = XA1 + n; zero = tmp + n;
	XBw = zero + n;                                   /* P vectors of n */
	IBt = XBw + unn * uP;                             /* n x nb */
	Esep = IBt + unn * (size_t)(nb + 1);
	Esup = Esep + uP; xs = Esup + uP; Ea = xs + uP; gacc = Ea + uP; ys = gacc + uP;
	Esep2 = ys + uP; Hsup = Esep2 + uP2; E2 = Hsup + uP2;
	mb = E2 + uP2; mbb = mb + (size_t)(nb + 1); ms = mbb + nbb + 1; msb = ms + (size_t)(ns + 1); mss = msb + nsb + 1;
	iaF = mss + nss + 1; mbF = iaF + uP + 1; msF = mbF + uP + 1;
	wsd = msF + uP + 1;
	(void)wsd; (void)tmp;
	{
		for (p = 0; p < P; p++) {
			int e = sp->par[p].eff, col = sp->par[p].col;
			if (e == 9) A[p] = sp->cs + (size_t)col * unn;
			if (e == 10) B[p] = sp->cr + (size_t)col * unn;
			if (e == 11) { A[p] = sp->ci + (size_t)col * unn; B[p] = A[p]; }
			if (e == 7) A[p] = buf7;
			if (e == 8) A[p] = buf8;
			if (e == 1 || e == 3 || e == 5) A[p] = (e == 1 ? od : (e == 3 ? idg : td));
			if (e == 2 || e == 4 || e == 6) B[p] = (e == 2 ? idg : (e == 4 ? od : td));
			if (e >= 22 && e <= 27) {
				if (hA[p]) A[p] = psbuf + (size_t)p * unn * 2;
				if (hB[p]) B[p] = psbuf + (size_t)p * unn * 2 + unn;
			}
		}
		if (todo >= 2) for (p = 0; p < P * P; p++) H[p] = 0.0;
		if (Exx) for (p = 0; p < P; p++) Exx[p] = 0.0;
		for (p = 0; p < P; p++) gacc[p] = 0.0;
		for (i = 0; i <= m; i++) {
			int isev = (i < m), counted;
			nwint s = 0, r = 0, ja, rreal = 0;
			double Ma, Mb, Z0 = 0.0, Zc = 0.0, Zt, lr = 0.0, lsr_sig = 0.0, logZ, dt = 0.0, idx = (double)(i + 1);
			double prior = (double)i;

			if (i == m && !(interval && sp->dtc > 0.0)) break;
			counted = (i >= sp->ncond);
			if (isev) { s = (nwint)sp->ev[3 * i] - 1; r = (nwint)sp->ev[3 * i + 1] - 1; dt = sp->ev[3 * i + 2]; }
			else dt = sp->dtc;
			(void)ja;
			if (sp->undir && isev && s > r) { nwint tq = s; s = r; r = tq; }
			if (sp->aom == 1 && isev) { rreal = r; r = (s == 0) ? 1 : 0; }
			if (needshare) {
				for (j = 0; j < n; j++) {
					if (i == 0) { od[j] = fb; idg[j] = fb; td[j] = fb; }
					else {
						od[j] = st.ocnt[j] / prior; idg[j] = st.icnt[j] / prior;
						td[j] = (st.ocnt[j] + st.icnt[j]) / (2.0 * prior);
					}
				}
			}
			for (p = 0; p < P; p++) {
				int e = sp->par[p].eff;
				if (e == 7) for (j = 0; j < n; j++) buf7[j] = st.ocnt[j] == 0.0 ? fb : 0.0;
				if (e == 8) for (j = 0; j < n; j++) buf8[j] = st.icnt[j] == 0.0 ? fb : 0.0;
				if (e >= 22 && e <= 27) {
					nwint pa = st.pa, pb = st.pb;
					int hp = st.hasprev;
					double *ua = hA[p] ? psbuf + (size_t)p * unn * 2 : NULL, *wb = hB[p] ? psbuf + (size_t)p * unn * 2 + unn : NULL;
					if (ua) for (j = 0; j < n; j++) ua[j] = 0.0;
					if (wb) for (j = 0; j < n; j++) wb[j] = 0.0;
					if (hp) {
						if (e == 23) ua[pb] = 1.0;
						if (e == 27) ua[pa] = 1.0;
						if (e == 24) wb[pa] = 1.0;
						if (e == 25) wb[pb] = 1.0;
						if (e == 26) {
							for (j = 0; j < n; j++) ua[j] = 1.0;
							ua[pa] = 0.0; ua[pb] = 0.0;
							wb[pa] = -1.0; wb[pb] = -1.0;
						}
					}
				}
			}
			/* the risk set: actors in it at this event */
			for (j = 0; j < n; j++) {
				actS[j] = (char)(!sp->haswin || (idx >= sp->lo[j] && idx <= sp->hi[j]));
			}
			if (nD > 0) {
				double tcur = isev ? ((SIM_on && interval && i >= SIM_n0 && i > 0) ? sp->abst[i - 1] : sp->abst[i]) : (m > 0 ? sp->abst[m - 1] + sp->dtc : 0.0);
				ext_advance(&ex, sp, i, tcur);
				for (dpos = 0; dpos < nD; dpos++) {
					int pp = dpar[dpos], qx = sp->par[pp].eff - XE0;
					ext_fill_par(&ex, sp, qx, sp->par[pp].col, i, tcur, &st, actS);
					memcpy(Dv + (size_t)dpos * unn * unn, ex.X, unn * unn * sizeof(double));
				}
				for (c = 0; c < n * n; c++) {
					double sdv = 0.0;
					for (dpos = 0; dpos < nD; dpos++) sdv += theta[dpar[dpos]] * Dv[(size_t)dpos * unn * unn + (size_t)c];
					dsum[c] = sdv;
				}
			}
			/* a_j and b_k */
			for (j = 0; j < n; j++) { a[j] = 0.0; b[j] = 0.0; }
			for (p = 0; p < P; p++) {
				if (hA[p]) { const double *u = A[p]; double th = theta[p]; for (j = 0; j < n; j++) a[j] += th * u[j]; }
				if (hB[p]) { const double *w = B[p]; double th = theta[p]; for (j = 0; j < n; j++) b[j] += th * w[j]; }
			}
			if (nFE > 0) for (j = 1; j < n; j++) {
				if (fesnd[j] >= 0) a[j] += theta[fesnd[j]];
				if (feint[j] >= 0) { a[j] += theta[feint[j]]; b[j] += theta[feint[j]]; }
				if (ferec[j] >= 0) b[j] += theta[ferec[j]];
			}
			if (SIM_on && isev && i >= SIM_n0) {
				/* draw the event i from the model: the probability of the dyad (j,k) is proportional to exp(linear predictor) */
				double mxv = -1e308, Zs = 0.0, us, cum = 0.0;
				nwint pj = 0, pk = 0;
				int found = 0;
				for (j = 0; j < n; j++) {
					if (!actS[j]) continue;
					for (k = 0; k < n; k++) {
						double v;
						int32_t ps;
						if (j == k || !actS[k] || (sp->undir && k < j)) continue;
						if (sp->hasmask && sp->mask[j * n + k] == 0.0) continue;
						ps = st.pidx ? st.pidx[j * n + k] : -1;
						if (ps >= 0 && st.row[j].excl[ps]) continue;
						v = a[j] + b[k];
						if (ps >= 0) v += st.row[j].sig[ps];
						if (nD > 0) v += dsum[j * n + k];
						if (v > mxv) mxv = v;
					}
				}
				if (mxv < -1e307) { rc = 2; goto done; }
				for (j = 0; j < n; j++) {
					if (!actS[j]) continue;
					for (k = 0; k < n; k++) {
						double v;
						int32_t ps;
						if (j == k || !actS[k] || (sp->undir && k < j)) continue;
						if (sp->hasmask && sp->mask[j * n + k] == 0.0) continue;
						ps = st.pidx ? st.pidx[j * n + k] : -1;
						if (ps >= 0 && st.row[j].excl[ps]) continue;
						v = a[j] + b[k];
						if (ps >= 0) v += st.row[j].sig[ps];
						if (nD > 0) v += dsum[j * n + k];
						Zs += exp(v - mxv);
					}
				}
				us = sim_u01() * Zs;
				for (j = 0; j < n && !found; j++) {
					if (!actS[j]) continue;
					for (k = 0; k < n; k++) {
						double v;
						int32_t ps;
						if (j == k || !actS[k] || (sp->undir && k < j)) continue;
						if (sp->hasmask && sp->mask[j * n + k] == 0.0) continue;
						ps = st.pidx ? st.pidx[j * n + k] : -1;
						if (ps >= 0 && st.row[j].excl[ps]) continue;
						v = a[j] + b[k];
						if (ps >= 0) v += st.row[j].sig[ps];
						if (nD > 0) v += dsum[j * n + k];
						cum += exp(v - mxv);
						pj = j; pk = k;
						if (cum >= us) { found = 1; break; }
					}
				}
				s = pj; r = pk;
				((double *)sp->ev)[3 * i] = (double)(s + 1);
				((double *)sp->ev)[3 * i + 1] = (double)(r + 1);
				if (interval) {
					double wt = -log(sim_u01()) / (Zs * exp(mxv));
					((double *)sp->ev)[3 * i + 2] = wt;
					dt = wt;
					if (sp->hast && i > 0) ((double *)sp->abst)[i] = sp->abst[i - 1] + wt;
				}
			}
			/* the realised dyad */
			if (isev) {
				if (!actS[s] || !actS[r]) { rc = 2; goto done; }
				if (sp->hasmask && sp->mask[s * n + r] == 0.0) { rc = 2; goto done; }
				for (p = 0; p < P; p++) {
					double x = 0.0;
					int e = sp->par[p].eff;
					if (hA[p]) x += A[p][s];
					if (hB[p]) x += B[p][r];
					if (hS[p]) { double v = sval_one(sp, &st, e, sp->par[p].col, s, r); x += v; lsr_sig += theta[p] * v; }
					if (hD[p]) {
						int dq; double v = 0.0;
						for (dq = 0; dq < nD; dq++) if (dpar[dq] == p) v = Dv[(size_t)dq * unn * unn + (size_t)(s * n + r)];
						x += v; lsr_sig += theta[p] * v;
					}
					if (e == 19) x = (sp->par[p].col == s) ? 1.0 : 0.0;
					if (e == 20) x = (sp->par[p].col == r) ? 1.0 : 0.0;
					if (e == 21) x = ((sp->par[p].col == s) ? 1.0 : 0.0) + ((sp->par[p].col == r) ? 1.0 : 0.0);
					xs[p] = x;
				}
				lr = a[s] + b[r] + lsr_sig;
			}
			for (p = 0; p < P; p++) Ea[p] = 0.0;
			if (needE2) for (p = 0; p < P * P; p++) E2[p] = 0.0;
			if (!dense) {
				nwint nb0 = 0;
				Ma = -1e308; Mb = -1e308;
				for (j = 0; j < n; j++) {
					if (!actS[j]) continue;
					if (a[j] > Ma) Ma = a[j];
					if (b[j] > Mb) Mb = b[j];
					nb0++;
				}
				if (nb0 == 0) { rc = 1; goto done; }
				for (j = 0; j < n; j++) {
					ea[j] = actS[j] ? exp(a[j] - Ma) : 0.0;
					eb[j] = actS[j] ? exp(b[j] - Mb) : 0.0;
				}
				excl_sum(eb, XB1, n);
				excl_sum(ea, XA1, n);
				for (j = 0; j < n; j++) Z0 += ea[j] * XB1[j];
				if (!(Z0 > 1e-250) || !isfinite(Z0)) { rc = 1; goto done; }
				/* separable moments */
				for (p = 0; p < P; p++) {
					double s1 = 0.0;
					if (hA[p]) { const double *u = A[p]; for (j = 0; j < n; j++) s1 += ea[j] * u[j] * XB1[j]; }
					if (hB[p]) { const double *w = B[p]; for (j = 0; j < n; j++) s1 += eb[j] * w[j] * XA1[j]; }
					Esep[p] = s1;
				}
				if (needE2) {
					for (p = 0; p < P; p++) if (hB[p]) {
						const double *w = B[p];
						for (j = 0; j < n; j++) tmp[j] = eb[j] * w[j];
						excl_sum(tmp, XBw + (size_t)p * n, n);
					}
					for (p = 0; p < P; p++) for (q = p; q < P; q++) {
						double s2 = 0.0;
						if (hA[p] && hA[q]) { const double *u = A[p], *v = A[q]; for (j = 0; j < n; j++) s2 += ea[j] * u[j] * v[j] * XB1[j]; }
						if (hB[p] && hB[q]) { const double *u = B[p], *v = B[q]; for (j = 0; j < n; j++) s2 += eb[j] * u[j] * v[j] * XA1[j]; }
						if (hA[p] && hB[q]) { const double *u = A[p]; const double *xw = XBw + (size_t)q * n; for (j = 0; j < n; j++) s2 += ea[j] * u[j] * xw[j]; }
						if (hB[p] && hA[q]) { const double *u = A[q]; const double *xw = XBw + (size_t)p * n; for (j = 0; j < n; j++) s2 += ea[j] * u[j] * xw[j]; }
						Esep2[(size_t)p * P + q] = s2;
					}
				}
				for (p = 0; p < P; p++) Esup[p] = 0.0;
				if (needE2) for (p = 0; p < P * P; p++) Hsup[p] = 0.0;
				if (st.nbig > 0) { rc = 1; goto done; }
				if (st.np > 0) {
					for (k = 0; k < n; k++) for (q = 0; q < nb; q++) IBt[(size_t)k * (size_t)nb + (size_t)q] = B[bl[q]][k];
					/* the sparse correction, one sender row at a time: sums over the dyads of the row, then the parts of the sender */
					for (j = 0; j < n; j++) {
						Row *R = &st.row[j];
						double m0 = 0.0, eaj = ea[j];
						if (R->len == 0 || eaj == 0.0) continue;
						for (q = 0; q < nb; q++) mb[q] = 0.0;
						for (q = 0; q < (int)nss; q++) mss[q] = 0.0;
						for (q = 0; q < ns; q++) ms[q] = 0.0;
						if (needE2) {
							for (q = 0; q < (int)nbb; q++) mbb[q] = 0.0;
							for (q = 0; q < (int)nsb; q++) msb[q] = 0.0;
						}
						for (c = 0; c < R->len; c++) {
							int32_t kk = R->k[c];
							double ebk = eb[kk], w1, w2;
							const double *sv, *ib;
							int u, v;
							if (ebk == 0.0) continue;
							w1 = ebk * R->e1[c];
							w2 = ebk * R->ex[c];
							sv = R->sv + (size_t)c * (size_t)ns;
							ib = IBt + (size_t)kk * (size_t)nb;
							m0 += w1;
							for (u = 0; u < nb; u++) mb[u] += w1 * ib[u];
							for (u = 0; u < ns; u++) ms[u] += w2 * sv[u];
							if (needE2) {
								size_t pos = 0;
								for (u = 0; u < nb; u++) { double wu = w1 * ib[u]; for (v = u; v < nb; v++) mbb[pos++] += wu * ib[v]; }
								for (u = 0; u < ns; u++) {
									double wu = w2 * sv[u];
									for (v = 0; v < nb; v++) msb[(size_t)u * nb + v] += wu * ib[v];
								}
								pos = 0;
								for (u = 0; u < ns; u++) { double wu = w2 * sv[u]; for (v = u; v < ns; v++) mss[pos++] += wu * sv[v]; }
							}
							else {
								/* mss is only needed with the second moments */
							}
						}
						Zc += eaj * m0;
						for (p = 0; p < P; p++) {
							double ia = hA[p] ? A[p][j] : 0.0;
							double bsum = hB[p] ? mb[bpos[p]] : 0.0, ssum = hS[p] ? ms[spos[p]] : 0.0;
							iaF[p] = ia; mbF[p] = bsum; msF[p] = ssum;
							Esup[p] += eaj * (ia * m0 + bsum + ssum);
						}
						if (needE2) {
							for (p = 0; p < P; p++) {
								double iap = iaF[p];
								int bp = bpos[p], sp_ = spos[p];
								double *hrow = Hsup + (size_t)p * P;
								for (q = p; q < P; q++) {
									double iaq = iaF[q], t = 0.0;
									int bq = bpos[q], sq = spos[q];
									if (iap != 0.0) { t += iap * (iaq * m0 + mbF[q] + msF[q]); }
									if (iaq != 0.0) { t += iaq * (mbF[p] + msF[p]); }
									if (bp >= 0 && bq >= 0) { int lo = bp < bq ? bp : bq, hi = bp < bq ? bq : bp; t += mbb[(size_t)lo * (size_t)nb - (size_t)lo * (size_t)(lo - 1) / 2 + (size_t)(hi - lo)]; }
									if (sp_ >= 0 && sq >= 0) { int lo = sp_ < sq ? sp_ : sq, hi = sp_ < sq ? sq : sp_; t += mss[(size_t)lo * (size_t)ns - (size_t)lo * (size_t)(lo - 1) / 2 + (size_t)(hi - lo)]; }
									if (sq >= 0 && bp >= 0) t += msb[(size_t)sq * nb + bp];
									if (sp_ >= 0 && bq >= 0) t += msb[(size_t)sp_ * nb + bq];
									hrow[q] += eaj * t;
								}
							}
						}
					}
				}
				Zt = Z0 + Zc;
				if (!(Zt > 1e-6 * Z0) || !isfinite(Zt)) { rc = 1; goto done; }
				for (p = 0; p < P; p++) Ea[p] = (Esep[p] + Esup[p]) / Zt;
				if (needE2) for (p = 0; p < P; p++) for (q = p; q < P; q++) E2[(size_t)p * P + q] = (Esep2[(size_t)p * P + q] + Hsup[(size_t)p * P + q]) / Zt;
				logZ = Ma + Mb + log(Zt);
			}
			else {
				/* dense evaluator: all dyads j != k of the risk set, one global shift */
				double mx = -1e308, Z = 0.0;
				if (swt && isev && counted) {
					/* case-control sampling of the risk set: the observed dyad (weight 1) and sampnum of the other dyads, each with weight (R - 1) / sampnum */
					size_t nc = 0, q2;
					uint64_t z = (uint64_t)(sp->sampseed * 1000003.0) + (uint64_t)i * 0x9E3779B97F4A7C15ULL;
					for (c = 0; c < n * n; c++) swt[c] = 0.0;
					for (j = 0; j < n; j++) {
						if (!actS[j]) continue;
						for (k = 0; k < n; k++) {
							int32_t ps2;
							if (j == k || !actS[k] || (j == s && k == r) || (sp->undir && k < j)) continue;
							ps2 = st.pidx ? st.pidx[j * n + k] : -1;
							if (ps2 >= 0 && st.row[j].excl[ps2]) continue;
							scand[nc++] = (int32_t)(j * n + k);
						}
					}
					if ((size_t)sp->sampnum >= nc) { for (q2 = 0; q2 < nc; q2++) swt[scand[q2]] = 1.0; }
					else {
						double wsamp = (double)nc / (double)sp->sampnum;
						for (q2 = 0; q2 < (size_t)sp->sampnum; q2++) {
							uint64_t u;
							size_t pick;
							int32_t tmpv;
							z += 0x9E3779B97F4A7C15ULL; u = z;
							u = (u ^ (u >> 30)) * 0xBF58476D1CE4E5B9ULL; u = (u ^ (u >> 27)) * 0x94D049BB133111EBULL; u ^= u >> 31;
							pick = q2 + (size_t)(u % (uint64_t)(nc - q2));
							tmpv = scand[q2]; scand[q2] = scand[pick]; scand[pick] = tmpv;
							swt[scand[q2]] = wsamp;
						}
					}
					swt[s * n + r] = 1.0;
				}
				else if (swt) for (c = 0; c < n * n; c++) swt[c] = 1.0;
				for (j = 0; j < n; j++) {
					if (!actS[j]) continue;
					for (k = 0; k < n; k++) {
						double v;
						int32_t ps;
						if (j == k || !actS[k]) continue;
						if (sp->aom == 1 && k != (j == 0 ? 1 : 0)) continue;
						if (sp->aom == 2 && isev && j != s) continue;
						if (sp->undir && k < j) continue;
						ps = st.pidx ? st.pidx[j * n + k] : -1;
						if (ps >= 0 && st.row[j].excl[ps]) continue;
						v = a[j] + b[k];
						if (ps >= 0) v += st.row[j].sig[ps];
						if (nD > 0) v += dsum[j * n + k];
						if (swt && swt[j * n + k] == 0.0) continue;
						if (v > mx) mx = v;
					}
				}
				if (mx < -1e307) { rc = 2; goto done; }
				if (DG_out) for (c = 0; c < n * n; c++) DG_v[c] = NAN;
				for (j = 0; j < n; j++) {
					if (!actS[j]) continue;
					for (k = 0; k < n; k++) {
						double v, w;
						int32_t ps;
						int f[4], nf = 0, u;
						if (j == k || !actS[k]) continue;
						if (sp->aom == 1 && k != (j == 0 ? 1 : 0)) continue;
						if (sp->aom == 2 && isev && j != s) continue;
						if (sp->undir && k < j) continue;
						ps = st.pidx ? st.pidx[j * n + k] : -1;
						if (ps >= 0 && st.row[j].excl[ps]) continue;
						v = a[j] + b[k];
						if (ps >= 0) v += st.row[j].sig[ps];
						if (nD > 0) v += dsum[j * n + k];
						if (swt && swt[j * n + k] == 0.0) continue;
						w = exp(v - mx);
						if (swt) w *= swt[j * n + k];
						Z += w;
						if (DG_out) DG_v[j * n + k] = v;
						if (todo >= 1 || needE2) {
							for (p = 0; p < P; p++) {
								double x = 0.0;
								if (hA[p]) x += A[p][j];
								if (hB[p]) x += B[p][k];
								if (hS[p] && ps >= 0) x += st.row[j].sv[(size_t)ps * (size_t)ns + (size_t)spos[p]];
								ys[p] = x;
							}
							if (nFE > 0) {
								if (j > 0 && fesnd[j] >= 0) f[nf++] = fesnd[j];
								if (j > 0 && feint[j] >= 0) f[nf++] = feint[j];
								if (k > 0 && ferec[k] >= 0) f[nf++] = ferec[k];
								if (k > 0 && feint[k] >= 0) f[nf++] = feint[k];
							}
							for (dpos = 0; dpos < nD; dpos++) ys[dpar[dpos]] = Dv[(size_t)dpos * unn * unn + (size_t)(j * n + k)];
							for (p = 0; p < P; p++) if (ys[p] != 0.0) Ea[p] += w * ys[p];
							for (u = 0; u < nf; u++) Ea[f[u]] += w;
							if (needE2) {
								for (p = 0; p < P; p++) {
									double yp = ys[p];
									if (yp == 0.0) continue;
									for (q = p; q < P; q++) if (ys[q] != 0.0) E2[(size_t)p * P + q] += w * yp * ys[q];
								}
								for (u = 0; u < nf; u++) {
									int fu = f[u];
									for (p = 0; p < P; p++) {
										double yp = ys[p];
										if (yp == 0.0) continue;
										if (p < fu) E2[(size_t)p * P + fu] += w * yp; else E2[(size_t)fu * P + p] += w * yp;
									}
									for (q = 0; q < nf; q++) {
										int fq = f[q];
										if (fu <= fq) E2[(size_t)fu * P + fq] += w;
									}
								}
							}
						}
					}
				}
				if (!(Z > 0.0) || !isfinite(Z)) { rc = 2; goto done; }
				if (DG_out && counted) {
					double *e6 = DG_out + 6 * (size_t)i, vobs = 0.0, tol = 0.0, f, topm = 0.0;
					double *psn = DG_out + 6 * ((size_t)m + 1), *prc = psn + n;
					nwint gg = 0, qq = 0, RR = 0, nk, kk2;
					if (isev) { vobs = DG_v[s * n + r]; tol = 1e-10 * (1.0 + fabs(vobs)); }
					for (j = 0; j < n; j++) for (k = 0; k < n; k++) {
						double v = DG_v[j * n + k];
						if (isnan(v)) continue;
						DG_w[RR] = exp(v - mx);
						RR++;
						if (isev) { if (v > vobs + tol) gg++; else if (fabs(v - vobs) <= tol) qq++; }
						f = interval ? dt * exp(v) : exp(v - mx) / Z;
						if (!isfinite(f)) { rc = 2; goto done; }
						psn[j] += f; prc[k] += f;
					}
					e6[0] = (double)gg; e6[1] = (double)qq; e6[2] = (double)RR;
					e6[3] = isev ? vobs - (mx + log(Z)) : NAN;
					e6[4] = interval ? dt * exp(mx) * Z : 0.0;
					if (interval && !isfinite(e6[4])) { rc = 2; goto done; }
					if (isev) {
						qsort(DG_w, (size_t)RR, sizeof(double), cmp_desc);
						nk = (nwint)DG_k < RR ? (nwint)DG_k : RR;
						for (kk2 = 0; kk2 < nk; kk2++) topm += DG_w[kk2];
						e6[5] = topm / Z;
					}
					else e6[5] = NAN;
				}
				for (p = 0; p < P; p++) Ea[p] /= Z;
				if (needE2) for (p = 0; p < P; p++) for (q = p; q < P; q++) E2[(size_t)p * P + q] /= Z;
				logZ = mx + log(Z);
			}
			if (counted) {
				if (interval) {
					double rate;
					if (logZ > 700.0) { rc = (dense ? 2 : 1); goto done; }
					rate = dt * exp(logZ);
					lltot += (isev ? lr : 0.0) - rate;
					if (todo >= 1) for (p = 0; p < P; p++) gacc[p] += (isev ? xs[p] : 0.0) - rate * Ea[p];
					if (todo >= 2) for (p = 0; p < P; p++) for (q = p; q < P; q++) H[p * P + q] -= rate * E2[(size_t)p * P + q];
				}
				else {
					lltot += lr - logZ;
					if (todo >= 1) for (p = 0; p < P; p++) gacc[p] += xs[p] - Ea[p];
					if (todo >= 2) for (p = 0; p < P; p++) for (q = p; q < P; q++) H[p * P + q] -= E2[(size_t)p * P + q] - Ea[p] * Ea[q];
					if (Exx) for (p = 0; p < P; p++) Exx[p] += E2[(size_t)p * P + p];
				}
			}
			if (DG_res && counted && isev && todo >= 2) {
				for (p = 0; p < P; p++) {
					DG_res[(size_t)i * 2 * (size_t)P + (size_t)p] = xs[p] - Ea[p];
					DG_res[(size_t)i * 2 * (size_t)P + (size_t)P + (size_t)p] = E2[(size_t)p * P + p] - Ea[p] * Ea[p];
				}
			}
			if (sp->aom == 1 && isev) r = rreal;
			if (isev) {
				if (state_update(&st, s, r)) { rc = 909; goto done; }
				if (st.row) {
					if (st.has7 || st.has13) refresh_row(&st, s);        /* the dyadic statistics of the other effects are static */
					if (st.has8 || st.has14) refresh_row(&st, r);
					refresh_touched(&st);
				}
			}
		}
		*ll = lltot;
		for (p = 0; p < P; p++) g[p] = gacc[p];
		if (todo >= 2) for (p = 0; p < P; p++) for (q = p + 1; q < P; q++) H[q * P + p] = H[p * P + q];
	}
done:
	free(ws); free(psbuf); free(actS);
fin:
	free(Dv); free(dsum); free(swt); free(scand); ext_free(&ex);
	free(hA); free(hB); free(hS); free(hD); free(dpar); free(bl); free(sl); free(bpos); free(spos); free(fesnd); free(ferec); free(feint); free(A); free(B);
	state_free(&st);
	return rc;
}


/* ------------------------------------------------------------------
   Typed events (remstats consider_type, FEtype): the risk set is the set of triples (c, j, k) (event type c, sender j, receiver k).
   Every parameter is a statistic of the history (inertia ... recency; counts of the past events of one type or of all types) of the
   dyad (j,k), restricted to the candidates of one type c (interact), or the dummy of a type (FEtype). The likelihood is the softmax over all
   triples (ordinal) or the rate integral over them (interval). The dense evaluator only: full memory, no scaling, none of the other options.
   ------------------------------------------------------------------ */
static int run_typed(const Spec *sp, const double *theta, int todo, double *ll, double *g, double *H, double *Exx) {
	nwint n = sp->n, m = sp->m, i, j, k, c;
	int P = sp->P, C = sp->ntype, tm = sp->tmode, p, q, rc = 0, interval = (sp->mode == 1), nE = 1 + (tm > 0 ? C : 0), t;
	size_t unn = (size_t)n, nn = unn * unn;
	Ext *E = NULL;
	int *hq = NULL, *hh = NULL, *hy = NULL, *hf = NULL;     /* per parameter: statistic, history (0 all, 1+type), candidate type (-1 any), 1 = fixed effect */
	double *Dv = NULL, *vv = NULL, *ys = NULL, *Ea = NULL, *E2 = NULL, *xs = NULL, *gacc = NULL;
	double lltot = 0.0;

	if (sp->hasmask || sp->haswin || sp->sampnum > 0 || sp->aom || sp->undir || sp->hasw || sp->memmode != 0 || sp->ntv || sp->nus || sp->nint) {
		SF_error("rem_sim: typed events cannot be combined with riskset(), entry(), exit(), sampnum(), actor(), undirected, evweight, memory() or the covariate statistics\n");
		return 198;
	}
	if (!sp->abst) return 198;
	hq = (int *)calloc((size_t)P + 1, sizeof(int)); hh = (int *)calloc((size_t)P + 1, sizeof(int));
	hy = (int *)calloc((size_t)P + 1, sizeof(int)); hf = (int *)calloc((size_t)P + 1, sizeof(int));
	E = (Ext *)calloc((size_t)nE, sizeof(Ext));
	Dv = (double *)calloc((size_t)(P + 1) * nn, sizeof(double));
	vv = (double *)calloc((size_t)C * nn, sizeof(double));
	ys = (double *)calloc((size_t)P + 1, sizeof(double)); Ea = (double *)calloc((size_t)P + 1, sizeof(double));
	xs = (double *)calloc((size_t)P + 1, sizeof(double)); gacc = (double *)calloc((size_t)P + 1, sizeof(double));
	E2 = (double *)calloc((size_t)P * (size_t)P + 1, sizeof(double));
	if (!hq || !hh || !hy || !hf || !E || !Dv || !vv || !ys || !Ea || !xs || !gacc || !E2) { rc = 909; goto fin; }
	for (t = 0; t < nE; t++) {
		if (ext_init(&E[t], sp)) { rc = 909; goto fin; }
		E[t].tsel = (t == 0) ? -1 : t - 1;
	}
	for (p = 0; p < P; p++) {
		int e = sp->par[p].eff, col = sp->par[p].col, qx = e - XE0;
		if (e < XE0 || !(qx <= 17 || qx == XFET)) { SF_error("rem_sim: typed events: only the history statistics (inertia, reciprocity, degrees, two-paths, recency) and the fixed effects of the types are available\n"); rc = 198; goto fin; }
		hq[p] = qx;
		if (qx == XFET) { hf[p] = 1; hy[p] = col + 1; hh[p] = 0; }
		else {
			if (sp->xscal[qx] != 0) { SF_error("rem_sim: typed events: scaling is not available\n"); rc = 198; goto fin; }
			if (tm == 0) { hh[p] = 0; hy[p] = -1; }
			else if (tm == 1) { hh[p] = 1 + col; hy[p] = -1; }
			else { hh[p] = 1 + col / C; hy[p] = col % C; }
		}
	}
	if (todo >= 2) for (p = 0; p < P * P; p++) H[p] = 0.0;
	for (p = 0; p < P; p++) { Exx[p] = 0.0; gacc[p] = 0.0; }
	for (i = 0; i <= m; i++) {
		int isev = (i < m), counted, ct = 0;
		nwint s = 0, r = 0;
		double dt = 0.0, tcur, mx = -1e308, Z = 0.0, lr = 0.0, logZ;
		if (i == m && !(interval && sp->dtc > 0.0)) break;
		counted = (i >= sp->ncond);
		if (isev) { s = (nwint)sp->ev[3 * i] - 1; r = (nwint)sp->ev[3 * i + 1] - 1; dt = sp->ev[3 * i + 2]; ct = (int)sp->etype[i] - 1; }
		else dt = sp->dtc;
		tcur = isev ? sp->abst[i] : (m > 0 ? sp->abst[m - 1] + sp->dtc : 0.0);
		for (t = 0; t < nE; t++) ext_advance(&E[t], sp, i, tcur);
		for (p = 0; p < P; p++) if (!hf[p]) {
			ext_fill(&E[hh[p]], hq[p], 0, sp->xuniq[hq[p]], tcur, NULL, NULL);
			memcpy(Dv + (size_t)p * nn, E[hh[p]].X, nn * sizeof(double));
		}
		for (c = 0; c < C; c++) for (j = 0; j < n; j++) for (k = 0; k < n; k++) {
			double v = 0.0;
			if (j == k) { vv[(size_t)c * nn + (size_t)(j * n + k)] = NAN; continue; }
			for (p = 0; p < P; p++) {
				double y;
				if (hf[p]) y = (hy[p] == (int)c) ? 1.0 : 0.0;
				else y = (hy[p] < 0 || hy[p] == (int)c) ? Dv[(size_t)p * nn + (size_t)(j * n + k)] : 0.0;
				v += theta[p] * y;
			}
			vv[(size_t)c * nn + (size_t)(j * n + k)] = v;
			if (v > mx) mx = v;
		}
		if (isev) {
			lr = vv[(size_t)ct * nn + (size_t)(s * n + r)];
			for (p = 0; p < P; p++) {
				if (hf[p]) xs[p] = (hy[p] == ct) ? 1.0 : 0.0;
				else xs[p] = (hy[p] < 0 || hy[p] == ct) ? Dv[(size_t)p * nn + (size_t)(s * n + r)] : 0.0;
			}
		}
		for (p = 0; p < P; p++) Ea[p] = 0.0;
		for (p = 0; p < P * P; p++) E2[p] = 0.0;
		for (c = 0; c < C; c++) for (j = 0; j < n; j++) for (k = 0; k < n; k++) {
			double v = vv[(size_t)c * nn + (size_t)(j * n + k)], w;
			if (isnan(v)) continue;
			w = exp(v - mx);
			Z += w;
			for (p = 0; p < P; p++) {
				if (hf[p]) ys[p] = (hy[p] == (int)c) ? 1.0 : 0.0;
				else ys[p] = (hy[p] < 0 || hy[p] == (int)c) ? Dv[(size_t)p * nn + (size_t)(j * n + k)] : 0.0;
			}
			for (p = 0; p < P; p++) {
				double yp = ys[p];
				if (yp == 0.0) continue;
				Ea[p] += w * yp;
				for (q = p; q < P; q++) if (ys[q] != 0.0) E2[(size_t)p * P + q] += w * yp * ys[q];
			}
		}
		if (!(Z > 0.0) || !isfinite(Z)) { rc = 2; goto fin; }
		for (p = 0; p < P; p++) Ea[p] /= Z;
		for (p = 0; p < P; p++) for (q = p; q < P; q++) E2[(size_t)p * P + q] /= Z;
		logZ = mx + log(Z);
		if (counted) {
			if (interval) {
				double rate;
				if (logZ > 700.0) { rc = 2; goto fin; }
				rate = dt * exp(logZ);
				lltot += (isev ? lr : 0.0) - rate;
				for (p = 0; p < P; p++) gacc[p] += (isev ? xs[p] : 0.0) - rate * Ea[p];
				if (todo >= 2) for (p = 0; p < P; p++) for (q = p; q < P; q++) H[p * P + q] -= rate * E2[(size_t)p * P + q];
			}
			else {
				lltot += lr - logZ;
				for (p = 0; p < P; p++) gacc[p] += xs[p] - Ea[p];
				if (todo >= 2) for (p = 0; p < P; p++) for (q = p; q < P; q++) H[p * P + q] -= E2[(size_t)p * P + q] - Ea[p] * Ea[q];
				for (p = 0; p < P; p++) Exx[p] += E2[(size_t)p * P + p];
			}
		}
	}
	*ll = lltot;
	for (p = 0; p < P; p++) g[p] = gacc[p];
	if (todo >= 2) for (p = 0; p < P; p++) for (q = p + 1; q < P; q++) H[q * P + p] = H[p * P + q];
fin:
	if (E) { for (t = 0; t < nE; t++) ext_free(&E[t]); }
	free(E); free(hq); free(hh); free(hy); free(hf); free(Dv); free(vv); free(ys); free(Ea); free(E2); free(xs); free(gacc);
	return rc;
}

/* ------------------------------------------------------------------
   Blob reading
   ------------------------------------------------------------------ */
static int spec_read(Spec *sp, nwint L) {
	nwint i, pos;
	int k, c, e;
	memset(sp, 0, sizeof(Spec));
	sp->blob = (double *)malloc((size_t)L * sizeof(double));
	if (!sp->blob) return 909;
	for (i = 0; i < L; i++) {
		ST_double v;
		SF_vdata(1, (ST_int)(i + 1), &v);
		sp->blob[i] = v;
	}
	if (L < HDR || (int)sp->blob[0] != REM_PROTOCOL) return 198;
	sp->n = (nwint)sp->blob[1];
	sp->m = (nwint)sp->blob[2];
	sp->mode = (int)sp->blob[3];
	sp->ncond = (int)sp->blob[4];
	sp->dtc = sp->blob[5];
	sp->ncs = (int)sp->blob[6]; sp->ncr = (int)sp->blob[7]; sp->nci = (int)sp->blob[8]; sp->nce = (int)sp->blob[9];
	sp->hasmask = sp->blob[10] != 0.0; sp->haswin = sp->blob[11] != 0.0; sp->hasdrop = sp->blob[12] != 0.0;
	for (k = 0; k < NEFF; k++) sp->act[k] = sp->blob[16 + k] != 0.0;
	sp->memmode = (int)sp->blob[XH_MEM]; sp->mv1 = sp->blob[XH_MEM + 1]; sp->mv2 = sp->blob[XH_MEM + 2];
	sp->hast = sp->blob[XH_HAST] != 0.0;
	for (k = 0; k < NXMAX; k++) {
		sp->xact[k] = (int)sp->blob[XH_FLAG + k];
		sp->xscal[k] = (int)sp->blob[XH_FLAG + NXMAX + k];
		sp->xuniq[k] = sp->blob[XH_FLAG + 2 * NXMAX + k] != 0.0;
	}
	sp->ntv = (int)sp->blob[XH_NTV];
	sp->hasw = (int)sp->blob[XH_HASW]; sp->nus = (int)sp->blob[XH_NUS]; sp->nint = (int)sp->blob[XH_NINT];
	sp->aom = (int)sp->blob[XH_AOM]; sp->undir = (int)sp->blob[XH_UNDIR]; sp->sampnum = (int)sp->blob[XH_SAMP]; sp->sampseed = sp->blob[XH_SAMP + 1];
	sp->ntype = (int)sp->blob[XH_NTYPE]; sp->tmode = (int)sp->blob[XH_TMODE]; sp->fetype = (int)sp->blob[XH_FETYPE];
	sp->extq = NULL; sp->extc = NULL; sp->etype = NULL;
	if (sp->ntype < 0 || sp->ntype > 1000 || sp->tmode < 0 || sp->tmode > 2) return 198;
	if (sp->memmode < 0 || sp->memmode > 3 || sp->ntv < 0 || sp->nus < 0 || sp->nint < 0 || sp->sampnum < 0 || sp->aom < 0 || sp->aom > 2) return 198;
	if (sp->n < 2 || sp->m < 1) return 198;
	if (sp->n * sp->n > 2000000000LL) { SF_error("rem_sim: too many actors\n"); return 198; }
	if (sp->mode != 0 && sp->mode != 1) return 198;
	if (sp->ncond < 0 || sp->ncond >= sp->m) return 198;
	if (sp->ncs < 0 || sp->ncr < 0 || sp->nci < 0 || sp->nce < 0) return 198;
	{ int anyx = 0; for (k = 0; k < NXMAX; k++) if (sp->xact[k] > 0) anyx = 1; if (anyx && !sp->hast) return 198; }
	pos = HDR;
	sp->ev = sp->blob + pos; pos += 3 * sp->m;
	if (sp->ntype > 0) { sp->etype = sp->blob + pos; pos += sp->m; }
	if (sp->hast) { sp->abst = sp->blob + pos; pos += sp->m; }
	if (sp->ntv > 0) { sp->tvx = sp->blob + pos; pos += (nwint)sp->ntv * (sp->m + 1) * sp->n; }
	sp->usx = NULL; sp->evw = NULL; sp->intab = NULL;
	if (sp->nus > 0) { sp->usx = sp->blob + pos; pos += (nwint)sp->nus * (sp->m + 1) * sp->n * sp->n; }
	if (sp->hasw) { sp->evw = sp->blob + pos; pos += sp->m; }
	if (sp->nint > 0) { sp->intab = sp->blob + pos; pos += 2 * (nwint)sp->nint; }
	sp->cs = sp->blob + pos; pos += sp->n * sp->ncs;
	sp->cr = sp->blob + pos; pos += sp->n * sp->ncr;
	sp->ci = sp->blob + pos; pos += sp->n * sp->nci;
	sp->C = sp->blob + pos; pos += sp->n * sp->n * sp->nce;
	if (sp->hasmask) { sp->mask = sp->blob + pos; pos += sp->n * sp->n; }
	if (sp->haswin) { sp->lo = sp->blob + pos; pos += sp->n; sp->hi = sp->blob + pos; pos += sp->n; }
	/* the parameters of the full model */
	{
		nwint cnt = 0;
		for (e = 1; e <= NEFF; e++) if (sp->act[e - 1]) {
			int nc = 1;
			if (e == 9) nc = sp->ncs; else if (e == 10) nc = sp->ncr; else if (e == 11) nc = sp->nci; else if (e == 12) nc = sp->nce;
			else if (e >= 19 && e <= 21) nc = (int)sp->n - 1;
			cnt += nc;
		}
		for (e = 0; e < NXMAX; e++) if (sp->xact[e] > 0) cnt += sp->xact[e];
		sp->Pall = (int)cnt;
		sp->pall = (Par *)calloc((size_t)(cnt > 0 ? cnt : 1), sizeof(Par));
		sp->par = (Par *)calloc((size_t)(cnt > 0 ? cnt : 1), sizeof(Par));
		if (!sp->pall || !sp->par) return 909;
		cnt = 0;
		for (e = 1; e <= NEFF; e++) if (sp->act[e - 1]) {
			int nc = 1;
			if (e == 9) nc = sp->ncs; else if (e == 10) nc = sp->ncr; else if (e == 11) nc = sp->nci; else if (e == 12) nc = sp->nce;
			else if (e >= 19 && e <= 21) nc = (int)sp->n - 1;
			for (c = 0; c < nc; c++) { sp->pall[cnt].eff = e; sp->pall[cnt].col = (e >= 19 && e <= 21) ? c + 1 : c; cnt++; }
		}
		{
			int tvb = 0, nxb = 0;
			sp->extq = (int *)calloc((size_t)(cnt + 64), sizeof(int)); sp->extc = (int *)calloc((size_t)(cnt + 64), sizeof(int));
			if (!sp->extq || !sp->extc) return 909;
			for (e = 0; e < NXMAX; e++) if (sp->xact[e] > 0) {
				for (c = 0; c < sp->xact[e]; c++) {
					sp->pall[cnt].eff = XE0 + e;
					sp->pall[cnt].col = ((e >= XTV0 && e <= 25) ? tvb + c : ((e >= XUS || sp->ntype > 0) ? c : 0));
					if (e < XINT) { sp->extq[nxb] = e; sp->extc[nxb] = sp->pall[cnt].col; nxb++; }
					cnt++;
				}
				if (e >= XTV0 && e <= 25) tvb += sp->xact[e];
			}
			sp->nextb = nxb;
			if (tvb != sp->ntv) return 198;
			if (sp->xact[XUS] != sp->nus || sp->xact[XINT] != sp->nint) return 198;
			for (c = 0; c < 2 * sp->nint; c++) if (sp->intab[c] < 0 || (int)sp->intab[c] >= nxb) return 198;
		}
	}
	if (sp->hasdrop) { sp->drop = sp->blob + pos; pos += sp->Pall; }
	if (pos != L) return 198;
	if (sp->etype) for (i = 0; i < sp->m; i++) if (!(sp->etype[i] >= 1.0 && sp->etype[i] <= (double)sp->ntype)) { SF_error("rem_sim: an event type is outside 1..C\n"); return 198; }
	for (i = 0; i < sp->m; i++) {
		double a = sp->ev[3 * i], b = sp->ev[3 * i + 1];
		if (!(a >= 1.0 && a <= (double)sp->n && b >= 1.0 && b <= (double)sp->n) || a == b) {
			SF_error("rem_sim: an event has a sender or receiver outside 1..n, or sender == receiver\n");
			return 198;
		}
	}
	sp->P = 0;
	for (k = 0; k < sp->Pall; k++) if (!sp->hasdrop || sp->drop[k] == 0.0) sp->par[sp->P++] = sp->pall[k];
	return 0;
}

/* ------------------------------------------------------------------
   Plugin entry point
   ------------------------------------------------------------------ */
STDLL stata_call(int argc, char *argv[]) {
	char *argbuf, *tok;
	int code, todo, Pt, k, rc = 0, usedense = 0;
	nwint L;
	double *theta = NULL, *g = NULL, *H = NULL, *Exx = NULL, ll = 0.0;
	Spec sp;

	if (argc < 1) { SF_error("rem_sim: missing argument string\n"); return 198; }
	argbuf = (char *)malloc(strlen(argv[0]) + 1);
	if (!argbuf) return 909;
	strcpy(argbuf, argv[0]);
	tok = strtok(argbuf, " \t");
	code = tok ? (int)atof(tok) : 0;
	if (code == 99) {
		free(argbuf);
		SF_vstore(2, 1, (ST_double)REM_PROTOCOL);
		return 0;
	}
#ifndef REM_NO_DIAG    /* -DREM_NO_DIAG builds a plugin as it was before code 40 (the tests use it to check the message of an old plugin) */
	if (code == 98) {      /* diagnostics level: 1 = code 40 (per-event ranks, expected counts) available */
		free(argbuf);
		SF_vstore(2, 1, 1.0);
		return 0;
	}
	if (code != 20 && code != 21 && code != 22 && code != 30 && code != 40 && code != 42) {
#else
	if (code != 20 && code != 21 && code != 22 && code != 30) {
#endif
		free(argbuf);
		SF_error("rem_sim: unknown algorithm code (plugin and package versions do not match)\n");
		return 198;
	}
	{
		char *t1 = strtok(NULL, " \t"), *t2 = strtok(NULL, " \t"), *t3 = strtok(NULL, " \t");
		if (!t1 || !t2 || !t3) { free(argbuf); SF_error("rem_sim: short argument string\n"); return 198; }
		L = (nwint)atof(t1);
		todo = (int)atof(t2);
		Pt = (int)atof(t3);
	}
	if (Pt < 0 || Pt > 100000) { free(argbuf); return 198; }
	theta = (double *)calloc((size_t)(Pt > 0 ? Pt : 1), sizeof(double));
	g = (double *)calloc((size_t)(Pt > 0 ? Pt : 1), sizeof(double));
	H = (double *)calloc((size_t)(Pt > 0 ? Pt : 1) * (size_t)(Pt > 0 ? Pt : 1), sizeof(double));
	Exx = (double *)calloc((size_t)(Pt > 0 ? Pt : 1), sizeof(double));
	if (!theta || !g || !H || !Exx) { free(argbuf); free(theta); free(g); free(H); free(Exx); return 909; }
	for (k = 0; k < Pt; k++) {
		char *t = strtok(NULL, " \t");
		if (!t) { free(argbuf); free(theta); free(g); free(H); free(Exx); return 198; }
		theta[k] = atof(t);
	}
	{
		char *tseed = strtok(NULL, " \t");
		SIM_z = tseed ? (uint64_t)(atof(tseed)) * 0x2545F4914F6CDD1DULL + 12345ULL : 12345ULL;
	}
	free(argbuf);

	rc = spec_read(&sp, L);
	if (rc == 0 && code == 30) {
		/* every parameter of the model, at theta = 0 */
		for (k = 0; k < sp.Pall; k++) sp.par[k] = sp.pall[k];
		sp.P = sp.Pall;
		for (k = 0; k < Pt; k++) theta[k] = 0.0;
		todo = 2;
	}
	if (rc == 0 && sp.P != Pt) { SF_error("rem_sim: parameter count does not match the model\n"); rc = 198; }
	if (rc == 0 && sp.ntype > 0 && (code == 40 || code == 42)) { SF_error("rem_sim: residuals and simulation are not available for typed events\n"); rc = 198; }
	if (rc == 0 && code == 42) {
		/* simulation: events SIM_n0 .. m-1 are drawn from the model at theta (todo = number of events kept from the data) */
		size_t q, mm = (size_t)sp.m;
		sp.blob = sp.blob;
		SIM_on = 1; SIM_n0 = todo < 0 ? 0 : (todo > (int)sp.m ? (int)sp.m : todo);
		rc = run(&sp, theta, 0, 1, 0, &ll, g, H, Exx);
		SIM_on = 0;
		if (rc == 0) {
			SF_vstore(2, 1, ll);
			for (q = 0; q < mm; q++) {
				SF_vstore(2, (ST_int)(2 + 3 * q), sp.ev[3 * q]);
				SF_vstore(2, (ST_int)(3 + 3 * q), sp.ev[3 * q + 1]);
				SF_vstore(2, (ST_int)(4 + 3 * q), sp.ev[3 * q + 2]);
			}
		}
		free(sp.blob); free(sp.pall); free(sp.par); free(sp.extq); free(sp.extc);
		free(theta); free(g); free(H); free(Exx);
		return rc;
	}
	if (rc == 0 && code == 40) {
		/* diagnostics: dense evaluation at theta; todo carries k (the top-k of the hit measure) */
		size_t nn = (size_t)sp.n * (size_t)sp.n, tot = 6 * ((size_t)sp.m + 1) + 2 * (size_t)sp.n + 2 * (size_t)sp.P * (size_t)sp.m, q;
		double *res;
		DG_k = todo < 1 ? 1 : todo;
		DG_out = (double *)calloc(tot, sizeof(double));
		DG_v = (double *)malloc(nn * sizeof(double));
		DG_w = (double *)malloc(nn * sizeof(double));
		if (!DG_out || !DG_v || !DG_w) rc = 909;
		else {
			for (q = 0; q < 6 * ((size_t)sp.m + 1); q++) DG_out[q] = NAN;
			DG_res = DG_out + 6 * ((size_t)sp.m + 1) + 2 * (size_t)sp.n;
			for (q = 0; q < 2 * (size_t)sp.P * (size_t)sp.m; q++) DG_res[q] = NAN;
			rc = run(&sp, theta, 2, 1, 0, &ll, g, H, Exx);
			if (rc == 0) {
				res = DG_out;
				SF_vstore(2, 1, ll);
				for (q = 0; q < tot; q++) SF_vstore(2, (ST_int)(2 + q), isnan(res[q]) ? SV_missval : res[q]);
			}
			else if (rc == 1 || rc == 2) { SF_vstore(2, 1, SV_missval); rc = 0; }
		}
		free(DG_out); free(DG_v); free(DG_w);
		DG_out = NULL; DG_v = NULL; DG_w = NULL; DG_res = NULL;
		free(sp.blob); free(sp.pall); free(sp.par); free(sp.extq); free(sp.extc);
		free(theta); free(g); free(H); free(Exx);
		return rc;
	}
	if (rc == 0) {
		int wantexx = (code == 30);
		if (sp.ntype > 0) { usedense = 1; rc = run_typed(&sp, theta, todo, &ll, g, H, Exx); }
		else if (code == 21) { usedense = 1; rc = run(&sp, theta, todo, 1, wantexx, &ll, g, H, Exx); }
		else {
			rc = run(&sp, theta, todo, 0, wantexx, &ll, g, H, Exx);
			if (rc == 1 && code != 22) { usedense = 1; rc = run(&sp, theta, todo, 1, wantexx, &ll, g, H, Exx); }
		}
	}
	if (rc == 1 || rc == 2) {
		/* gave up (code 22) or no finite normaliser: a missing log likelihood */
		SF_vstore(2, 1, SV_missval);
		rc = 0;
	}
	else if (rc == 0) {
		int bad = !isfinite(ll);
		for (k = 0; k < Pt; k++) if (!isfinite(g[k])) bad = 1;
		if (todo >= 2) for (k = 0; k < Pt * Pt; k++) if (!isfinite(H[k])) bad = 1;
		SF_vstore(2, 1, bad ? SV_missval : ll);
		for (k = 0; k < Pt; k++) SF_vstore(2, (ST_int)(2 + k), bad ? SV_missval : g[k]);
		if (todo >= 2) for (k = 0; k < Pt * Pt; k++) SF_vstore(2, (ST_int)(2 + Pt + k), bad ? SV_missval : H[k]);
		for (k = 0; k < Pt; k++) SF_vstore(2, (ST_int)(2 + Pt + Pt * Pt + k), Exx[k]);
		SF_vstore(2, (ST_int)(2 + Pt + Pt * Pt + Pt), (ST_double)usedense);
	}
	free(sp.blob); free(sp.pall); free(sp.par); free(sp.extq); free(sp.extc);
	free(theta); free(g); free(H); free(Exx);
	return rc;
}
