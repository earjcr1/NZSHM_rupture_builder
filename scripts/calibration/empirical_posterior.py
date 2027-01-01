"""The empirical probability's length scales and their uncertainty (2026-12-16, the user's choice: passing probabilities
taken straight from Biasi & Wesnousky's (and, for steps and gaps, Rodriguez Padilla et al.'s) observations, by simple
curves fitted to them,
the tails extrapolated, the uncertainty propagated; no stress model).

The model (Build.java's EMPIRICAL PROBABILITY): each step of a rupture passes with
    q = exp(-w (1 - g) d / LAM_SS - g d / LAM_GAP - (1 - w) (1 - g) d / LAM_DS - A / LAM_BEND),
w the departing subsection's strike-slip share (|cos rake| / (|cos rake| + |sin rake|) from 2026-12-22; cos^2 before), d the jump distance on the fault traces (km;
2026-12-18, the user's choice, as Biasi & Wesnousky and Rodriguez Padilla et al. measured theirs: the closest approach of
the two subsections' surface traces in map view, 0 within the mapping tolerance; before, OpenSHA's 3D surface distance; 0
along a fault), g the jump's gap share (2026-12-17, the user's choice: steps and gaps apart, blended by angle): cos^2 of the
angle between the departing subsection's direction of travel and the jump path (its leading edge midpoint to the
landing's trailing trace end, in map view; mid-depth edge midpoints until 2026-12-18), 0 at 90 deg or more; so a jump straight ahead, between faults end to end,
is a gap, one sideways or back, between overlapping faults, a step, and one between faults offset and apart is split.
A the turn between the travel directions (degrees), charged whatever the mechanism (2026-12-17, the user's choice:
dip-slip bends as strike-slip ones; before, w A, dip-slip bends passing, as B&W 2017 find no trend with angle for them:
LAM_BEND is fitted to strike-slip bends alone; the notebook's DS_BEND_CHARGED c, 1 by default, mixes the two as one choice
for the whole model, the bend factor c f_BEND(sum A) + (1 - c) f_BEND(sum w A); 0.5 tried 2026-12-18 late). An oblique subsection's decay rates per km are its shares' weighted means
of the strike-slip and dip-slip rates (2026-12-16, the user's choice); a jump's gap share takes LAM_GAP whatever the
mechanism (2026-12-19, the user's choice; there are no dip-slip gap data, and from 2026-12-17 to 12-19 LAM_DS took a
dip-slip jump's whole distance), its step share LAM_SS or LAM_DS by the strike-slip share. Mechanism changes are not charged (and, from
2027-01-01, not limited: MAX_KAGAN_DEG 180). A path's P is
exp(-X_SS / LAM_SS - X_GAP / LAM_GAP - X_DS / LAM_DS - X_BEND / LAM_BEND), its exposures summed over its steps; its mean
over the posterior below, f_SS(X_SS) f_GAP(X_GAP) f_DS(X_DS) f_BEND(X_BEND), f(X) = E[exp(-X / lambda)], exactly.

Data (B&W's convention: logit of the raw pass rate = logit q + ln(N_pass / N_stop), each class weighing equally; each
data set its own offset):
  strike-slip steps (2026-12-17, the user's choice: steps and gaps apart; B&W's steps pooled with Rodriguez Padilla et
      al.'s step-overs, each data set its own offset, both sharing LAM_SS; the posterior half that with the step-overs
      of 1 km or more, half that with all, as the gaps):
    B&W 2016 steps: Table 5, whole-km widths 1-6 (62 passed, 26 stopped) and the five ending steps over 6 km (8, 9, 10,
      10, 10 km, from the per-event Table 1); measured at right angles to the trace or its continuation;
    Rodriguez Padilla et al. (2024, GRL; rp2024_stepovers.csv, from their geometries.csv) strike-slip step-overs
      (spaces between parallel, overlapping faults, by width): of 1 km or more (B&W's cut), 3 breached (to 1.9 km) and
      27 not (to 85 km); all 71, 41 breached (from 0.06 km) and 30 not (from 0.70 km; 38 of the 41 under 1 km
      breached).
    The half with the step-overs of 1 km or more: 3.44 km (2.67-4.52); with all, 2.87 km (2.32-3.60). B&W's steps,
      from 1 km, are in both halves (none smaller). Rodriguez Padilla's step-overs alone: from 1 km 5.05 km (1.99-11.8),
      all 1.85 km (1.24-2.87).
    --no-pool-rp: B&W's steps alone, LAM_SS 3.32 km (2.57-4.41).
    Before 2026-12-17 Rodriguez Padilla et al.'s gaps of 1 km or more were pooled in too, gaps charged as steps:
      LAM_SS 3.85 km (3.09-4.91).
  strike-slip gaps (2026-12-17, the user's choice): Rodriguez Padilla et al.'s (rp2024_gaps.csv, from their
      geometries.csv; spaces between coplanar faults, by length), the posterior half that from the gaps of 1 km or more
      (B&W's cut: 45 breached, to 15.4 km; 4 not, 2.1-4.0 km; alone 6.05 km, 3.57-13.4) and half that from all 130
      (125 breached, from 0.15 km; 5 not, 0.73-4.0 km; alone 3.96 km, 2.57-7.36). In B&W's convention the fit depends
      on the cut (from 2 km, 8.16 km): each data set's offset is its own pass/stop ratio, and the small gaps are nearly
      all breached. Rodriguez Padilla et al.'s gaps and step-overs differ most in their raw breach rates (45 of 49
      against 3 of 30 from 1 km), which the offsets absorb: from 1 km their length scales nearly agree (6.05 and 5.05 km).
    --no-pool-rp: no gap data; gaps as B&W's steps (LAM_GAP's posterior LAM_SS's).
  dip-slip steps: B&W 2016 Tables 1-2, per event, measured at the surface as their strike-slip steps (normal and reverse
      pooled: 32 passed, to 12 km; 7 stopped, to 5 km). Apart (2026-12-18, considered and declined by the user: the
      reverse fit rests on two stops): normal 24 passed, 5 stopped, 6.04 km (3.59-12.6); reverse 8 passed (1-12 km), 2
      stopped (1, 3.4 km), 12.9 km (5.59-53.8). Not used: Zhang, Mao & Slemmons (1999, Tectonophysics 308), five Basin
      and Range normal events, all in B&W 2016 but measured differently (discontinuities over 0.5 km wide; a stop where
      the main slip stopped or was much impeded): crossed 0.3-5.0 km, stopped 5.2-13.3 km; alone 5.84 km (3.32-11.3); in
      place of B&W's for those five events, the pooled LAM_DS 6.47 km (4.48-10.1). One length scale for all steps, strike-slip
      and dip-slip (each data set its own offset), would be 4.39 km (3.55-5.53); apart they fit better by 2.9 in log
      likelihood (a likelihood-ratio p of about 0.016).
  strike-slip bends (2026-12-18, the user's choice: B&W's alone, the bends they analysed themselves, one posterior):
    B&W 2017 Table 1 (bw2017_table1.csv, parse_bw2017.py): interior bends passed, end bends stopped, of 5 deg or more:
      140 and 51. Their passing ratios (2017 Fig. 8; 2021 Fig. 4c) are binned from 5 deg (bins centred at 7.5, 12.5,
      ... deg), and their passing curve below about 10 deg (2021 Fig. 4d, Table 2, to 0.999 at 0 deg) is a smooth
      extrapolation. Left out: their 11 interior bends of 2-4 deg, since a rupture ending at so small a bend is coded as
      ending at something else (ends of 0, -1 or -2, left out), so bends under 5 deg could only count as passes (with
      them: 26.0 deg, 21.7-31.7).
    Why B&W's alone: they fit straight lines of at least 5-7 km to the traces and count every interior bend between
      them on its own, an out-and-back as two (Table 1: in the 33 strike-slip ruptures with two or more interior bends,
      the bends sum to 2,156 deg, their net deflections to 516 deg), and B&W 2021 charge their curve at every ~7 km
      subsection boundary of UCERF3, angles in 3D: as Build charges every turn between its subsections (3.8-12 km
      long, median 8.8 km, at 75 km). Rodriguez Padilla et al.'s bends (rp2024_bends.csv; 313 breached and 76 not, of
      5 deg or more) measure a double bend (out and back, median 0.8 km long, below the subsections' scale) as one
      angle; their single and double bends fit one length scale (23.1 and 28.9 deg apart), and charging a double
      bend's two turns each would need 57.7 deg.
    Before 2026-12-18 (2026-12-17, the user's choice): B&W's pooled with Rodriguez Padilla et al.'s, each data set its
      own offset, the posterior half from the bends of 5 deg or more (25.8 deg, 23.1-29.2) and half from all (23.9 deg,
      21.4-26.8): LAM_BEND 24.8 deg (21.8-28.4). Rodriguez Padilla's alone (from 5 deg): 25.2 deg (21.9-29.3); their
      releasing and restraining double bends 31.2 and 26.9 deg (overlapping: not split).
Each length scale's posterior: flat prior on ln lambda, on a grid (0.1 to 3000); a mixture's components each normalised
before they are added. The four are independent (separate data).
The prior (2026-12-21, the user's request; the notebook's LENGTH_SCALE_PRIOR): 'log_uniform', flat in ln lambda (the
default, as before); or 'jeffreys', each component's Jeffreys prior, the square root of the expected Fisher information
in kappa = 1/lambda of its observations (every feature's width or angle, passed or stopped, its data set's offset held
fixed), summed over its data sets. For pass/stop data it goes as kappa^-1/2 at large lambda (flat in ln lambda:
kappa^-1; flat in 1/lambda: kappa^0), so it thins the upper tails, most where there are few stops: LAM_DS 7.05 km
(4.61-12.3), its mean factor at a 96 km step 1.5e-4 against 2.9e-4.

Result: LAM_SS 3.11 km (90% 2.41-4.26), LAM_GAP 4.85 km (2.78-11.1), LAM_DS 7.51 km (4.80-13.7), LAM_BEND 27.1 deg
(22.5-33.2). A stretched exponential exp(-(x/lam)^k) was tried (2026-12-16): strike-slip steps' maximum likelihood k is
1.00 (then pooled with the gaps); bends' k 1.24 (0.88-1.62), log likelihood 1.0 better than k = 1; the dip-slip steps
leave k to the prior. So k = 1.

Maduo's two surface gaps (Yuan et al. 2022: 20 and 38 km, breached, over slip at depth) are left out: one event,
published for being extreme, which would double LAM_GAP (10.3 km, 5.9-22.9). As raw pass rates instead of B&W's
convention, the gaps alone give 36 km: the convention, not the data, decides.

The posterior mean of P at long jumps is set by the upper tail of the length scales' posteriors: for a strike-slip step
exposure of 50 km it is 19 times the P at the median lambda, at 75 km 385 times (B&W's steps alone: 10 and 126 times;
the step-overs from 1 km, unmixed, until 2026-12-17: 7.9 and 76);
for gaps, 85 and 3600 times (its posterior is wide: few unbreached gaps); for bends, B&W's alone (from 2026-12-18), 1.61
times at 240 deg and 6.33 at 480 deg (pooled with Rodriguez Padilla's, 2026-12-17 to 12-18: 1.31 and 2.9).
Gauss-Hermite nodes (3 per length scale, 2026-12-16) missed that by up to 46% per rupture (Wellington, against 125
nodes); hence the exposures, and the posterior itself, written whole: rows param,lambda,weight (param lam_ss_km,
lam_gap_km, lam_ds_km, lam_bend_deg), the grid's points whose weight is at least 1e-30 of the largest, weights normalised
per param (Build's arg 29; the notebook writes it in the run folder as prob_posterior.csv).

    python empirical_posterior.py [--no-pool-rp] [--prior jeffreys] [--out prob_posterior.csv]
prints the posteriors (and the mean P's inflation) and writes the posterior."""
import argparse, math, os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))


def rep(x, n):
    return [x] * n


SS_STEP_PASS = rep(1, 26) + rep(2, 21) + rep(3, 10) + rep(4, 3) + rep(5, 2)
SS_STEP_STOP = rep(1, 6) + rep(2, 10) + rep(3, 4) + rep(4, 2) + rep(5, 2) + rep(6, 2) + [8, 9, 10, 10, 10]
NORMAL_PASS = [1, 1, 1, 1, 1.5, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 7, 7, 10]
REVERSE_PASS = [1, 2, 2, 6, 8, 10, 10, 12]
NORMAL_STOP, REVERSE_STOP = [1.5, 2, 2, 3, 5], [1, 3.4]


def bends(amin=5.0):
    """B&W 2017's strike-slip bends of amin degrees or more (bw2017_table1.csv): passed (interior) and stopped (end)
    angles, and the number of events. Ends of 0, -1 or -2 are their codes for ends at something other than a bend, and
    left out; their stopping bends are all of 5 deg or more, 11 of their interior bends 2-4 deg."""
    t = pd.read_csv(os.path.join(HERE, 'bw2017_table1.csv'), dtype=str).fillna('')
    t = t[t.mech == 'S']
    nums = lambda s: [float(x) for x in s.split(';') if x not in ('', '0')]
    xp, xs = [], []
    for _, r in t.iterrows():
        xp += [a for a in nums(r.interior) if a >= amin and a > 0]
        xs += [float(v) for v in (r.end1, r.end2) if v not in ('', 'ND') and float(v) >= amin and float(v) > 0]
    return xp, xs, len(t)


def rp_bends(amin=5.0):
    """Rodriguez Padilla et al.'s strike-slip bends of amin degrees or more (rp2024_bends.csv): passed (breached) and
    stopped (unbreached) angles, a double bend as one angle. Not used since 2026-12-18 (LAM_BEND from B&W's alone); kept for
    comparison."""
    t = pd.read_csv(os.path.join(HERE, 'rp2024_bends.csv'), comment='#')
    t = t[t.angle_deg >= amin]
    return t.angle_deg[t.breached == 1].tolist(), t.angle_deg[t.breached == 0].tolist()


def rp_stepovers(amin=0.0):
    """Rodriguez Padilla et al.'s strike-slip step-overs of amin km or more (rp2024_stepovers.csv): passed (breached) and
    stopped (unbreached) widths."""
    t = pd.read_csv(os.path.join(HERE, 'rp2024_stepovers.csv'), comment='#')
    t = t[t.width_km >= amin]
    return t.width_km[t.breached == 1].tolist(), t.width_km[t.breached == 0].tolist()


def rp_gaps(amin=0.0):
    """Rodriguez Padilla et al.'s strike-slip gaps of amin km or more (rp2024_gaps.csv): passed (breached) and stopped
    (unbreached) lengths."""
    t = pd.read_csv(os.path.join(HERE, 'rp2024_gaps.csv'), comment='#')
    t = t[t.length_km >= amin]
    return t.length_km[t.breached == 1].tolist(), t.length_km[t.breached == 0].tolist()


def data(pool_rp=True):
    """per length scale: its posterior's components, (weight, data sets) each, a data set (passed, stopped, what); and its
    unit. A component's posterior is its data sets' likelihoods multiplied (flat prior on ln lambda), normalised; the
    length scale's, its components' posteriors in proportion to their weights (one component: that posterior)."""
    bp, bs, ne = bends()
    bw = (SS_STEP_PASS, SS_STEP_STOP, 'strike-slip steps (B&W 2016)')
    if pool_rp:   # steps: half the posterior with the step-overs of 1 km or more, half with all (2026-12-17, the user's
        #           choice: as the gaps; B&W's steps, from 1 km, in both halves)
        steps = [(0.5, [bw, (*rp_stepovers(1.0), 'strike-slip step-overs of 1 km or more (Rodriguez Padilla et al. 2024)')]),
                 (0.5, [bw, (*rp_stepovers(), 'strike-slip step-overs, all (Rodriguez Padilla et al. 2024)')])]
    else:
        steps = [(1.0, [bw])]
    if pool_rp:   # gaps: half the posterior from the gaps of 1 km or more, half from all (2026-12-17, the user's choice)
        gaps = [(0.5, [(*rp_gaps(1.0), 'strike-slip gaps of 1 km or more (Rodriguez Padilla et al. 2024)')]),
                (0.5, [(*rp_gaps(), 'strike-slip gaps, all (Rodriguez Padilla et al. 2024)')])]
    else:         # no gap data: gaps as B&W's steps
        gaps = [(1.0, [bw])]
    # bends: B&W's alone, of 5 deg or more, one posterior, pool_rp or not (2026-12-18, the user's choice; pooled with
    # Rodriguez Padilla et al.'s, half from 5 deg and half from all, 2026-12-17 to 12-18)
    bend = [(1.0, [(bp, bs, f'strike-slip bends of 5 deg or more (B&W 2017, {ne} events)')])]
    return {'lam_ss_step_km': (steps, 'km'),
            'lam_ss_gap_km': (gaps, 'km'),
            'lam_ds_step_km': ([(1.0, [(NORMAL_PASS + REVERSE_PASS, NORMAL_STOP + REVERSE_STOP, 'dip-slip steps (B&W 2016)')])], 'km'),
            'lam_ss_bend_deg': (bend, 'deg')}


GRID = np.linspace(math.log(0.1), math.log(3000), 4001)


def loglik(P, S, grid=GRID):
    """log likelihood of q = exp(-x / lambda) on a grid of ln lambda, in B&W's convention"""
    P, S = np.asarray(P, float), np.asarray(S, float)
    lam = np.exp(grid)
    c = math.log(len(P) / len(S))
    def l(x, s):
        a = -x[None, :] / lam[:, None]          # ln q
        b = np.log(-np.expm1(a))                # ln (1 - q)
        return -np.logaddexp(0, -s * (a - b + c))
    return l(P, 1).sum(1) + l(S, -1).sum(1)


PARAMS = {'lam_ss_step_km': 'lam_ss_km', 'lam_ss_gap_km': 'lam_gap_km', 'lam_ds_step_km': 'lam_ds_km',
          'lam_ss_bend_deg': 'lam_bend_deg'}   # data() -> Build's param names


PRIORS = ('log_uniform', 'jeffreys')


def log_jeffreys(sets, grid=GRID):
    """ln of a component's Jeffreys prior on the grid of ln lambda: sqrt of the expected Fisher information in kappa =
    1/lambda of its data sets' observations (each feature, passed or stopped, by its width or angle x; P(pass) =
    sigmoid(logit q + c), c its data set's offset, as loglik), times |d kappa / d ln lambda| = kappa"""
    k = np.exp(-grid)
    I = 0
    with np.errstate(over='ignore', under='ignore', divide='ignore'):
        for P, S, _ in sets:
            x = np.asarray(list(P) + list(S), float)
            c = math.log(len(P) / len(S))
            a = -np.outer(k, x)                         # ln q
            om = -np.expm1(a)                           # 1 - q
            z = a - np.log(om) + c                      # logit P(pass)
            e = np.exp(-np.abs(z))
            I = I + np.sum(e / (1 + e) ** 2 * (x[None, :] / om) ** 2, axis=1)   # p (1 - p) (dz / d kappa)^2
        return 0.5 * np.log(I) - grid


def density(comps, grid=GRID, prior='log_uniform'):
    """a length scale's posterior on the grid (weights summing to 1): its components' posteriors, each normalised,
    in proportion to their weights; prior: 'log_uniform' (flat in ln lambda) or 'jeffreys' (each component's own)"""
    assert prior in PRIORS, prior
    W = 0
    for wt, sets in comps:
        L = sum(loglik(P, S, grid) for P, S, _ in sets) + (log_jeffreys(sets, grid) if prior == 'jeffreys' else 0)
        w = np.exp(L - L.max())
        W = W + wt * w / w.sum()
    return W / W.sum()


def posterior(pool_rp=True, floor=1e-30, grid=GRID, prior='log_uniform'):
    """{Build's param: (lambdas, weights)}: each length scale's posterior on the grid, the points with weight >= floor x
    the largest, weights normalised"""
    out = {}
    for name, (comps, unit) in data(pool_rp).items():
        W = density(comps, grid, prior); keep = W >= floor * W.max()
        out[PARAMS[name]] = (np.exp(grid[keep]), W[keep] / W[keep].sum())
    return out


def write_posterior(path, pool_rp=True, prior='log_uniform'):
    """the posterior as Build reads it (arg 29): param,lambda,weight"""
    with open(path, 'w') as f:
        f.write('param,lambda,weight\n')
        for par, (lam, w) in posterior(pool_rp, prior=prior).items():
            f.writelines(f'{par},{l!r},{x!r}\n' for l, x in zip(lam.tolist(), w.tolist()))
    return path


def quantile(W, p, grid=GRID):
    """the p quantile of a posterior on the grid (weights summing to 1)"""
    return math.exp(grid[np.searchsorted(np.cumsum(W), p)])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--pool-rp', action=argparse.BooleanOptionalAction, default=True,
                    help="use Rodriguez Padilla et al.'s step-overs (pooled into LAM_SS) and gaps (LAM_GAP) (default; "
                         "--no-pool-rp: B&W's alone, gaps as B&W's steps). Bends are B&W's alone either way.")
    ap.add_argument('--prior', choices=PRIORS, default='log_uniform',
                    help="the length scales' prior: flat in ln lambda (default) or each component's Jeffreys prior")
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    post = posterior(a.pool_rp, prior=a.prior)
    for name, (comps, unit) in data(a.pool_rp).items():
        for wt, sets in comps:
            for P, S, what in sets:
                print(f'{what}: {len(P)} passed, {len(S)} stopped' + (f' (weight {wt:g})' if len(comps) > 1 else ''))
            if len(comps) > 1:
                W = density([(1.0, sets)], prior=a.prior)
                print(f'  this component alone: lambda {quantile(W, .5):.3g} {unit} (90% {quantile(W, .05):.3g}-{quantile(W, .95):.3g})')
        W = density(comps, prior=a.prior)
        lam, w = post[PARAMS[name]]
        med = lam[np.searchsorted(np.cumsum(w), 0.5)]
        xs = (5, 10, 20, 50, 75) if unit == 'km' else (30, 60, 120, 240, 480)
        print(f'  {PARAMS[name]}: lambda {quantile(W, .5):.3g} {unit} (90% {quantile(W, .05):.3g}-{quantile(W, .95):.3g}); {len(lam)} rows written; '
              'mean P / P at the median: ' + ', '.join(f'{x:g} {unit} {(w @ np.exp(-x / lam)) / math.exp(-x / med):.3g}' for x in xs))
    if a.out:
        write_posterior(a.out, a.pool_rp, a.prior)
        print('written:', a.out)


if __name__ == '__main__':
    main()
