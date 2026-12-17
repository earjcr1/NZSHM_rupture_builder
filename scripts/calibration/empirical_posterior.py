"""The empirical probability's length scales and their uncertainty (2026-12-16, the user's choice: passing probabilities
taken straight from Biasi & Wesnousky's observations, by simple curves fitted to them, the tails extrapolated, the
uncertainty propagated; no stress model).

The model (Build.java's EMPIRICAL PROBABILITY): each step of a rupture passes with
    q = exp(-w d / LAM_SS - (1 - w) d / LAM_DS - w A / LAM_BEND),
w = cos^2(rake) of the departing subsection (its strike-slip share), d the jump distance (km; 0 along a fault and at a
junction), A the turn between the travel directions (degrees): an oblique subsection's decay rates are its shares'
weighted means of the strike-slip and dip-slip rates (2026-12-16, the user's choice). Dip-slip bends pass (B&W 2017: no
trend with angle). Gaps are steps (d is the end-to-end distance). Mechanism changes are left to the Kagan limit. A path's
P is exp(-X_SS / LAM_SS - X_DS / LAM_DS - X_BEND / LAM_BEND), its exposures summed over its steps; its mean over the
posterior below, f_SS(X_SS) f_DS(X_DS) f_BEND(X_BEND), f(X) = E[exp(-X / lambda)], exactly.

Data (B&W's convention: logit of the raw pass rate = logit q + ln(N_pass / N_stop), each class weighing equally; each
data set its own offset):
  strike-slip distances (2026-12-16, the user's choice: B&W's steps pooled with Rodriguez Padilla et al.'s gaps and
      step-overs, for the narrower posterior; each data set its own offset, all three sharing LAM_SS):
    B&W 2016 steps: Table 5, whole-km widths 1-6 (62 passed, 26 stopped) and the five ending steps over 6 km (8, 9, 10,
      10, 10 km, from the per-event Table 1);
    Rodriguez Padilla et al. (2024, GRL; their geometries.csv) strike-slip gaps and step-overs of 1 km or more (B&W's
      cut): gaps 45 breached (to 15.4 km), 4 not; step-overs 3 breached (to 1.9 km), 27 not (to 85 km).
    --no-pool-rp: B&W's steps alone, LAM_SS 3.32 km (2.57-4.41; ln sd 0.163 against the pooled 0.142);
  dip-slip steps: B&W 2016 Tables 1-2, per event (normal and reverse pooled: 32 passed, to 12 km; 7 stopped, to 5 km;
      too few to fit apart: normal 6.0 km, reverse 12.9 km (5.6-54));
  strike-slip bends (2026-12-17, the user's choice: B&W's pooled with Rodriguez Padilla et al.'s, as the steps; each
      data set its own offset, both sharing LAM_BEND):
    B&W 2017 Table 1 (bw2017_table1.csv, parse_bw2017.py): interior bends of 5 deg or more passed, end bends of 5 deg
      or more stopped (140 and 51);
    Rodriguez Padilla et al. (2024; rp2024_bends.csv, from their geometries.csv): bends of 5 deg or more (B&W's cut),
      breached passed, unbreached stopped (313, to 46.6 deg, and 76, 6.6-66.7 deg); a double bend (out and back, median
      0.8 km long) as one angle.
    --no-pool-rp: B&W's alone, LAM_BEND 27.1 deg (22.5-33.2; ln sd 0.118 against the pooled 0.071). Rodriguez Padilla's
      alone: 25.2 deg (21.9-29.3); their releasing and restraining double bends 31.2 and 26.9 deg (overlapping: not
      split); their single and double bends 23.1 and 28.9 deg as one angle, one length scale fitting both (log
      likelihood 0.6 better split). Charging a double bend's two turns each, as Build does along a path, would need
      57.7 deg: Build over-penalises out-and-back wiggles in the traces (charging the net change in direction over a
      few km instead: the user, 2026-12-17, "we can wait").
Each length scale's posterior: flat prior on ln lambda, on a grid (0.1 to 3000). The three are independent (separate data).

Result: LAM_SS 3.85 km (90% 3.09-4.91), LAM_DS 7.51 km (4.80-13.7), LAM_BEND 25.8 deg (23.1-29.2). A stretched
exponential exp(-(x/lam)^k) was tried (2026-12-16): strike-slip steps' maximum likelihood k is 1.00; bends' k 1.24
(0.88-1.62), log likelihood 1.0 better than k = 1; the dip-slip steps leave k to the prior. So k = 1.

Gaps fitted alone agree with the steps (2026-12-16): Rodriguez Padilla et al.'s 130 strike-slip gaps (125 breached), in
B&W's convention, lambda 4.0 km (2.6-7.4); with Maduo's two (Yuan et al. 2022: 20 and 38 km, breached) 8.7 km. As raw
pass rates instead, 36 km: the convention, not the data, decides. With Maduo too, LAM_SS would be 4.95 km (3.97-6.32):
one event, 1.1 km (left out: an event published for being extreme).

The posterior mean of P at long jumps is set by the upper tail of the length scales' posteriors: for a strike-slip
exposure of 50 km it is 4.0 times the P at the median lambda, at 75 km 19 times (B&W's steps alone: 10 and 126 times); for
bends, 1.22 times at 240 deg and 2.25 at 480 deg (B&W's bends alone: 1.61 and 6.33).
Gauss-Hermite nodes (3 per length scale, 2026-12-16) missed that by up to 46% per rupture (Wellington, against 125
nodes); hence the exposures, and the posterior itself, written whole: rows param,lambda,weight (param lam_ss_km, lam_ds_km,
lam_bend_deg), the grid's points whose weight is at least 1e-30 of the largest, weights normalised per param (Build's arg
29; the notebook writes it in the run folder as prob_posterior.csv).

    python empirical_posterior.py [--no-pool-rp] [--out prob_posterior.csv]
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
RP_GAP_PASS = [1.051, 1.052, 1.089, 1.143, 1.152, 1.17, 1.266, 1.278, 1.33, 1.33, 1.35, 1.395, 1.416, 1.468, 1.505, 1.594,
               1.595, 1.754, 1.805, 1.862, 1.878, 1.914, 1.922, 1.948, 1.983, 2.041, 2.058, 2.068, 2.077, 2.285, 2.516,
               2.577, 2.694, 2.731, 2.812, 2.874, 2.919, 3.236, 4.462, 5.404, 6.413, 6.802, 7.325, 7.41, 15.449]
RP_GAP_STOP = [2.072, 3.018, 3.763, 3.981]
RP_STEPOVER_PASS = [1.008, 1.116, 1.868]
RP_STEPOVER_STOP = [1.446, 1.593, 1.814, 1.85, 2.47, 2.538, 3.179, 3.186, 3.217, 5.842, 6.031, 6.702, 8.885, 8.969, 9.235,
                    11.663, 13.904, 16.241, 18.376, 19.774, 21.915, 25.083, 27.607, 35.997, 38.384, 45.755, 84.784]


def bends(amin=5.0):
    t = pd.read_csv(os.path.join(HERE, 'bw2017_table1.csv'), dtype=str).fillna('')
    t = t[t.mech == 'S']
    nums = lambda s: [float(x) for x in s.split(';') if x not in ('', '0')]
    xp, xs = [], []
    for _, r in t.iterrows():
        xp += [a for a in nums(r.interior) if a >= amin]
        xs += [float(v) for v in (r.end1, r.end2) if v not in ('', 'ND') and float(v) >= amin]
    return xp, xs, len(t)


def rp_bends(amin=5.0):
    """Rodriguez Padilla et al.'s strike-slip bends of amin degrees or more (rp2024_bends.csv): passed (breached) and
    stopped (unbreached) angles, a double bend as one angle."""
    t = pd.read_csv(os.path.join(HERE, 'rp2024_bends.csv'), comment='#')
    t = t[t.angle_deg >= amin]
    return t.angle_deg[t.breached == 1].tolist(), t.angle_deg[t.breached == 0].tolist()


def data(pool_rp=True):
    """per length scale: its data sets, (passed, stopped, what) each, and its unit"""
    bp, bs, ne = bends()
    rbp, rbs = rp_bends()
    rp = [(RP_GAP_PASS, RP_GAP_STOP, 'strike-slip gaps of 1 km or more (Rodriguez Padilla et al. 2024)'),
          (RP_STEPOVER_PASS, RP_STEPOVER_STOP, 'strike-slip step-overs of 1 km or more (Rodriguez Padilla et al. 2024)')]
    return {'lam_ss_step_km': ([(SS_STEP_PASS, SS_STEP_STOP, 'strike-slip steps (B&W 2016)')] + (rp if pool_rp else []), 'km'),
            'lam_ds_step_km': ([(NORMAL_PASS + REVERSE_PASS, NORMAL_STOP + REVERSE_STOP, 'dip-slip steps (B&W 2016)')], 'km'),
            'lam_ss_bend_deg': ([(bp, bs, f'strike-slip bends of 5 deg or more (B&W 2017, {ne} events)')]
                                + ([(rbp, rbs, 'strike-slip bends of 5 deg or more (Rodriguez Padilla et al. 2024)')] if pool_rp else []), 'deg')}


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


PARAMS = {'lam_ss_step_km': 'lam_ss_km', 'lam_ds_step_km': 'lam_ds_km', 'lam_ss_bend_deg': 'lam_bend_deg'}   # data() -> Build's param names


def posterior(pool_rp=True, floor=1e-30, grid=GRID):
    """{Build's param: (lambdas, weights)}: each length scale's posterior on the grid, the points with weight >= floor x
    the largest, weights normalised"""
    out = {}
    for name, (sets, unit) in data(pool_rp).items():
        L = sum(loglik(P, S, grid) for P, S, _ in sets)
        W = np.exp(L - L.max()); keep = W >= floor
        out[PARAMS[name]] = (np.exp(grid[keep]), W[keep] / W[keep].sum())
    return out


def write_posterior(path, pool_rp=True):
    """the posterior as Build reads it (arg 29): param,lambda,weight"""
    with open(path, 'w') as f:
        f.write('param,lambda,weight\n')
        for par, (lam, w) in posterior(pool_rp).items():
            f.writelines(f'{par},{l!r},{x!r}\n' for l, x in zip(lam.tolist(), w.tolist()))
    return path


def quantile(L, p, grid=GRID):
    W = np.exp(L - L.max()); W /= W.sum()
    return math.exp(grid[np.searchsorted(np.cumsum(W), p)])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--pool-rp', action=argparse.BooleanOptionalAction, default=True,
                    help="pool Rodriguez Padilla et al.'s gaps and step-overs into LAM_SS and their bends into LAM_BEND "
                         "(default; --no-pool-rp: B&W's alone)")
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    post = posterior(a.pool_rp)
    for name, (sets, unit) in data(a.pool_rp).items():
        L = 0
        for P, S, what in sets:
            L = L + loglik(P, S)
            print(f'{what}: {len(P)} passed, {len(S)} stopped')
        lam, w = post[PARAMS[name]]
        med = lam[np.searchsorted(np.cumsum(w), 0.5)]
        xs = (5, 10, 20, 50, 75) if unit == 'km' else (30, 60, 120, 240, 480)
        print(f'  lambda {quantile(L, .5):.3g} {unit} (90% {quantile(L, .05):.3g}-{quantile(L, .95):.3g}); {len(lam)} rows written; '
              'mean P / P at the median: ' + ', '.join(f'{x:g} {unit} {(w @ np.exp(-x / lam)) / math.exp(-x / med):.3g}' for x in xs))
    if a.out:
        write_posterior(a.out, a.pool_rp)
        print('written:', a.out)


if __name__ == '__main__':
    main()
