"""The conserved probability's parameters, M0 and DSIG, and their uncertainty (2026-12-15, the user's request to propagate it).

The model (Build.java's CONSERVED PROBABILITY): an option passes with q = 1 - exp(-s slip / (M0 + DSIG margin)), s the
model 1 pooled dCFF median per metre of slip, slip the rupture so far's average slip (NZSHM22's scaling from its area),
margin 1 + 2 (P.n)(P.u): 0 for a step between parallel faults, 1 - cos 2A for a strike-slip bend of angle A.

Data: Biasi & Wesnousky's strike-slip passing and stopping features, as counts: steps (2016, Table 5: whole-km widths
1-6, 62 passed, 26 stopped) and bends (2017, Table 1, bw2017_table1.csv from parse_bw2017.py: 42 events, interior
bends of 5 deg or more passed, end bends of 5 deg or more stopped). B&W's convention (their passing ratio of fractions,
so each class weighs equally): logit of the raw pass rate = logit q + ln(N_pass / N_stop). Each feature's q is the
mean over the calibration configurations of its width or angle (calib_scores.csv: s from Stiff.java on synthetic
vertical right-lateral steps (releasing and restraining, with and without overlap) and bends (releasing and restraining),
made by make_configs.py and scored by score.py; sides unknown in the data), for a source of SRC_KM (40 km: the slip
2.11 m). Flat prior on ln M0 and ln DSIG; the posterior on a 161 x 161 grid.

Result (40 km): M0 0.94 MPa x/ 1.16 (1 sd), DSIG 5.8 MPa x/ 1.29, correlation -0.37 (in the logs); the maximum
likelihood 0.93, 6.0. The earlier point calibration (least squares on B&W's published curves, 2026-12-15), 0.87 and
8.75, lies inside (log likelihood 1.4 below the maximum). An event bootstrap of the bends gives a narrower spread
(x/ 1.12, x/ 1.18). The source length is a larger uncertainty than the data's: at 20 km M0 0.60, DSIG 4.0; at 80 km
1.39, 8.2 (the fit scales M0 with s x slip); not included here.

Nodes: Gauss-Hermite, N1 x N2 points on the posterior's principal axes (whitened by its mean and covariance), each
weight times the ratio of the posterior to its Gaussian approximation at the node, normalised. 5 x 5 (25 nodes) is the
notebook's: on the lower North Island at 50 km, each rupture's mean P within 0.34% of an 11 x 11 set's at the 99th
percentile (1.5% at most; 3 x 3: 2%, 7%).

    python conserved_posterior.py [--src-km 40] [--nodes 5 5] [--out prob_nodes.csv]
prints the posterior and writes the nodes (node,M0_MPa,dsig_MPa,weight; the notebook's PROB_CONSERVED NODES)."""
import argparse, math, os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
STEP_W = np.arange(1, 7)
STEP_PASS = np.array([26, 21, 10, 3, 2, 0])
STEP_STOP = np.array([6, 10, 4, 2, 2, 2])


def slip(Ls, W=20.0):
    A = Ls * W
    return 10 ** (1.5 * (math.log10(A) + 4.2) + 9.05) / (3e10 * A * 1e6)


def setup(src_km, amin=5.0):
    d = pd.read_csv(os.path.join(HERE, 'calib_scores.csv'))
    d = d[d.src_km == src_km]
    sl = slip(src_km)
    st = d[d.kind == 'step']
    S_step = [st[st.w == w].s.values * sl for w in STEP_W]
    bd = d[d.kind == 'bend']
    AA = np.sort(bd.A.unique())
    SR = np.array([bd[(bd.A == a) & (bd.side == 'releasing')].s.iloc[0] for a in AA]) * sl
    ST = np.array([bd[(bd.A == a) & (bd.side == 'restraining')].s.iloc[0] for a in AA]) * sl
    t = pd.read_csv(os.path.join(HERE, 'bw2017_table1.csv'), dtype=str).fillna('')
    t = t[t.mech == 'S']
    nums = lambda s: [float(x) for x in s.split(';') if x not in ('', '0')]
    xp, xs = [], []
    for _, r in t.iterrows():
        xp += [a for a in nums(r.interior) if a >= amin]
        xs += [float(v) for v in (r.end1, r.end2) if v not in ('', 'ND') and float(v) >= amin]
    return dict(sl=sl, S_step=S_step, AA=AA, SR=SR, ST=ST, xp=np.array(xp), xs=np.array(xs), n_events=len(t))


def q1(S, M):
    return np.where(S > 0, 1 - np.exp(-np.maximum(S, 0) / M), 0.0)


def loglik(D, M0, DS):
    def ll(q, npass, nstop, o):
        q = np.clip(q, 1e-12, 1 - 1e-12)
        z = np.log(q) - np.log1p(-q) + o
        return -np.sum(npass * np.logaddexp(0, -z)) - np.sum(nstop * np.logaddexp(0, z))
    qs = np.array([np.mean(q1(S, M0)) for S in D['S_step']])
    l = ll(qs, STEP_PASS, STEP_STOP, math.log(STEP_PASS.sum() / STEP_STOP.sum()))
    def qb(A):
        mg = 1 - np.cos(2 * np.radians(A))
        return (q1(np.interp(A, D['AA'], D['SR']), M0 + DS * mg) + q1(np.interp(A, D['AA'], D['ST']), M0 + DS * mg)) / 2
    o = math.log(len(D['xp']) / len(D['xs']))
    return l + ll(qb(D['xp']), 1, 0, o) + ll(qb(D['xs']), 0, 1, o)


def posterior(src_km=40.0, n=161):
    D = setup(src_km)
    lm = np.linspace(math.log(0.2), math.log(4), n)
    ld = np.linspace(math.log(1), math.log(60), n)
    L = np.array([[loglik(D, math.exp(a), math.exp(b)) for b in ld] for a in lm])
    return D, lm, ld, L


def nodes(lm, ld, L, n1, n2):
    from scipy.interpolate import RegularGridInterpolator
    W = np.exp(L - L.max()); W /= W.sum()
    A, B = np.meshgrid(lm, ld, indexing='ij')
    mu = np.array([(W * A).sum(), (W * B).sum()])
    c = (W * (A - mu[0]) * (B - mu[1])).sum()
    C = np.array([[(W * (A - mu[0]) ** 2).sum(), c], [c, (W * (B - mu[1]) ** 2).sum()]])
    Lc = np.linalg.cholesky(C)
    lp = RegularGridInterpolator((lm, ld), L - L.max(), bounds_error=False, fill_value=-np.inf)
    x1, w1 = np.polynomial.hermite_e.hermegauss(n1)
    x2, w2 = np.polynomial.hermite_e.hermegauss(n2)
    rows = []
    for a, wa in zip(x1, w1):
        for b, wb in zip(x2, w2):
            th = mu + Lc @ np.array([a, b])
            rows.append((math.exp(th[0]), math.exp(th[1]), wa * wb * math.exp(float(lp(th[None, :])[0]) + 0.5 * (a * a + b * b))))
    rows = np.array(rows)
    rows[:, 2] /= rows[:, 2].sum()
    return mu, C, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--src-km', type=float, default=40.0)
    ap.add_argument('--nodes', type=int, nargs=2, default=(5, 5))
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    D, lm, ld, L = posterior(a.src_km)
    i, j = np.unravel_index(np.argmax(L), L.shape)
    mu, C, rows = nodes(lm, ld, L, *a.nodes)
    sa, sb = math.sqrt(C[0, 0]), math.sqrt(C[1, 1])
    print(f'source {a.src_km:g} km (slip {D["sl"]:.2f} m); steps {STEP_PASS.sum()} passed, {STEP_STOP.sum()} stopped; '
          f'bends: {D["n_events"]} events, {len(D["xp"])} passed, {len(D["xs"])} stopped')
    print(f'maximum likelihood: M0 {math.exp(lm[i]):.3f} MPa, DSIG {math.exp(ld[j]):.2f} MPa')
    print(f'posterior: M0 {math.exp(mu[0]):.3f} MPa x/ {math.exp(sa):.3f}, DSIG {math.exp(mu[1]):.2f} MPa x/ {math.exp(sb):.3f} '
          f'(1 sd of the logs), correlation {C[0, 1] / (sa * sb):.2f}')
    print(f'{len(rows)} nodes: M0 {rows[:, 0].min():.3f}-{rows[:, 0].max():.3f}, DSIG {rows[:, 1].min():.2f}-{rows[:, 1].max():.2f}')
    for k, (m, d, w) in enumerate(rows):
        print(f'  ({m:.6g}, {d:.6g}, {w:.6g}),')
    if a.out:
        with open(a.out, 'w') as f:
            f.write('node,M0_MPa,dsig_MPa,weight\n')
            for k, (m, d, w) in enumerate(rows):
                f.write(f'{k},{m:.6g},{d:.6g},{w:.6g}\n')


if __name__ == '__main__':
    main()
