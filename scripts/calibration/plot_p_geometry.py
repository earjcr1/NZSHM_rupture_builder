"""Figures of the empirical probability (2026-12-17): which length scale charges which fault geometry, with what P, from
which data.

    python plot_p_geometry.py OUT_DIR [--prior jeffreys]

writes OUT_DIR/p_geometry.png (map-view sketches of the situations Build meets, each with the q it charges, its mean
over the posterior and 90% range, and the data behind it) and OUT_DIR/p_curves.png (each length scale's passing curve
with its 90% band, the features it was fitted to, and the long-jump tails). The P values come from the posterior
empirical_posterior.py writes (as Build reads it); a range is the 5-95% of q over draws of the length scales.
--prior: the length scales' prior (the notebook's LENGTH_SCALE_PRIOR; 2026-12-21): 'log_uniform' (default) or
'jeffreys', which writes p_geometry_jeffreys.png and p_curves_jeffreys.png.
--ds-cap: the dip-slip cap drawn (the notebook's DS_MAX_3D_KM, km; 2026-12-22, default 15, the benchmark's; 0 for none): a
jump whose dip-slip part, (1 - w) times the closest 3D approach of its two subsections, is over it is left out, and every
other keeps its q. Marked in dark red on the dip-slip step, gap and oblique sketches and on the dip-slip step and gap curves.
"""
import argparse, math, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, FancyArrowPatch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import empirical_posterior as ep

# one colour per length scale (Okabe-Ito, colour-blind safe), the same in both figures
COL = {'lam_ss_km': '#0072B2', 'lam_gap_km': '#E69F00', 'lam_ds_km': '#009E73', 'lam_bend_deg': '#CC79A7'}
SYM = {'lam_ss_km': 'λ_SS', 'lam_gap_km': 'λ_GAP', 'lam_ds_km': 'λ_DS', 'lam_bend_deg': 'λ_BEND'}
FAULT, RUP, TXT, MUTED = '#9a9a9a', '#1a1a1a', '#222222', '#666666'
SRC = {'lam_ss_km': 'B&W 2016 steps + RP 2024 step-overs: ½ with those ≥ 1 km, ½ with all',
       'lam_gap_km': 'RP 2024 gaps: ½ from those ≥ 1 km, ½ from all 130',
       'lam_ds_km': 'B&W 2016 normal and reverse steps',
       'lam_bend_deg': 'B&W 2017 bends of 5° or more'}

PRIOR = 'log_uniform'
CAP = 15.0   # the dip-slip cap drawn, km (DS_MAX_3D_KM); 0: none
CAPCOL = '#B00000'


def setup(prior):
    """the posteriors under the prior, their draws, and the caption strings (median and 90% range of each length scale,
    and of each half of a mixture)"""
    global PRIOR, POST, RNG, DRAW, LAM, HALF, JTITLE, SUFFIX
    PRIOR = prior
    JTITLE = ' with the Jeffreys prior on the length scales' if prior == 'jeffreys' else ''
    SUFFIX = '_jeffreys' if prior == 'jeffreys' else ''
    POST = ep.posterior(True, prior=prior)
    RNG = np.random.default_rng(0)
    DRAW = {k: RNG.choice(l, size=200000, p=w) for k, (l, w) in POST.items()}
    g = lambda v: f'{v:#.3g}'.rstrip('.')
    LAM, HALF = {}, {}
    for name, (comps, unit) in ep.data(True).items():
        W = ep.density(comps, prior=prior); u = '°' if unit == 'deg' else f' {unit}'
        LAM[ep.PARAMS[name]] = f'{g(ep.quantile(W, .5))}{u} ({g(ep.quantile(W, .05))}–{g(ep.quantile(W, .95))})'
        HALF[ep.PARAMS[name]] = [g(ep.quantile(ep.density([(1.0, sets)], prior=prior), .5)) for _, sets in comps]


def f(par, X):
    lam, w = POST[par]
    return float(w @ np.exp(-X / lam))


def q_stats(X):
    """X: {param: exposure}: the mean of q over the (independent) posteriors, and the 5-95% range of q over draws."""
    mean = math.prod(f(p, x) for p, x in X.items())
    lnq = sum(-x / DRAW[p] for p, x in X.items())
    lo, hi = np.exp(np.percentile(lnq, [5, 95]))
    return mean, lo, hi


def pfmt(m, lo, hi):
    g = lambda v: f'{v:.2f}' if v >= 0.01 else f'{v:.1e}'
    return f'P = {g(m)}  (90%: {g(lo)}–{g(hi)})'


# ---- the sketches ----
def trace(ax, xs, ys, rup=None, mech=None, side=1):
    """a fault trace (grey), its ruptured part (rup: (i, j) segment indices or 'all') in black; mech 'R' (triangles on
    the hanging wall, side +1 left of the direction of drawing) or 'N' (ticks)"""
    ax.plot(xs, ys, color=FAULT, lw=2.4, solid_capstyle='round', zorder=2)
    if rup is not None:
        a, b = (0, len(xs)) if rup == 'all' else rup
        ax.plot(xs[a:b], ys[a:b], color=RUP, lw=4.2, solid_capstyle='round', zorder=3)
    if mech:
        for k in range(len(xs) - 1):
            x0, y0, x1, y1 = xs[k], ys[k], xs[k + 1], ys[k + 1]
            L = math.hypot(x1 - x0, y1 - y0); ux, uy = (x1 - x0) / L, (y1 - y0) / L; nx, ny = -uy * side, ux * side
            for t in np.arange(0.6, L - 0.3, 1.1):
                px, py = x0 + ux * t, y0 + uy * t
                if mech == 'R':
                    ax.fill([px - ux * .28, px + ux * .28, px + nx * .42], [py - uy * .28, py + uy * .28, py + ny * .42],
                            color=FAULT, zorder=2)
                else:
                    ax.plot([px, px + nx * .38], [py, py + ny * .38], color=FAULT, lw=1.6, zorder=2)


def jump(ax, p0, p1, col, ls='--'):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle='-|>', mutation_scale=14, color=col, lw=2.2, linestyle=ls,
                                 shrinkA=2, shrinkB=2, zorder=4))


def travel(ax, x, y, ang=0):
    """a small arrow showing the rupture's direction of travel"""
    dx, dy = math.cos(math.radians(ang)) * 1.1, math.sin(math.radians(ang)) * 1.1
    ax.add_patch(FancyArrowPatch((x, y), (x + dx, y + dy), arrowstyle='-|>', mutation_scale=11, color=RUP, lw=1.4, zorder=5))


def label(ax, x, y, s, col=TXT, fontsize=10, **k):
    ax.text(x, y, s, color=col, fontsize=fontsize, zorder=6, **k)


def caption(ax, lines):
    """the text block under a sketch: [(text, colour, bold)]"""
    y = 0.36
    for s, c, b in lines:
        ax.text(0.02, y, s, transform=ax.transAxes, fontsize=9.6, color=c, fontweight='bold' if b else 'normal', va='top')
        y -= 0.085


def panel(ax, title):
    ax.set_xlim(-0.5, 10.5); ax.set_ylim(-4.6, 5.6); ax.set_aspect('equal'); ax.axis('off')
    ax.set_title(title, fontsize=11.5, loc='left', color=TXT, fontweight='bold')


def geometry(out):
    fig, axs = plt.subplots(3, 3, figsize=(15.5, 15.5))
    axs = axs.ravel()

    # 1. gap
    ax = axs[0]; panel(ax, '1. Gap: faults end to end (any mechanism)')
    trace(ax, [0, 4], [3, 3], rup='all'); trace(ax, [7, 10], [3, 3], rup='all'); travel(ax, 1, 3.6)
    jump(ax, (4, 3), (7, 3), COL['lam_gap_km']); label(ax, 5.5, 3.4, 'd = 3 km', ha='center')
    label(ax, 5.5, 1.6, 'straight ahead: g = 1', col=MUTED, ha='center', fontsize=9)
    m = q_stats({'lam_gap_km': 3})
    caption(ax, [('q = exp(−d / λ_GAP)', COL['lam_gap_km'], True), (pfmt(*m), TXT, False),
                 (f'λ_GAP {LAM["lam_gap_km"]}:', MUTED, False), (SRC['lam_gap_km'], MUTED, False)]
            + ([(f'from a dip-slip subsection, also the cap (see 6 and 7)', CAPCOL, False)] if CAP else []))

    # 2. step-over
    ax = axs[1]; panel(ax, '2. Step-over: faults side by side')
    trace(ax, [0, 6.5], [1.5, 1.5], rup=(0, 2)); trace(ax, [3.5, 10], [4.5, 4.5], rup='all'); travel(ax, 1, 0.9)
    ax.plot([5, 6.5], [1.5, 1.5], color=FAULT, lw=2.4, zorder=3.5)
    jump(ax, (5, 1.5), (5, 4.5), COL['lam_ss_km']); label(ax, 5.25, 2.9, 'd = 3 km')
    label(ax, 7.0, 2.6, 'sideways: g = 0', col=MUTED, fontsize=9)
    m = q_stats({'lam_ss_km': 3})
    caption(ax, [('q = exp(−d / λ_SS)', COL['lam_ss_km'], True), (pfmt(*m), TXT, False),
                 (f'λ_SS {LAM["lam_ss_km"]}:', MUTED, False), (SRC['lam_ss_km'], MUTED, False)])

    # 3. offset and apart
    ax = axs[2]; panel(ax, '3. Offset and apart: split by angle')
    trace(ax, [0, 4], [1.5, 1.5], rup='all'); trace(ax, [7, 10], [4.5, 4.5], rup='all'); travel(ax, 1, 0.9)
    ax.plot([4, 7], [1.5, 1.5], color=MUTED, lw=1, ls=':', zorder=1)
    jump(ax, (4, 1.5), (7, 4.5), COL['lam_gap_km']); jump(ax, (4.06, 1.44), (7.06, 4.44), COL['lam_ss_km'])
    ax.add_patch(Arc((4, 1.5), 2.4, 2.4, theta1=0, theta2=45, color=TXT, lw=1.2, zorder=4)); label(ax, 5.35, 1.75, 'θ = 45°', fontsize=9)
    label(ax, 3.2, 3.6, 'd = 4.2 km', ha='right')
    label(ax, 10.3, 2.4, 'g = cos²θ = 0.5:\nhalf gap, half step', col=MUTED, ha='right', fontsize=9)
    m = q_stats({'lam_gap_km': 0.5 * 4.243, 'lam_ss_km': 0.5 * 4.243})
    caption(ax, [('q = exp(−g d / λ_GAP − (1 − g) d / λ_SS)', TXT, True), (pfmt(*m), TXT, False),
                 ('θ: the jump path from the direction of travel;', MUTED, False), ('g = 0 from 90° (sideways or back)', MUTED, False)])

    # 4. bend along a fault
    ax = axs[3]; panel(ax, '4. Bend along a fault (any mechanism)')
    t = math.tan(math.radians(20))
    trace(ax, [0, 5, 10], [1.5, 1.5, 1.5 + 5 * t], rup='all'); travel(ax, 1, 2.1)
    ax.plot([5, 9], [1.5, 1.5], color=MUTED, lw=1, ls=':', zorder=1)
    ax.add_patch(Arc((5, 1.5), 5, 5, theta1=0, theta2=20, color=COL['lam_bend_deg'], lw=2.2, zorder=4))
    label(ax, 7.7, 1.9, 'A = 20°', col=COL['lam_bend_deg'])
    label(ax, 5, 4.2, 'every turn between subsections, however\nsmall (first fault too); dip-slip too (12-17)', col=MUTED, ha='center', fontsize=9)
    m = q_stats({'lam_bend_deg': 20})
    caption(ax, [('q = exp(−A / λ_BEND)', COL['lam_bend_deg'], True), (pfmt(*m), TXT, False),
                 (f'λ_BEND {LAM["lam_bend_deg"]}:', MUTED, False), (SRC['lam_bend_deg'], MUTED, False)])

    # 5. junction
    ax = axs[4]; panel(ax, '5. Junction: onto a branching fault')
    c, s = math.cos(math.radians(30)), math.sin(math.radians(30))
    trace(ax, [0, 5, 10], [1.5, 1.5, 1.5], rup=(0, 2)); trace(ax, [5, 5 + 5.2 * c], [1.5, 1.5 + 5.2 * s], rup='all'); travel(ax, 1, 2.1)
    ax.add_patch(Arc((5, 1.5), 4, 4, theta1=0, theta2=30, color=COL['lam_bend_deg'], lw=2.2, zorder=4))
    label(ax, 7.2, 1.85, 'A = 30°', col=COL['lam_bend_deg'])
    label(ax, 2.5, 3.6, 'traces within 150 m: d = 0\n(no jump distance)', col=MUTED, ha='center', fontsize=9)
    m = q_stats({'lam_bend_deg': 30})
    caption(ax, [('q = exp(−A / λ_BEND): the turn only', COL['lam_bend_deg'], True), (pfmt(*m), TXT, False),
                 (f'λ_BEND {LAM["lam_bend_deg"]}:', MUTED, False), (SRC['lam_bend_deg'], MUTED, False)])

    # 6. dip-slip step
    ax = axs[5]; panel(ax, '6. Dip-slip step (reverse or normal)')
    trace(ax, [0, 6.5], [1.5, 1.5], rup=(0, 2), mech='R'); trace(ax, [3.5, 10], [4.5, 4.5], rup='all', mech='R'); travel(ax, 1, 0.9)
    ax.plot([5, 6.5], [1.5, 1.5], color=FAULT, lw=2.4, zorder=3.5)
    jump(ax, (5, 1.5), (5, 4.5), COL['lam_ds_km']); label(ax, 5.25, 2.9, 'd = 3 km')
    label(ax, 7.0, 1.5, 'a step; its gaps\ntake λ_GAP (see 1)', col=MUTED, fontsize=9, va='center')
    m = q_stats({'lam_ds_km': 3})
    caption(ax, [('q = exp(−d / λ_DS); its bends as any: A / λ_BEND', COL['lam_ds_km'], True), (pfmt(*m), TXT, False),
                 (f'λ_DS {LAM["lam_ds_km"]}:', MUTED, False), (SRC['lam_ds_km'], MUTED, False)]
            + ([(f'cap: left out where (1 − w) d_3D > {CAP:g} km (w = 0 here)', CAPCOL, False)] if CAP else []))

    # 7. oblique
    ax = axs[6]; panel(ax, '7. Oblique fault: rates blended by rake')
    trace(ax, [0, 6.5], [1.5, 1.5], rup=(0, 2), mech='N', side=-1); trace(ax, [3.5, 10], [4.5, 4.5], rup='all', mech='N', side=-1)
    travel(ax, 1, 2.1); ax.plot([5, 6.5], [1.5, 1.5], color=FAULT, lw=2.4, zorder=3.5)
    jump(ax, (4.85, 1.5), (4.85, 4.5), COL['lam_ss_km']); jump(ax, (5.15, 1.5), (5.15, 4.5), COL['lam_ds_km'])
    label(ax, 5.4, 2.9, 'd = 3 km'); label(ax, 7.3, 1.9, 'rake 45°:\nw = 0.5', col=MUTED, fontsize=9)
    m = q_stats({'lam_ss_km': 1.5, 'lam_ds_km': 1.5})
    caption(ax, [('q = exp(−w d / λ_SS − (1 − w) d / λ_DS)', TXT, True), (pfmt(*m), TXT, False),
                 ('w: the departing subsection\'s strike-slip share, |cos| / (|cos| + |sin|) of the rake;', MUTED, False),
                 ('bends charged A / λ_BEND, as any. NZ: 49% oblique, w ≈ 0.27 or 0.73', MUTED, False)]
            + ([(f'cap: (1 − w) d_3D ≤ {CAP:g} km, so d_3D ≤ {CAP / 0.5:g} km here (rake 20: {CAP / (0.342 / 1.282):.0f})', CAPCOL, False)] if CAP else []))

    # 8. mechanism change
    ax = axs[7]; panel(ax, '8. Change of mechanism')
    trace(ax, [0, 5], [3, 3], rup='all'); trace(ax, [6.5, 10], [1, 4.5], mech='N', side=1); travel(ax, 1, 3.6)
    jump(ax, (5, 3), (7.8, 2.4), MUTED)
    ax.plot([6.0, 6.8], [2.35, 3.15], color='#B00000', lw=2.4, zorder=6); ax.plot([6.0, 6.8], [3.15, 2.35], color='#B00000', lw=2.4, zorder=6)
    label(ax, 2.5, 1.4, 'strike-slip', col=MUTED, ha='center', fontsize=9); label(ax, 9.9, 0.6, 'normal', col=MUTED, ha='right', fontsize=9)
    caption(ax, [('not in P: no switch where the mechanisms', TXT, True), ('differ by more than 90° (Kagan angle, MAX_KAGAN_DEG)', TXT, True),
                 ('Within it, the jump is charged by the departing', MUTED, False),
                 ('subsection\'s w, and the turn as a bend: A / λ_BEND', MUTED, False)])

    # 9. a whole path
    ax = axs[8]; panel(ax, '9. A rupture: P is the product of its steps')
    t15 = math.tan(math.radians(15))
    trace(ax, [0, 2.5, 4.5], [0.8, 0.8, 0.8 + 2 * t15], rup='all'); travel(ax, 0.3, 1.3)
    trace(ax, [6.5, 9.0], [0.8 + 4 * t15, 0.8 + 6.5 * t15], rup='all')
    trace(ax, [7.0, 10.3], [4.6, 4.6 + 3.3 * t15], rup='all')
    ax.plot([2.5, 4.6], [0.8, 0.8], color=MUTED, lw=1, ls=':', zorder=1)
    ax.add_patch(Arc((2.5, 0.8), 3.4, 3.4, theta1=0, theta2=15, color=COL['lam_bend_deg'], lw=2.2, zorder=4)); label(ax, 4.35, 0.15, '15°', col=COL['lam_bend_deg'])
    jump(ax, (4.5, 0.8 + 2 * t15), (6.5, 0.8 + 4 * t15), COL['lam_gap_km']); label(ax, 5.5, 2.0, '2 km gap', ha='center', fontsize=9.5)
    y0 = 0.8 + 5.2 * t15
    jump(ax, (8.0, y0), (8.0, 4.6 + 1.0 * t15), COL['lam_ss_km']); label(ax, 8.2, 3.25, '3 km step', fontsize=9.5)
    m = q_stats({'lam_bend_deg': 15, 'lam_gap_km': 2, 'lam_ss_km': 3})
    caption(ax, [('P = exp(−15°/λ_BEND) exp(−2/λ_GAP) exp(−3/λ_SS)', TXT, True), (pfmt(*m), TXT, False),
                 ('averaged exactly over the four independent posteriors;', MUTED, False),
                 ('a straight rupture with no jump has P = 1', MUTED, False)])

    fig.suptitle(f'The empirical P{JTITLE}: what each geometry is charged, and from which data (strike-slip unless marked; map view)',
                 fontsize=13, x=0.02, ha='left', y=0.995)
    fig.text(0.02, 0.004, 'P: the mean over the length scales\' posteriors (as Build averages it), with the 5–95% range of q over draws. '
             'Black: ruptured; grey: fault; dashed arrow: jump, coloured by the length scale that charges it.\n'
             'B&W: Biasi & Wesnousky; RP: Rodriguez Padilla et al. The 3 km and 20–30° examples are illustrative; Build charges each '
             'subsection boundary a rupture crosses.'
             + (f'\nDark red: the dip-slip cap (DS_MAX_3D_KM {CAP:g} km), on the closest 3D approach of the two subsections, which can be '
                'shorter than d, on the traces, where faults dip towards each other.' if CAP else ''), fontsize=9, color=MUTED)
    fig.tight_layout(rect=(0, 0.025, 1, 0.985))
    p = os.path.join(out, f'p_geometry{SUFFIX}.png'); fig.savefig(p, dpi=130); plt.close(fig)
    return p


# ---- the curves ----
def band(ax, par, x, outline=False):
    lam, w = POST[par]
    mean = np.array([w @ np.exp(-v / lam) for v in x])
    lo, hi = (np.exp(-x[:, None] / np.percentile(DRAW[par], [5, 95])[None, :])).T
    if outline:   # where bands overlap: their edges only
        ax.plot(x, lo, color=COL[par], lw=0.9, alpha=0.7); ax.plot(x, hi, color=COL[par], lw=0.9, alpha=0.7)
    else:
        ax.fill_between(x, lo, hi, color=COL[par], alpha=0.18, lw=0)
    ax.plot(x, mean, color=COL[par], lw=2.2)
    return mean


def rug(ax, vals, y, col):
    v = np.asarray(vals, float)
    yy = y + RNG.uniform(-0.018, 0.018, len(v))
    ax.scatter(v, yy, marker='|', s=40, color=col, alpha=0.55, lw=1.2)


SHORT = {'strike-slip steps (B&W 2016)': 'B&W 2016 steps', 'strike-slip step-overs of 1 km or more (Rodriguez Padilla et al. 2024)':
         'RP 2024 step-overs ≥ 1 km', 'strike-slip step-overs, all (Rodriguez Padilla et al. 2024)': 'RP 2024 step-overs, all',
         'strike-slip gaps, all (Rodriguez Padilla et al. 2024)': 'RP 2024 gaps, all',
         'dip-slip steps (B&W 2016)': 'B&W 2016 normal + reverse steps',
         'strike-slip bends of 5 deg or more (B&W 2017, 42 events)': 'B&W 2017 bends ≥ 5°',
         'strike-slip bends of 5 deg or more (Rodriguez Padilla et al. 2024)': 'RP 2024 bends ≥ 5°',
         'strike-slip bends, all (B&W 2017, 42 events)': 'B&W 2017 bends, all', 'strike-slip bends, all (Rodriguez Padilla et al. 2024)':
         'RP 2024 bends, all'}


def curves(out):
    D = ep.data(True)
    fig, axs = plt.subplots(2, 3, figsize=(16, 10.4))
    xc = max(16, math.ceil(CAP * 4 / 3 / 4) * 4) if CAP else 16   # room past the cap
    specs = [('lam_ss_km', 'lam_ss_step_km', 'Strike-slip steps', 'jump distance d (km)', 16),
             ('lam_gap_km', 'lam_ss_gap_km', 'Strike-slip gaps', 'jump distance d (km)', xc),
             ('lam_ds_km', 'lam_ds_step_km', 'Dip-slip steps', 'jump distance d (km)', xc),
             ('lam_bend_deg', 'lam_ss_bend_deg', 'Strike-slip bends', 'turn A (degrees)', 70)]
    med = LAM
    for ax, (par, dname, title, xl, xmax) in zip([axs[0, 0], axs[0, 1], axs[0, 2], axs[1, 0]], specs):
        x = np.linspace(0, xmax, 400)
        band(ax, par, x)
        mix = len(D[dname][0]) > 1
        if mix:   # the mixture's two halves
            for (wt, sets), ls in zip(D[dname][0], ('--', ':')):
                W = ep.density([(1.0, sets)], prior=PRIOR); lam = np.exp(ep.GRID)
                ax.plot(x, [W @ np.exp(-v / lam) for v in x], color=COL[par], lw=1.2, ls=ls)
        # the features: passed above, stopped below, one row per data set (the first next to the curve's range)
        sets = [s for _, ss in D[dname][0] for s in ss]
        if mix:
            sets = sets[len(D[dname][0][0][1]):]   # the second half's, all (the first half's are part of them)
        lines = []
        for k, (P, S, what) in enumerate(sets):
            rug(ax, P, 1.07 + 0.07 * k, COL[par]); rug(ax, S, -0.07 - 0.07 * k, '#555555')
            beyond = sum(v > xmax for v in list(P) + list(S))
            row = '' if len(sets) == 1 else ('inner rows: ' if k == 0 else 'outer rows: ')
            lines += [f'{row}{SHORT[what]}', f'{len(P)} passed, {len(S)} stopped' + (f' ({beyond} beyond {xmax:g})' if beyond else '')]
        if par == 'lam_ss_km':
            lines += [f'- - -  half with step-overs ≥ 1 km: {HALF[par][0]} km', f'·······  half with all: {HALF[par][1]} km']
        if par == 'lam_gap_km':
            lines += [f'- - -  half from gaps ≥ 1 km: {HALF[par][0]} km', f'·······  half from all 130: {HALF[par][1]} km']
        capped = CAP and par in ('lam_ds_km', 'lam_gap_km')
        right, top = (CAP / xmax - 0.02, 0.84) if capped else (0.97, 0.80)   # left of the cap's band
        for k, t in enumerate(lines):
            ax.text(right, top - 0.05 * k, t, transform=ax.transAxes, ha='right', fontsize=8.6, color=MUTED)
        ax.set_xlim(0, xmax); ax.set_ylim(-0.08 - 0.07 * len(sets), 1.08 + 0.07 * len(sets))
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1]); ax.axhline(0, color='#dddddd', lw=0.8, zorder=0); ax.axhline(1, color='#dddddd', lw=0.8, zorder=0)
        ax.set_xlabel(xl, fontsize=10); ax.set_ylabel('passing probability q', fontsize=10)
        ax.set_title(f'{title}: {SYM[par]} {med[par]}', fontsize=11, loc='left', color=TXT)
        for sp in ('top', 'right'):
            ax.spines[sp].set_visible(False)
        ax.tick_params(colors=MUTED, labelsize=9)
        if CAP and par in ('lam_ds_km', 'lam_gap_km'):   # the dip-slip cap
            ax.axvspan(CAP, xmax, color=CAPCOL, alpha=0.07, lw=0, zorder=0)
            ax.axvline(CAP, color=CAPCOL, lw=1.5, ls=(0, (5, 2)), zorder=1)
            ax.text(CAP - 0.25, 0.04, f'DS_MAX_3D_KM {CAP:g}', rotation=90, color=CAPCOL, fontsize=8.6, ha='right', va='bottom')
            t = ('left out where\n(1 − w) d_3D\n> {c:g} km, so\nd_3D over\n{c:g} at ±90,\n{a:.1f} at 70/110,\n{b:g} at ±135,\n{e:.0f} at 20/160'
                 if par == 'lam_ds_km' else 'dip-slip\ndepartures\'\ngaps left out\nwhere\n(1 − w) d_3D\n> {c:g} km\n(rake ±90:\nd_3D > {c:g})')
            ax.text(CAP + 0.25, 0.97, t.format(c=CAP, a=CAP / (1 - 0.342 / 1.282), b=2 * CAP, e=CAP / (0.342 / 1.282)),
                    color=CAPCOL, fontsize=8.2, va='top')
    # the tails: the distance curves on a log scale to the 75 km budget (2026-12-18; 70 before), and bends to 480 deg
    ax = axs[1, 1]; x = np.linspace(0, 75, 500); ends = {}
    for par in ('lam_ss_km', 'lam_gap_km', 'lam_ds_km'):
        ends[par] = band(ax, par, x, outline=True)[-1]
    ys = {'lam_ds_km': ends['lam_ds_km'] * 2.2, 'lam_gap_km': ends['lam_gap_km'] / 2.2, 'lam_ss_km': ends['lam_ss_km']}
    for par, y in ys.items():
        ax.text(76, y, f'{SYM[par]} {ends[par]:.1e}', color=COL[par], fontsize=9.5, va='center', fontweight='bold')
    ax.set_yscale('log'); ax.set_ylim(1e-9, 1.5); ax.set_xlim(0, 75)
    ax.set_xlabel('jump exposure X (km, summed along the rupture)', fontsize=10); ax.set_ylabel('mean P (log)', fontsize=10)
    ax.set_title('Long jumps: the tails, to the 75 km budget', fontsize=11, loc='left', color=TXT)
    ax.text(0.03, 0.04, 'thin lines: 90% band', transform=ax.transAxes, fontsize=8.6, color=MUTED)
    if CAP:
        ax.text(0.03, 0.10, f'the dip-slip cap is on each jump, not on X:\neach jump\'s (1 − w) d_3D ≤ {CAP:g} km', transform=ax.transAxes,
                fontsize=8.6, color=CAPCOL)
    ax = axs[1, 2]; x = np.linspace(0, 480, 500)
    mean = band(ax, 'lam_bend_deg', x)
    ax.text(486, mean[-1], f'λ_BEND {mean[-1]:.1e}', color=COL['lam_bend_deg'], fontsize=9.5, va='center', fontweight='bold')
    ax.set_yscale('log'); ax.set_ylim(1e-10, 1.5); ax.set_xlim(0, 480)
    ax.set_xlabel('bend exposure X_BEND (degrees, summed along the rupture)', fontsize=10); ax.set_ylabel('mean P (log)', fontsize=10)
    ax.set_title('Many bends: the tail', fontsize=11, loc='left', color=TXT)
    for a in (axs[1, 1], axs[1, 2]):
        for sp in ('top', 'right'):
            a.spines[sp].set_visible(False)
        a.tick_params(colors=MUTED, labelsize=9); a.grid(axis='y', color='#eeeeee', lw=0.8)
    fig.suptitle(f'The empirical P\'s passing curves{JTITLE}: the mean over each posterior (line) and its 90% band, with the features fitted',
                 fontsize=13, x=0.02, ha='left')
    fig.text(0.02, 0.004, 'Ticks: the features, passed (above 1, coloured) and stopped (below 0, grey), one row per data set. They are fitted in '
             'Biasi & Wesnousky\'s convention (each data set\'s own offset,\nln N_pass / N_stop), so the ticks are not pass rates the curve '
             'should follow. B&W: Biasi & Wesnousky; RP: Rodriguez Padilla et al.'
             + (f'\nDark red: the dip-slip cap (DS_MAX_3D_KM {CAP:g} km, from 2026-12-22): a jump whose dip-slip part, (1 − w) times the closest '
                '3D approach of its two subsections, is over it is left out; every other keeps the q drawn.\nd here is on the traces, '
                'which can be longer than the 3D distance where faults dip towards each other.' if CAP else ''), fontsize=9, color=MUTED)
    fig.tight_layout(rect=(0, 0.06 if CAP else 0.035, 0.97, 0.97))
    p = os.path.join(out, f'p_curves{SUFFIX}.png'); fig.savefig(p, dpi=130); plt.close(fig)
    return p


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('out')
    ap.add_argument('--prior', choices=ep.PRIORS, default='log_uniform',
                    help="the length scales' prior: flat in ln lambda (default) or each fit's Jeffreys prior")
    ap.add_argument('--ds-cap', type=float, default=15.0,
                    help="the dip-slip cap drawn, km (the notebook's DS_MAX_3D_KM; default 15, the benchmark's; 0 for none)")
    a = ap.parse_args()
    CAP = a.ds_cap
    setup(a.prior)
    os.makedirs(a.out, exist_ok=True)
    print(geometry(a.out)); print(curves(a.out))
