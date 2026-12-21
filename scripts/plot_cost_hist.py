"""The run's ruptures by the cost of leaving each out, and what each MAX_DROP_COST x tried leaves out (2026-12-21; the
cost version of p_hist_max_drop_costs.png, a standard output from the dev figure of the j100 benchmark the same day):
cost_hist_max_drop_costs.png.

A rupture's cost in a thinning by cost (P is the thinning's: P h with the jump-to-length penalty, else Build's P):
- left out for a stand-in: P (1 - J), J its area-weighted Jaccard similarity to the stand-in (thinning.npz);
- left out with P <= x, or below the build's P floor: P;
- kept: P (1 - J_max), J_max its largest J to a rupture kept before it in the thinning's order (0 if none overlaps it):
  what leaving it out would cost, with the most similar more probable kept rupture standing for it.
The thinning keeps a rupture only when that is above x, so each x leaves out exactly the ruptures that cost at most x.
Both are checked here: every kept rupture must cost more than x, and each stand-in's J, recomputed, must match
thinning.npz's.
One row per thinning (the run's MAX_DROP_COST and COMPARE_DROP_COSTS, the smaller x first): the ruptures by cost, kept,
left out for a stand-in and left out with P <= x. The last panel: the cost left out, summed from the cheapest rupture up
to x. The ruptures below the floor are read from p_hist.npz (plot_p_hist.py's whole build, binned by P, their cost);
after a floor without it, only those above the floor are shown (said in the subtitle). cost_hist.npz keeps the
histograms and sums, and each thinning's kept ruptures in its order with their J_max.
Not for a thinning with the retired MAX_JUMP_TO_LENGTH cap, which leaves ruptures out whatever their cost.

    python plot_cost_hist.py RUN FAULT_SECTIONS [--tol 0.15] [--others THINNING.npz ...] [--threads N] [--out PNG]"""
import os, sys, json, math, time, argparse
import numpy as np
import numba as nb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from thinning import read_bin, parse, ss_share, ss_share_form
from section_areas import section_areas
from plot_p_hist import EDGES, DX, INK, INK2, GRIDC, AXC, LEFT, SHADE, shades, jl_fit, _ph, _key, pruned_at
from plot_mfd import fmt_cut

STAND = '#a3a3a3'                              # left out for a stand-in (LEFT: left out with P <= x)


@nb.njit(cache=True)
def _postings(so, S, nsub):
    """For ruptures in rank order (so, S), each subsection's ruptures, ascending."""
    n = len(so) - 1
    ptr = np.zeros(nsub + 1, np.int64)
    for k in range(len(S)):
        ptr[S[k] + 1] += 1
    for s in range(nsub):
        ptr[s + 1] += ptr[s]
    post = np.empty(len(S), np.int32); fill = ptr[:-1].copy()
    for r in range(n):
        for k in range(so[r], so[r + 1]):
            s = S[k]; post[fill[s]] = r; fill[s] += 1
    return ptr, post


@nb.njit(parallel=True, cache=True)
def _jmax_earlier(so, S, A, Aw, ptr, post, nch):
    """For ruptures in rank order (so, S: rank 0 first; Aw their areas), each one's largest J to one of lower rank."""
    n = len(so) - 1; out = np.zeros(n)
    for c in nb.prange(nch):
        acc = np.zeros(n); touched = np.empty(n, np.int32)
        for r in range(c, n, nch):
            nt = 0
            for k in range(so[r], so[r + 1]):
                s = S[k]; a = A[s]
                for q in range(ptr[s], ptr[s + 1]):
                    j = post[q]
                    if j >= r:
                        break
                    if acc[j] == 0.0:
                        touched[nt] = j; nt += 1
                    acc[j] += a
            best = 0.0
            for t in range(nt):
                j = touched[t]; sh = acc[j]
                J = sh / (Aw[r] + Aw[j] - sh)
                if J > best:
                    best = J
                acc[j] = 0.0
            out[r] = best
    return out


@nb.njit(cache=True)
def _jpair(so, S, A, Aw, a, b):
    """J of ruptures a[t] and b[t] (each one's subsections sorted)."""
    out = np.empty(len(a))
    for t in range(len(a)):
        i, j = a[t], b[t]; p, q, sh = so[i], so[j], 0.0
        while p < so[i + 1] and q < so[j + 1]:
            if S[p] == S[q]:
                sh += A[S[p]]; p += 1; q += 1
            elif S[p] < S[q]:
                p += 1
            else:
                q += 1
        out[t] = sh / (Aw[i] + Aw[j] - sh)
    return out


def _ranked(so, S, rows):
    """so and S of the ruptures rows, in that order."""
    L = so[rows + 1] - so[rows]; so2 = np.zeros(len(rows) + 1, np.int64); so2[1:] = np.cumsum(L)
    idx = np.repeat(so[rows] - so2[:-1], L) + np.arange(so2[-1])
    return so2, S[idx]


def _hist(v, w=None):
    return np.histogram(np.clip(np.log10(np.maximum(v, 1e-300)), EDGES[0] + 1e-9, 0), EDGES, weights=w)[0]


def plot_cost_hist(run_dir, fault_sections, out=None, title=None, others=None, tol=0.15, threads=None):
    """Draws cost_hist_max_drop_costs.png (or out) for a run thinned by cost, and writes cost_hist.npz; others: the
    thinning.npz of its COMPARE_DROP_COSTS (the notebook's compare_npz). Returns the PNG's path."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    t0 = time.time()
    if threads:
        nb.set_num_threads(min(int(threads), nb.config.NUMBA_NUM_THREADS))
    out = out or os.path.join(run_dir, 'cost_hist_max_drop_costs.png')
    tmain = np.load(os.path.join(run_dir, 'thinning.npz'))
    if str(tmain['method']) != 'greedy_cost':
        raise ValueError(f'{run_dir}: not thinned by cost ({tmain["method"]})')
    fit = jl_fit(tmain)
    fl = os.path.join(run_dir, 'build_floor.json'); floor = json.load(open(fl))['p_floor'] if os.path.exists(fl) else None

    # the run's own ruptures (after a floor, those above it): P h, their areas
    z = np.load(os.path.join(run_dir, 'scalars_all.npz'))
    P = np.fromfile(os.path.join(run_dir, 'ruptures_all_relp.bin'), dtype='>f8').astype(float); n = len(P)
    so, S = parse(read_bin(os.path.join(run_dir, 'ruptures_all.bin')))
    if len(so) != n + 1 or len(z['R_m']) != n:
        raise RuntimeError(f'{run_dir}: ruptures_all.bin, its P and scalars_all.npz disagree')
    fs = json.load(open(fault_sections))['features']; nsub = len(fs)
    rake = np.array([f['properties']['Rake'] for f in fs], float)
    ss = np.add.reduceat(ss_share(rake, ss_share_form(run_dir))[S], so[:-1]) / np.diff(so)   # (the run's STRIKE_SLIP_SHARE, 2026-12-22)
    Ph = _ph(P, z['R_m'], z['length_km'], ss, fit); del ss, z, P
    A = np.array(section_areas(fault_sections), float)
    Aw = np.add.reduceat(A[S], so[:-1])

    # below the floor: p_hist.npz's whole build less the run's own ruptures (their cost is P), else none shown
    h_below, n_below, P_below, partial = np.zeros(len(EDGES) - 1, np.int64), 0, 0.0, False
    above = math.fsum(Ph.tolist()); tot = above
    if floor is not None:
        cache = os.path.join(run_dir, 'p_hist.npz'); c = np.load(cache) if os.path.exists(cache) else None
        if c is not None and str(c['key']) == _key(floor, fit, tol) and np.array_equal(c['edges'], EDGES) \
                and int(c['n']) == n + int(c['n_below']):
            h_below = c['hist'] - _hist(Ph); n_below, P_below, tot = int(c['n_below']), float(c['sum_below']), float(c['sum_all'])
            if (h_below < 0).any() or int(h_below.sum()) != n_below or not math.isclose(above + P_below, tot, rel_tol=1e-9):
                raise RuntimeError(f'{cache} does not hold the run\'s ruptures above the floor')
        else:
            partial = True; n_built = json.load(open(fl))['n_built']
    mid = (EDGES[:-1] + EDGES[1:]) / 2
    wbel = h_below * 10 ** mid                  # the below-floor cost by bin: bin middles, scaled to their exact sum
    if wbel.sum():
        wbel *= P_below / wbel.sum()

    # each thinning: every rupture's cost and fate, checked against the thinning's rule
    runs = [(float(tmain['cut']), tmain, True)] + [(float(np.load(f)['cut']), np.load(f), False) for f in others or []]
    runs = sorted({x: (x, t, m) for x, t, m in runs}.values(), key=lambda r: r[0])
    rows, keep_all, jk_all = [], [], []
    for x, t, main in runs:
        t1 = time.time()
        if jl_fit(t) != fit:
            raise ValueError(f'the thinning at {x:g} used another jump-to-length fit than the run\'s')
        kept, pr, J = t['kept'], t['pruned'], t['J']
        fate = np.zeros(n, np.int8); fate[pr] = 1; fate[kept] = 2           # 0: P <= x, 1: for a stand-in, 2: kept
        if ((fate == 0) != (Ph <= x)).any():
            raise ValueError(f'the thinning at {x:g}: some ruptures with P > x neither kept nor left out for a stand-in '
                             f'(the retired MAX_JUMP_TO_LENGTH cap?), or its P <= x does not match P h here')
        Jr = _jpair(so, S, A, Aw, pr.astype(np.int64), t['stand_in'].astype(np.int64))
        dJ = float(np.abs(Jr - J).max()) if len(J) else 0.0
        if dJ > 1e-9:
            raise RuntimeError(f'the thinning at {x:g}: a stand-in\'s J recomputed differs from thinning.npz\'s by {dJ:.2g}')
        kr = kept[np.argsort(t['order'][kept], kind='stable')].astype(np.int64)
        so2, S2 = _ranked(so, S, kr)
        ptr, post = _postings(so2, S2, nsub)
        Jk = _jmax_earlier(so2, S2, A, Aw[kr], ptr, post, nb.get_num_threads() * 32); del so2, S2, ptr, post
        cost = np.where(fate == 0, Ph, 0.0)
        cost[pr] = Ph[pr] * (1 - J); cost[kr] = Ph[kr] * (1 - Jk)
        bad = int((cost[kr] <= x * (1 + 1e-12)).sum())
        if bad:
            raise RuntimeError(f'the thinning at {x:g}: {bad:,} kept ruptures cost at most x, against its rule')
        lo = fate < 2
        w = _hist(cost[lo], cost[lo])
        cum = np.cumsum(w + wbel); cum = cum / cum[-1]
        lx = math.log10(x); m = EDGES[1:] <= lx + 1e-9
        xs = np.r_[EDGES[0], EDGES[1:][m], lx]; ys = np.r_[0.0, cum[m], 1.0]
        i = max(int(np.searchsorted(ys, 0.5)), 1)
        half = xs[i - 1] + (xs[i] - xs[i - 1]) * (0.5 - ys[i - 1]) / max(ys[i] - ys[i - 1], 1e-300)
        rows.append(dict(x=x, main=main, hk=_hist(cost[kr]), hs=_hist(cost[pr]), hl=_hist(cost[fate == 0]) + h_below,
                         w=w, xs=xs, ys=ys, half=10 ** (lx - half),
                         c_s=math.fsum(cost[pr].tolist()), c_l=math.fsum(cost[fate == 0].tolist()) + P_below,
                         nk=len(kr), ns=len(pr), nl=int((fate == 0).sum()) + n_below,
                         m2=int((cost[kr] <= 2 * x).sum()), Jk_med=float(np.median(Jk)) if len(Jk) else math.nan,
                         n_alone=int((Jk == 0).sum())))
        keep_all.append(kr.astype(np.int32)); jk_all.append(Jk)
        print(f'x = {x:g}: {len(kr):,} kept, each costing over x (J_max to one kept before: median {rows[-1]["Jk_med"]:.3f}, '
              f'{rows[-1]["n_alone"]:,} with none overlapping); stand-ins\' J recomputed within {dJ:.1e} ({time.time() - t1:.0f} s)')
        del cost, fate
    np.savez(os.path.join(run_dir, 'cost_hist.npz'), edges=EDGES, cuts=[r['x'] for r in rows], main=[r['main'] for r in rows],
             hist_kept=np.array([r['hk'] for r in rows]), hist_stand_in=np.array([r['hs'] for r in rows]),
             hist_p_le_x=np.array([r['hl'] for r in rows]), cost_left_out_by_bin=np.array([r['w'] for r in rows]),
             cost_stand_ins=[r['c_s'] for r in rows], cost_p_le_x=[r['c_l'] for r in rows], sum_all=tot,
             n_below=n_below, partial=partial, half_factor=[r['half'] for r in rows],
             kept_ptr=np.r_[0, np.cumsum([len(k) for k in keep_all])], kept_in_order=np.concatenate(keep_all),
             kept_jmax=np.concatenate(jk_all))

    # the figure
    k = len(rows); col = shades(k)
    allh = [r['hk'] + r['hs'] + r['hl'] for r in rows]
    x0 = math.floor(EDGES[np.flatnonzero(allh[0])[0]]) - 0.2
    H = 2.65 * k + 4.15                        # inches
    fig = plt.figure(figsize=(12, H), dpi=110)
    gs = fig.add_gridspec(k + 1, 1, height_ratios=[1] * k + [1.15], hspace=0.24, left=0.085, right=0.80,
                          top=1 - 1.62 / H, bottom=1.45 / H)
    axes = [fig.add_subplot(gs[i]) for i in range(k + 1)]
    for ax in axes[1:]:
        ax.sharex(axes[0])
    fig.text(0.085, 1 - 0.18 / H, title or 'The ruptures by cost, and what each MAX_DROP_COST x tried leaves out',
             fontsize=14, color=INK, ha='left', va='top')
    pk = 'P × h(x)' if fit else 'Build\'s P'
    if partial:
        who = (f'The {n:,} ruptures above the build\'s P floor (Build\'s P > {fmt_cut(floor)}) of the {n_built:,} built (the '
               f'rest not shown nor counted: no p_hist.npz)')
    else:
        pr = pruned_at(run_dir)
        who = f'All {n + n_below:,} ruptures built' + (f' (Build pruned at P ≤ {fmt_cut(pr)})' if pr else '')
    fig.text(0.085, 1 - 0.52 / H,
             f'{who}, by the cost of leaving each out in that thinning (bins of {DX:g} in log10 cost; P is {pk}):\n'
             'kept, and left out for a stand-in: P (1 − J), J to the most similar more probable kept rupture (to its stand-in);\n'
             'left out with P ≤ x' + (f', and the {n_below:,} below the build\'s P floor' if n_below else '')
             + ': P. Each x leaves out exactly the ruptures that cost at most x.',
             fontsize=9.5, color=INK2, ha='left', va='top', linespacing=1.4)
    fig.legend(handles=[Patch(color=col[min(k - 1, k // 2)], label='kept (each row its own shade of blue)'),
                        Patch(color=STAND, label='left out for a stand-in'),
                        Patch(color=LEFT, label='left out with P ≤ x' + (' (below the floor included)' if n_below else ''))],
               loc='upper left', bbox_to_anchor=(0.08, 1 - 1.08 / H), ncol=3, fontsize=8.8, frameon=False, labelcolor=INK,
               handlelength=1.4, columnspacing=1.6)
    ymax = 10 ** math.ceil(math.log10(max(max(h.max() for h in allh), 1)) + 0.5)
    for ax, r, c, hall in zip(axes, rows, col, allh):
        lx = math.log10(r['x'])
        ax.axvspan(x0, lx, color=SHADE, lw=0, zorder=0)
        ax.bar(mid, hall, width=DX, color=LEFT, lw=0, zorder=1)
        ax.bar(mid, r['hs'], width=DX, color=STAND, lw=0, zorder=2)
        ax.bar(mid, r['hk'], width=DX, color=c, lw=0, zorder=2)
        ax.axvline(lx, color=INK, lw=1.1, ls=(0, (4, 3)), zorder=3)
        ax.set_yscale('log'); ax.set_ylim(0.7, ymax)
        ax.grid(axis='y', color=GRIDC, lw=0.6, zorder=0); ax.set_axisbelow(True)
        cost = r['c_s'] + r['c_l']
        ax.set_title(f'x = {fmt_cut(r["x"])}' + ('  (the run\'s MAX_DROP_COST: its final set)' if r['main'] else ''),
                     loc='left', fontsize=11, color=INK, fontweight='bold', pad=4)
        ax.text(lx - 0.15, ymax * 0.7, 'cost ≤ x:\nleft out', fontsize=8.5, color=INK, ha='right', va='top')
        ax.text(lx + 0.15, ymax * 0.7, 'cost > x:\nkept', fontsize=8.5, color=INK, ha='left', va='top')
        ax.text(1.015, 0.97, f'kept  {r["nk"]:,}\n  cost ≤ 2x  {r["m2"]:,}\nleft out for a\n  stand-in  {r["ns"]:,}\nP ≤ x  {r["nl"]:,}'
                f'\n\ncost  {cost:.3g}\n  ({cost / tot * 100:.3g}% of P)\n  for stand-ins  {r["c_s"]:.3g}\n  P ≤ x  {r["c_l"]:.3g}'
                f'\n  half from ruptures\n  costing over x / {r["half"]:.2g}',
                transform=ax.transAxes, fontsize=8.8, color=INK, va='top', ha='left', linespacing=1.3)
        ax.set_ylabel('ruptures', color=INK2, fontsize=9)
        plt.setp(ax.get_xticklabels(), visible=False)
    ax = axes[-1]
    for r, c in zip(rows, col):
        ax.plot(r['xs'], r['ys'], color=c, lw=2.4 if r['main'] else 1.8, zorder=3,
                label=f'x = {fmt_cut(r["x"])}' + ('  (the final set)' if r['main'] else ''))
        ax.plot([math.log10(r['x']) - math.log10(r['half'])], [0.5], 'o', color=c, ms=4.5, zorder=4)
    ax.axhline(0.5, color=GRIDC, lw=0.8, zorder=1)
    ax.legend(loc='upper left', bbox_to_anchor=(0.03, 0.95), frameon=False, fontsize=9, labelcolor=INK, handlelength=2.2)
    ax.set_ylim(-0.02, 1.04); ax.set_ylabel('share of the cost', color=INK2, fontsize=9)
    ax.grid(color=GRIDC, lw=0.6); ax.set_axisbelow(True)
    ax.set_title('The cost left out, summed from the cheapest rupture up to x (share of each x\'s total; dots: half of it)',
                 loc='left', fontsize=11, color=INK, fontweight='bold', pad=4)
    ax.set_xlabel('log10 cost  (P (1 − J), or P)', color=INK2, fontsize=10)
    ax.set_xlim(x0, 0.05)
    for a in axes:
        for s in ('top', 'right'):
            a.spines[s].set_visible(False)
        for s in ('left', 'bottom'):
            a.spines[s].set_color(AXC)
        a.tick_params(colors=INK2, labelsize=8.5)
    fig.text(0.085, 0.1 / H, 'A rupture is left out when P ≤ x, or when a more probable kept rupture can stand for it at a '
             'cost P (1 − J) ≤ x (J the area-weighted Jaccard similarity).\nA kept rupture\'s cost is what leaving it out would '
             'cost, with the most similar more probable kept rupture standing for it (P if none overlaps it);\nthe thinning '
             f'keeps it only when that is above x. Cost: the sum over those left out; % of the sum of P over '
             + ('the whole build' if not partial else 'the ruptures shown') + f' ({tot:,.2f}).\nDrawn by scripts/plot_cost_hist.py.',
             fontsize=8, color=INK2, ha='left', va='bottom', linespacing=1.4)
    fig.savefig(out); plt.close(fig)
    print(f'{out} ({time.time() - t0:.0f} s)')
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('run'); ap.add_argument('fault_sections')
    ap.add_argument('--tol', type=float, default=0.15, help='MAPPING_TOL_KM (to match p_hist.npz)')
    ap.add_argument('--others', nargs='*', default=[], help='the thinning.npz of the comparison thinnings')
    ap.add_argument('--threads', type=int, default=None)
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    plot_cost_hist(a.run, a.fault_sections, a.out, others=a.others, tol=a.tol, threads=a.threads)
