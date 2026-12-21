"""The run's ruptures by P, and what each MAX_DROP_COST x tried leaves out (2026-12-21; a standard output from the dev
figure of the j100 benchmark the same day): p_hist_max_drop_costs.png.

Every rupture built is binned by log10 P, with P the thinning's (P h with the jump-to-length penalty, else Build's P).
After the build's P floor (floor_build.py, build_floor.json), the ruptures set aside are read from build_full/ in
chunks, so the whole build is shown; each has Build's P <= the floor, so P h <= the floor too, and every x at or above
the floor leaves it out. One row per thinning (the run's MAX_DROP_COST and COMPARE_DROP_COSTS, the smaller x first):
the ruptures kept, left out for a stand-in (P (1 - J) <= x with a kept rupture), and left out as P <= x; the cost
(the sum of P (1 - J) over those left out for a stand-in and of P over those with P <= x) and the P of all left out,
each as a share of the whole build's P. The last panel: the share of each bin kept, above x.
The whole build's histogram and sums are kept in p_hist.npz (read again when the build is unchanged).

    python plot_p_hist.py RUN GEOMETRY_CACHE FAULT_SECTIONS [--tol 0.15] [--others THINNING.npz ...]"""
import os, sys, json, math, time, argparse
import numpy as np
import numba as nb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calibration'))
from thinning import read_bin, parse, offsets, per_rupture, scalar_tables, jumps_on_traces, ss_share, ss_share_form
from plot_mfd import fmt_cut

DX = 0.1                                       # bin width, decades of P
EDGES = np.round(np.arange(-30, DX / 2, DX), 10); EDGES[-1] = 1e-9      # the last bin includes P = 1
CHUNK = 150_000_000                            # int16 values per read of a whole build (300 MB)
RAMP = ['#84b9f3', '#6aabf1', '#519ced', '#338ced', '#257de0', '#2370cd', '#1b64be', '#1757ac', '#0f4a96', '#0e3d7e']
INK, INK2, GRIDC, AXC, LEFT, SHADE = '#191919', '#666666', '#e7e7e7', '#c2c2c2', '#d4d4d4', '#f2f2f2'


def shades(k):
    """k steps of the blue ramp (250 to 700), light to dark, for k thinnings in order of x."""
    fixed = {1: [3], 2: [0, 6], 3: [0, 3, 6], 4: [0, 3, 6, 9]}
    return [RAMP[i] for i in fixed.get(k, np.round(np.linspace(0, 9, k)).astype(int).tolist())]


@nb.njit(cache=True)
def _complete(buf):
    """The number of whole records at the start of buf (each its length, then its subsections) and where they end."""
    n = 0; k = 0
    while k < len(buf) and k + 1 + buf[k] <= len(buf):
        n += 1; k += 1 + buf[k]
    return n, k


@nb.njit(cache=True)
def _ss_share(buf, so, w):
    """Each rupture's mean of w over its subsections (w its strike-slip share, thinning.ss_share)."""
    N = len(so) - 1; out = np.empty(N)
    for r in range(N):
        k0 = so[r] + r; m = buf[k0]; s = 0.0
        for q in range(m): s += w[buf[k0 + 1 + q]]
        out[r] = s / m
    return out


def pruned_at(run_dir):
    """Build's pruning floor (BUILD_PRUNE_P, settings.json; 2026-12-21), or None."""
    f = os.path.join(run_dir, 'settings.json')
    return json.load(open(f))['run_settings'].get('BUILD_PRUNE_P') if os.path.exists(f) else None


def jl_fit(t):
    s = str(t['jl_fit']) if 'jl_fit' in t.files else ''
    return json.loads(s) if s else None


def _ph(P, R_m, Lt, ss, fit):
    if fit is None:
        return P
    from jump_to_length import log_h
    return P * np.exp(log_h(R_m.astype(np.int32) / 1000.0 / Lt, ss, fit))


def whole_build(src, geom, fs, tol, fit, floor, on_traces, form='cos2'):
    """The whole build's histogram of log10 P (P h) and its sums of P (P h): all, and below the floor (Build's P <= floor;
    none without one), read in chunks from src's ruptures_all.bin and ruptures_all_relp.bin (src: the run's folder
    before the floor, or its build_full/ after it)."""
    full = src
    tab = scalar_tables(geom, fs, tol, on_traces)
    rake = np.array([f['properties']['Rake'] for f in json.load(open(fs))['features']], float)
    w = ss_share(rake, form)   # (form: the run's STRIKE_SLIP_SHARE, 2026-12-22)
    hist = np.zeros(len(EDGES) - 1, np.int64); S = {'all': [], 'below': [], 'build_below': []}; nr = nbelow = 0
    carry = np.zeros(0, np.int16)
    with open(os.path.join(full, 'ruptures_all.bin'), 'rb') as fb, open(os.path.join(full, 'ruptures_all_relp.bin'), 'rb') as fp:
        while True:
            chunk = np.fromfile(fb, dtype='>i2', count=CHUNK).astype(np.int16)
            buf = np.concatenate([carry, chunk]) if len(carry) else chunk
            if len(buf) == 0:
                break
            m, k = _complete(buf)
            if m == 0 or (len(chunk) == 0 and k < len(buf)):
                raise RuntimeError(f'{full}/ruptures_all.bin: an incomplete record')
            b = buf[:k]; so = offsets(b)
            R, M, Lt, nf, amb, missing = per_rupture(b, so, *tab)
            if missing:
                raise RuntimeError(f'{missing} jumps between subsections without a distance')
            P = np.fromfile(fp, dtype='>f8', count=m).astype(float)
            if len(P) != m:
                raise RuntimeError(f'{full}: fewer P than ruptures')
            Ph = _ph(P, R, Lt, _ss_share(b, so, w), fit); bl = P <= floor if floor is not None else np.zeros(m, bool)
            hist += np.histogram(np.clip(np.log10(Ph), EDGES[0] + 1e-9, 0), EDGES)[0]
            S['all'].append(math.fsum(Ph.tolist())); S['below'].append(math.fsum(Ph[bl].tolist()))
            S['build_below'].append(math.fsum(P[bl].tolist()))
            nr += m; nbelow += int(bl.sum()); carry = buf[k:].copy()
        if len(np.fromfile(fp, dtype='>f8', count=1)):
            raise RuntimeError(f'{full}: more P than ruptures')
    return dict(hist=hist, n=nr, n_below=nbelow, **{f'sum_{k}': math.fsum(v) for k, v in S.items()})


def _key(floor, fit, tol):
    return f'floor {floor} tol {tol:g} fit {json.dumps(fit, sort_keys=True)}'


def summarise(run_dir, geom_dir, fault_sections, tol, fit, floor, src=None):
    """Writes run_dir/p_hist.npz, the whole build's histogram and sums, from src (default run_dir: the notebook calls
    this before the build's P floor sets ruptures aside; floor: BUILD_P_FLOOR, or None). fit: the h(x) fit (a dict,
    the path of its JSON, or None)."""
    t0 = time.time()
    if isinstance(fit, str):
        fit = json.load(open(fit))
    W = whole_build(src or run_dir, geom_dir, fault_sections, tol, fit, floor, jumps_on_traces(run_dir), ss_share_form(run_dir))
    np.savez(os.path.join(run_dir, 'p_hist.npz'), key=_key(floor, fit, tol), edges=EDGES, **W)
    print(f'the whole build by P: {W["n"]:,} ruptures, sum of P {W["sum_all"]:,.2f}'
          + (f'; {W["n_below"]:,} with Build\'s P <= {floor:g}, their P {W["sum_below"]:.4g}' if floor is not None else '')
          + f' (p_hist.npz, {time.time() - t0:.0f} s)')
    return W


def plot_p_hist(run_dir, geom_dir, fault_sections, out=None, title=None, others=None, tol=0.15):
    """Draws p_hist_max_drop_costs.png (or out) for a run thinned by cost; others: the thinning.npz of its
    COMPARE_DROP_COSTS (the notebook's compare_npz). Returns the PNG's path."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    t0 = time.time()
    out = out or os.path.join(run_dir, 'p_hist_max_drop_costs.png')
    tmain = np.load(os.path.join(run_dir, 'thinning.npz'))
    if str(tmain['method']) != 'greedy_cost':
        raise ValueError(f'{run_dir}: not thinned by cost ({tmain["method"]})')
    fit = jl_fit(tmain)
    fl = os.path.join(run_dir, 'build_floor.json'); floor = json.load(open(fl))['p_floor'] if os.path.exists(fl) else None

    # the run's own ruptures (after a floor, those above it): P h, and each thinning's fate
    z = np.load(os.path.join(run_dir, 'scalars_all.npz'))
    P = np.fromfile(os.path.join(run_dir, 'ruptures_all_relp.bin'), dtype='>f8').astype(float); n = len(P)
    so, S = parse(read_bin(os.path.join(run_dir, 'ruptures_all.bin')))
    if len(so) != n + 1 or len(z['R_m']) != n:
        raise RuntimeError(f'{run_dir}: ruptures_all.bin, its P and scalars_all.npz disagree')
    rake = np.array([f['properties']['Rake'] for f in json.load(open(fault_sections))['features']], float)
    ss = np.add.reduceat(ss_share(rake, ss_share_form(run_dir))[S], so[:-1]) / np.diff(so); del S
    Ph = _ph(P, z['R_m'], z['length_km'], ss, fit); lp = np.log10(Ph)
    runs = [(float(tmain['cut']), tmain, True)] + [(float(np.load(f)['cut']), np.load(f), False) for f in others or []]
    runs = sorted({x: (x, t, m) for x, t, m in runs}.values(), key=lambda r: r[0])
    fates = []
    for x, t, main in runs:
        if jl_fit(t) != fit:
            raise ValueError(f'the thinning at {x:g} used another jump-to-length fit than the run\'s')
        f = np.zeros(n, np.int8); f[t['pruned']] = 1; f[t['kept']] = 2      # 0: P <= x, 1: for a stand-in, 2: kept
        over = (f == 0) & (Ph > x)                                          # MAX_JUMP_TO_LENGTH's (retired) cap
        if over.any() and not float(t['max_jump_ratio']):
            raise RuntimeError(f'the thinning at {x:g}: {int(over.sum()):,} with P > x neither kept nor left out for a stand-in')
        f[over] = 3
        if ((f == 0) != (Ph <= x)).any():
            raise RuntimeError(f'the thinning at {x:g}: its P <= x does not match P h here')
        fates.append(f)

    # the whole build: p_hist.npz (summarise, before the floor), else build_full/ (KEEP_FULL_BUILD), else the run's own
    # files without a floor; after a floor without either, only the ruptures above it (said in the subtitle)
    cache = os.path.join(run_dir, 'p_hist.npz'); key = _key(floor, fit, tol); W = None
    if os.path.exists(cache):
        c = np.load(cache)
        if str(c['key']) == key and np.array_equal(c['edges'], EDGES) and int(c['n']) == n + int(c['n_below']):
            W = {k: c[k] for k in c.files}
    if W is None and (floor is None or os.path.isdir(os.path.join(run_dir, 'build_full'))):
        W = summarise(run_dir, geom_dir, fault_sections, tol, fit, floor,
                      None if floor is None else os.path.join(run_dir, 'build_full'))
    partial = W is None
    if partial:
        W = dict(hist=np.histogram(lp, EDGES)[0], n=n, n_below=0, sum_all=math.fsum(Ph.tolist()), sum_below=0.0)
        n_built = json.load(open(fl))['n_built']
    h_all, N, n_below = W['hist'], int(W['n']), int(W['n_below'])
    below, tot = float(W['sum_below']), float(W['sum_all'])
    above = math.fsum(Ph.tolist())
    if N != n + n_below or not math.isclose(above + below, tot, rel_tol=1e-9, abs_tol=1e-9) \
            or (h_all - np.histogram(lp, EDGES)[0] < 0).any():
        raise RuntimeError(f'the whole build ({N:,} ruptures, P {tot:.6f}) does not hold the run\'s ({n:,}, P {above:.6f})')

    mid = (EDGES[:-1] + EDGES[1:]) / 2; nz = np.flatnonzero(h_all)
    x0 = min(math.floor(EDGES[nz[0]]) - 0.2, math.log10(runs[0][0]) - 1.5)   # room for the label left of the smallest x
    k = len(runs); col = shades(k)
    H = 2.65 * k + 3.95                        # inches
    fig = plt.figure(figsize=(12, H), dpi=110)
    top = 1 - 1.5 / H; bot = 1.2 / H
    gs = fig.add_gridspec(k + 1, 1, height_ratios=[1] * k + [1.15], hspace=0.24, left=0.085, right=0.80, top=top, bottom=bot)
    axes = [fig.add_subplot(gs[i]) for i in range(k + 1)]
    for ax in axes[1:]:
        ax.sharex(axes[0])
    fig.text(0.085, 1 - 0.18 / H, title or 'The ruptures by P, and what each MAX_DROP_COST x tried leaves out',
             fontsize=14, color=INK, ha='left', va='top')
    pk = 'P × h(x), ' if fit else 'P, '
    if partial:
        sub = (f'The {N:,} ruptures above the build\'s P floor (Build\'s P > {fmt_cut(floor)}) of the {n_built:,} built, by '
               f'{pk}the P the thinning uses; bins of {DX:g} in log10 P.\nThe {n_built - N:,} below the floor were set aside '
               f'before the thinning and not kept (KEEP_FULL_BUILD), so they are not shown nor counted in the cost.')
    else:
        pr = pruned_at(run_dir)
        sub = (f'All {N:,} ruptures built' + (f' (Build pruned at P ≤ {fmt_cut(pr)})' if pr else '')
               + f', by {pk}the P the thinning uses; bins of {DX:g} in log10 P.'
               + ((f'\nThe {n_below:,} below the build\'s P floor (Build\'s P ≤ {fmt_cut(floor)}) are set aside before the '
                   f'thinning: every x at or above the floor leaves them out.' if n_below else
                   f'\nNone is below the build\'s P floor (Build\'s P ≤ {fmt_cut(floor)}).') if floor is not None else ''))
    fig.text(0.085, 1 - 0.52 / H, sub, fontsize=9.5, color=INK2, ha='left', va='top', linespacing=1.4)
    fig.legend(handles=[Patch(color=col[min(k - 1, k // 2)], label='kept (each row its own shade of blue)'),
                        Patch(color=LEFT, label='left out: right of the dashed line for a stand-in (P (1 − J) ≤ x with a '
                                                'kept rupture); left of it, P ≤ x')],
               loc='upper left', bbox_to_anchor=(0.08, 1 - 0.88 / H), ncol=2, fontsize=8.8, frameon=False, labelcolor=INK,
               handlelength=1.4, columnspacing=1.6)
    ymax = 10 ** math.ceil(math.log10(max(h_all.max(), 1)) + 0.5)
    for ax, (x, t, main), f, c in zip(axes, runs, fates, col):
        lx = math.log10(x); kept = f == 2
        hk = np.histogram(lp[kept], EDGES)[0]
        ax.axvspan(x0, lx, color=SHADE, lw=0, zorder=0)
        ax.bar(mid, h_all, width=DX, color=LEFT, lw=0, zorder=1)
        ax.bar(mid, hk, width=DX, color=c, lw=0, zorder=2)
        ax.axvline(lx, color=INK, lw=1.1, ls=(0, (4, 3)), zorder=3)
        ax.set_yscale('log'); ax.set_ylim(0.7, ymax)
        ax.grid(axis='y', color=GRIDC, lw=0.6, zorder=0); ax.set_axisbelow(True)
        nk, ns, nl, no = int(kept.sum()), int((f == 1).sum()), int((f == 0).sum()) + n_below, int((f == 3).sum())
        lo = math.fsum(Ph[f == 0].tolist()) + below
        cost = math.fsum((Ph[t['pruned']] * (1 - t['J'])).tolist()) + lo
        lost = math.fsum(Ph[f != 2].tolist()) + below
        ax.set_title(f'x = {fmt_cut(x)}' + ('  (the run\'s MAX_DROP_COST: its final set)' if main else ''), loc='left',
                     fontsize=11, color=INK, fontweight='bold', pad=4)
        ax.text(lx - 0.15, ymax * 0.7, f'P ≤ x: all left out\n{nl:,}', fontsize=8.5, color=INK, ha='right', va='top')
        ax.text(1.015, 0.97, f'kept  {nk:,}\nleft out for a\n  stand-in  {ns:,}\nP ≤ x  {nl:,}'
                + (f'\nover the jump-to-\n  length cap  {no:,}' if no else '')
                + f'\n\ncost  {cost:.3g}\n  ({cost / tot * 100:.3g}% of P)\nP left out  {lost:.3g}\n  ({lost / tot * 100:.3g}% of P)',
                transform=ax.transAxes, fontsize=8.8, color=INK, va='top', ha='left', linespacing=1.3)
        ax.set_ylabel('ruptures', color=INK2, fontsize=9)
        plt.setp(ax.get_xticklabels(), visible=False)
    ax = axes[-1]
    for (x, t, main), f, c in zip(runs, fates, col):
        hk = np.histogram(lp[f == 2], EDGES)[0]
        fr = np.where(h_all > 0, hk / np.maximum(h_all, 1), np.nan); fr[mid < math.log10(x)] = np.nan
        ax.plot(mid, fr, color=c, lw=2.4 if main else 1.8, zorder=3,
                label=f'x = {fmt_cut(x)}' + ('  (the final set)' if main else ''))
    ax.legend(loc='center left', bbox_to_anchor=(0.03, 0.55), frameon=False, fontsize=9, labelcolor=INK, handlelength=2.2)
    ax.set_ylim(-0.02, 1.04); ax.set_ylabel('share kept', color=INK2, fontsize=9)
    ax.grid(color=GRIDC, lw=0.6); ax.set_axisbelow(True)
    ax.set_title('Share of each bin kept, above x', loc='left', fontsize=11, color=INK, fontweight='bold', pad=4)
    ax.set_xlabel('log10 P' + ('  (P × h, the thinning\'s P)' if fit else '  (Build\'s P)'), color=INK2, fontsize=10)
    ax.set_xlim(x0, 0.05)
    for a in axes:
        for s in ('top', 'right'):
            a.spines[s].set_visible(False)
        for s in ('left', 'bottom'):
            a.spines[s].set_color(AXC)
        a.tick_params(colors=INK2, labelsize=8.5)
    fig.text(0.085, 0.1 / H, 'A rupture is left out when P ≤ x, or when a more probable kept rupture can stand for it at a '
             'cost P (1 − J) ≤ x (J the area-weighted Jaccard similarity).\nCost: the sum of P (1 − J) over those left out '
             'for a stand-in and of P over those with P ≤ x; P left out: the sum of P over all left out. % of the sum of P over '
             + ('the whole build' if not partial else 'the ruptures shown') + f' ({tot:,.2f}).\nDrawn by scripts/plot_p_hist.py.',
             fontsize=8, color=INK2, ha='left', va='bottom', linespacing=1.4)
    fig.savefig(out); plt.close(fig)
    print(f'{out} ({time.time() - t0:.0f} s)')
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('run'); ap.add_argument('geom'); ap.add_argument('fault_sections')
    ap.add_argument('--tol', type=float, default=0.15, help='MAPPING_TOL_KM')
    ap.add_argument('--others', nargs='*', default=[], help='the thinning.npz of the comparison thinnings')
    ap.add_argument('--out', default=None)
    ap.add_argument('--summarise-from', default=None, metavar='DIR',
                    help='first write p_hist.npz from the whole build in DIR (its ruptures_all.bin and ruptures_all_relp.bin; '
                         'for a run floored without KEEP_FULL_BUILD, the build\'s files kept elsewhere)')
    a = ap.parse_args()
    if a.summarise_from:
        t = np.load(os.path.join(a.run, 'thinning.npz')); fl = os.path.join(a.run, 'build_floor.json')
        summarise(a.run, a.geom, a.fault_sections, a.tol, jl_fit(t),
                  json.load(open(fl))['p_floor'] if os.path.exists(fl) else None, a.summarise_from)
    plot_p_hist(a.run, a.geom, a.fault_sections, a.out, others=a.others, tol=a.tol)
