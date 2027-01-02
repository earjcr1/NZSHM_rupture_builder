"""Ruptures per 0.1-magnitude bin (2026-12-10): the thinned set (blue bars, on top) against the NZSHM22 reference set
(REFERENCE_RUPSET: the 411k set since 2026-12-28, the 387k set before; red bars), and the build's set before thinning
(grey line); since 2026-12-16 (the user's request) also the set after the thinning's first step, the Jaccard thinning
(dark blue line), when the sampling (its second step) followed it; since 2026-12-18 the cost cut (scripts/cost_cut.py,
thinning.npz method 'cost_cut'; since that afternoon the thinning by cost, 'greedy_cost') is named in the legend, and
other thinnings of the same build can be drawn beside it (others: their thinning.npz, each a line; the user's request,
2026-12-18, for MAX_DROP_COST 1e-5 and 1e-4). M = log10(area) + 4.2 (scripts/thinning.py's scalars_all.npz); the
reference set's magnitudes from its properties.csv. Bins at x.x0, as NZSHM22's. (2027-01-02, the user's request) Further
OpenSHA rupture sets can be drawn too, each a red (then orange) line (refs: (zip, label) pairs; the 1,074k set that
OpenSHA's Coulomb generator builds with NZSHM22's settings on the fixed jar, in the README's figure). (2027-01-02, the
user's choice, revised the same day) The build and its thinnings in shades of blue (the build light blue, the kept set blue
bars, the COMPARE_DROP_COSTS lines a medium and a dark blue; the build gray and the larger cutoff black before), the
reference set a black line (red bars before), the further sets red lines (green before).

    python plot_mfd.py RUN_DIR REFERENCE_RUPSET.zip [OUT.png] [TITLE] [--others THINNING.npz ...] [--refs ZIP LABEL ...]
"""
import csv, io, os, sys, zipfile
import numpy as np


def reference_magnitudes(ref_zip):
    with zipfile.ZipFile(ref_zip) as z:
        with z.open('ruptures/properties.csv') as f:
            return np.array([float(r['Magnitude']) for r in csv.DictReader(io.TextIOWrapper(f))])


def kept_sets(run_dir):
    """The thinned sets' rows of ruptures_all.bin: (after the Jaccard thinning, or None if no sampling followed it; the
    final set). Since 2026-12-16, thinning.npz (method 'jaccard') and sampling.npz; a run sampled by the retired
    thinning.py --runs has both in thinning.npz (method 'sample': greedy_kept, kept)."""
    t = np.load(os.path.join(run_dir, 'thinning.npz'))
    f = os.path.join(run_dir, 'sampling.npz')
    if os.path.exists(f):
        return t['kept'], np.load(f)['kept']
    if 'method' in t.files and str(t['method']) == 'sample':
        return t['greedy_kept'], t['kept']
    return None, t['kept']


REF_COLOURS = ['#e40f0f', '#e67800']
BUILT_COLOUR, REF_COLOUR = '#9ecae1', 'k'   # (2027-01-02) the build's line (gray before) and the reference set's (red bars before)   # the further reference sets' lines (refs), in order: as Report.java's --extra-scalars
OTHER_COLOURS = ['#4292c6', '#08519c', '#7a3fa0']     # the other thinnings' lines, in order (the notebook: the smaller MAX_DROP_COST medium blue, the larger dark blue; 2027-01-02, dark blue and black before)


def other_sets(others):
    """For each thinning.npz path of others (the same build's), its kept rows and legend label."""
    out = []
    for f in others or []:
        t = np.load(f)
        out.append((t['kept'].astype(np.int64), set_label(t, len(t['kept']))))
    return out


def final_label(run_dir, jac, n):
    """The legend's name for the final set of n ruptures (jac: kept_sets' first value)."""
    if jac is not None:
        return f'After the sampling (step 2): {n:,}'
    return set_label(np.load(os.path.join(run_dir, 'thinning.npz')), n)


def fmt_cut(x):
    """x in powers of ten, as 1e-05 (and 2.5e-05), the same at every scale."""
    m, e = f'{x:.6e}'.split('e')
    return f"{float(m):g}e{'-' if int(e) < 0 else '+'}{abs(int(e)):02d}"


def build_label(run_dir, n):
    """The legend's name for the build's set: after the build's P floor (build_floor.json, 2026-12-20), the ruptures above it."""
    f = os.path.join(run_dir, 'build_floor.json')
    if os.path.exists(f):
        import json
        fl = json.load(open(f))
        return f'Built, P above {fmt_cut(fl["p_floor"])}: {n:,} (of {fl["n_built"]:,})'
    return f'Before thinning: {n:,}'


def legend_order(ax, **kw):
    """The legend: the build first, the Jaccard thinning, the thinned sets by size (largest first), the reference set, then
    any further reference sets (their labels starting NZSHM22)."""
    hs, ls = ax.get_legend_handles_labels()
    def key(i):
        l = ls[i]
        if l.startswith(('Before', 'Built')): return (0, 0)
        if 'Jaccard' in l: return (1, 0)
        if l.startswith('NZSHM22 rupture set'): return (3, 0)
        if l.startswith('NZSHM22'): return (3, 1)   # further reference sets (refs), after it
        try: return (2, -int(l.rsplit(': ', 1)[1].replace(',', '')))
        except ValueError: return (2, 0)
    o = sorted(range(len(hs)), key=key)
    return ax.legend([hs[i] for i in o], [ls[i] for i in o], **kw)


def suptitle(fig, title, drop=0.03):
    """The figure's title, broken after its first ': ' when one line would be wider than the figure (2026-12-19: with the
    jump-to-length penalty's name, the step-4 titles ran past both edges); the axes then move down by drop."""
    t = fig.suptitle(title, fontsize=13, fontweight='bold')
    if ': ' in title and t.get_window_extent(fig.canvas.get_renderer()).width > 0.97 * fig.bbox.width:
        t.set_text(title.replace(': ', ':\n', 1))
        fig.subplots_adjust(top=fig.subplotpars.top - drop)
    return t


def set_label(t, n):
    """The legend's name for the set of n ruptures a thinning.npz (t) keeps."""
    if 'method' in t.files and str(t['method']) == 'greedy_cost':
        ratio = float(t['max_jump_ratio']) if 'max_jump_ratio' in t.files else 0.0   # the jump-to-length filter, if any
        if ratio:
            return f'After MAX_JUMP_TO_LENGTH {ratio:g}, MAX_DROP_COST {fmt_cut(float(t["cut"]))}: {n:,}'
        return f'After the thinning by cost, MAX_DROP_COST {fmt_cut(float(t["cut"]))}: {n:,}'
    if 'method' in t.files and str(t['method']) == 'cost_cut':
        return f'After the cost cut, P(1 - J_nn) > {float(t["cut"]):g}: {n:,}'
    return f'Thinned: {n:,}'


def plot_mfd(run_dir, ref_zip, out=None, title=None, ymin=1, others=None, refs=None):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    M = np.load(os.path.join(run_dir, 'scalars_all.npz'))['M']
    jac, kept = kept_sets(run_dir)
    Mref = reference_magnitudes(ref_zip)
    MB = 0.1
    lo = np.floor(min(M.min(), Mref.min()) / MB + 1e-9) * MB
    xb = np.round(np.arange(lo, max(M.max(), Mref.max()) + MB + 1e-9, MB), 6)
    h = lambda m: np.histogram(m + 1e-9, bins=xb)[0]
    Mx = [(reference_magnitudes(z), lab) for z, lab in refs or []]
    if Mx:   # the bins span the further sets too
        lo = min(lo, np.floor(min(m.min() for m, _ in Mx) / MB + 1e-9) * MB)
        xb = np.round(np.arange(lo, max([M.max(), Mref.max()] + [m.max() for m, _ in Mx]) + MB + 1e-9, MB), 6)
    n_all, n_kept, n_ref = h(M), h(M[kept]), h(Mref)
    fig, ax = plt.subplots(figsize=(10.5, 6.4), dpi=110)
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.12, top=0.9)
    y = n_all.astype(float); y[y == 0] = np.nan
    ax.step(xb, np.r_[y, y[-1]], where='post', color=BUILT_COLOUR, lw=1.8, label=build_label(run_dir, len(M)))
    x, w = xb[:-1] + MB / 2, MB * 0.86
    if jac is not None:
        yj = h(M[jac]).astype(float); yj[yj == 0] = np.nan
        ax.step(xb, np.r_[yj, yj[-1]], where='post', color='#002f6c', lw=1.6, zorder=4,
                label=f'After the Jaccard thinning (step 1): {len(jac):,}')
    ax.bar(x[n_kept > 0], n_kept[n_kept > 0], width=w, color='#0060c0', alpha=0.6, linewidth=0, zorder=3,
           label=final_label(run_dir, jac, len(kept)))
    for (rows, lab), c in zip(other_sets(others), OTHER_COLOURS):
        yo = h(M[rows]).astype(float); yo[yo == 0] = np.nan
        ax.step(xb, np.r_[yo, yo[-1]], where='post', color=c, lw=1.8, zorder=5, label=lab)
    yr = n_ref.astype(float); yr[yr == 0] = np.nan   # (2027-01-02) a line (bars before)
    ax.step(xb, np.r_[yr, yr[-1]], where='post', color=REF_COLOUR, lw=1.8, zorder=5, label=f'NZSHM22 rupture set: {len(Mref):,}')
    nx_max = 0
    for (m, lab), c in zip(Mx, REF_COLOURS):
        yx = h(m).astype(float); nx_max = max(nx_max, np.nanmax(yx)); yx[yx == 0] = np.nan
        ax.step(xb, np.r_[yx, yx[-1]], where='post', color=c, lw=1.8, zorder=5, label=f'{lab}: {len(m):,}')
    ax.set_yscale('log')
    ax.set_xlim(xb[0], xb[-1])
    # (2026-12-27, the user's request) y from 10^0 to the decade above the highest bar of the build and the reference set,
    # so the reference set's tops show (10^5 at 100 km); before, from ymin up to the unthinned peak, which cut them off
    ax.set_ylim(ymin, 10 ** np.ceil(np.log10(max(n_all.max(), n_ref.max(), nx_max))))
    ax.set_xlabel('Magnitude (0.1 bins)', fontsize=12)
    ax.set_ylabel('Ruptures per bin', fontsize=12)
    ax.grid(color='0.9', linewidth=0.8)
    ax.set_axisbelow(True)
    legend_order(ax, loc='upper left', fontsize=10, frameon=True)
    suptitle(fig, title or 'Ruptures per magnitude bin')
    out = out or os.path.join(run_dir, 'mfd.png')
    fig.savefig(out)
    plt.close(fig)
    return out


if __name__ == '__main__':
    a = sys.argv[1:]; opt = {}
    for flag in ('--refs', '--others'):   # each takes the arguments up to the next flag
        if flag in a:
            i = a.index(flag); j = next((k for k in range(i + 1, len(a)) if a[k].startswith('--')), len(a))
            opt[flag] = a[i + 1:j]; a = a[:i] + a[j:]
    r = opt.get('--refs', []); refs = list(zip(r[::2], r[1::2]))
    print(plot_mfd(a[0], a[1], *(a[2:4]), others=opt.get('--others'), refs=refs))
