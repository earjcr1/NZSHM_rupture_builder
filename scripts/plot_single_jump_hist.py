"""Jumps per 1 km bin of single jump distance (2026-12-21, the user's request; the README's jump figure since then): as
scripts/plot_jump_hist.py, but counting every jump of every rupture rather than each rupture's total R. A jump is a
switch between consecutive subsections on different faults along the rupture's stored path, its distance as Build counts
it: the closest approach of the two subsections' traces (trace_dist.csv), 0 within the mapping tolerance. A rupture's
jumps sum to its R (scalars_all.npz's R_m), checked for every rupture; a rupture with three jumps adds three. Drawn: the
build's set above the P floor (grey line), the final set (blue bars), the set after the Jaccard thinning when the
sampling followed it, and other thinnings of the same build (others: their thinning.npz, each a line); below, the
fraction of each bin's jumps kept. Only for runs whose jumps were measured on the traces (from 2026-12-18).

    python plot_single_jump_hist.py RUN_DIR GEOMETRY_CACHE [OUT.png] [TITLE] [--tol 0.15] [--others THINNING.npz ...]
"""
import os, sys, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, 'checks')]
from plot_mfd import kept_sets, final_label, other_sets, OTHER_COLOURS, fmt_cut, suptitle, build_label
from thinning import read_bin, offsets, jumps_on_traces


def jump_distances(run_dir, geom_dir, tol=0.15):
    """Every jump of the build's ruptures (ruptures_all.bin): (row, distance in km), the distances as Build counts them,
    checked to sum to each rupture's R_m."""
    from common import Work
    from plot_rupture_maps import _switches
    W = Work(geom_dir); par = W.parent.astype(np.int64); n = len(par)
    td = W.trace_dists(tol)
    keys = np.array([i * n + j for i, j in td], np.int64); vals = np.array(list(td.values()), np.int64)
    o = np.argsort(keys); keys, vals = keys[o], vals[o]
    buf = read_bin(os.path.join(run_dir, 'ruptures_all.bin')); so = offsets(buf); N = len(so) - 1
    sw = _switches(buf, so, np.arange(N, dtype=np.int64), par)
    k = sw[:, 1] * n + sw[:, 2]; p = np.searchsorted(keys, k)
    if not (keys[np.minimum(p, len(keys) - 1)] == k).all():
        raise RuntimeError(f'{run_dir}: a jump between subsections without a trace distance')
    dm = vals[p]; row = sw[:, 0]
    R = np.load(os.path.join(run_dir, 'scalars_all.npz'))['R_m']
    if len(R) != N or (np.bincount(row, weights=dm, minlength=N).astype(np.int64) != R).any():
        raise RuntimeError(f'{run_dir}: the jumps do not sum to each rupture\'s R_m')
    return N, row, dm / 1000.0


def plot_single_jump_hist(run_dir, geom_dir, out=None, title=None, bw=1.0, others=None, tol=0.15):
    """The figure (out, default jump_hist_single.png in the run's folder); None for a run whose jumps were not
    measured on the traces."""
    if not jumps_on_traces(run_dir):
        print(f'{run_dir}: jumps not measured on the traces; no single-jump histogram'); return None
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter
    N, row, d = jump_distances(run_dir, geom_dir, tol)
    jac, kept = kept_sets(run_dir)

    def in_set(rows):
        m = np.zeros(N, bool); m[rows] = True
        return m[row]
    xb = np.arange(0, max(np.ceil(d.max() / bw) if len(d) else 0, 1) * bw + bw / 2, bw)   # the last bin includes its right edge (numpy)
    mk = in_set(kept)
    na, nk = np.histogram(d, bins=xb)[0], np.histogram(d[mk], bins=xb)[0]
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(10.5, 7.6), dpi=110, sharex=True,
                                 gridspec_kw=dict(height_ratios=[3, 1.3], hspace=0.08))
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.10, top=0.90)
    ax.stairs(np.where(na > 0, na, np.nan), xb, color='0.6', lw=1.6, label=build_label(run_dir, N) + f' ruptures; {len(d):,} jumps')
    x, w, m = xb[:-1] + bw / 2, bw * 0.86, nk > 0
    if jac is not None:
        mj = in_set(jac); nj = np.histogram(d[mj], bins=xb)[0]
        ax.stairs(np.where(nj > 0, nj, np.nan), xb, color='#002f6c', lw=1.6, zorder=4,
                  label=f'After the Jaccard thinning (step 1): {len(jac):,} ruptures; {mj.sum():,} jumps')
    ax.bar(x[m], nk[m], width=w, color='#0060c0', alpha=0.6, linewidth=0, zorder=3,
           label=final_label(run_dir, jac, len(kept)) + f' ruptures; {mk.sum():,} jumps')
    oth = []
    for (rows, lab), c in zip(other_sets(others), OTHER_COLOURS):
        mo = in_set(rows); no = np.histogram(d[mo], bins=xb)[0]; oth.append((no, mo, c))
        ax.stairs(np.where(no > 0, no, np.nan), xb, color=c, lw=1.8, zorder=5, label=lab + f' ruptures; {mo.sum():,} jumps')
    ax.set_yscale('log')
    ax.set_ylim(top=ax.get_ylim()[1] * 10)   # a decade of headroom for the legend
    ax.set_ylabel('Jumps per bin (every jump of every rupture)', fontsize=11.5)
    ax.grid(color='0.9', linewidth=0.8)
    ax.set_axisbelow(True)
    hs, ls = ax.get_legend_handles_labels()   # the build first, then the other sets by size (as plot_mfd's legend_order, by jumps)
    o = sorted(range(len(hs)), key=lambda i: (not ls[i].startswith('Built'), -int(ls[i].rsplit('; ', 1)[1].split()[0].replace(',', ''))))
    ax.legend([hs[i] for i in o], [ls[i] for i in o], loc='upper right', fontsize=9.5)
    bx.bar(x, np.where(na > 0, nk / np.maximum(na, 1), np.nan), width=w, color='#0060c0', alpha=0.6, linewidth=0)
    if jac is not None:
        bx.stairs(np.where(na > 0, nj / np.maximum(na, 1), np.nan), xb, color='#002f6c', lw=1.4)
    for no, _, c in oth:
        bx.stairs(np.where(na > 0, no / np.maximum(na, 1), np.nan), xb, color=c, lw=1.6, zorder=5)
    bx.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    bx.set_ylabel('Fraction kept', fontsize=11)
    bx.grid(color='0.9', linewidth=0.8)
    bx.set_axisbelow(True)
    bx.set_xlabel(f'Single jump distance (km, {bw:g} km bins; on the traces, 0 within {tol * 1000:.0f} m)', fontsize=12)
    bx.set_xlim(xb[0], xb[-1])
    suptitle(fig, title or 'Jumps per single jump distance, before and after thinning')
    z = lambda msk: int((d[msk] == 0).sum())
    fig.text(0.97, 0.005, f'The first bin holds the jumps of 0 (traces within {tol * 1000:.0f} m): {z(slice(None)):,} built, '
             + (f'{z(mj):,} after the Jaccard thinning, ' if jac is not None else '') + f'{z(mk):,} kept'
             + ''.join(f' ({z(mo):,} at {fmt_cut(float(np.load(f)["cut"]))})' for (_, mo, _), f in zip(oth, others or []))
             + f'\nrun: {os.path.basename(os.path.normpath(run_dir))}', ha='right', fontsize=8.5, color='0.35')
    out = out or os.path.join(run_dir, 'jump_hist_single.png')
    fig.savefig(out)
    plt.close(fig)
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('run'); ap.add_argument('geom'); ap.add_argument('out', nargs='?'); ap.add_argument('title', nargs='?')
    ap.add_argument('--tol', type=float, default=0.15, help='MAPPING_TOL_KM')
    ap.add_argument('--others', nargs='*', default=None, help='other thinnings\' thinning.npz, each drawn as a line')
    a = ap.parse_args()
    print(plot_single_jump_hist(a.run, a.geom, a.out, a.title, others=a.others, tol=a.tol))
