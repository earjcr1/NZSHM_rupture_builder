"""Ruptures per 1 km bin of total jump distance R (2026-12-11; first drawn 2026-12-10 while designing the thinning): the
build's set before thinning (grey line) and the thinned set (blue bars), and below, the fraction of each bin kept; since
2026-12-16 also the set after the Jaccard thinning (dark blue line, and its fraction), when the sampling followed it; since
2026-12-18 other thinnings of the same build too (others: their thinning.npz, each a line, and its fraction). R is the sum
of a rupture's jump distances as Build counts them (on the fault traces since 2026-12-18, 0 within the mapping
tolerance; before, 3D, a junction jump 0; scripts/thinning.py's scalars_all.npz).

    python plot_jump_hist.py RUN_DIR [OUT.png] [TITLE] [--others THINNING.npz ...]
"""
import os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_mfd import kept_sets, final_label, other_sets, OTHER_COLOURS, fmt_cut, legend_order, suptitle, build_label


def plot_jump_hist(run_dir, out=None, title=None, bw=1.0, others=None):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter
    R = np.load(os.path.join(run_dir, 'scalars_all.npz'))['R_m'] / 1000.0
    jac, kept = kept_sets(run_dir)
    xb = np.arange(0, max(np.ceil(R.max() / bw), 1) * bw + bw / 2, bw)   # the last bin includes its right edge (numpy)
    na, nk = np.histogram(R, bins=xb)[0], np.histogram(R[kept], bins=xb)[0]
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(10.5, 7.6), dpi=110, sharex=True,
                                 gridspec_kw=dict(height_ratios=[3, 1.3], hspace=0.08))
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.10, top=0.90)
    ax.stairs(np.where(na > 0, na, np.nan), xb, color='0.6', lw=1.6, label=build_label(run_dir, len(R)))
    x, w, m = xb[:-1] + bw / 2, bw * 0.86, nk > 0
    if jac is not None:
        nj = np.histogram(R[jac], bins=xb)[0]
        ax.stairs(np.where(nj > 0, nj, np.nan), xb, color='#002f6c', lw=1.6, zorder=4,
                  label=f'After the Jaccard thinning (step 1): {len(jac):,}')
    ax.bar(x[m], nk[m], width=w, color='#0060c0', alpha=0.6, linewidth=0, zorder=3,
           label=final_label(run_dir, jac, len(kept)))
    oth = [(np.histogram(R[rows], bins=xb)[0], lab, c, rows) for (rows, lab), c in zip(other_sets(others), OTHER_COLOURS)]
    for no, lab, c, _ in oth:
        ax.stairs(np.where(no > 0, no, np.nan), xb, color=c, lw=1.8, zorder=5, label=lab)
    ax.set_yscale('log')
    ax.set_ylim(top=ax.get_ylim()[1] * 10)   # a decade of headroom for the legend (2026-12-20: it hid the build's line)
    ax.set_ylabel('Ruptures per bin', fontsize=12)
    ax.grid(color='0.9', linewidth=0.8)
    ax.set_axisbelow(True)
    legend_order(ax, loc='upper left', fontsize=10)
    f = np.where(na > 0, nk / np.maximum(na, 1), np.nan)
    bx.bar(x, f, width=w, color='#0060c0', alpha=0.6, linewidth=0)
    if jac is not None:
        bx.stairs(np.where(na > 0, nj / np.maximum(na, 1), np.nan), xb, color='#002f6c', lw=1.4)
    for no, lab, c, _ in oth:
        bx.stairs(np.where(na > 0, no / np.maximum(na, 1), np.nan), xb, color=c, lw=1.6, zorder=5)
    bx.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    bx.set_ylabel('Fraction kept', fontsize=11)
    bx.grid(color='0.9', linewidth=0.8)
    bx.set_axisbelow(True)
    bx.set_xlabel(f'Total jump distance R (km, {bw:g} km bins)', fontsize=12)
    bx.set_xlim(xb[0], xb[-1])
    suptitle(fig, title or 'Ruptures per total jump distance, before and after thinning')
    fig.text(0.97, 0.01, f'R = 0 (no jumps): {(R == 0).sum():,} before thinning, '
             + (f'{(R[jac] == 0).sum():,} after the Jaccard thinning, ' if jac is not None else '')
             + f'{(R[kept] == 0).sum():,} kept'
             + ''.join(f' ({(R[rows] == 0).sum():,} at {fmt_cut(float(np.load(f)["cut"]))})' for (_, _, _, rows), f in zip(oth, others or []))
             + '; '
             f'run: {os.path.basename(os.path.normpath(run_dir))}', ha='right', fontsize=8.5, color='0.35')
    out = out or os.path.join(run_dir, 'jump_hist.png')
    fig.savefig(out)
    plt.close(fig)
    return out


if __name__ == '__main__':
    a = sys.argv[1:]; oth = None
    if '--others' in a:
        i = a.index('--others'); oth = a[i + 1:]; a = a[:i]
    print(plot_jump_hist(a[0], *(a[1:3]), others=oth))
