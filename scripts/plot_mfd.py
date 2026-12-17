"""Ruptures per 0.1-magnitude bin (2026-12-10): the thinned set (blue bars, on top) against the NZSHM22 387k set (red
bars), and the build's set before thinning (grey line); since 2026-12-16 (the user's request) also the set after the
thinning's first step, the Jaccard thinning (dark blue line), when the sampling (its second step) followed it; since
2026-12-18 the cost cut (scripts/cost_cut.py, thinning.npz method 'cost_cut') is named in the legend. M =
log10(area) + 4.2 (scripts/thinning.py's scalars_all.npz); the 387k set's magnitudes from its properties.csv. Bins at
x.x0, as NZSHM22's.

    python plot_mfd.py RUN_DIR REFERENCE_RUPSET.zip [OUT.png] [TITLE]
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


def final_label(run_dir, jac, n):
    """The legend's name for the final set of n ruptures (jac: kept_sets' first value)."""
    if jac is not None:
        return f'After the sampling (step 2): {n:,}'
    t = np.load(os.path.join(run_dir, 'thinning.npz'))
    if 'method' in t.files and str(t['method']) == 'cost_cut':
        return f'After the cost cut, P(1 - J_nn) > {float(t["cut"]):g}: {n:,}'
    return f'Thinned: {n:,}'


def plot_mfd(run_dir, ref_zip, out=None, title=None, ymin=6):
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
    n_all, n_kept, n_ref = h(M), h(M[kept]), h(Mref)
    fig, ax = plt.subplots(figsize=(10.5, 6.4), dpi=110)
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.12, top=0.9)
    y = n_all.astype(float); y[y == 0] = np.nan
    ax.step(xb, np.r_[y, y[-1]], where='post', color='0.6', lw=1.6, label=f'Before thinning: {len(M):,}')
    x, w = xb[:-1] + MB / 2, MB * 0.86
    if jac is not None:
        yj = h(M[jac]).astype(float); yj[yj == 0] = np.nan
        ax.step(xb, np.r_[yj, yj[-1]], where='post', color='#002f6c', lw=1.6, zorder=4,
                label=f'After the Jaccard thinning (step 1): {len(jac):,}')
    ax.bar(x[n_kept > 0], n_kept[n_kept > 0], width=w, color='#0060c0', alpha=0.6, linewidth=0, zorder=3,
           label=final_label(run_dir, jac, len(kept)))
    ax.bar(x[n_ref > 0], n_ref[n_ref > 0], width=w, color='#e40f0f', alpha=0.4, linewidth=0, zorder=2,
           label=f'NZSHM22 387k rupture set: {len(Mref):,}')
    ax.set_yscale('log')
    ax.set_xlim(xb[0], xb[-1])
    a, b = np.log10(ymin), np.log10(n_all.max())       # y from ymin up to the unthinned peak, 5% padding
    ax.set_ylim(10 ** (a - 0.05 * (b - a)), 10 ** (b + 0.05 * (b - a)))
    ax.set_xlabel('Magnitude (0.1 bins)', fontsize=12)
    ax.set_ylabel('Ruptures per bin', fontsize=12)
    ax.grid(color='0.9', linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(loc='upper left', fontsize=10, frameon=True)
    fig.suptitle(title or 'Ruptures per magnitude bin', fontsize=13, fontweight='bold')
    out = out or os.path.join(run_dir, 'mfd.png')
    fig.savefig(out)
    plt.close(fig)
    return out


if __name__ == '__main__':
    print(plot_mfd(sys.argv[1], sys.argv[2], *(sys.argv[3:5])))
