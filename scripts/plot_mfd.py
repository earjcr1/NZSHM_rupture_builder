"""Ruptures per 0.1-magnitude bin (2026-12-10): the thinned set (blue bars, on top) against the NZSHM22 387k set (red
bars), and the build's set before thinning (grey line). M = log10(area) + 4.2 (scripts/thinning.py's scalars_all.npz);
the 387k set's magnitudes from its properties.csv. Bins at x.x0, as NZSHM22's.

    python plot_mfd.py RUN_DIR REFERENCE_RUPSET.zip [OUT.png] [TITLE]
"""
import csv, io, os, sys, zipfile
import numpy as np


def reference_magnitudes(ref_zip):
    with zipfile.ZipFile(ref_zip) as z:
        with z.open('ruptures/properties.csv') as f:
            return np.array([float(r['Magnitude']) for r in csv.DictReader(io.TextIOWrapper(f))])


def plot_mfd(run_dir, ref_zip, out=None, title=None, ymin=6):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    M = np.load(os.path.join(run_dir, 'scalars_all.npz'))['M']
    kept = np.load(os.path.join(run_dir, 'thinning.npz'))['kept']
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
    ax.bar(x[n_kept > 0], n_kept[n_kept > 0], width=w, color='#0060c0', alpha=0.6, linewidth=0, zorder=3,
           label=f'Thinned: {len(kept):,}')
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
