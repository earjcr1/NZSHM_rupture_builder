"""Thinning by a probability cutoff alone, explored (2026-12-16, the user's request): the build's whole set
(ruptures_all.bin, before the jump-to-length filter) cut at P >= each threshold, and each cut set's ruptures per
0.1-magnitude bin (thresholds_mfd.png, with the NZSHM22 387k set) and per 1 km of total jump distance
(thresholds_jump.png); one row per threshold in thresholds.csv. A diagnostic only: nothing downstream reads it, and the
Jaccard thinning (thinning.py) starts from the whole set. The notebook's step 4 until 2026-12-18, when the user had it
taken out of the notebook: now run by hand. P is Build's (ruptures_all_relp.bin); M and the total jump R
from scalars_all.npz (computed here, by thinning.py's scalars(), if the run folder has none yet).

With samples (2026-12-17, the user's request), the sampled sets of sampling.py (one sampling.npz per K, e.g. reruns of
step 6 at several K) are drawn beside the cuts, dashed, with the Jaccard thinning's set (thinning.npz), their limit as K
grows; those sets are after the jump-to-length filter, and one row each is added to thresholds.csv.

    python plot_thresholds.py RUN_DIR REFERENCE_RUPSET.zip GEOM_DIR FAULT_SECTIONS MAPPING_TOL_KM [TAG] [--samples NPZ ...]
"""
import os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_mfd import reference_magnitudes

THRESHOLDS = tuple(10.0 ** -k for k in range(6, 1, -1))     # 1e-6, 1e-5, ..., 1e-2 (2026-12-17, the user's choice; 1e-10 to 1e-2 before)


def run_scalars(run_dir, geom_dir=None, fault_sections=None, tol=None):
    """scalars_all.npz's R_m and M (written first, by thinning.py's scalars(), if missing)."""
    f = os.path.join(run_dir, 'scalars_all.npz')
    if not os.path.exists(f):
        from thinning import read_bin, offsets, scalars, jumps_on_traces
        buf = read_bin(os.path.join(run_dir, 'ruptures_all.bin'))
        R, M, Lt, nf, _ = scalars(buf, offsets(buf), geom_dir, fault_sections, tol, jumps_on_traces(run_dir))
        np.savez(f, R_m=R.astype(np.int32), M=M, length_km=Lt, n_faults=nf.astype(np.int16))
    z = np.load(f)
    return z['R_m'] / 1000.0, z['M']


def plot_thresholds(run_dir, ref_zip, geom_dir=None, fault_sections=None, tol=None, tag=None, thresholds=THRESHOLDS,
                    samples=()):
    """The two figures and the table (thresholds_mfd.png, thresholds_jump.png, thresholds.csv); tag: the titles' suffix;
    samples: sampling.npz files (sampling.py's, of this run's build and Jaccard thinning), drawn too, in order of K."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    R, M = run_scalars(run_dir, geom_dir, fault_sections, tol)
    P = np.fromfile(os.path.join(run_dir, 'ruptures_all_relp.bin'), dtype='>f8')
    if not len(P) == len(R) == len(M):
        raise SystemExit(f'ruptures_all_relp.bin has {len(P):,} ruptures, scalars_all.npz {len(R):,}')
    th = sorted(thresholds)
    keep = [P >= t for t in th]
    cmap = plt.get_cmap('viridis')                               # (2026-12-17: 'Blues' gave too little contrast)
    col = [cmap(x) for x in np.linspace(0.85, 0.0, len(th))]     # light yellow-green (lowest cutoff) to dark purple (highest)
    smp = sorted(((int(z['runs']), z['kept'].astype(np.int64)) for z in map(np.load, samples)), key=lambda x: x[0])
    jac = np.load(os.path.join(run_dir, 'thinning.npz'))['kept'].astype(np.int64) if smp else None
    if smp and max(int(q[-1]) for _, q in smp if len(q)) >= len(P):
        raise SystemExit(f'a sampling.npz keeps a row beyond ruptures_all_relp.bin\'s {len(P):,}: not this run\'s')
    scol = [plt.get_cmap('Oranges')(x) for x in np.linspace(1.0, 0.4, len(smp))]   # dark (smallest K) to light (largest)
    lab = lambda t: f'1e{int(round(np.log10(t)))}' if abs(np.log10(t) - round(np.log10(t))) < 1e-9 else f'{t:.3g}'
    name = os.path.basename(os.path.normpath(run_dir))
    suf = f' ({tag})' if tag else ''
    outs = []

    def frame(ax, fig, xlabel, suptitle, note, hs=()):
        ax.set_yscale('log')
        ax.set_xlabel(xlabel, fontsize=12)
        ax.set_ylabel('Ruptures per bin', fontsize=12)
        ax.grid(color='0.9', linewidth=0.8)
        ax.set_axisbelow(True)
        h, l = ax.get_legend_handles_labels()
        cut = [(a, b) for a, b in zip(h, l) if all(a is not x for x in hs)]
        leg = ax.legend(*zip(*cut), loc='upper left', bbox_to_anchor=(1.01, 1.0), fontsize=9.5, frameon=False,
                        title='Cut at P ≥', title_fontsize=10, alignment='left')
        if hs:
            ax.add_artist(leg)
            ax.legend(hs, [x.get_label() for x in hs], loc='lower left', bbox_to_anchor=(1.01, 0.0), fontsize=9.5, frameon=False,
                      title='Sampled, K runs\n(after the filter and the Jaccard thinning)', title_fontsize=10, alignment='left')
        fig.suptitle(suptitle, fontsize=13, fontweight='bold')
        fig.text(0.985, 0.012, note, ha='right', fontsize=8.5, color='0.35')

    stair = lambda n: np.where(n > 0, n, np.nan)

    def sampled(ax, hist, edges):
        """The sampled sets, dashed, smallest K first, then the Jaccard set (dotted); their handles."""
        hs = [ax.stairs(stair(hist(q)), edges, lw=1.7, color=c, ls=(0, (4, 1.6)), zorder=4, label=f'K = {K:,}: {len(q):,}')
              for (K, q), c in zip(smp, scol)]
        if smp:
            hs.append(ax.stairs(stair(hist(jac)), edges, lw=1.7, color='0.2', ls=(0, (1, 1.4)), zorder=4,
                                label=f'K → ∞ (the Jaccard set): {len(jac):,}'))
        return hs
    suf2 = ', and sampled at each K' if smp else ''
    note2 = ('' if not smp else '\nSampled (dashed): the Jaccard set\'s families, each kept with chance 1 − (1 − P)^K; '
             'one draw per rupture for every K (seed 0), so each set holds the smaller K\'s.')
    bottom = 0.14 if smp else 0.12
    # ruptures per magnitude
    Mref = reference_magnitudes(ref_zip)
    MB = 0.1
    lo = np.floor(min(M.min(), Mref.min()) / MB + 1e-9) * MB
    xb = np.round(np.arange(lo, max(M.max(), Mref.max()) + MB + 1e-9, MB), 6)
    h = lambda m: np.histogram(m + 1e-9, bins=xb)[0]
    fig, ax = plt.subplots(figsize=(12.5, 6.4), dpi=110)
    fig.subplots_adjust(left=0.07, right=0.755, bottom=bottom, top=0.9)
    nr = h(Mref)
    ax.bar(xb[:-1][nr > 0] + MB / 2, nr[nr > 0], width=MB * 0.86, color='#e40f0f', alpha=0.3, linewidth=0, zorder=1,
           label=f'NZSHM22 387k set: {len(Mref):,}')
    ax.stairs(stair(h(M)), xb, color='0.55', lw=1.8, zorder=2, label=f'none (the build): {len(M):,}')
    for t, k, c in zip(th, keep, col):
        ax.stairs(stair(h(M[k])), xb, color=c, lw=1.6, zorder=3, label=f'{lab(t)}: {int(k.sum()):,}')
    hs = sampled(ax, lambda q: h(M[q]), xb)
    ax.set_xlim(xb[0], xb[-1])
    ax.set_ylim(0.7, h(M).max() * 2)
    frame(ax, fig, 'Magnitude (0.1 bins)', 'Ruptures per magnitude bin, the build\'s set cut at each P' + suf2 + suf,
          f'Cut (solid): every rupture of the build (ruptures_all.bin), before the jump-to-length filter. Run: {name}{note2}', hs)
    outs.append(os.path.join(run_dir, 'thresholds_mfd.png')); fig.savefig(outs[-1]); plt.close(fig)

    # ruptures per total jump distance
    bw = 1.0
    jb = np.arange(0, max(np.ceil(R.max() / bw), 1) * bw + bw / 2, bw)
    fig, ax = plt.subplots(figsize=(12.5, 6.4), dpi=110)
    fig.subplots_adjust(left=0.07, right=0.755, bottom=bottom, top=0.9)
    ax.stairs(stair(np.histogram(R, bins=jb)[0]), jb, color='0.55', lw=1.8, label=f'none (the build): {len(R):,}')
    for t, k, c in zip(th, keep, col):
        ax.stairs(stair(np.histogram(R[k], bins=jb)[0]), jb, color=c, lw=1.6, label=f'{lab(t)}: {int(k.sum()):,}')
    hs = sampled(ax, lambda q: np.histogram(R[q], bins=jb)[0], jb)
    ax.set_xlim(jb[0], jb[-1])
    ax.set_ylim(0.7, np.histogram(R, bins=jb)[0].max() * 2)
    frame(ax, fig, f'Total jump distance R (km, {bw:g} km bins; the first holds R = 0)',
          'Ruptures per total jump distance, the build\'s set cut at each P' + suf2 + suf,
          f'R = 0 (no jumps): {(R == 0).sum():,} in the build. Cut (solid): every rupture, before the jump-to-length filter. '
          f'Run: {name}{note2}', hs)
    outs.append(os.path.join(run_dir, 'thresholds_jump.png')); fig.savefig(outs[-1]); plt.close(fig)

    # one row per threshold
    Ps = float(P.sum())
    rows = ['set,threshold,K,ruptures,P_share,no_jump,median_jump_km,max_jump_km,M_min,M_max,M8_plus']
    sets = ([('build', '0', '', np.flatnonzero(P >= 0))] + [('cut', f'{t:g}', '', np.flatnonzero(k)) for t, k in zip(th, keep)]
            + [('sampled', '', str(K), q) for K, q in smp] + ([('jaccard', '', '', jac)] if smp else []))
    for kind, t, K, k in sets:
        n = len(k)
        rows.append(f'{kind},{t},{K},{n},{float(P[k].sum()) / Ps if Ps else 0:.6f},{int((R[k] == 0).sum())},'
                    + (f'{np.median(R[k]):.2f},{R[k].max():.2f},{M[k].min():.2f},{M[k].max():.2f},{int((M[k] >= 8).sum())}'
                       if n else ',,,,0'))
    outs.append(os.path.join(run_dir, 'thresholds.csv'))
    open(outs[-1], 'w').write('\n'.join(rows) + '\n')
    return outs


if __name__ == '__main__':
    a = sys.argv[1:]
    s = a.index('--samples') if '--samples' in a else len(a)
    print(plot_thresholds(a[0], a[1], a[2], a[3], float(a[4]), *(a[5:min(s, 6)]), samples=a[s + 1:]))
