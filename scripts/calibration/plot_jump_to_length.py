"""The README's figure of the jump-to-length penalty h(x) (2026-12-19): h for strike-slip and dip-slip ruptures against
Biasi & Wesnousky's (2016) ruptures with a jump (jump_to_length.py, bw2016_events.csv), with the retired ratio cap.

    python plot_jump_to_length.py OUT_DIR       writes OUT_DIR/jump_to_length_h.png"""
import math, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from jump_to_length import events, fit, log_h1

INK, MUTED, FAINT, GRID = '#1f2328', '#59636e', '#c9ced6', '#eceef1'
COL = {'SS': '#257de0', 'DS': '#f47230'}
NAME = {'SS': 'strike-slip', 'DS': 'dip-slip (normal and reverse)'}


def main(out_dir):
    f = fit(); ev = events()
    halo = [pe.withStroke(linewidth=3, foreground='white')]
    fig = plt.figure(figsize=(12.5, 6.4), dpi=130)
    ax = fig.add_axes([0.07, 0.17, 0.60, 0.72])
    xs = np.logspace(np.log10(0.004), np.log10(12), 600)
    ax.axvspan(1, 12, color='#f3f4f6', zorder=0, lw=0)
    ax.axvline(1, color=MUTED, lw=1.2, ls=(0, (5, 3)), zorder=1)
    ax.text(1.12, 1.45, 'shaded: beyond the retired\nratio cap, which left out\nevery rupture with R > L', fontsize=8.5,
            color=MUTED, va='top', ha='left', zorder=6)
    for c, mk in (('SS', 'o'), ('DS', '^')):
        ax.plot(xs, np.exp(log_h1(xs, f[c])), color=COL[c], lw=2.2, zorder=3,
                label=f'h, {NAME[c]} (lognormal fit, n = {f[c]["n"]})')
        x = np.sort([e['x'] for e in ev if e['cls'] == c and e['x'] > 0]); n = len(x)
        S = (n - np.arange(n) - 0.5) / n                 # plotting position, exceedance
        ax.plot(x, np.minimum(1, 2 * S), mk, ms=7.5, mfc=COL[c], mec='white', mew=1.2, zorder=4,
                label=f'B&W ruptures, {NAME[c]}:\n  min(1, 2 × observed share with this ratio or more)')
        med = math.exp(f[c]['mu'])
        ax.plot([med], [1], 'o', ms=5, color=COL[c], zorder=5)
        ax.annotate(f'{"strike-slip" if c == "SS" else "dip-slip"} median\nratio {med:.2f}', (med, 1), xytext=(0, 14),
                    textcoords='offset points', ha='center', fontsize=8, color=INK)
        v1 = math.exp(float(log_h1(np.array([1.0]), f[c])[0]))
        ax.plot([1], [v1], 'o', ms=5, color=INK, zorder=6)
        ax.annotate(f'× {v1:.3f} at R = L', (1, v1), xytext=(8, 4) if c == 'DS' else (-8, -3), textcoords='offset points',
                    ha='left' if c == 'DS' else 'right', va='bottom' if c == 'DS' else 'top', fontsize=8.5, color=INK,
                    path_effects=halo, zorder=7)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(0.004, 12); ax.set_ylim(1e-4, 2.2)
    ax.set_xlabel('x = total jump / on-fault length (R / L)', fontsize=10, color=INK)
    ax.set_ylabel('h(x), the factor on P', fontsize=10, color=INK)
    ax.grid(True, which='major', color=GRID, lw=0.8); ax.set_axisbelow(True)
    for sp in ax.spines.values():
        sp.set_color(FAINT)
    ax.tick_params(colors=MUTED, labelsize=8.5)
    ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize=8, frameon=False, labelcolor=INK, borderaxespad=0)
    ax.set_title('The jump-to-length penalty h(x), fitted to Biasi & Wesnousky\'s (2016) ruptures with a jump',
                 fontsize=11.5, color=INK, loc='left', pad=10)
    fig.text(0.07, 0.015, 'h = min(1, 2 S(x)), S the predictive chance of a ratio x or more (lognormal in x, Student t '
             'with n − 1 degrees of freedom): no penalty below the median ratio.\nA rupture\'s h blends the two in logs by '
             'its mean cos²(rake). x for B&W: the gaps and steps crossed over the rupture length less its gaps; for the '
             'model:\nthe total jump on the traces over the summed subsection lengths. Drawn by '
             'scripts/calibration/plot_jump_to_length.py.', fontsize=7.8, color=MUTED)
    out = os.path.join(out_dir, 'jump_to_length_h.png')
    fig.savefig(out)
    print('written', out)


if __name__ == '__main__':
    main(sys.argv[1])
