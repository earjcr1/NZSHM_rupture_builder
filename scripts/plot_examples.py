"""Example ruptures of a built rupture set on the fault map (rupture builder, 2026-12-07).

plot_examples(fault_sections, ruptures, out_png, title='', seed=0): ruptures is a list of subsection sequences in order of
travel. Eight panels: the rupture with the most faults, the one with the most subsections, ruptures at the 99th, 90th,
75th and 50th percentiles of faults per rupture, and a random three-fault and two-fault rupture (each pick random among
equals, by seed). Each panel draws the rupture's subsections coloured along the rupture, numbers its faults in order of
travel, marks each fault switch with an arrow between subsection centres, lists the faults (subsections on each), and
draws the other faults nearby in grey.
"""
import json
import textwrap

import numpy as np


def load_traces(fault_sections):
    """Each subsection's trace (lon, lat; longitudes east of 180 kept positive), its fault section and the section's name."""
    F = json.load(open(fault_sections))['features']
    tr, par, pname = {}, {}, {}
    for f in F:
        p = f['properties']
        g = f['geometry']
        c = np.array(g['coordinates'] if g['type'] == 'LineString' else sum(g['coordinates'], []))[:, :2]
        c[:, 0] = np.where(c[:, 0] < 0, c[:, 0] + 360, c[:, 0])
        tr[p['FaultID']] = c
        par[p['FaultID']] = p['ParentID']
        pname[p['ParentID']] = p['ParentName']
    return tr, par, pname


def clusters(r, par):
    """The rupture's runs of subsections on one fault section, in order of travel: [[section, [subsections]], ...]."""
    out = []
    for x in r:
        if out and par[x] == out[-1][0]:
            out[-1][1].append(x)
        else:
            out.append([par[x], [x]])
    return out


def pick(ruptures, par, seed=0):
    """(label, rupture) for the eight panels."""
    rng = np.random.default_rng(seed)
    nf = np.array([len(clusters(r, par)) for r in ruptures])
    ns = np.array([len(r) for r in ruptures])
    out = [(f'most faults ({nf.max()})', ruptures[int(np.argmax(nf))]),
           (f'most subsections ({ns.max()})', ruptures[int(np.argmax(ns))])]
    for q in (99, 90, 75, 50):
        k = int(np.percentile(nf, q, method='nearest'))
        idx = np.flatnonzero(nf == k)
        out.append((f'{q}th percentile of faults ({k})', ruptures[int(rng.choice(idx))]))
    for k in (3, 2):
        idx = np.flatnonzero(nf == k)
        if idx.size:
            out.append((f'a {k}-fault rupture', ruptures[int(rng.choice(idx))]))
    return out


def plot_examples(fault_sections, ruptures, out_png, title='', seed=0):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib import cm
    tr, par, pname = load_traces(fault_sections)
    picks = pick(ruptures, par, seed)
    fig, axs = plt.subplots(2, 4, figsize=(22, 14))
    axs = axs.ravel()
    for ax, (label, r) in zip(axs, picks):
        cl = clusters(r, par)
        allc = np.vstack([tr[x] for x in r])
        lo, hi = allc.min(0), allc.max(0)
        pad = max(0.15, 0.15 * (hi - lo).max())
        for s, c in tr.items():                           # the faults nearby, in grey
            if (c[:, 0].max() > lo[0] - 2 * pad and c[:, 0].min() < hi[0] + 2 * pad and
                    c[:, 1].max() > lo[1] - 2 * pad and c[:, 1].min() < hi[1] + 2 * pad):
                ax.plot(c[:, 0], c[:, 1], color='#c8c8c8', lw=0.8, zorder=1)
        cols = cm.viridis(np.linspace(0, 0.95, len(cl)))
        for k, (p, xs) in enumerate(cl):
            for x in xs:
                ax.plot(tr[x][:, 0], tr[x][:, 1], color=cols[k], lw=3, zorder=3)
            m = tr[xs[len(xs) // 2]]
            mid = m[len(m) // 2]
            ax.text(mid[0], mid[1], str(k + 1), fontsize=9, fontweight='bold', color='k', zorder=5,
                    bbox=dict(boxstyle='round,pad=0.15', fc='white', ec=cols[k], lw=1.2))
        for k in range(len(cl) - 1):                      # fault switches, between subsection centres
            pa, pb = tr[cl[k][1][-1]].mean(0), tr[cl[k + 1][1][0]].mean(0)
            ax.annotate('', xy=pb, xytext=pa, arrowprops=dict(arrowstyle='->', color='#b2182b', lw=1.2), zorder=4)
        ax.set_xlim(lo[0] - pad, hi[0] + pad)
        ax.set_ylim(lo[1] - pad, hi[1] + pad)
        ax.set_aspect(1 / np.cos(np.radians(allc[:, 1].mean())))
        ax.set_title(f'{label}: {len(cl)} faults, {len(r)} subsections', fontsize=11, loc='left')
        names = '; '.join(f'{k + 1} {pname[p]} ({len(xs)})' for k, (p, xs) in enumerate(cl))
        ax.text(0.0, -0.09, textwrap.fill(names, 62), transform=ax.transAxes, va='top', fontsize=7.5)
        ax.tick_params(labelsize=8)
    for ax in axs[len(picks):]:
        ax.axis('off')
    # (2026-12-28, the user's request) the key on a second line: on one line with the title it ran off the figure
    fig.suptitle(title + '\nRuptures in order of travel (numbers; red arrows: fault switches, between subsection centres; '
                 'brackets: subsections on each fault)', fontsize=12, x=0.01, ha='left')
    fig.tight_layout(rect=(0, 0.02, 1, 0.945))
    fig.subplots_adjust(hspace=0.75)
    fig.savefig(out_png, dpi=110)
    plt.close(fig)
    return out_png
