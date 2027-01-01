"""Maps of the final set's extreme ruptures (2026-12-21; a standard output from the dev maps of the j100 benchmark,
2026-12-19/20). Three figures, each of ruptures picked in order and sharing no fault (section) with an earlier pick:
    lowest_p.png             the six lowest P (P h with the jump-to-length penalty); with the empirical P, its factors
                             f_SS f_DS f_BEND f_GAP (the posterior means of exp(-X / lambda), prob_posterior.csv) and
                             exposures X (ruptures_all_pexp.bin), and under the dip-slip cap's first rule (DS_MAX_3D_KM,
                             2026-12-22 morning only) its factor exp(-X_CAP), the product of w over the jumps beyond it
    largest_jumps.png        the three largest gaps (gap share g >= 0.5) and the three largest steps, from the largest
                             jump of each pair of faults
    largest_total_jumps.png  the three largest total jumps R, then the six largest whose largest jump is at most half R
Each map: the rupture's faults numbered and coloured in the order of its path, its largest jump dashed and its other
jumps dotted, the faults around, and the coastline. A jump is drawn trace point to trace point (2026-12-21; before,
between the closest points of the two traces): from the departing subsection's leading trace end to the landing
subsection's trailing one, the ends of Build's jump tests. Its label is the jump as the build counted it, the closest
approach of the two traces (trace_dist.csv, 0 within MAPPING_TOL_KM), which a side-by-side step's line can exceed.
The path is the direction whose gap exposure Build stored (ruptures_all_pexp.bin), else as stored. (2027-01-01) A
fault section visited for one subsection takes the direction of travel that passes Build's jump tests (before, its
trace's order, which could draw a landing Build refuses, doubling back).

    python plot_rupture_maps.py RUN GEOMETRY_CACHE FAULT_SECTIONS COASTLINE [--tol 0.15] [--label TEXT]"""
import os, sys, math, json, csv, time, argparse
from collections import defaultdict
import numpy as np
import numba as nb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, 'checks'), os.path.join(HERE, 'calibration')]
from thinning import read_bin, parse, offsets, jumps_on_traces, ss_share, ss_share_form

FCOL = ['#0072B2', '#E69F00', '#009E73', '#CC79A7', '#56B4E9', '#D55E00']   # Okabe-Ito, a fixed order: the path's faults
INK, MUTED, FAINT = '#1f2328', '#59636e', '#c9ced6'


@nb.njit(cache=True)
def _switches(buf, so, rows, par):
    """Each switch (consecutive subsections on different faults, in the stored order) of ruptures rows: (row, s, j)."""
    cnt = 0
    for r in rows:
        k0 = so[r] + r; m = buf[k0]
        for q in range(m - 1):
            if par[buf[k0 + 1 + q]] != par[buf[k0 + 2 + q]]: cnt += 1
    out = np.empty((cnt, 3), np.int64); c = 0
    for r in rows:
        k0 = so[r] + r; m = buf[k0]
        for q in range(m - 1):
            s = buf[k0 + 1 + q]; j = buf[k0 + 2 + q]
            if par[s] != par[j]:
                out[c, 0] = r; out[c, 1] = s; out[c, 2] = j; c += 1
    return out


def read_coast(path):
    coast, seg = [], []
    if not path or not os.path.exists(path):
        return coast
    for line in open(path):
        if line.startswith('#'):
            continue
        if line.startswith('segment'):
            if seg: coast.append(np.array(seg))
            seg = []
        else:
            la, lo = map(float, line.split()); seg.append((lo, la))
    if seg: coast.append(np.array(seg))
    return coast


class Run:
    def __init__(self, run, geom, fault_sections, tol, thinning=None):
        from common import Work
        self.run = run
        W = Work(geom); self.W = W; self.par = W.parent; self.tfirst, self.tlast = W.traces()
        self.td = W.trace_dists(tol)
        st = json.load(open(os.path.join(run, 'settings.json'))) if os.path.exists(os.path.join(run, 'settings.json')) else {}
        self.tol = tol; self.max_turn = float(st.get('knobs', {}).get('MAX_TURN_DEG', 135.0))   # for the jump tests (dirs)
        self.max_path = float(st.get('fixed_rules', {}).get('MAX_JUMP_PATH_DEG') or self.max_turn)
        self.buf = read_bin(os.path.join(run, 'ruptures_all.bin')); self.so = offsets(self.buf); n = len(self.so) - 1
        self.P = np.fromfile(os.path.join(run, 'ruptures_all_relp.bin'), dtype='>f8').astype(float)
        fe = os.path.join(run, 'ruptures_all_pexp.bin')
        self.E = np.fromfile(fe, dtype='>f8').reshape(n, -1) if os.path.exists(fe) else None
        z = np.load(os.path.join(run, 'scalars_all.npz'))
        self.R, self.L, self.M, self.nf = z['R_m'] / 1000., z['length_km'], z['M'], z['n_faults']
        self.T = np.load(thinning or os.path.join(run, 'thinning.npz')); self.kept = self.T['kept'].astype(np.int64)
        fs = json.load(open(fault_sections))['features']
        self.pname = [f['properties']['ParentName'] for f in fs]
        self.rake = np.array([f['properties']['Rake'] for f in fs], float)
        self.trace = [np.array(f['geometry']['coordinates'], float)[:, :2] for f in fs]       # lon, lat
        jl = str(self.T['jl_fit']) if 'jl_fit' in self.T.files else ''
        self.H = np.ones(n)
        if jl:            # h(x) as the thinning applied it: x = R / L, blended in logs by the mean strike-slip share (the run's)
            from jump_to_length import log_h
            so2, S = parse(self.buf)
            ss = np.add.reduceat(ss_share(self.rake, ss_share_form(run))[S], so2[:-1]) / np.diff(so2); del S
            k = self.kept
            self.H[k] = np.exp(log_h(z['R_m'][k].astype(np.int32) / 1000.0 / self.L[k], ss[k], json.loads(jl)))
        self.has_h = bool(jl)
        self.Ph = self.P * self.H
        post = defaultdict(list); fp = os.path.join(run, 'prob_posterior.csv')
        if os.path.exists(fp):
            for r in csv.DictReader(open(fp)):
                post[r['param']].append((float(r['lambda']), float(r['weight'])))
        self.post = post

    def path(self, i):
        a = self.so[i] + i
        return [int(x) for x in self.buf[a + 1:a + 1 + self.buf[a]]]

    def faults(self, i):
        return list(dict.fromkeys(self.par[s] for s in self.path(i)))

    def gshare(self, s, d, j, e):
        ends = (self.tfirst, self.tlast)
        lead, back, land = ends[1 - d][s], ends[d][s], ends[e][j]
        v = lead - back; p = land - lead
        nv, np_ = math.hypot(*v), math.hypot(*p)
        if not (nv > 0 and np_ > 0):
            return 0.0
        c = float(v @ p) / (nv * np_)
        return c * c if c > 0 else 0.0

    def passes(self, s, d, j, e):
        """Build's jump tests on the traces (JUMP_POINTS 'upper_edge_ends'): from s's leading end (travel d) to j's trailing
        end (travel e), the jump vector within MAX_JUMP_PATH_DEG of the pre-jump direction and 90 deg of the post-jump
        one (both skipped within the mapping tolerance), and the post-jump direction within MAX_TURN_DEG of the pre-jump."""
        ends = (self.tfirst, self.tlast)
        pre = ends[1 - d][s] - ends[d][s]; post = ends[1 - e][j] - ends[e][j]; jv = ends[e][j] - ends[1 - d][s]
        ang = lambda a, b: math.degrees(math.acos(max(-1.0, min(1.0, float(a @ b) / (math.hypot(*a) * math.hypot(*b)))))) \
            if math.hypot(*a) > 0 and math.hypot(*b) > 0 else 0.0
        if ang(post, pre) > self.max_turn:
            return False
        return math.hypot(*jv) <= self.tol or (ang(jv, pre) <= self.max_path and ang(jv, post) <= 90)

    def dirs(self, path):
        """Each subsection's direction of travel along the path: 0 in its trace's order, 1 against. A run of two or more
        subsections on a fault section gives it; (2027-01-01) a run of one does not, and takes the direction that passes
        Build's jump tests from the subsection before and to the one after (where both or neither do, the one whose
        trailing end is nearer the previous subsection's leading end). Before, a run of one took the trace's order."""
        par, W, n = self.par, self.W, len(path)
        out = [None] * n
        for k, s in enumerate(path):
            if k + 1 < n and par[path[k + 1]] == par[s]:
                out[k] = 0 if path[k + 1] == W.next[s] else 1
            elif k > 0 and par[path[k - 1]] == par[s]:
                out[k] = 0 if path[k - 1] == W.prev[s] else 1
        ends = (self.tfirst, self.tlast)
        for k, s in enumerate(path):
            if out[k] is not None:
                continue
            ok = [e for e in (0, 1)
                  if (k == 0 or self.passes(path[k - 1], out[k - 1], s, e))
                  and (k == n - 1 or any(self.passes(s, e, path[k + 1], f) for f in ((0, 1) if out[k + 1] is None else (out[k + 1],))))]
            if len(ok) == 1 or k == 0:
                out[k] = ok[0] if ok else 0
            else:
                lead = ends[1 - out[k - 1]][path[k - 1]]
                out[k] = min(ok or (0, 1), key=lambda e: math.hypot(*(ends[e][s] - lead)))
        return out

    def jump_ends(self, path):
        """{(s, j): the jump's two trace points (lon, lat)} (2026-12-21): the departing subsection's leading trace end and
        the landing subsection's trailing one, as gshare takes them (the ends of Build's jump tests, on the traces)."""
        out, D = {}, self.dirs(path)
        for k in range(len(path) - 1):
            s, j = path[k], path[k + 1]
            if self.par[s] != self.par[j]:
                d, e = D[k], D[k + 1]
                out[(s, j)] = ((self.trace[s][-1], self.trace[s][0])[d], (self.trace[j][0], self.trace[j][-1])[e])
        return out

    def best_path(self, i):
        """The stored path, or reversed if that is the one whose gap exposure Build stored; its switches (d km, g, s, j)."""
        path = self.path(i); first = None
        for cand in (path, path[::-1]):
            sw, D = [], self.dirs(cand)
            for k in range(len(cand) - 1):
                s, j = cand[k], cand[k + 1]
                if self.par[s] != self.par[j]:
                    sw.append((self.td[(s, j)] / 1000., self.gshare(s, D[k], j, D[k + 1]), s, j))
            first = first or (cand, sw)
            if self.E is None or abs(sum(d * g for d, g, _, _ in sw) - self.E[i, 3]) <= 0.01:
                return cand, sw
        return first


def _pick(order, faults, k):
    out, used = [], set()
    for i in order:
        f = set(faults(i))
        if f & used:
            continue
        out.append(int(i)); used |= f
        if len(out) == k:
            break
    return out


def picks(r):
    """The three sets of picks: lowest P (P h), largest jumps (3 gaps, 3 steps), largest total jumps (3, then 6 with no
    jump over half the total)."""
    k = r.kept
    low = _pick(k[np.argsort(r.Ph[k], kind='stable')].tolist(), r.faults, 6)
    sw = _switches(r.buf, r.so, k, r.par.astype(np.int64))
    n = len(r.par)
    tdk = {a * n + b: v for (a, b), v in r.td.items()}
    d = np.array([tdk[s * n + j] for s, j in zip(sw[:, 1].tolist(), sw[:, 2].tolist())], float) / 1000.
    rows = sw[:, 0]
    # per rupture: its largest jump; per pair of faults: the switch with the largest jump (then the larger P)
    big = defaultdict(float)
    for i, x in zip(rows.tolist(), d.tolist()):
        if x > big[i]: big[i] = x
    pa, pb = r.par[sw[:, 1]], r.par[sw[:, 2]]
    lo, hi = np.minimum(pa, pb), np.maximum(pa, pb)
    o = np.lexsort((-r.P[rows], -d))            # the largest d first, then the larger P (stable: the kept order)
    seen, pair_best = set(), []
    for t in o.tolist():
        key = (int(lo[t]), int(hi[t]))
        if key not in seen:
            seen.add(key); pair_best.append(t)
    jumps, used, ng, nst = [], set(), 0, 0
    for t in pair_best:
        i, s, j = (int(v) for v in sw[t])
        a, b = r.par[s], r.par[j]
        if a in used or b in used:
            continue
        cand, sws = r.best_path(i)
        g = next((gg for dd, gg, ss, jj in sws if {ss, jj} == {s, j}), 0.0)
        if (g >= 0.5 and ng == 3) or (g < 0.5 and nst == 3):
            continue
        jumps.append(i); used |= {a, b}; ng += g >= 0.5; nst += g < 0.5
        if len(jumps) == 6:
            break
    byR = k[np.argsort(-r.R[k], kind='stable')].tolist()
    top = _pick(byR, r.faults, 3)
    multi = _pick([i for i in byR if big[i] <= 0.5 * r.R[i] and r.R[i] > 0], r.faults, 6)
    return low, jumps, top + [None] * (3 - len(top)) + multi     # the largest on the top row


def mech(rk):
    rk = ((rk + 180) % 360) - 180
    w = math.cos(math.radians(rk)) ** 2
    if w >= 0.5:
        sense = 'dextral' if abs(rk) > 90 else 'sinistral'
        return sense + ('' if w > 0.97 else (' reverse' if rk > 0 else ' normal'))
    return ('reverse' if rk > 0 else 'normal') + ('' if w < 0.03 else (' dextral' if abs(rk) > 90 else ' sinistral'))


def draw(r, picks_, mode, title, out, coast, note=''):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.patheffects as pe
    halo = [pe.withStroke(linewidth=3, foreground='white')]
    ncol = 3; nrow = max(1, math.ceil(len(picks_) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(5.2 * ncol, 5.4 * nrow), dpi=110)
    axes = np.atleast_1d(axes).ravel()
    P, H, M, R, L, E = r.P, r.H, r.M, r.R, r.L, r.E
    trace, par, pname, rake = r.trace, r.par, r.pname, r.rake
    for ax, i in zip(axes, picks_):
        if i is None:
            ax.axis('off'); continue
        path, sw = r.best_path(i)
        faults = []
        for s in path:
            if not faults or faults[-1][0] != par[s]:
                faults.append([par[s], []])
            faults[-1][1].append(s)
        big = max(sw, key=lambda t: t[0]) if sw else None
        pts = np.vstack([trace[s] for s in path])
        lon0, lat0 = pts[:, 0].mean(), pts[:, 1].mean()
        kx, ky = 111.32 * math.cos(math.radians(lat0)), 110.57
        span = max(np.ptp(pts[:, 0]) * kx, np.ptp(pts[:, 1]) * ky) / 2 + 22      # km, half the window
        hx, hy = span / kx, span / ky
        ax.set_xlim(lon0 - hx, lon0 + hx); ax.set_ylim(lat0 - hy, lat0 + hy)
        ax.set_aspect(1 / math.cos(math.radians(lat0)))
        for c in coast:
            ax.plot(c[:, 0], c[:, 1], color='#9aa3ad', lw=0.7, zorder=1)
        for t in trace:
            if (abs(t[:, 0] - lon0) < 1.3 * hx).any() and (abs(t[:, 1] - lat0) < 1.3 * hy).any():
                ax.plot(t[:, 0], t[:, 1], color=FAINT, lw=0.8, zorder=2)
        for kk, (p, subs) in enumerate(faults):
            for s in subs:
                ax.plot(trace[s][:, 0], trace[s][:, 1], color=FCOL[kk % len(FCOL)], lw=2.6, solid_capstyle='round', zorder=4)
        je = r.jump_ends(path)
        for d, g, s, j in sw:          # every jump: trace point to trace point, the leading end to the landing's trailing one
            (x0, y0), (x1, y1) = je[(s, j)]
            if big is not None and (d, s, j) == (big[0], big[2], big[3]) and d > 0:
                ax.plot([x0, x1], [y0, y1], color=INK, lw=1.5, ls=(0, (5, 3)), zorder=5)
                ax.plot([x0, x1], [y0, y1], 'o', ms=4, color=INK, zorder=6)
                ax.text((x0 + x1) / 2, (y0 + y1) / 2, f'{d:.1f} km', color=INK, fontsize=9.5, fontweight='bold',
                        ha='center', va='center', path_effects=halo, zorder=7)
            elif d > 0:
                ax.plot([x0, x1], [y0, y1], color=MUTED, lw=1.0, ls=(0, (1, 2)), zorder=5)
                ax.text((x0 + x1) / 2, (y0 + y1) / 2, f'{d:.1f}', color=MUTED, fontsize=8, ha='center', va='center',
                        path_effects=halo, zorder=7)
        for kk, (p, subs) in enumerate(faults):       # a numbered tag on each fault, edged in its colour
            c = trace[subs[len(subs) // 2]].mean(0)
            ax.text(c[0], c[1], str(kk + 1), color=INK, fontsize=8, fontweight='bold', ha='center', va='center', zorder=8,
                    bbox=dict(boxstyle='circle,pad=0.2', fc='white', ec=FCOL[kk % len(FCOL)], lw=1.5))
        xy = ax.transAxes.inverted().transform(ax.transData.transform(pts))   # the key, in the upper corner farther away
        left = np.min(np.hypot(xy[:, 0] - 0.0, xy[:, 1] - 1.0)) > np.min(np.hypot(xy[:, 0] - 1.0, xy[:, 1] - 1.0))
        ax.text(0.02 if left else 0.98, 0.98, '\n'.join(f'{kk + 1}. {pname[subs[0]]}, {mech(rake[subs[0]])}'
                                                       for kk, (p, subs) in enumerate(faults)),
                transform=ax.transAxes, ha='left' if left else 'right', va='top', fontsize=8, color=INK, zorder=9,
                bbox=dict(boxstyle='round,pad=0.35', fc='white', ec=FAINT, alpha=0.92))
        ph = (f'P {P[i]:.1e} × h {H[i]:.2g} = {P[i] * H[i]:.1e}' if r.has_h else f'P {P[i]:.1e}')
        nj = sum(t[0] > 1 for t in sw); xr = R[i] / L[i]
        if mode == 'lowp':
            g = lambda v: f'{v:.2g}' if v >= 0.01 else f'{v:.1e}'
            lines = [(f'P h {P[i] * H[i]:.2e} = P {P[i]:.2e} × h {H[i]:.2g} (x = R/L {xr:.2f})' if r.has_h
                      else f'P {P[i]:.2e} (x = R/L {xr:.2f})')]
            names = ('lam_ss_km', 'lam_ds_km', 'lam_bend_deg', 'lam_gap_km')
            if E is not None and all(r.post.get(nm) for nm in names):
                X = E[i]
                fpost = lambda nm, v: sum(w * math.exp(-v / l) for l, w in r.post[nm]) / sum(w for _, w in r.post[nm])
                f = [fpost(nm, X[q]) for q, nm in enumerate(names)]
                fc = math.exp(-X[5]) if len(X) > 5 else 1.0   # the dip-slip cap's factor under its first rule (2026-12-22 morning; X_CAP the sixth)
                if abs(math.prod(f) * fc / P[i] - 1) < 1e-3:
                    lines += [f'f_SS {g(f[0])} ({X[0]:.1f} km) · f_DS {g(f[1])} ({X[1]:.1f} km)',
                              f'f_BEND {g(f[2])} ({X[2]:.0f}°) · f_GAP {g(f[3])} ({X[3]:.1f} km)']
                    if fc < 1:
                        lines.append(f'dip-slip cap: × {g(fc)} (jumps beyond it passing as strike-slip)')
            lines.append(f'M {M[i]:.2f}, {L[i]:.0f} km long, {len(faults)} faults; '
                         + (f'jump {big[0]:.1f} km, g {big[1]:.2f}' if len(sw) == 1 else f'total jump {R[i]:.1f} km'))
            ttl = '\n'.join(lines)
        elif mode == 'total':
            ttl = (f'total jump {R[i]:.1f} km: {nj} jump{"s" if nj != 1 else ""} over 1 km, the largest {big[0]:.1f}\n'
                   f'length {L[i]:.0f} km, x = R/L {xr:.2f}\n{ph}\nM {M[i]:.2f}, {len(faults)} faults')
        else:
            kind = 'gap (end to end)' if big[1] >= 0.5 else 'step (side by side)'
            ttl = (f'{pname[big[2]]} → {pname[big[3]]}\njump {big[0]:.1f} km, gap share {big[1]:.2f}: a {kind}\n{ph}'
                   f'\nM {M[i]:.2f}, {len(faults)} faults, total jump {R[i]:.1f} km')
        ax.set_title(ttl, fontsize=9.5, color=INK, loc='left')
        ax.tick_params(labelsize=7, colors=MUTED)
        for sp in ax.spines.values():
            sp.set_color(FAINT)
        lowl = np.min(np.hypot(xy[:, 0] - 0.0, xy[:, 1])) >= np.min(np.hypot(xy[:, 0] - 1.0, xy[:, 1]))   # a 20 km bar
        sx = lon0 - hx + 0.08 * 2 * hx if lowl else lon0 + hx - 0.08 * 2 * hx - 20 / kx
        sy = lat0 - hy + 0.06 * 2 * hy
        ax.plot([sx, sx + 20 / kx], [sy, sy], color=INK, lw=2, zorder=8)
        ax.text(sx + 10 / kx, sy + 0.02 * 2 * hy, '20 km', ha='center', fontsize=8, color=INK, path_effects=halo, zorder=8)
    for ax in axes[len(picks_):]:
        ax.axis('off')
    fig.suptitle(title, fontsize=12, color=INK, x=0.01, ha='left')
    fig.text(0.01, 0.005, 'Jump: drawn from the departing subsection\'s leading trace end to the landing subsection\'s '
             'trailing one; labelled with the closest approach of the two traces, as Build measures it. Faults '
             'numbered and coloured in the order of the path. Dashed: the largest jump; dotted: the rupture\'s other '
             'jumps (km). Mechanism from the fault model\'s rake. Gap share g = cos² of the angle between the direction of '
             'travel and the jump: 1 end to end, 0 side by side.' + (' ' + note if note else '')
             + ' Drawn by scripts/plot_rupture_maps.py.', fontsize=8, color=MUTED, wrap=True)
    fig.tight_layout(rect=(0, 0.05 if note else 0.03, 1, 0.96), h_pad=3.0)
    fig.savefig(out); plt.close(fig)
    return out


def plot_rupture_maps(run_dir, geom_dir, fault_sections, coast, tol=0.15, label='', out_dir=None):
    """The three maps of the run's final set (thinning.npz), in out_dir (default the run's folder). Returns their paths;
    none for a run whose jumps were not measured on the traces."""
    t0 = time.time()
    if not jumps_on_traces(run_dir):
        print(f'{run_dir}: jumps not measured on the traces; no rupture maps'); return []
    out_dir = out_dir or run_dir
    r = Run(run_dir, geom_dir, fault_sections, tol)
    low, jumps, total = picks(r)
    cs = read_coast(coast); lab = f' ({label})' if label else ''
    pk = 'P h' if r.has_h else 'P'
    k = r.kept; cut = float(r.T['cut']) if 'cut' in r.T.files else None
    outs = [
        draw(r, low, 'lowp', f'The lowest-probability kept ruptures: the six lowest {pk}, no fault shared{lab}; '
             f'the cut keeps {pk} from {r.Ph[k].min():.3g}', os.path.join(out_dir, 'lowest_p.png'), cs,
             'P = f_SS f_DS f_BEND f_GAP, each the posterior mean of exp(−X/λ) for the rupture\'s exposure X (km of '
             'strike-slip and dip-slip steps, degrees of bends, km of gaps)' + ('; h = min(1, 2S(x)), x = R/L.' if r.has_h else '.')),
        draw(r, jumps, 'jump', f'The largest single jumps kept: the three largest gaps and steps, no fault shared{lab}',
             os.path.join(out_dir, 'largest_jumps.png'), cs),
        draw(r, total, 'total', f'The largest total jumps kept{lab}. Top row: the three largest, no fault shared.\n'
             'Below: the largest where no single jump is over half the total, no fault shared',
             os.path.join(out_dir, 'largest_total_jumps.png'), cs)]
    print(f'rupture maps: lowest P {low}; largest jumps {jumps}; largest total jumps {[i for i in total if i is not None]} '
          f'({time.time() - t0:.0f} s)')
    return outs


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('run'); ap.add_argument('geom'); ap.add_argument('fault_sections'); ap.add_argument('coast')
    ap.add_argument('--tol', type=float, default=0.15, help='MAPPING_TOL_KM')
    ap.add_argument('--label', default='', help='added to the titles, as "100 km budget, x = 1e-6"')
    ap.add_argument('--out-dir', default=None)
    a = ap.parse_args()
    for p in plot_rupture_maps(a.run, a.geom, a.fault_sections, a.coast, a.tol, a.label, a.out_dir):
        print(p)
