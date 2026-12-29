"""Geometry tests (2026-12-07): the exact contact geometry (exact_geometry.py) and the caches built from OpenSHA.

1. Primitives against brute force: segment-segment, point-triangle and triangle-triangle distances on random cases
   (touching, crossing and separate), each against dense sampling (never longer than sampled; never shorter by more
   than the sampling's resolution).
2. OpenSHA's edges against the exact surfaces: geom2.csv's mid-depth edge midpoints (from OpenSHA's 1 km grid) against
   the exact surfaces' edges, every subsection.
3. OpenSHA's distances against the exact ones: OpenSHA's grid distance (exact3_all.csv's grid_km; near.csv's before
   2026-12-29) never shorter than contacts.csv's exact one, and by how much it is longer. And (2026-12-29, near.csv by
   exact 3D distance) near.csv's distance equal to exact3_all.csv's exact_km, the same pairs, within 2 m of contacts.csv's
   (two exact calculations), and Geom's reach (cache.json's opensha_km) at least exact_all3.reach_needed: every pair within
   the cache's NEAR_KM by exact distance is in near.csv.
4. Geom.java's pre-filter (pairs whose centroids are more than DMAX + 55 km apart are never measured): safe if no two
   subsections' surfaces reach more than 55 km from their centroids in total.
5. Kagan angles: kagan.csv against an independent calculation (moment tensors' eigenvectors), every pair.
6. The traces (2026-12-18, the empirical probability's jumps on the fault traces): traces.csv's ends against the
   geojson's first and last trace points (in geom2.csv's frame, every subsection), and their direction against
   geom2.csv's edge-to-edge one; trace_dist.csv against an independent calculation (chords on the sphere in 3D, not
   exact_geometry.py's plane), every pair within 15 km and 20,000 more; and never shorter than contacts.csv's exact 3D
   distance (the surfaces hold the traces).

    python test_geometry.py FAULT_SECTIONS WORK_DIR
Prints one verdict per test; exit status 1 if any fails.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import exact_geometry as X                                    # noqa: E402
from common import Work, kagan_from_tensors, read_csv_rows    # noqa: E402


def brute_seg(p1, q1, p2, q2, n=400):
    s = np.linspace(0, 1, n)[:, None]
    A, B = p1 + s * (q1 - p1), p2 + s * (q2 - p2)
    return np.sqrt(((A[:, None, :] - B[None, :, :]) ** 2).sum(-1)).min()


def tri_points(a, b, c, n=60):
    u, v = np.meshgrid(np.linspace(0, 1, n), np.linspace(0, 1, n))
    m = (u + v) <= 1
    u, v = u[m], v[m]
    return a + u[:, None] * (b - a) + v[:, None] * (c - a)


def brute_tri(T1, T2, n=60):
    P, Q = tri_points(*T1, n=n), tri_points(*T2, n=n)
    d = np.inf
    for k in range(0, len(P), 400):
        d = min(d, np.sqrt(((P[k:k + 400, None, :] - Q[None, :, :]) ** 2).sum(-1)).min())
    return d


def test_primitives(rng, log):
    worst = dict(seg=0.0, tri=0.0)
    bad = []
    for k in range(300):
        p1, q1, p2, q2 = rng.normal(size=(4, 3)) * rng.choice([0.1, 1, 10])
        if k % 3 == 0:                      # touching: one end on the other segment
            p2 = p1 + rng.random() * (q1 - p1)
        ex, br = X.segseg(p1, q1, p2, q2), brute_seg(p1, q1, p2, q2)
        res = np.linalg.norm(q1 - p1) / 399 + np.linalg.norm(q2 - p2) / 399
        if ex > br + 1e-9 or br - ex > res:
            bad.append(('segseg', k, ex, br))
        worst['seg'] = max(worst['seg'], br - ex)
    for k in range(120):
        T1 = rng.normal(size=(3, 3)) * 5
        T2 = rng.normal(size=(3, 3)) * 5 + (rng.normal(size=3) * (0 if k % 4 == 0 else rng.choice([1, 5, 20])))
        ex, br = X.tritri(T1, T2), brute_tri(T1, T2)
        res = 2 * max(np.ptp(T1, 0).max(), np.ptp(T2, 0).max()) / 59
        if ex > br + 1e-9 or br - ex > res:
            bad.append(('tritri', k, ex, br))
        worst['tri'] = max(worst['tri'], br - ex)
    ok = not bad
    log(f'  {"PASS" if ok else "FAIL"}  primitives: 300 segment pairs, 120 triangle pairs against brute force'
        f' (largest sampled excess {worst["seg"]:.2e}, {worst["tri"]:.2e} km)' + ('' if ok else f'; {len(bad)} wrong, e.g. {bad[0]}'))
    return ok


def test_edges(fs, W, log):
    F = json.load(open(fs))['features']
    SUB = X.surfaces(F)
    xyz = X.frame(173.0, -41.5)
    worst, who = 0.0, None
    for i, S in enumerate(SUB):
        T = xyz(S['tlon'], S['tlat'], S['up'])
        B = xyz(S['blon'], S['blat'], S['lo'])
        for k, ref in ((0, W.S[i]), (-1, W.E[i])):
            mid = (T[k] + B[k]) / 2
            dd = float(np.linalg.norm(mid - ref))
            if dd > worst:
                worst, who = dd, (i, 'start' if k == 0 else 'end')
    ok = worst < 0.01
    log(f'  {"PASS" if ok else "FAIL"}  edges: geom2.csv\'s mid-depth edge midpoints within {worst * 1000:.1f} m of the exact '
        f'surfaces\' (worst: subsection {who[0]}, {who[1]} edge; limit 10 m)')
    return ok, worst


def test_distances(fs, W, log):
    near = {}
    for t in read_csv_rows(os.path.join(W.work, 'near.csv'))[1]:
        near[(int(t[0]), int(t[1]))] = float(t[2])
    ea = os.path.join(W.work, 'exact3_all.csv')
    exact = os.path.exists(ea)        # (2026-12-29) near.csv by exact 3D distance, OpenSHA's in exact3_all.csv
    grid, extra = near, []
    if exact:
        rows = read_csv_rows(ea)[1]
        grid = {(int(t[0]), int(t[1])): float(t[2]) for t in rows}
        ex3 = {(int(t[0]), int(t[1])): float(t[3]) for t in rows}
        diff = [k for k, v in ex3.items() if abs(near.get(k, math.inf) - v) > 6e-5]
        if set(ex3) != set(near) or diff:
            extra.append(f'near.csv and exact3_all.csv: {len(set(ex3) ^ set(near))} pairs in one only, {len(diff)} distances differ')
        ci = json.load(open(os.path.join(W.work, 'cache.json')))
        sys.path.insert(0, os.path.join(HERE, '..'))
        from exact_all3 import reach_needed
        need = reach_needed(fs, ci['near_km'])
        if not ci.get('opensha_km') or ci['opensha_km'] < need:
            extra.append(f"Geom's reach {ci.get('opensha_km')} km short of the {need:g} km every pair within {ci['near_km']:g} km exact needs")
        # no pair further apart in 3D than on the traces (every subsection reaching the surface), in metres as Build
        # rounds them: so a jump budget or reach on the traces or in 3D (-Dbudgetby=trace_or_3d) is one in 3D
        tr = {(int(t[0]), int(t[1])): float(t[2]) for t in read_csv_rows(os.path.join(W.work, 'trace_dist.csv'))[1]}
        m = lambda km: math.floor(km * 1000 + 0.5)
        longer = [(k, v, tr.get(k)) for k, v in ex3.items() if k not in tr or m(v) > m(tr[k])]
        if longer:
            extra.append(f'{len(longer)} pairs further apart in 3D than on the traces (or not in trace_dist.csv), e.g. {longer[0]}')
    over, n, shorter, apart = [], 0, [], []
    for t in read_csv_rows(os.path.join(W.work, 'contacts.csv'))[1]:
        i, j, ex = int(t[0]), int(t[1]), float(t[2])
        g = grid.get((i, j), grid.get((j, i)))
        if g is None:
            continue
        n += 1
        over.append(g - ex)
        if g < ex - 0.002:          # near.csv is rounded to 1 m, contacts.csv to 0.1 m
            shorter.append((i, j, g, ex))
        if exact and abs(near.get((i, j), near.get((j, i))) - ex) > 0.002:
            apart.append((i, j, near.get((i, j), near.get((j, i))), ex))
    if apart:
        extra.append(f'{len(apart)} near.csv distances over 2 m from contacts.csv\'s, e.g. {apart[0]}')
    over = np.array(over)
    ok = not shorter and not extra
    log(f'  {"PASS" if ok else "FAIL"}  distances: OpenSHA\'s grid never shorter than exact on {n:,} pairs within 3 km '
        f'(longer by median {np.median(over) * 1000:.0f} m, max {over.max() * 1000:.0f} m)' +
        ('' if not shorter else f'; {len(shorter)} shorter, e.g. {shorter[0]}') +
        (f'; near.csv by exact 3D distance: equal to exact3_all.csv\'s on its {len(near):,} pairs, within 2 m of contacts.csv\'s, '
         f"Geom's reach {ci['opensha_km']:g} km (needed {need:g}), none further apart in 3D than on the traces" if exact and not extra else '') +
        ('; ' + '; '.join(extra) if extra else ''))
    return ok, float(over.max())


def test_prefilter(fs, W, log, dmax_slack=55.0):
    F = json.load(open(fs))['features']
    SUB = X.surfaces(F)
    rad = np.zeros(len(SUB))
    for i, S in enumerate(SUB):
        xyz = X.frame(S['tlon'][0], S['tlat'][0])
        P = np.vstack([xyz(S['tlon'], S['tlat'], S['up']), xyz(S['blon'], S['blat'], S['lo'])])
        c = P.mean(0)
        rad[i] = np.sqrt(((P - c) ** 2).sum(1)).max()
    top = np.sort(rad)[-2:].sum()
    ok = top <= dmax_slack - 2.0      # 2 km margin for the centroid's definition (patch centres, not corners)
    log(f'  {"PASS" if ok else "FAIL"}  pre-filter: the two widest subsections reach {top:.1f} km from their centroids in total '
        f'(Geom.java skips pairs beyond DMAX + {dmax_slack:g} km; largest single reach {rad.max():.1f} km)')
    return ok, top


def test_kagan(W, log):
    mech = W.mechanisms()
    worst, n, who = 0.0, 0, None
    for t in read_csv_rows(os.path.join(W.work, 'kagan.csv'))[1]:
        i, j, k = int(t[0]), int(t[1]), float(t[2])
        k2 = kagan_from_tensors(mech[i], mech[j])
        n += 1
        if abs(k - k2) > worst:
            worst, who = abs(k - k2), (i, j, k, k2)
    ok = worst <= 0.006
    log(f'  {"PASS" if ok else "FAIL"}  Kagan angles: kagan.csv within {worst:.4f} deg of an independent calculation on {n:,} pairs'
        + ('' if ok else f' (worst {who})'))
    return ok, worst


def test_traces(fs, W, log, rng, n_more=20000):
    F = json.load(open(fs))['features']
    xyz = X.frame(173.0, -41.5)             # geom2.csv's frame: km east and north of 41.5S 173E
    first, last = W.traces()
    worst_end = 0.0
    for i, f in enumerate(F):
        c = np.array(f['geometry']['coordinates'], float)[:, :2]
        P = xyz(c[[0, -1], 0], c[[0, -1], 1], 0.0)[:, :2]
        worst_end = max(worst_end, float(np.abs(P[0] - first[i]).max()), float(np.abs(P[1] - last[i]).max()))
    v = last - first; u = W.E[:, :2] - W.S[:, :2]
    ang = np.degrees(np.arccos(np.clip((v * u).sum(1) / np.hypot(*v.T) / np.hypot(*u.T), -1, 1)))
    R = 6371.0072
    def ecef(c):
        lo, la = np.radians(c[:, 0]), np.radians(c[:, 1])
        return R * np.c_[np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]
    T = [ecef(np.array(f['geometry']['coordinates'], float)[:, :2]) for f in F]
    rows = read_csv_rows(os.path.join(W.work, 'trace_dist.csv'))[1]
    near = {(int(t[0]), int(t[1])): float(t[2]) for t in read_csv_rows(os.path.join(W.work, 'near.csv'))[1]}
    if len(rows) != len(near):
        log(f'  FAIL  traces: trace_dist.csv has {len(rows):,} pairs, near.csv {len(near):,}')
        return False, None
    pick = [k for k, t in enumerate(rows) if near[(int(t[0]), int(t[1]))] <= 15.0]
    rest = np.setdiff1d(np.arange(len(rows)), pick)
    pick = np.sort(np.concatenate([pick, rng.choice(rest, min(n_more, len(rest)), replace=False)])).astype(int)
    worst_d, who = 0.0, None
    for k in pick:
        i, j, d = int(rows[k][0]), int(rows[k][1]), float(rows[k][2])
        A, B = T[i], T[j]
        m = min(X.segseg(A[a], A[a + 1], B[b], B[b + 1]) for a in range(len(A) - 1) for b in range(len(B) - 1))
        if abs(m - d) > worst_d:
            worst_d, who = abs(m - d), (i, j, d, m)
    con = read_csv_rows(os.path.join(W.work, 'contacts.csv'))[1]
    td = {(int(t[0]), int(t[1])): float(t[2]) for t in rows}
    below = [(int(t[0]), int(t[1])) for t in con if td[(int(t[0]), int(t[1]))] < float(t[2]) - 0.0002]
    ok = worst_end < 0.001 and ang.max() < 0.5 and worst_d < 0.01 and not below
    log(f'  {"PASS" if ok else "FAIL"}  traces: traces.csv\'s ends within {worst_end * 1000:.2f} m of the geojson\'s (limit 1 m), '
        f'their direction within {ang.max():.3f} deg of geom2.csv\'s (limit 0.5); trace_dist.csv within {worst_d * 1000:.1f} m of '
        f'chords on the sphere on {len(pick):,} pairs (limit 10 m; worst {who}); {len(below)} of {len(con):,} contacts.csv pairs '
        'closer on the traces than in 3D (must be 0)')
    return ok, worst_d


def run(fs, work, log=print):
    rng = np.random.default_rng(0)
    W = Work(work)
    res = {}
    res['primitives'] = test_primitives(rng, log)
    res['edges'] = test_edges(fs, W, log)[0]
    res['distances'] = test_distances(fs, W, log)[0]
    res['prefilter'] = test_prefilter(fs, W, log)[0]
    res['kagan'] = test_kagan(W, log)[0]
    if os.path.exists(os.path.join(work, 'traces.csv')):   # (geometry caches from 2026-12-18)
        res['traces'] = test_traces(fs, W, log, rng)[0]
    else:
        log('  (traces: a geometry cache from before 2026-12-18, without traces.csv: not tested)')
    return res


if __name__ == '__main__':
    r = run(sys.argv[1], sys.argv[2])
    sys.exit(0 if all(r.values()) else 1)
