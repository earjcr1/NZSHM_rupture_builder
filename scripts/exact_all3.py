"""Exact 3D closest approach of the geometry cache's pairs, and near.csv by it (2026-12-27 for the parked route orders;
2026-12-28 in the repo, for least jumping from each start's 'trace_or_3d', Build's -Dfsexact; 2026-12-29, the user's:
near.csv itself by the exact distance, for the jump budget and reach on the traces or in 3D, Build's -Dbudgetby).

The two subsections' surfaces as exact_geometry.py makes them (OpenSHA's, without the grid; < 1 m), each split into
triangles, and the least distance between any two (exact_geometry's tritri), in the first subsection's azimuthal frame;
as exact_dist3.py does for the pairs near the dip-slip cap.

OpenSHA's distance (Geom's near.csv) is never shorter than the exact one (5 m allowed) and reads at most sqrt(2) km longer
where fully calculated, E = h_i + h_j + 0.5 km on its possible quick estimates (exact_dist3.py), so at most 2 max(h) + 0.5
km: 49.5 km on the NZ CFM (the largest found, 3.2 km). So Geom lists pairs out to reach_needed (the reach plus that bound)
and exact_near cuts its lists to the pairs within the reach by their exact distance: every such pair is among them. It
computes the exact distance only where OpenSHA's less its bound could be within the reach, checks OpenSHA's against its
bounds there and stops if any pair is outside them, and writes, in the geometry cache:
  near.csv        i, j, dist_km: the pairs within the reach exact (in Geom's order), dist_km the exact distance
  trace_dist.csv, kagan.csv   cut to the same pairs
  exact3_all.csv  i, j, grid_km (OpenSHA's), exact_km, for the same pairs (written last: the cache is complete with it)
Build counts a distance within the mapping tolerance as 0 (the user's: as on the traces). ~6 minutes on 7 processes for
the NZ CFM at the 101 km reach (328k pairs computed, 238k kept).

    python exact_all3.py FAULT_SECTIONS GEOMETRY_CACHE NEAR_KM [NPROC]
"""
import json, math, os, re, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from exact_geometry import surfaces, frame, tritri
from exact_dist3 import surface_sizes, QUICK, GRID_EXCESS

SUB = None
SLACK = 5e-3      # km: OpenSHA's distance may read this much short (its grid points on its own construction of the surface)


def _tris(i, xyz):
    S = SUB[i]; T, B = xyz(S['tlon'], S['tlat'], S['up']), xyz(S['blon'], S['blat'], S['lo'])
    out = []
    for k in range(len(T) - 1):
        out += [(T[k], T[k + 1], B[k + 1]), (T[k], B[k + 1], B[k])]
    return out


def _init(fs):
    global SUB
    SUB = surfaces(json.load(open(fs))['features'])


def _work(chunk):
    out = []
    for i, j in chunk:
        xyz = frame(SUB[i]['tlon'][0], SUB[i]['tlat'][0])
        A, B = _tris(i, xyz), _tris(j, xyz)
        out.append(min(tritri(a, b) for a in A for b in B))
    return out


def _features(fault_sections):
    F = json.load(open(fault_sections))['features']
    if not all(f['properties']['FaultID'] == i for i, f in enumerate(F)):
        raise ValueError('FaultID must equal the feature index')
    return F


def reach_needed(fault_sections, near_km):
    """How far Geom's (OpenSHA's) list must reach, km (rounded up), for every pair within near_km by exact 3D distance to
    be in it: near_km plus the most OpenSHA's distance can read long (max(sqrt(2), 2 max(h) + 0.5) km) and SLACK."""
    _, h = surface_sizes(surfaces(_features(fault_sections)))
    return float(math.ceil(float(near_km) + max(GRID_EXCESS, 2 * float(h.max()) + 0.5) + SLACK))


def exact_near(fault_sections, geom_dir, near_km, nproc=7):
    """Cut the geometry cache geom_dir's lists (Geom's near.csv, trace_dist.csv, kagan.csv) to the pairs within near_km by
    exact 3D distance, and write exact3_all.csv (see above). Returns a one-line summary."""
    t0 = time.time()
    near_km = float(near_km)
    if os.path.exists(os.path.join(geom_dir, 'exact3_all.csv')):
        raise ValueError(f'{geom_dir}: exact3_all.csv exists, its lists already cut')
    m = re.search(r'different-parent pairs within ([0-9.]+) km', open(os.path.join(geom_dir, 'geom.log')).read())
    if not m:
        raise ValueError(f'{geom_dir}/geom.log: Geom\'s reach not found')
    reach, need = float(m.group(1)), reach_needed(fault_sections, near_km)
    if reach < need:
        raise ValueError(f'Geom listed pairs to {reach:g} km: every pair within {near_km:g} km exact needs {need:g}')
    _init(fault_sections)
    near = pd.read_csv(os.path.join(geom_dir, 'near.csv'))
    L, h = surface_sizes(SUB)
    gk, ii, jj = near.dist_km.values, near.i.values, near.j.values
    quick = gk >= 0.9 * QUICK * np.maximum(L[ii], L[jj])
    bound = np.where(quick, h[ii] + h[jj] + 0.5, GRID_EXCESS)
    maybe = np.flatnonzero(gk - bound - SLACK <= near_km)     # the pairs that could be within near_km exact
    pairs = list(zip(ii[maybe].tolist(), jj[maybe].tolist()))
    chunks = [pairs[k:k + 500] for k in range(0, len(pairs), 500)]
    with Pool(nproc, initializer=_init, initargs=(fault_sections,)) as p:
        exm = np.array([x for part in p.map(_work, chunks) for x in part])
    d = gk[maybe] - exm
    bad = (d < -SLACK) | (d > bound[maybe] + 1e-3)
    if bad.any():
        k = int(np.argmax(np.where(bad, np.abs(d), -1)))
        raise RuntimeError(f'near.csv reads {d[k]:.4f} km off the exact distance for subsections {ii[maybe][k]} and '
                           f'{jj[maybe][k]} (its bound {bound[maybe][k]:.3f} km): outside the bounds')
    ex = np.full(len(near), np.inf)
    ex[maybe] = exm
    keep = ex <= near_km
    key = lambda a, b: a.astype(np.int64) * 100000 + b.astype(np.int64)
    ks = set(key(ii[keep], jj[keep]).tolist())

    def cut(name):   # trace_dist.csv, kagan.csv: the kept pairs, in their order
        df = pd.read_csv(os.path.join(geom_dir, name))
        df = df[np.isin(key(df.i.values, df.j.values), list(ks))]
        if len(df) != len(ks):
            raise RuntimeError(f'{name}: {len(df):,} rows for the {len(ks):,} pairs kept')
        return df

    td0 = pd.read_csv(os.path.join(geom_dir, 'trace_dist.csv'))   # (the 3D distance is never longer than the traces': none lost)
    tr_lost = int(((td0.trace_km.values <= near_km) & ~np.isin(key(td0.i.values, td0.j.values), list(ks))).sum())
    if tr_lost:
        raise RuntimeError(f'{tr_lost} pairs within {near_km:g} km on the traces are beyond it in 3D')
    td, kg = cut('trace_dist.csv'), cut('kagan.csv')
    nn = pd.DataFrame(dict(i=ii[keep], j=jj[keep], dist_km=ex[keep]))
    ea = pd.DataFrame(dict(i=ii[keep], j=jj[keep], grid_km=gk[keep], exact_km=ex[keep]))
    for df, name, fmt in ((td, 'trace_dist.csv', '%.4f'), (kg, 'kagan.csv', '%.2f'), (nn, 'near.csv', '%.4f'),
                          (ea, 'exact3_all.csv', '%.4f')):   # (each via a temporary file; exact3_all.csv last)
        f = os.path.join(geom_dir, name)
        df.to_csv(f + '.part', index=False, float_format=fmt)
        os.replace(f + '.part', f)
    dk = d[~quick[maybe]]; dq = d[quick[maybe]]
    say = (f'near.csv by exact 3D distance: Geom\'s {len(near):,} pairs within {reach:g} km (needed {need:g}), the exact '
           f'distance computed for {len(maybe):,}, {int(keep.sum()):,} within {near_km:g} km kept ({int((keep & (gk > near_km)).sum()):,} '
           f'of them beyond it by OpenSHA\'s, {int(((gk <= near_km) & ~keep).sum())} within it by OpenSHA\'s left out); OpenSHA\'s reads '
           f'{dk.min():.4f} to {dk.max():.4f} km longer where fully calculated, {dq.min():.4f} to {dq.max():.4f} km on the '
           f'possible quick estimates; outside the bounds: 0; pairs within it on the traces left out: 0; {time.time() - t0:.0f} s')
    cj = os.path.join(geom_dir, 'cache.json')
    if os.path.exists(cj):
        info = json.load(open(cj)); info.update(opensha_km=reach, exact_log=say)
        json.dump(info, open(cj, 'w'), indent=1)
    return say


if __name__ == '__main__':
    fs, geom, nk = sys.argv[1:4]
    print(exact_near(fs, geom, float(nk), int(sys.argv[4]) if len(sys.argv) > 4 else 7))
