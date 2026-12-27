"""Exact 3D closest approach of every near.csv pair (2026-12-27 for the parked route orders; 2026-12-28 in the repo, for
least jumping from each start's 'trace_or_3d', the user's: Build's -Dfsexact).

The two subsections' surfaces as exact_geometry.py makes them (OpenSHA's, without the grid; < 1 m), each split into
triangles, and the least distance between any two (exact_geometry's tritri), in the first subsection's azimuthal frame;
as exact_dist3.py does for the pairs near the dip-slip cap. Checks near.csv against its bounds as exact_dist3 does (0 to
sqrt(2) km longer where fully calculated, 0 to E on OpenSHA's possible quick estimates; 5 m short allowed) and stops if
any pair is outside them. Build counts a distance within the mapping tolerance as 0 (the user's: as on the traces).

Columns: i, j (near.csv's order, one row per pair), grid_km (near.csv), exact_km. It depends only on the fault sections
and the geometry cache's near.csv, so it is kept in its own labeled cache beside the geometry cache (caches.exact3_file),
made once (~4 minutes on 7 processes for the NZ CFM's 237,273 pairs).

    python exact_all3.py FAULT_SECTIONS GEOMETRY_CACHE OUT.csv [NPROC]
"""
import json, os, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from exact_geometry import surfaces, frame, tritri
from exact_dist3 import surface_sizes, QUICK, GRID_EXCESS

SUB = None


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


def exact_all3(fault_sections, geom_dir, out, nproc=7):
    """Write OUT (via a temporary file, renamed when complete) and return its path and a one-line summary."""
    t0 = time.time()
    F = json.load(open(fault_sections))['features']
    if not all(f['properties']['FaultID'] == i for i, f in enumerate(F)):
        raise ValueError('FaultID must equal the feature index')
    _init(fault_sections)
    near = pd.read_csv(os.path.join(geom_dir, 'near.csv'))
    pairs = list(zip(near.i.values.tolist(), near.j.values.tolist()))
    chunks = [pairs[k:k + 500] for k in range(0, len(pairs), 500)]
    with Pool(nproc, initializer=_init, initargs=(fault_sections,)) as p:
        ex = np.array([x for part in p.map(_work, chunks) for x in part])
    L, h = surface_sizes(SUB)
    gk, ii, jj = near.dist_km.values, near.i.values, near.j.values
    quick = gk >= 0.9 * QUICK * np.maximum(L[ii], L[jj])
    bound = np.where(quick, h[ii] + h[jj] + 0.5, GRID_EXCESS)
    d = gk - ex
    bad = (d < -5e-3) | (d > bound + 1e-3)
    if bad.any():
        k = int(np.argmax(np.where(bad, np.abs(d), -1)))
        raise RuntimeError(f'near.csv reads {d[k]:.4f} km off the exact distance for subsections {ii[k]} and {jj[k]} '
                           f'(its bound {bound[k]:.3f} km): outside the bounds')
    tmp = out + '.part'
    pd.DataFrame(dict(i=ii, j=jj, grid_km=gk, exact_km=ex)).to_csv(tmp, index=False, float_format='%.4f')
    os.replace(tmp, out)
    say = (f'{len(ii):,} pairs, {time.time() - t0:.0f} s; near.csv reads {d[~quick].min():.4f} to {d[~quick].max():.4f} km '
           f'longer on the {int((~quick).sum()):,} fully calculated, {d[quick].min():.4f} to {d[quick].max():.4f} km on the '
           f'{int(quick.sum()):,} possible quick estimates; outside the bounds: 0')
    return out, say


if __name__ == '__main__':
    fs, geom, outf = sys.argv[1:4]
    print(exact_all3(fs, geom, outf, int(sys.argv[4]) if len(sys.argv) > 4 else 7)[1])
