"""Exact 3D closest approach of subsection pairs near a distance (2026-12-21, for the dip-slip cap DS_MAX_3D_KM, Build's
-Ddscap and -Ddscapexact).

near.csv's 3D distance is OpenSHA's, between its gridded surfaces (spacing at most 1 km along strike and down dip). Its
grid points lie on the surfaces, so it never reads shorter than the exact distance; and every point of a surface is
within sqrt(2)/2 km of one of its grid points, so it reads at most sqrt(2) km longer. So a pair is within CAP km exactly
if near.csv says so, and beyond it if near.csv reads more than CAP + sqrt(2) km; between, only the exact distance
decides. This writes, for near.csv's pairs with dist_km in (CAP, CAP + BAND] (BAND 2 km, over sqrt(2)), the exact
closest approach of the two surfaces (exact_geometry.py's: OpenSHA's surfaces without the grid, < 1 m error), and checks
that near.csv reads 0 to sqrt(2) km longer on every one.

Columns: i, j (near.csv's order, one row per pair), grid_km (near.csv), exact_km.

    python exact_dist3.py FAULT_SECTIONS GEOMETRY_CACHE CAP_KM OUT.csv
"""
import os, sys, json, math
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from exact_geometry import surfaces, frame, tritri

BAND = 2.0        # km above the cap written (Build needs those up to cap + sqrt(2))
GRID_EXCESS = math.sqrt(2)


def exact_dist3(fault_sections, geom_dir, cap_km, out):
    F = json.load(open(fault_sections))['features']
    if not all(f['properties']['FaultID'] == i for i, f in enumerate(F)):
        raise ValueError('FaultID must equal the feature index')
    SUB = surfaces(F)

    def tris(i, xyz):
        S = SUB[i]; T, B = xyz(S['tlon'], S['tlat'], S['up']), xyz(S['blon'], S['blat'], S['lo'])
        out = []
        for k in range(len(T) - 1):
            out += [(T[k], T[k + 1], B[k + 1]), (T[k], B[k + 1], B[k])]
        return out
    near = pd.read_csv(os.path.join(geom_dir, 'near.csv'))
    near = near[(near.dist_km > cap_km) & (near.dist_km <= cap_km + BAND)]
    rows = []
    for i, j, g in zip(near.i.values, near.j.values, near.dist_km.values):
        xyz = frame(SUB[i]['tlon'][0], SUB[i]['tlat'][0])
        A, B = tris(i, xyz), tris(j, xyz)
        rows.append((int(i), int(j), float(g), min(tritri(a, b) for a in A for b in B)))
    df = pd.DataFrame(rows, columns=['i', 'j', 'grid_km', 'exact_km'])
    ex = df.grid_km - df.exact_km
    if len(df) and (ex.min() < -1e-3 or ex.max() > GRID_EXCESS + 1e-3):
        raise RuntimeError(f'near.csv reads {ex.min():.4f} to {ex.max():.4f} km off the exact distance: outside 0 to sqrt(2), '
                           f'so the cap could not rely on it outside the band')
    df.to_csv(out, index=False, float_format='%.4f')
    within = int((df.exact_km <= cap_km).sum())
    print(f'exact 3D distances for the {len(df):,} pairs near.csv puts {cap_km:g} to {cap_km + BAND:g} km apart: {within:,} '
          f'within {cap_km:g} km exactly; near.csv reads {ex.min() if len(df) else 0:.3f} to {ex.max() if len(df) else 0:.3f} km longer ({out})')
    return out


if __name__ == '__main__':
    exact_dist3(sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4])
