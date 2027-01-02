"""Exact 3D closest approach of subsection pairs where near.csv's cannot decide the dip-slip cap (2026-12-21; this rule
2026-12-22: DS_MAX_3D_KM, Build's -Ddscap and -Ddscapexact).

The cap: a jump's dip-slip part, (1 - w) times the closest 3D approach of its two subsections, w the departing one's
strike-slip share (STRIKE_SLIP_SHARE, from its rake in the geometry cache's mech.csv), at most CAP km.

near.csv's 3D distance is OpenSHA's (SectionDistanceAzimuthCalculator), and never shorter than the exact one: it is
always a distance between points of the two surfaces. How much longer it can read depends on how it was computed:
- The full calculation, between the gridded surfaces (spacing at most 1 km along strike and down dip): every point of a
  surface is within sqrt(2)/2 km of one of its grid points, so at most sqrt(2) km longer.
- The quick estimate: OpenSHA keeps it, without the full calculation, where it is 5 times the longer subsection's length
  or more (found 2026-12-22: Hanmer and Leader North, 1.8 km longer near 30 km). It runs from the first surface's
  perimeter, 1 km apart, to the second's corners, mid-strike edge points and middle only. Any point of a surface is
  within h of its perimeter and of those points, h a quarter of its trace length plus half its down-dip width (along
  its grid lines), and a perimeter point within 0.5 km of a grid point there; so it reads at most E = h_i + h_j + 0.5 km
  longer. It is flagged here as possible from 0.9 times OpenSHA's threshold.
So a jump is within the cap if (1 - w) near.csv's is, and over it if (1 - w) (near.csv's - the bound) is; between, only
the exact distance decides. This writes, for near.csv's pairs with (1 - w) dist_km in (CAP, CAP + (1 - w) BAND] for
either subsection's w (BAND 2 km, over sqrt(2), or E + 0.1 km where the quick estimate is possible), the exact closest
approach of the two surfaces (exact_geometry.py's: OpenSHA's surfaces without the grid, < 1 m error), and checks that
near.csv reads 0 to sqrt(2) km longer on every one (0 to E on the possible quick estimates). Build and the reference
take the exact distance wherever this gives one, and require it within (1 - w) sqrt(2) km over the cap.

Columns: i, j (near.csv's order, one row per pair), grid_km (near.csv), exact_km.

whole (2027-01-02, the user's test, CAP_STRIKE_SLIP; Build's -Ddscapall): the cap on every jump's whole 3D distance,
whatever the mechanism: (1 - w) taken as 1 for every subsection.

    python exact_dist3.py FAULT_SECTIONS GEOMETRY_CACHE CAP_KM OUT.csv [component|cos2] [whole]
"""
import os, sys, json, math
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from exact_geometry import surfaces, frame, tritri
from thinning import ss_share

BAND = 2.0        # km of distance beyond the departing subsection's limit cap / (1 - w) written (Build needs sqrt(2))
GRID_EXCESS = math.sqrt(2)
QUICK = 5.0       # OpenSHA keeps its quick estimate from QUICK times the longer subsection's length (getAveLength)


def surface_sizes(SUB):
    """Per subsection: its trace length (km, along the trace; OpenSHA's getAveLength for these surfaces, the lower trace
    being the upper moved down dip) and h, a quarter of its trace length plus half its down-dip width (km)."""
    L, h = np.zeros(len(SUB)), np.zeros(len(SUB))
    for i, S in enumerate(SUB):
        xyz = frame(S['tlon'][0], S['tlat'][0])
        T, B = xyz(S['tlon'], S['tlat'], S['up']), xyz(S['blon'], S['blat'], S['lo'])
        L[i] = np.linalg.norm(np.diff(T, axis=0), axis=1).sum()
        h[i] = 0.25 * L[i] + 0.5 * np.linalg.norm(T - B, axis=1).max()
    return L, h


def exact_dist3(fault_sections, geom_dir, cap_km, out, w_share='component', whole=False):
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
    mech = pd.read_csv(os.path.join(geom_dir, 'mech.csv')).sort_values('id')
    if not (mech.id.values == np.arange(len(F))).all():
        raise ValueError('mech.csv: one row per subsection, ids 0 to n - 1')
    v = 1 - ss_share(mech.rake.values, w_share)   # each subsection's dip-slip share, departing
    if whole:   # (2027-01-02) the cap on the whole jump, every mechanism
        v = np.ones(len(v))
    L, h = surface_sizes(SUB)
    near = pd.read_csv(os.path.join(geom_dir, 'near.csv'))
    gk, ii, jj = near.dist_km.values, near.i.values, near.j.values
    quick = gk >= 0.9 * QUICK * np.maximum(L[ii], L[jj])   # OpenSHA's quick estimate possible
    bound = np.where(quick, h[ii] + h[jj] + 0.5, GRID_EXCESS)
    width = np.where(quick, bound + 0.1, BAND)
    band = lambda vv: (vv * gk > cap_km) & (vv * (gk - width) <= cap_km)
    sel = band(v[ii]) | band(v[jj])
    near = near[sel].assign(quick=quick[sel], bound=bound[sel])
    rows = []
    for i, j, g in zip(near.i.values, near.j.values, near.dist_km.values):
        xyz = frame(SUB[i]['tlon'][0], SUB[i]['tlat'][0])
        A, B = tris(i, xyz), tris(j, xyz)
        rows.append((int(i), int(j), float(g), min(tritri(a, b) for a in A for b in B)))
    df = pd.DataFrame(rows, columns=['i', 'j', 'grid_km', 'exact_km'])
    ex = df.grid_km.values - df.exact_km.values
    # (2026-12-22) near.csv may read a few metres short: OpenSHA's grid points lie on its own construction of the surface,
    # which can differ from exact_geometry's by metres away from the trace (Grampian / Stonewall, 32.45 km: 2.1 m short);
    # 5 m allowed, which cannot change what the cap decides
    over = (ex < -5e-3) | (ex > near.bound.values + 1e-3)
    if over.any():
        k = int(np.argmax(np.where(over, np.abs(ex), -1)))
        raise RuntimeError(f'near.csv reads {ex[k]:.4f} km off the exact distance for subsections {df.i[k]} and {df.j[k]} '
                           f'(its bound {near.bound.values[k]:.3f} km, {"quick estimate possible" if near.quick.values[k] else "full calculation"}), '
                           f'so the cap could not rely on it outside the band')
    df.to_csv(out, index=False, float_format='%.4f')
    nq, q = int(near.quick.sum()), near.quick.values
    print((f'exact 3D distances for the {len(df):,} pairs whose near.csv distance (the cap on the whole jump, every mechanism) '
           f'is over {cap_km:g} km by at most its bound: near.csv reads ' if whole else
           f'exact 3D distances for the {len(df):,} pairs whose dip-slip part, (1 - w) times near.csv\'s distance (w {w_share}, '
           f'either subsection\'s), is over {cap_km:g} km by at most (1 - w) times its bound: near.csv reads ') +
          f'{ex[~q].min() if (~q).any() else 0:.3f} to {ex[~q].max() if (~q).any() else 0:.3f} km longer on the '
          f'{len(df) - nq:,} fully calculated, {ex[q].min() if q.any() else 0:.3f} to {ex[q].max() if q.any() else 0:.3f} km '
          f'on the {nq:,} where its quick estimate was possible ({out})')
    return out


if __name__ == '__main__':
    exact_dist3(sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4], *sys.argv[5:6], whole='whole' in sys.argv[6:7])
