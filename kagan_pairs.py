"""Kagan angle for every candidate pair of near.csv (rupture builder, 2026-12-07): each subsection's double couple from its
strike (DipDir - 90, right-hand rule), dip and rake in fault_sections.geojson; the smallest rotation between two double
couples over their four-fold symmetry. Writes WORK_DIR/kagan.csv (i, j, kagan_deg) and WORK_DIR/mech.csv (each subsection's
strike, dip, rake, for the builder's Kagan checks against every subsection of a rupture).
    python kagan_pairs.py FAULT_SECTIONS WORK_DIR"""
import json, sys, numpy as np, pandas as pd
F = json.load(open(sys.argv[1]))['features']; W = sys.argv[2]
AX = {}
for f in F:
    p = f['properties']; phi, dl, lam = np.radians([p['DipDir'] - 90, p['DipDeg'], p['Rake']])
    n = np.array([-np.sin(dl)*np.sin(phi), np.sin(dl)*np.cos(phi), -np.cos(dl)])          # north, east, down (Aki & Richards)
    u = np.array([np.cos(lam)*np.cos(phi) + np.cos(dl)*np.sin(lam)*np.sin(phi),
                  np.cos(lam)*np.sin(phi) - np.cos(dl)*np.sin(lam)*np.cos(phi), -np.sin(lam)*np.sin(dl)])
    T, P = (n + u)/np.sqrt(2), (n - u)/np.sqrt(2); AX[p['FaultID']] = np.vstack([T, P, np.cross(T, P)])
SYM = [np.diag(d) for d in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
def kagan(a, b):
    return min(np.degrees(np.arccos(np.clip((np.trace(AX[b].T @ S @ AX[a]) - 1)/2, -1, 1))) for S in SYM)
pd.DataFrame([dict(id=f['properties']['FaultID'], strike=f['properties']['DipDir'] - 90, dip=f['properties']['DipDeg'],
               rake=f['properties']['Rake']) for f in F]).sort_values('id').to_csv(f'{W}/mech.csv', index=False)
nr = pd.read_csv(f'{W}/near.csv')
nr['kagan_deg'] = [kagan(i, j) for i, j in zip(nr.i, nr.j)]
nr[['i', 'j', 'kagan_deg']].to_csv(f'{W}/kagan.csv', index=False, float_format='%.2f')
print(f'kagan.csv: {len(nr):,} pairs; >60 deg {np.mean(nr.kagan_deg > 60):.0%}, >90 deg {np.mean(nr.kagan_deg > 90):.0%}')
