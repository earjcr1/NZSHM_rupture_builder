"""Principles (2026-12-21): do the rules, their shared inputs and their conventions hold up?

The checkup asks whether Build followed the rules; the differential and mutation tests whether Build agrees with the
reference builder; the audit how far the approximations move the scores (far sources, margins). Build and the reference
read the same caches, so an error in a shared input, a frame or a sign convention reaches both alike, and none of those
can see it (the grid-convergence error in Stiff, found 2026-12-15, was one). This suite looks there: at the inputs both
read, at the frames and conventions they assume, and at results that must not change when nothing physical does. Audit
parts C (consistency) and E (position) moved here on 2026-12-21.

    python principles.py RUN_DIR [--threads 2] [--jar JAR] [--skip-build] [--keep DIR] [--out FILE]

Writes RUN_DIR/principles_report.txt (flags first); exit status 1 if anything is flagged. A few minutes; Java heaps of at
most 4 GB, one or two threads.
1. Shared inputs and conventions.
   a. The inventory (INVENTORY below): each file Build reads, who writes it, who reads it, its frame and units. Flags a
      file Build or the reference opens that is not in it, and an entry whose readers no longer mention it.
   b. Stiff's constants as the stiffness cache states them (audit C).
   c. The run's settings (audit C).
   d. Coverage: stiffness for every candidate landing, a Kagan angle for every pair within NEAR_KM (audit C).
   e. Frames. Build's directions, turns and jump vectors are in Geom2's frame (azimuthal equidistant about 41.5S 173E):
      traces.csv against that frame recomputed here; its lengths and angles against the sphere's over the whole fault
      model; its north against true north (harmless unless a reader mixed the two: geom.csv's fx, fy are true-north and
      read by nothing); Stiff's UTM scale factor; and kagan_pairs.py, which compares two mechanisms each in its own local
      frame as if the frames were one (the frames' rotation bounds the error; how many decisions it could move).
   f. The fault model's conventions: the right-hand rule (DipDir 90 deg clockwise from the trace's direction): the
      NZ model's traces run either way (DipDir as the CFM gives it); kagan_pairs.py takes strike = DipDir - 90, OpenSHA's
      stiffness patches the trace's direction (dipping to its right), which Stiff turns to DipDir (2026-12-21; flagged
      if Stiff.java does not); one dip and rake per fault section (Build: Kagan 0 within a fault);
      subsections in order along their fault, meeting end to end; OpenSHA's (geom.csv) and kagan_pairs.py's (mech.csv)
      dip and rake as the geojson's; upper depths 0 (the upper-edge jump points).
2. Invariance of the stresses (Stiff on synthetic faults, with pin faults at the model's corners so that Stiff picks the
   run's UTM zone).
   a. Position (audit E): the same pairs at nine places over the model.
   b. Four pairs (a strike-slip collinear gap, a releasing step, a thrust's gap along strike, an oblique pair at an angle),
      placed far from the zone's central meridian, then turned (four angles), mirrored (east-west, the strike-slip sense
      flipped: rake 180 - rake, the trace reversed to keep the right-hand rule), re-described (vertical faults: trace
      reversed, rake -rake: the same double couple) and given left-hand traces (dipping faults: trace reversed, DipDir and
      rake kept: the same plane and, read from strike = DipDir - 90, the same mechanism). The receiver's stresses (its
      patches' tau and sigma, as sorted lists) must not change.
   c. Reciprocity (Betti): unit slip on A loads B, summed over B's patches, as B loads A, summed over A's.
3. Invariance of the geometry caches and of Build: the Kaikoura subset with its own caches, relabelled (fault sections in
   reverse order, other ids), moved (4 deg of longitude west: exact on the sphere) and turned (50 deg about its centre);
   each through Geom, Geom2, kagan_pairs.py, exact_geometry.py, exact_all3.py (2026-12-29), Stiff and Build (the run's rules, the budget at most 50 km,
   both jump-point rules); and the run's own caches with the subset file. The caches' intrinsic quantities (distances,
   angles, Kagan angles, stresses) and Build's ruptures, counters and P are compared with the subset's own.
4. Known answers: the antiplane solution for a long vertical strike-slip fault from the surface to depth W, unit slip
   (Delta tau(y, z) = -(mu / 2 pi) [(W - z) / (y^2 + (W - z)^2) + (W + z) / (y^2 + (W + z)^2)], no normal stress) at three
   distances beside it and below it; plane strain at the end of a strike-slip fault 200 km deep (two edge dislocations,
   nu 0.25: tau and sigma at mid-depth 6 km from its end, ahead, beside it on the releasing and restraining sides, and
   behind it); and a thrust's continuation along strike loaded.
5. Spec against code: Build's friction-grid guards and README.md's statement of Stiff's constants (audit C); decisions
   near fixed thresholds: MAPPING_TOL_KM (edge gaps, contacts, traces), MAX_KAGAN_DEG, and Build's own count of jump
   tests within 10 deg of a limit.
"""
import argparse
import copy
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import traceback

import numpy as np
import pandas as pd

from common import pooled_median, read_ruptures, read_stiffness, run_settings, sums
from differential import DEFAULT, JAR as DEFAULT_JAR, java_build

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.normpath(os.path.join(HERE, '..'))
PY = sys.executable
RE = 6371.0072            # km: OpenSHA's LocationUtils, exact_geometry.py
MU = 3e4                  # MPa: Stiff's lambda = mu
O = (173.0, -41.5)        # Geom2.java's frame centre (lon, lat)
SUB = 9.98                # synthetic subsections (km): just under five of Stiff's 2 km patches, so no count is on a knife edge
POSITION_TOL = 0.03       # 2a: the largest departure across the model, of the largest score (audit E's)
INVARIANCE_TOL = 0.03     # 2b: of the receiver's largest stress (a wrong convention moves it by tens of percent; OpenSHA's patch
                          # positions alone, sphere and ellipsoid mixed, move near-field stresses by up to ~2.5% with orientation)
RECIPROCITY_TOL = 0.03    # 2c: patch-centre sums (a midpoint rule over 2 km patches, 2 km and more apart)
KNOWN_TOL = 0.03          # 4: of the largest expected stress (the 400 km fault's ends, patch-centre depths)
FRAME_ANGLE_TOL = 0.5     # 1e: deg
FRAME_LENGTH_TOL = 0.005  # 1e: relative

# 1a. Every file Build reads, as (file, cache, writer, readers (names searched for in the readers' sources; the reference
# builder reads most through common.py's Work), frame and units)
INVENTORY = [
    ('geom.csv', 'geometry', 'Geom.java (OpenSHA)', ['Build.java', 'reference_build.py'],
     "cx, cy, cz: OpenSHA's patch centres in its UTM zone (m); fx, fy: the trace's azimuth from TRUE north (read by nothing); "
     'lenkm: the trace length on the sphere (km; the running length); dip, rake'),
    ('near.csv', 'geometry', 'Geom.java, cut by exact_all3.py', ['Build.java', 'reference_build.py', 'Stiff.java', 'kagan_pairs.py', 'exact_geometry.py', 'exact_all3.py'],
     "km, the exact 3D closest approach of the two surfaces (exact_all3.py, 2026-12-29; OpenSHA's 3D distance between 1 km "
     "gridded surfaces before), the pairs within NEAR_KM by it: the candidates' superset, Stiff's receivers, 'closest'"),
    ('geom2.csv', 'geometry', 'Geom2.java', ['Build.java', 'common.py'],
     'azimuthal equidistant frame about 41.5S 173E (km east, km north, z = -depth): edge midpoints at mid-depth (turn tests)'),
    ('traces.csv', 'geometry', 'Geom2.java', ['Build.java', 'common.py'],
     "geom2.csv's frame, map view: trace ends (upper-edge jump points, gap shares, bends)"),
    ('mech.csv', 'geometry', 'kagan_pairs.py', ['Build.java', 'reference_build.py'],
     'strike = DipDir - 90 (the right-hand rule assumed), dip, rake (deg): the strike-slip share w (|cos| / (|cos| + |sin|), cos^2 before 2026-12-22)'),
    ('kagan.csv', 'geometry', 'kagan_pairs.py', ['Build.java', 'common.py'],
     "deg; each subsection's double couple in its own local frame (north, east, down), compared as if in one"),
    ('contacts.csv', 'geometry', 'exact_geometry.py', ['Build.java', 'common.py'],
     "km, exact closest approach of the surfaces, in each pair's own azimuthal frame (touching, no indirect paths)"),
    ('edge_gaps.csv', 'geometry', 'exact_geometry.py', ['Build.java', 'common.py'],
     'km, as contacts.csv, edge by edge (junctions)'),
    ('trace_dist.csv', 'geometry', 'exact_geometry.py', ['Build.java', 'reference_build.py'],
     "km, map view, in each pair's azimuthal frame (jump distances: candidates, budget, P)"),
    ('stiff_', 'stiffness', 'Stiff.java (OpenSHA, Okada)', ['Build.java', 'common.py'],
     "MPa per m of source slip, per receiver patch: tau along the receiver's rake, sigma positive in compression; patch "
     'centres in one UTM zone (the traces\' centre), oriented to grid north (2026-12-15)'),
    ('prob_posterior.csv', 'run', 'calibration/empirical_posterior.py (the notebook)', ['common.py'],
     'the length scales (km, deg) and weights (Build: its argument 29)'),
    ('section_areas.csv', 'run', 'section_areas.py (the notebook)', ['common.py'],
     'km2 (Build: -Dareas, STRESS_SLIP area; the conserved P)'),
    # (2026-12-28: missing since the dip-slip cap, 2026-12-22; principles 1a flagged it on the D benchmark)
    ('ds_cap_exact_dist3.csv', 'run', 'exact_dist3.py (the notebook)', ['common.py'],
     "km, exact 3D closest approach of the two surfaces (exact_geometry.py's, in the first subsection's azimuthal frame), "
     "with near.csv's grid_km beside it, for near.csv's pairs (its order) whose (1 - w) times near.csv's distance lies just "
     'over DS_MAX_3D_KM; Build (-Ddscapexact) and the reference take it there, near.csv elsewhere (the dip-slip cap)'),
    ('exact3_all.csv', 'geometry', 'exact_all3.py (the notebook\'s step 1; its own cache 2026-12-28 to 12-29)', ['common.py', 'exact_all3.py'],
     "km, exact 3D closest approach of the two surfaces (exact_geometry.py's, in the first subsection's azimuthal frame) for "
     "every near.csv pair (its order), OpenSHA's grid_km beside it; read under LEAST_JUMPING_BY 'trace_or_3d' (Build's "
     '-Dfsexact, 2026-12-28), rounded to metres: 0 within MAPPING_TOL_KM, each jump\'s part of the 3D jump so far; as it '
     "is, the reach in 3D (JUMP_BUDGET_BY 'trace_or_3d', Build's -Dbudgetby, 2026-12-29)"),
]


# ---------------------------------------------------------------------------------------------------------- the sphere
def dest(lon, lat, az, d):
    la, lo, az, dd = np.radians(lat), np.radians(lon), np.radians(az), np.asarray(d, float) / RE
    la2 = np.arcsin(np.sin(la) * np.cos(dd) + np.cos(la) * np.sin(dd) * np.cos(az))
    lo2 = lo + np.arctan2(np.sin(az) * np.sin(dd) * np.cos(la), np.cos(dd) - np.sin(la) * np.sin(la2))
    return np.degrees(lo2), np.degrees(la2)


def bearing(lo1, la1, lo2, la2):
    """initial azimuth of the great circle from 1 to 2, deg from true north"""
    p1, p2 = np.radians(la1), np.radians(la2)
    dl = np.radians(np.asarray(lo2, float) - lo1)
    return np.degrees(np.arctan2(np.sin(dl) * np.cos(p2), np.cos(p1) * np.sin(p2) - np.sin(p1) * np.cos(p2) * np.cos(dl))) % 360


def gcd(lo1, la1, lo2, la2):
    p1, p2 = np.radians(la1), np.radians(la2)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(np.radians(np.asarray(lo2, float) - lo1) / 2) ** 2
    return 2 * RE * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def geom2_xy(lon, lat):
    """Geom2.java's frame: (horizontal distance from O) x (sin, cos) of the azimuth from O"""
    d, az = gcd(O[0], O[1], lon, lat), np.radians(bearing(O[0], O[1], lon, lat))
    return d * np.sin(az), d * np.cos(az)


def wrap(a):
    """to (-180, 180]"""
    a = (np.asarray(a, float) + 180.0) % 360.0 - 180.0
    return np.where(a == -180.0, 180.0, a)


def unit(lon, lat):
    lo, la = np.radians(lon), np.radians(lat)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], -1)


def lonlat(v):
    v = v / np.linalg.norm(v, axis=-1, keepdims=True)
    return np.degrees(np.arctan2(v[..., 1], v[..., 0])), np.degrees(np.arcsin(np.clip(v[..., 2], -1, 1)))


def rotation(axis, deg):
    """right-handed rotation about axis (a turn of -deg about the local vertical turns azimuths by +deg)"""
    k = np.asarray(axis, float) / np.linalg.norm(axis)
    a = math.radians(deg)
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + math.sin(a) * K + (1 - math.cos(a)) * K @ K


def enu(lon, lat):
    """local frames (rows: east, north, up) at each point, in Earth-centred coordinates"""
    lo, la = np.radians(lon), np.radians(lat)
    e = np.stack([-np.sin(lo), np.cos(lo), np.zeros_like(lo)], -1)
    n = np.stack([-np.sin(la) * np.cos(lo), -np.sin(la) * np.sin(lo), np.cos(la)], -1)
    return np.stack([e, n, unit(lon, lat)], -2)


def ang2(a, b):
    """angle between 2D vectors (rows), deg"""
    c = (a * b).sum(-1) / (np.linalg.norm(a, axis=-1) * np.linalg.norm(b, axis=-1))
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def ends(feats):
    c0 = np.array([f['geometry']['coordinates'][0][:2] for f in feats], float)
    c1 = np.array([f['geometry']['coordinates'][-1][:2] for f in feats], float)
    return c0, c1


# ------------------------------------------------------------------------------------------------------------ Java
def java(a, classes, mem='2g'):
    return ['java', f'-Xmx{mem}', '-cp', f'{a.jar}:{classes}']


def compile_classes(a):
    cls = os.path.join(a.tmp, 'classes')
    os.makedirs(cls, exist_ok=True)
    srcs = [os.path.join(SCRIPTS, 'java', f) for f in ('Geom.java', 'Geom2.java', 'Stiff.java', 'Build.java')]
    r = subprocess.run(['javac', '-nowarn', '-d', cls, '-cp', a.jar, '-sourcepath', '', '-implicit:none'] + srcs,
                       capture_output=True, text=True)
    if r.returncode:
        sys.exit('the Java code does not compile:\n' + r.stderr)
    return cls


FEATURE = dict(AseismicSlipFactor=0.0, CouplingCoeff=1.0, SlipRate=10.0, SubSectIndexDown=-1, SlipRateStdDev=1.0,
               Partition='CRUSTAL', Domain='0')


class Synth:
    """Synthetic fault sections: each fault a polyline in km (x east, y north) in its anchor's azimuthal equidistant
    frame (exact on the sphere: a turn about the anchor or a mirror through it is one on the sphere), cut into
    subsections of about SUB km; each subsection's DipDir 90 deg clockwise (the right-hand rule; anticlockwise with
    lefthand) from its direction at its midpoint."""

    def __init__(self):
        self.feats, self.npar = [], 0

    def _add(self, props, coords):
        i = len(self.feats)
        self.feats.append(dict(type='Feature', id=i, properties=dict(FaultID=i, **props, **FEATURE),
                               geometry=dict(type='LineString', coordinates=coords)))
        return i

    def fault(self, name, anchor, pts, dip, rake, low, up=0.0, lefthand=False):
        pts = np.asarray(pts, float)
        nodes = [pts[0]]
        for p, q in zip(pts[:-1], pts[1:]):
            k = max(1, int(round(np.hypot(*(q - p)) / SUB)))
            nodes += [p + (q - p) * t / k for t in range(1, k + 1)]
        nodes = np.array(nodes)
        lon, lat = dest(anchor[0], anchor[1], np.degrees(np.arctan2(nodes[:, 0], nodes[:, 1])), np.hypot(nodes[:, 0], nodes[:, 1]))
        pid, ids = self.npar, []
        self.npar += 1
        for k in range(len(nodes) - 1):
            L = float(gcd(lon[k], lat[k], lon[k + 1], lat[k + 1]))
            mlo, mla = dest(lon[k], lat[k], bearing(lon[k], lat[k], lon[k + 1], lat[k + 1]), L / 2)
            b = float(bearing(mlo, mla, lon[k + 1], lat[k + 1]))
            ids.append(self._add(dict(FaultName=f'{name}, Subsection {k}', DipDeg=float(dip), Rake=float(rake),
                                      LowDepth=float(low), UpDepth=float(up), DipDir=float((b + (-90 if lefthand else 90)) % 360),
                                      ParentID=pid, ParentName=name, SubSectIndex=k, SubSectIndexAlong=k),
                                 [[float(lon[k]), float(lat[k])], [float(lon[k + 1]), float(lat[k + 1])]]))
        return ids

    def pins(self, lo0, la0, lo1, la1):
        """two tiny faults at the model's corners, so that Stiff picks the run's UTM zone (the traces' centre)"""
        for k, (x, y) in enumerate(((lo0, la0), (lo1, la1))):
            self._add(dict(FaultName=f'pin {k}, Subsection 0', DipDeg=90.0, Rake=180.0, LowDepth=2.0, UpDepth=0.0, DipDir=90.0,
                           ParentID=self.npar, ParentName=f'pin {k}', SubSectIndex=0, SubSectIndexAlong=0),
                      [[x, y], [x, y + 0.01 * (1 if k == 0 else -1)]])
            self.npar += 1


def run_stiff(a, classes, feats, receivers, radius, tag):
    """Stiff on feats for the receivers (sources within radius km of each, centroids); {receiver: {source: (values, L)}}
    and its UTM line"""
    d = tempfile.mkdtemp(prefix=f'stiff_{tag}_', dir=a.tmp)
    gj = os.path.join(d, 'sections.geojson')
    json.dump(dict(type='FeatureCollection', features=feats), open(gj, 'w'))
    with open(os.path.join(d, 'near.csv'), 'w') as f:
        f.write('i,j,dist_km\n' + ''.join(f'{j},{j},0.0\n' for j in sorted(set(receivers))))
    r = subprocess.run(java(a, classes) + ['Stiff', gj, d, f'{radius:g}', str(a.threads), '100', tag],
                       capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(f'Stiff ({tag}) failed: ' + (r.stdout + r.stderr).strip()[-1500:])
    zl = [l for l in r.stdout.splitlines() if l.startswith('UTM zone')]
    return read_stiffness(d), (zl[0] if zl else 'no grid-north line in its output (the correction is gone?)')


def extent(st):
    fs = json.load(open(st['fault_sections']))['features']
    lon = [p[0] for f in fs for p in f['geometry']['coordinates']]
    lat = [p[1] for f in fs for p in f['geometry']['coordinates']]
    return min(lon), min(lat), max(lon), max(lat)


# ======================================================================================== 1. shared inputs, conventions
def part1(a, st, classes, ctx, say, flags, notes):
    feats = json.load(open(st['fault_sections']))['features']
    ctx['feats'] = feats
    W = st['work']
    # ---- a. the inventory
    say('  a. the inventory: each file Build reads (writer; frame and units)')
    src = {n: open(p).read() for n, p in (
        ('Build.java', os.path.join(SCRIPTS, 'java', 'Build.java')), ('Stiff.java', os.path.join(SCRIPTS, 'java', 'Stiff.java')),
        ('reference_build.py', os.path.join(HERE, 'reference_build.py')), ('common.py', os.path.join(HERE, 'common.py')),
        ('kagan_pairs.py', os.path.join(SCRIPTS, 'kagan_pairs.py')), ('exact_geometry.py', os.path.join(SCRIPTS, 'exact_geometry.py')),
        ('exact_all3.py', os.path.join(SCRIPTS, 'exact_all3.py')))}
    names = {e[0] for e in INVENTORY}
    for f, cache, writer, readers, frame in INVENTORY:
        say(f'     {f + ("*.bin" if f == "stiff_" else ""):<19} {cache:<9} {writer}; {frame}')
        stale = [r for r in readers if f not in src[r]]
        if stale:
            flags.append(f'1a: the inventory lists {f} as read by {", ".join(stale)}, which no longer mention it (update INVENTORY)')
    opened = set(re.findall(r'dir\+"/([\w.]+)"', src['Build.java'])) | set(re.findall(r"'(\w+\.csv)'", src['reference_build.py'] + src['common.py']))
    opened -= {'section_widths.csv', 'prob_nodes.csv'}   # (the retired width rule's; the conserved P's nodes: run files)
    missing = sorted(opened - names)
    gfiles = json.load(open(os.path.join(W, 'cache.json'))).get('files', [])
    missing += sorted(set(gfiles) - names - set(missing))
    say(f'     files Build or the reference opens, and the geometry cache holds: {len(opened | set(gfiles))}; '
        f'not in the inventory: {missing or "none"}')
    if missing:
        flags.append(f'1a: shared inputs not in the inventory (their frame and units unrecorded): {missing}')
    # ---- b. Stiff's constants and the stiffness cache's statement of them
    stiff_src, build_src = src['Stiff.java'], src['Build.java']
    m = re.search(r'new SubSectStiffnessCalculator\(s, ([\d.]+)d, ([\deE.+-]+), ([\deE.+-]+), ([\d.]+), PatchAlignment\.(\w+), ([\d.]+)d\)', stiff_src)
    nm_b = re.search(r'static int n, NM = (\d+)', build_src)
    if not (m and nm_b):
        flags.append('1b: could not read Stiff.java\'s or Build.java\'s constants (update principles.py)')
        return
    patch, lam, mu, _, align, _ = m.groups()
    ctx['consts'] = (patch, lam, mu, nm_b)
    capped = 'writeByte(0)' not in stiff_src or 'Math.min(cp' in stiff_src
    say(f'  b. Stiff.java: {float(patch):g} km patches ({align}), lambda {float(lam):g} MPa, mu {float(mu):g} MPa, '
        f'{"a cap in the code" if capped else "raw tau and sigma sums, no cap"}; Build\'s friction grid 0..{(int(nm_b.group(1)) - 1) / 100:g}')
    if capped:
        flags.append('1b: Stiff.java looks to cap patch pairs again; the checks and Build assume raw sums (update them)')
    if float(lam) != MU or float(mu) != MU:
        flags.append(f'1b: Stiff\'s Lame constants are not {MU:g} MPa (part 4\'s known answers assume them)')
    cj = json.load(open(os.path.join(st['stiff'], 'cache.json')))
    stated = cj.get('fixed_in_code', '')
    want = [f'{float(patch):g} km patches', f'lambda = mu = {float(lam) / 1000:g} GPa' if lam == mu else 'lambda', 'no cap']
    miss = [w for w in want if w not in stated]
    say(f'     the stiffness cache states: "{stated}"' + (f'; missing: {miss}' if miss else ': matches Stiff.java'))
    if miss:
        flags.append(f'1b: the stiffness cache\'s statement of Stiff\'s constants does not match Stiff.java: {miss}')
    # ---- c. the run's settings
    k, fr = st['raw']['knobs'], st['raw']['fixed_rules']
    gc = json.load(open(os.path.join(W, 'cache.json')))
    dist = st['dist']
    old_reach = fr.get('SELECTALL') and fr.get('DIST_KM') != 'TOTAL_JUMP_KM'
    checks = [('DIST_KM >= TOTAL_JUMP_KM (selectall, 2026-12-10 to 12-14)', dist >= k.get('TOTAL_JUMP_KM')) if old_reach else
              ('DIST_KM = TOTAL_JUMP_KM', dist == k.get('TOTAL_JUMP_KM')),
              (f'NEAR_KM ({gc["near_km"]:g}) >= DIST_KM', gc['near_km'] >= dist),
              (f'FRICTION_MAX ({fr["FRICTION_MAX"]}) <= {(int(nm_b.group(1)) - 1) / 100:g}', fr['FRICTION_MAX'] <= (int(nm_b.group(1)) - 1) / 100),
              ('FRICTION_TAPER_FROM below FRICTION_MAX', not fr.get('FRICTION_TAPER_FROM') or fr['FRICTION_TAPER_FROM'] < fr['FRICTION_MAX'])]
    for name, ok in checks:
        if not ok:
            flags.append(f'1c: setting check failed: {name}')
    say('  c. settings: ' + ', '.join(f'{n} {"ok" if ok else "FAILS"}' for n, ok in checks))
    # ---- d. coverage
    near = pd.read_csv(os.path.join(W, 'near.csv'))
    ctx['near'] = near
    nd = near[near.dist_km <= dist]
    need = set(nd.i) | set(nd.j)
    if st['landing'] == 'minimum':
        par = pd.read_csv(os.path.join(W, 'geom2.csv')).parent.values
        need |= {x + o for x in list(need) for o in range(-(st['minper'] - 1), st['minper'])
                 if 0 <= x + o < len(par) and par[x + o] == par[x]}
    have = {int(x) for x in open(os.path.join(st['stiff'], 'receivers.txt')).read().split()}
    say(f'  d. stiffness receivers: {len(need):,} needed (within DIST_KM of another fault in 3D'
        + (', and the MIN_PER_FAULT receivers along each landing\'s fault' if st['landing'] == 'minimum' else '') + f'), {len(need - have)} missing')
    if need - have:
        flags.append(f'1d: {len(need - have)} candidate landing subsections have no stiffness (Build would fail them)')
    kg = pd.read_csv(os.path.join(W, 'kagan.csv'))
    ctx['kagan'] = kg
    kp = set(zip(kg.i, kg.j)) | set(zip(kg.j, kg.i))
    nmiss = sum(1 for x in zip(near.i, near.j) if x not in kp)
    say(f'     Kagan angles: {len(near):,} subsection pairs within NEAR_KM, {nmiss} missing from kagan.csv')
    if nmiss:
        flags.append(f'1d: {nmiss} subsection pairs within NEAR_KM have no Kagan angle (Build stops on one)')
    # ---- e. frames
    c0, c1 = ends(feats)
    n = len(feats)
    tr = pd.read_csv(os.path.join(W, 'traces.csv')).sort_values('id')
    T0, T1 = tr[['x0', 'y0']].values, tr[['x1', 'y1']].values
    x0, y0 = geom2_xy(c0[:, 0], c0[:, 1])
    x1, y1 = geom2_xy(c1[:, 0], c1[:, 1])
    dev = max(np.abs(T0 - np.c_[x0, y0]).max(), np.abs(T1 - np.c_[x1, y1]).max())
    say(f'  e. traces.csv against Geom2\'s frame recomputed here (azimuthal equidistant about {abs(O[1])}S {O[0]}E): '
        f'largest difference {dev * 1000:.2f} m')
    if dev > 0.001:
        flags.append(f'1e: traces.csv departs by {dev * 1000:.0f} m from the frame Geom2.java states (its frame is not what Build assumes)')
    L_frame = np.hypot(*(T1 - T0).T)
    L_sph = gcd(c0[:, 0], c0[:, 1], c1[:, 0], c1[:, 1])
    lerr = np.abs(L_frame / L_sph - 1)
    # turns between consecutive subsections of a fault: in the frame, and on the sphere (bearings at the shared point)
    par = np.array([f['properties']['ParentID'] for f in feats])
    cons = np.where(par[:-1] == par[1:])[0]
    t_frame = ang2(T1[cons] - T0[cons], T1[cons + 1] - T0[cons + 1])
    fin = (bearing(c1[cons, 0], c1[cons, 1], c0[cons, 0], c0[cons, 1]) + 180) % 360
    ini = bearing(c0[cons + 1, 0], c0[cons + 1, 1], c1[cons + 1, 0], c1[cons + 1, 1])
    t_sph = np.abs(wrap(ini - fin))
    terr = np.abs(t_frame - t_sph)
    # jump vectors: from a subsection's end to either end of another within 15 km on the traces, against its direction
    td = pd.read_csv(os.path.join(W, 'trace_dist.csv'))
    ctx['trace_dist'] = td
    q = td[td.trace_km <= 15.0]
    I = np.r_[q.i.values, q.j.values, q.i.values, q.j.values]
    J = np.r_[q.j.values, q.i.values, q.j.values, q.i.values]
    E = np.r_[np.zeros(2 * len(q), int), np.ones(2 * len(q), int)]
    P_frame = np.where(E[:, None] == 0, T0[J], T1[J])
    P_ll = np.where(E[:, None] == 0, c0[J], c1[J])
    far = np.hypot(*(P_frame - T1[I]).T) > 0.5
    I, P_frame, P_ll = I[far], P_frame[far], P_ll[far]
    j_frame = ang2(T1[I] - T0[I], P_frame - T1[I])
    fin = (bearing(c1[I, 0], c1[I, 1], c0[I, 0], c0[I, 1]) + 180) % 360
    j_sph = np.abs(wrap(bearing(c1[I, 0], c1[I, 1], P_ll[:, 0], P_ll[:, 1]) - fin))
    jerr = np.abs(j_frame - j_sph)
    say(f'     Geom2\'s frame against the sphere, over the fault model ({n:,} subsections): trace lengths within '
        f'{lerr.max():.3%} (median {np.median(lerr):.4%}); turns between consecutive subsections within {terr.max():.3f} deg; '
        f'jump vectors\' angles to the direction of travel ({len(jerr):,}, ends within 15 km on the traces) within {jerr.max():.3f} deg')
    if lerr.max() > FRAME_LENGTH_TOL or max(terr.max(), jerr.max()) > FRAME_ANGLE_TOL:
        flags.append(f'1e: Geom2\'s frame distorts lengths by up to {lerr.max():.2%} or angles by up to '
                     f'{max(terr.max(), jerr.max()):.2f} deg over the fault model (over {FRAME_LENGTH_TOL:.1%} / {FRAME_ANGLE_TOL} deg)')
    ctx['frame_angle_err'] = max(terr.max(), jerr.max())
    nlo, nla = dest(c0[:, 0], c0[:, 1], 0.0, 1.0)
    nx, ny = geom2_xy(nlo, nla)
    conv = np.degrees(np.arctan2(nx - x0, ny - y0))
    bad_fx = [r for r in ('Build.java', 'reference_build.py') if re.search(r'["\']f[xy]["\']|\bfx\b\s*=', src[r])]
    say(f'     the frame\'s north against true north: up to {np.abs(conv).max():.2f} deg over the model; '
        f'geom.csv\'s true-north fx, fy read by: {bad_fx or "nothing"}')
    if bad_fx:
        flags.append(f'1e: {bad_fx} read geom.csv\'s fx, fy (true north) while their other directions are in Geom2\'s '
                     f'frame: mixed frames, off by up to {np.abs(conv).max():.1f} deg')
    else:
        notes.append(f'1e: geom.csv\'s fx, fy are azimuths from true north, while every direction Build uses is in '
                     f'Geom2\'s frame, whose north departs from true north by up to {np.abs(conv).max():.1f} deg over the model. '
                     'Nothing reads fx, fy; a future reader must not mix them with geom2.csv or traces.csv (the 2026-12-15 kind of error).')
    mlo = 0.5 * (c0[:, 0] + c1[:, 0])
    mla = 0.5 * (c0[:, 1] + c1[:, 1])
    zone = int((171.0 + 180) // 6) + 1
    cm = -183 + 6 * zone
    k_utm = 0.9996 * (1 + (np.radians(mlo - cm) * np.cos(np.radians(mla))) ** 2 / 2)
    say(f'     Stiff\'s UTM zone (zone {zone}, central meridian {cm}E, if the traces\' centre is in it): scale factor '
        f'{k_utm.min():.5f} to {k_utm.max():.5f} over the model (distances between patches that much long or short; '
        'left as it is, Stiff.java)')
    # Kagan angles: each mechanism in its own local frame, compared as if the frames were one
    kk = kg.merge(td, on=['i', 'j'])
    kk = kk[kk.trace_km <= dist]
    Fi, Fj = enu(mlo[kk.i.values], mla[kk.i.values]), enu(mlo[kk.j.values], mla[kk.j.values])
    Rr = np.einsum('nab,ncb->nac', Fj, Fi)
    rot = np.degrees(np.arccos(np.clip((np.trace(Rr, axis1=1, axis2=2) - 1) / 2, -1, 1)))
    flip = int((np.abs(kk.kagan_deg.values - st['kagan']) <= rot).sum()) if st['kagan'] < 180 else 0
    say(f'     kagan_pairs.py\'s local frames: over the {len(kk):,} pairs within the budget ({dist:g} km on the traces) the two '
        f'frames differ by up to {rot.max():.2f} deg (median {np.median(rot):.2f}); a Kagan angle can be off by at most that. '
        f'Pairs whose angle lies within it of MAX_KAGAN_DEG {st["kagan"]:g}: {flip:,}')
    if flip:
        notes.append(f'1e: kagan_pairs.py compares two subsections\' mechanisms each in its own local frame, as if one; between '
                     f'pairs up to {dist:g} km apart the frames differ by up to {rot.max():.2f} deg, and {flip:,} of the '
                     f'{len(kk):,} pairs within the budget lie that close to MAX_KAGAN_DEG {st["kagan"]:g} (the angle in one '
                     'Earth-centred frame could fall on the other side of it)')
    # ---- f. the fault model's conventions
    az = bearing(c0[:, 0], c0[:, 1], c1[:, 0], c1[:, 1])
    dd = np.array([f['properties']['DipDir'] for f in feats], float)
    dip = np.array([f['properties']['DipDeg'] for f in feats], float)
    rake = np.array([f['properties']['Rake'] for f in feats], float)
    off = wrap(dd - (az + 90))
    left = np.abs(off) > 90
    skew = (np.abs(off) > 30) & ~left
    vert = dip >= 89.999
    say(f'  f. right-hand rule (DipDir 90 deg clockwise from the trace\'s first-to-last direction): {int((~left & ~skew).sum()):,} '
        f'of {n:,} subsections within 30 deg; {int(skew.sum())} 30-90 deg off; {int(left.sum())} left-hand '
        f'({int((left & vert).sum())} of them vertical); |offset| median {np.median(np.abs(off)):.1f} deg, 99th percentile '
        f'{np.percentile(np.abs(off), 99):.1f}')
    ctx['lefthand'] = int((left & ~vert).sum())
    # OpenSHA's SubSectStiffnessCalculator.buildPatch gives each patch the strike of the surface along the trace (in the
    # order of its points) and dips it to the right of that; only the patch centre honours DipDir. Stiff turns the patches
    # that dip away from DipDir (2026-12-21); 2b checks the stresses.
    turned = 'getDipDirection' in open(os.path.join(SCRIPTS, 'java', 'Stiff.java')).read()
    ctx['stiff_turns'] = turned
    if (left & ~vert).any():
        txt = (f'1f: {int((left & ~vert).sum())} dipping subsections ({len(set(par[left & ~vert]))} fault sections) have left-hand '
               'traces (DipDir anticlockwise from the trace\'s direction; the geojson allows it, DipDir as the CFM gives it). '
               'kagan_pairs.py, exact_geometry.py and OpenSHA\'s surfaces read DipDir; OpenSHA\'s stiffness patches dip to the '
               'trace\'s right')
        if turned:
            notes.append(txt + ', and Stiff turns those that dip away from DipDir (2026-12-21; 2b checks the stresses)')
        else:
            flags.append(txt + ', and Stiff.java does not turn them: Stiff\'s stresses on and from them are those of patches '
                         'dipping the other way')
    if (left & vert & (np.abs(np.sin(np.radians(rake))) > 0.01)).any():
        notes.append(f'1f: {int((left & vert & (np.abs(np.sin(np.radians(rake))) > 0.01)).sum())} vertical oblique subsections '
                     'have left-hand traces: their rake counts from DipDir - 90 (the CFM\'s), its vertical part on DipDir\'s side'
                     + ('' if turned else '; OpenSHA\'s patches put it on the trace\'s right (Stiff does not turn them)'))
    gp = pd.DataFrame(dict(par=par, dip=dip, rake=rake, dd=dd)).groupby('par').agg(lambda x: x.nunique())
    multi = gp[(gp.dip > 1) | (gp.rake > 1)]
    say(f'     one dip and rake per fault section: {len(gp) - len(multi)} of {len(gp)}; fault sections whose DipDir '
        f'varies along them: {int((gp.dd > 1).sum())}')
    if len(multi):
        flags.append(f'1f: {len(multi)} fault sections have more than one dip or rake (Build takes the Kagan angle within a fault as 0)')
    idx = np.array([f['properties'].get('SubSectIndex', -1) for f in feats])
    order_bad = [i for i in range(n - 1) if par[i] == par[i + 1] and idx[i + 1] != idx[i] + 1]
    blocks = [p for i, p in enumerate(par) if i == 0 or par[i - 1] != p]
    split = len(blocks) - len(set(blocks))
    gapm = gcd(c1[cons, 0], c1[cons, 1], c0[cons + 1, 0], c0[cons + 1, 1]) * 1000
    fid_bad = sum(f['properties']['FaultID'] != i for i, f in enumerate(feats))
    say(f'     subsections in order: FaultID = position {"everywhere" if not fid_bad else f"not for {fid_bad}"}; fault sections '
        f'in one block each {"yes" if not split else f"no ({split} split)"}; SubSectIndex in steps of 1 '
        f'{"yes" if not order_bad else f"no ({len(order_bad)})"}; consecutive subsections meet within {gapm.max():.2f} m')
    if fid_bad or split or order_bad or gapm.max() > 1.0:
        flags.append('1f: the subsections are not in order along their faults, meeting end to end (Build\'s travel along a '
                     'fault, MIN_PER_FAULT\'s receivers and the reference all assume it)')
    g = pd.read_csv(os.path.join(W, 'geom.csv'))
    mech = pd.read_csv(os.path.join(W, 'mech.csv')).sort_values('id')
    d_os = max(np.abs(g.dip.values - dip).max(), np.abs(wrap(g.rake.values - rake)).max())
    d_mech = max(np.abs(wrap(mech.strike.values - (dd - 90))).max(), np.abs(mech.dip.values - dip).max(),
                 np.abs(wrap(mech.rake.values - rake)).max())
    say(f'     OpenSHA\'s dip and rake (geom.csv) against the geojson\'s: within {d_os:.3f} deg; mech.csv\'s strike, dip and '
        f'rake: within {d_mech:.3f} deg')
    if d_os > 0.05 or d_mech > 0.01:
        flags.append(f'1f: OpenSHA (geom.csv, {d_os:.2f} deg) or kagan_pairs.py (mech.csv, {d_mech:.2f} deg) reads the '
                     'mechanisms differently from the geojson')
    up = np.array([f['properties']['UpDepth'] for f in feats], float)
    say(f'     upper depths: {int((up == 0).sum()):,} of {n:,} at 0 (the upper-edge jump points read the upper edges from the traces)')
    if (up != 0).any() and st['jump_points'] == 'upper_edge_ends':
        flags.append(f'1f: {int((up != 0).sum())} subsections have an upper depth below 0 under JUMP_POINTS upper_edge_ends')


# ============================================================================================ 2. stresses' invariance
def part_position(a, st, classes, ctx, say, flags, notes):
    """(audit part E, 2026-12-15) three synthetic pairs at nine places over the model"""
    lo0, la0, lo1, la1 = extent(st)
    pairs = [('2 km collinear gap', 2.0, 0.0), ('1 km releasing step', 0.0, -1.0), ('3 km restraining step, 2 km gap', 2.0, 3.0)]
    spots = [(lo0 + fx * (lo1 - lo0), la0 + fy * (la1 - la0)) for fx in (0.1, 0.5, 0.9) for fy in (0.1, 0.5, 0.9)]
    feats, cfg = [], []

    def fault(lon0, lat0, pts, name):
        pid = len(cfg) * 2 + (1 if name.endswith('receiver') else 0)
        ids = []
        for k in range(len(pts) - 1):
            (x0, y0), (x1, y1) = pts[k], pts[k + 1]
            ll = lambda x, y: [lon0 + x / (111.32 * math.cos(math.radians(lat0))), lat0 + y / 111.32]
            az = math.degrees(math.atan2(x1 - x0, y1 - y0)) % 360
            i = len(feats)
            feats.append(dict(type='Feature', id=i, properties=dict(
                FaultID=i, FaultName=f'{name}, Subsection {k}', DipDeg=90.0, Rake=180.0, LowDepth=20.0, UpDepth=0.0,
                DipDir=(az + 90) % 360, ParentID=pid, ParentName=name, SubSectIndex=k, SubSectIndexAlong=k, **FEATURE),
                geometry=dict(type='LineString', coordinates=[ll(x0, y0), ll(x1, y1)])))
            ids.append(i)
        return ids
    for name, x0, w in pairs:
        for lo, la in spots:
            src = fault(lo, la, [(-10.0 * (8 - k), 0.0) for k in range(9)], f'{name} at {lo:.1f} {la:.1f}, source')
            rec = fault(lo, la, [(x0 + 10.0 * k, w) for k in range(5)], f'{name} at {lo:.1f} {la:.1f}, receiver')
            cfg.append(dict(name=name, src=src, rec=rec))
    sy = Synth()
    sy.feats, sy.npar = feats, 2 * len(cfg)
    sy.pins(lo0, la0, lo1, la1)
    t0 = time.time()
    S, zl = run_stiff(a, classes, sy.feats, [j for c in cfg for j in c['rec']], 200, 'pos')
    say(f'  a. position (audit E): Stiff on {len(cfg)} synthetic pairs ({len(spots)} places in lon {lo0:.2f}..{lo1:.2f}, '
        f'lat {la0:.2f}..{la1:.2f}): {time.time() - t0:.0f} s; {zl}')
    worst = 0.0
    for name, _, _ in pairs:
        A = np.array([[pooled_median(S, j, c['src'], 101) for j in c['rec']] for c in cfg if c['name'] == name])
        ref = np.median(A, axis=0)
        dev = float(np.abs(A - ref).max() / np.abs(ref).max())
        worst = max(worst, dev)
        say(f'     {name}: best landing {A.max(1).min():.3f} to {A.max(1).max():.3f} per m over the {len(A)} places; '
            f'largest departure {dev:.1%} of the largest score')
    if worst > POSITION_TOL:
        flags.append(f'2a: the same pair of faults gets stresses differing by up to {worst:.0%} with where it lies in the '
                     f'model (over {POSITION_TOL:.0%}): a projection problem in Stiff (its grid-north correction, 2026-12-15)')


def pair_specs():
    """part 2b's pairs (km, the anchor's frame; each fault: pts, dip, rake, low), and part 4's restraining step"""
    v = lambda pts: dict(pts=pts, dip=90.0, rake=180.0, low=11.98)
    src = [(-3 * SUB, 0.0), (0.0, 0.0)]
    h = math.radians(65)
    return [
        ('A', 'strike-slip, 2 km collinear gap', v(src), v([(2.0, 0.0), (2.0 + 2 * SUB, 0.0)])),
        ('B', 'strike-slip, 1 km releasing step', v(src), v([(0.0, -1.0), (2 * SUB, -1.0)])),
        ('C', 'thrust (dip 30), 2 km gap along strike', dict(pts=src, dip=30.0, rake=90.0, low=9.98),
         dict(pts=[(2.0, 0.0), (2.0 + 2 * SUB, 0.0)], dip=30.0, rake=90.0, low=9.98)),
        ('D', 'oblique pair at 25 deg (dip 60 rake 135; dip 45 rake 60, 4 km ahead, 3 km aside)',
         dict(pts=src, dip=60.0, rake=135.0, low=11.98 * math.sin(math.radians(60))),
         dict(pts=[(4.0, 3.0), (4.0 + 2 * SUB * math.sin(h), 3.0 + 2 * SUB * math.cos(h))], dip=45.0, rake=60.0,
              low=11.98 * math.sin(math.radians(45)))),
    ]


def turned(f, th):
    c, s = math.cos(math.radians(th)), math.sin(math.radians(th))
    return dict(f, pts=[(x * c + y * s, -x * s + y * c) for x, y in f['pts']])


def mirrored(f):
    return dict(f, pts=[(-x, y) for x, y in reversed(f['pts'])], rake=float(wrap(180.0 - f['rake'])))


def redescribed(f):
    return dict(f, pts=list(reversed(f['pts'])), rake=float(wrap(-f['rake'])))


def lefthanded(f):
    return dict(f, pts=list(reversed(f['pts'])), lefthand=True)


def receiver_arrays(S, rec, src):
    Ts, Ss = [], []
    for j in rec:
        T, Sg = sums(S[j], src)
        Ts.append(T)
        Ss.append(Sg)
    return np.concatenate(Ts), np.concatenate(Ss)


def part2(a, st, classes, ctx, say, flags, notes):
    part_position(a, st, classes, ctx, say, flags, notes)
    lo0, la0, lo1, la1 = extent(st)
    anchor = (lo0 + 0.85 * (lo1 - lo0), la0 + 0.8 * (la1 - la0))
    sy = Synth()
    inst, recs = {}, []
    for key, name, s, r in pair_specs():
        vs = [('as built', lambda f: f)] + [(f'turned {th}', (lambda th: lambda f: turned(f, th))(th)) for th in (40, 125, 210, 300)]
        vs.append(('mirrored', mirrored))
        if s['dip'] == 90 and r['dip'] == 90:
            vs.append(('re-described', redescribed))
        if s['dip'] < 90 and r['dip'] < 90:
            vs.append(('left-hand traces', lefthanded))
        for vname, fn in vs:
            si = sy.fault(f'{key} {vname} source', anchor, **fn(s))
            ri = sy.fault(f'{key} {vname} receiver', anchor, **fn(r))
            inst[(key, vname)] = dict(src=si, rec=ri)
            recs += ri + (si if vname == 'as built' and key in 'BCD' else [])
    s = dict(pair_specs()[1][2])
    si = sy.fault('Br source', anchor, **s)
    ri = sy.fault('Br receiver', anchor, **dict(s, pts=[(0.0, 1.0), (2 * SUB, 1.0)]))
    inst[('Br', 'as built')] = dict(src=si, rec=ri)
    recs += ri
    sy.pins(lo0, la0, lo1, la1)
    t0 = time.time()
    S, zl = run_stiff(a, classes, sy.feats, recs, 100, 'inv')
    ctx['S2'], ctx['inst2'] = S, inst
    say(f'  b. Stiff on {len(inst)} synthetic pairs at {anchor[0]:.2f}E {abs(anchor[1]):.2f}S: {time.time() - t0:.0f} s; {zl}')
    say('     the receiver\'s patches\' tau and sigma (sorted) against the pair as built, largest difference as a share of its '
        'largest stress:')
    worst = 0.0
    for key, name, _, _ in pair_specs():
        base = receiver_arrays(S, inst[(key, 'as built')]['rec'], inst[(key, 'as built')]['src'])
        scale = max(np.abs(base[0]).max(), np.abs(base[1]).max())
        row = []
        for (k2, vname), d in inst.items():
            if k2 != key or vname == 'as built':
                continue
            T, Sg = receiver_arrays(S, d['rec'], d['src'])
            if len(T) != len(base[0]):
                flags.append(f'2b: {name}, {vname}: {len(T)} receiver patches against {len(base[0])} as built (the patches depend on the description)')
                row.append(f'{vname} {len(T)} patches')
                continue
            dev = max(np.abs(np.sort(T) - np.sort(base[0])).max(), np.abs(np.sort(Sg) - np.sort(base[1])).max()) / scale
            worst = max(worst, dev) if vname != 'left-hand traces' else worst
            row.append(f'{vname} {dev:.2%}')
            if vname == 'left-hand traces' and dev > INVARIANCE_TOL:
                (flags if ctx.get('lefthand') else notes).append(
                    f'2b: {name}: given a left-hand trace (the same plane, DipDir and rake kept), Stiff\'s stresses change by '
                    f'{dev:.0%}: OpenSHA orients each stiffness patch by its trace\'s direction (dipping to its right), not by DipDir, '
                    'so a left-hand trace\'s patches are mirrored about their centres and the rake applied to the mirrored plane '
                    + ('(Stiff.java\'s turn of such patches, 2026-12-21, is not working)' if ctx.get('stiff_turns') else
                       '(Stiff.java does not turn them: OpenSHA\'s SubSectStiffnessCalculator.buildPatch dips each patch to the right of the trace)')
                    + (f', and the fault model has {ctx["lefthand"]} dipping left-hand subsections' if ctx.get('lefthand')
                       else '; the fault model has no dipping left-hand subsections (1f), so nothing is affected now'))
        say(f'     {key} {name} ({len(base[0])} patches, largest |stress| {scale:.3f} MPa per m): ' + '; '.join(row))
    if worst > INVARIANCE_TOL:
        flags.append(f'2b: turning, mirroring or re-describing a pair changes Stiff\'s stresses by up to {worst:.1%} (over '
                     f'{INVARIANCE_TOL:.0%}): an orientation or sign convention is wrong')
    elif worst > 0.005:
        notes.append(f'2b: turning a pair moves Stiff\'s stresses by up to {worst:.1%} (mirroring and re-describing it, which keep '
                     'its orientation, by 0.1% at most). OpenSHA places each subsection on a sphere and projects it with the WGS84 '
                     'ellipsoid\'s UTM (distances between subsections ~0.27% long east-west and ~0.12% short north-south at 41.5S, '
                     'the same at the central meridian), then lays its patches out in exact metres: the geometry is stretched '
                     'with direction, which moves near-field stresses by a few percent (2026-12-21)')
    say('  c. reciprocity (Betti): sum over B\'s patches of tau from unit slip on A, against the same with A and B swapped')
    for key in 'BCD':
        d = inst[(key, 'as built')]
        ab = receiver_arrays(S, d['rec'], d['src'])[0].sum()
        ba = receiver_arrays(S, d['src'], d['rec'])[0].sum()
        dev = abs(ab - ba) / max(abs(ab), abs(ba))
        say(f'     {key}: {ab:.4f} against {ba:.4f} MPa per m x patches ({dev:.2%})')
        if dev > RECIPROCITY_TOL:
            flags.append(f'2c: pair {key} is not reciprocal ({ab:.3f} against {ba:.3f}, {dev:.0%}): tau or the slip vectors '
                         'are not resolved alike for source and receiver')


# ======================================================================================== 3. geometry and Build
def subset_features(st, name):
    fs = json.load(open(st['fault_sections']))['features']
    P = {int(x) for x in open(os.path.join(SCRIPTS, 'subsets', f'subset_{name}.txt')).read().split()}
    sel = [copy.deepcopy(f) for f in fs if f['properties']['ParentID'] in P]
    real = np.array([f['properties']['FaultID'] for f in sel])
    for k, f in enumerate(sel):
        f['id'] = k
        f['properties']['FaultID'] = k
    return sel, real


def relabel(feats):
    """fault sections in reverse order, new ParentIDs; back[new id] = old id"""
    blocks = []
    for f in feats:
        if not blocks or blocks[-1][0]['properties']['ParentID'] != f['properties']['ParentID']:
            blocks.append([])
        blocks[-1].append(f)
    out, back = [], []
    for rank, blk in enumerate(reversed(blocks)):
        for f in blk:
            g = copy.deepcopy(f)
            k = len(out)
            g['id'] = k
            g['properties'].update(FaultID=k, ParentID=9000 + 7 * rank)
            out.append(g)
            back.append(f['properties']['FaultID'])
    return out, np.array(back)


def rotate(feats, R):
    """every trace point turned by R on the sphere; each subsection's DipDir turned with it at the trace's midpoint"""
    out = copy.deepcopy(feats)
    for f in out:
        c = np.array(f['geometry']['coordinates'], float)
        lo, la = lonlat(unit(c[:, 0], c[:, 1]) @ R.T)
        mid = unit(c[0, 0], c[0, 1]) + unit(c[-1, 0], c[-1, 1])
        mlo, mla = lonlat(mid)
        qlo, qla = dest(mlo, mla, f['properties']['DipDir'], 1.0)
        m2, q2 = lonlat(mid @ R.T), lonlat(unit(qlo, qla) @ R.T)
        f['properties']['DipDir'] = float(round(float(bearing(m2[0], m2[1], q2[0], q2[1])), 6))
        f['geometry']['coordinates'] = [[float(x), float(y)] + list(p[2:]) for x, y, p in zip(lo, la, f['geometry']['coordinates'])]
    return out


def pipeline(a, classes, feats, tag, near_km, radius, dist):
    d = tempfile.mkdtemp(prefix=f'geom_{tag}_', dir=a.tmp)
    gj = os.path.join(d, 'sections.geojson')
    json.dump(dict(type='FeatureCollection', features=feats), open(gj, 'w'))
    sys.path.insert(0, SCRIPTS)
    from exact_all3 import reach_needed   # (2026-12-29) as the notebook: OpenSHA's pairs that far, then cut by exact distance
    for cmd, what in ((java(a, classes) + ['Geom', gj, d, f'{reach_needed(gj, near_km):g}'], 'Geom'), (java(a, classes) + ['Geom2', gj, d], 'Geom2'),
                      ([PY, os.path.join(SCRIPTS, 'kagan_pairs.py'), gj, d], 'kagan_pairs.py'),
                      ([PY, os.path.join(SCRIPTS, 'exact_geometry.py'), gj, d], 'exact_geometry.py'),
                      ([PY, os.path.join(SCRIPTS, 'exact_all3.py'), gj, d, f'{near_km:g}', str(a.threads)], 'exact_all3.py'),
                      (java(a, classes) + ['Stiff', gj, d, f'{radius:g}', str(a.threads), f'{dist:g}', 'p'], 'Stiff')):
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError(f'{tag}: {what} failed: ' + (r.stdout + r.stderr).strip()[-1500:])
        if what == 'Geom':   # (2026-12-29) its log, as the notebook keeps it: exact_all3.py reads Geom's reach there
            open(os.path.join(d, 'geom.log'), 'w').write(r.stdout)
    return d


def tables(d, stiff_dir, idmap, n):
    """the caches' intrinsic quantities, keyed by the subset's own ids: idmap[cache id] = subset id (-1: not in it)"""
    m = lambda x: idmap[np.asarray(x, int)]
    out = {}
    for name, col in (('near.csv', 'dist_km'), ('trace_dist.csv', 'trace_km'), ('contacts.csv', 'dist_km'), ('kagan.csv', 'kagan_deg')):
        t = pd.read_csv(os.path.join(d, name))
        i, j = m(t.i), m(t.j)
        ok = (i >= 0) & (j >= 0)
        out[name] = {frozenset((a_, b_)): v for a_, b_, v in zip(i[ok], j[ok], t[col].values[ok])}
    t = pd.read_csv(os.path.join(d, 'edge_gaps.csv'))
    i, j = m(t.i), m(t.j)
    ok = (i >= 0) & (j >= 0)
    out['edge_gaps.csv'] = {frozenset(((a_, e1), (b_, e2))): v for a_, e1, b_, e2, v in
                            zip(i[ok], t.ei.values[ok], j[ok], t.ej.values[ok], t.gap_km.values[ok])}
    g = pd.read_csv(os.path.join(d, 'geom.csv'))
    g = g[m(g.id) >= 0]
    out['geom.csv'] = {int(m([x])[0]): (le, dp, rk, npch) for x, le, dp, rk, npch in zip(g.id, g.lenkm, g.dip, g.rake, g.npatch)}
    g2 = pd.read_csv(os.path.join(d, 'geom2.csv'))
    tr = pd.read_csv(os.path.join(d, 'traces.csv'))
    keep = m(g2.id) >= 0
    ids2 = m(g2.id[keep])
    Sx, Ex = np.zeros((n, 3)), np.zeros((n, 3))
    Sx[ids2], Ex[ids2] = g2[['sx', 'sy', 'sz']].values[keep], g2[['ex', 'ey', 'ez']].values[keep]
    keep = m(tr.id) >= 0
    idt = m(tr.id[keep])
    T0, T1 = np.zeros((n, 2)), np.zeros((n, 2))
    T0[idt], T1[idt] = tr[['x0', 'y0']].values[keep], tr[['x1', 'y1']].values[keep]
    out['frame'] = (Sx, Ex, T0, T1)
    if stiff_dir:
        ins = np.zeros(len(idmap), bool)
        ins[idmap >= 0] = True
        S = read_stiffness(stiff_dir, ins)
        out['stiff'] = {(int(m([j])[0]), int(m([i])[0])): pooled_median(S, j, [i], 101) for j in S for i in S[j]}
    return out


def compare_tables(A, B, pairs):
    """largest differences of B against A (the subset's own)"""
    res = {}
    for name in ('near.csv', 'trace_dist.csv', 'contacts.csv', 'edge_gaps.csv', 'kagan.csv'):
        a_, b_ = A[name], B[name]
        common = a_.keys() & b_.keys()
        res[name] = (max((abs(a_[k] - b_[k]) for k in common), default=0.0), len(a_.keys() - b_.keys()), len(b_.keys() - a_.keys()))
    ga, gb = A['geom.csv'], B['geom.csv']
    res['geom.csv'] = max(max(abs(x - y) for x, y in zip(ga[k], gb[k])) for k in ga)
    (Sa, Ea, Ta0, Ta1), (Sb, Eb, Tb0, Tb1) = A['frame'], B['frame']
    i, j = pairs[:, 0], pairs[:, 1]
    la, lb = np.linalg.norm(Ea - Sa, axis=1), np.linalg.norm(Eb - Sb, axis=1)
    ta, tb = np.linalg.norm(Ta1 - Ta0, axis=1), np.linalg.norm(Tb1 - Tb0, axis=1)
    ua, ub = Ea - Sa, Eb - Sb
    cosang = lambda u, v: np.degrees(np.arccos(np.clip((u * v).sum(1) / np.linalg.norm(u, axis=1) / np.linalg.norm(v, axis=1), -1, 1)))
    res['frame lengths'] = max(np.abs(la / lb - 1).max(), np.abs(ta / tb - 1).max())
    far = np.linalg.norm(Ta0[j] - Ta1[i], axis=1) > 0.5          # (a jump vector's direction needs some length)
    res['frame angles'] = max(np.abs(cosang(ua[i], ua[j]) - cosang(ub[i], ub[j])).max(),
                              np.abs(ang2(Ta1[i] - Ta0[i], Ta1[j] - Ta0[j]) - ang2(Tb1[i] - Tb0[i], Tb1[j] - Tb0[j])).max(),
                              np.abs(ang2(Ta1[i] - Ta0[i], Ta0[j] - Ta1[i]) - ang2(Tb1[i] - Tb0[i], Tb0[j] - Tb1[i]))[far].max())
    res['frame distances'] = max(np.abs(np.linalg.norm(Sa[j] - Ea[i], axis=1) - np.linalg.norm(Sb[j] - Eb[i], axis=1)).max(),
                                 np.abs(np.linalg.norm(Ta0[j] - Ta1[i], axis=1) - np.linalg.norm(Tb0[j] - Tb1[i], axis=1)).max())
    if 'stiff' in A and 'stiff' in B:
        sa, sb = A['stiff'], B['stiff']
        common = sa.keys() & sb.keys()
        scale = max(abs(v) for v in sa.values())
        res['stiff'] = (max(abs(sa[k] - sb[k]) for k in common) / scale, len(sa.keys() - sb.keys()), len(sb.keys() - sa.keys()))
    return res


def build_keyed(res, back):
    rups, counts = res
    keys = [frozenset(int(back[x]) for x in r) for r in rups]
    return dict(zip(keys, range(len(keys)))), counts


def compare_builds(A, B):
    (ka, ca), (kb, cb) = A, B
    out = dict(counters=[c for c in ('emitted', 'unique', 'tests', 'passed') if ca[c] != cb[c]])
    out['only_a'], out['only_b'] = ka.keys() - kb.keys(), kb.keys() - ka.keys()
    common = list(ka.keys() & kb.keys())
    pa, pb = ca['relp'], cb['relp']
    ia, ib = np.array([ka[k] for k in common]), np.array([kb[k] for k in common])
    out['P'] = float(np.max(np.abs(pa[ia] - pb[ib]) / np.maximum(pa[ia], 1e-300))) if len(common) else 0.0
    ratio = pb[ib] / np.maximum(pa[ia], 1e-300) if len(common) else np.ones(0)
    out['n_P10'] = int((np.abs(np.log(np.maximum(ratio, 1e-300))) > math.log(1.1)).sum())
    out['P_ratio'] = float(np.exp(np.abs(np.log(np.maximum(ratio, 1e-300))).max())) if len(common) else 1.0
    out['X'] = float(np.abs(ca['pexp'][ia] - cb['pexp'][ib]).max()) if ca.get('pexp') is not None and len(common) else 0.0
    out['P_only_a'] = float(pa[[ka[k] for k in out['only_a']]].sum() / pa.sum()) if out['only_a'] else 0.0
    out['P_only_b'] = float(pb[[kb[k] for k in out['only_b']]].sum() / pb.sum()) if out['only_b'] else 0.0
    out['n'] = len(ka)
    return out


def part3(a, st, classes, ctx, say, flags, notes):
    if a.skip_build:
        say('  (skipped: --skip-build)')
        return
    sub = 'kaikoura'
    base, real = subset_features(st, sub)
    n = len(base)
    bud = float(min(st['dist'], 50.0))
    radius = st['raw']['fixed_rules'].get('SOURCE_RADIUS_KM', 150)
    near_km = json.load(open(os.path.join(st['work'], 'cache.json')))['near_km']
    c0, c1 = ends(base)
    centre = unit(c0[:, 0], c0[:, 1]).sum(0) + unit(c1[:, 0], c1[:, 1]).sum(0)
    rel, back_rel = relabel(base)
    variants = [('own caches', base, np.arange(n)), ('relabelled', rel, back_rel),
                ('moved 4 deg west', rotate(base, rotation([0, 0, 1], -4.0)), np.arange(n)),
                ('turned 50 deg', rotate(base, rotation(centre, -50.0)), np.arange(n))]
    say(f'  the {sub} subset: {n} subsections on {len({f["properties"]["ParentID"] for f in base})} fault sections; each variant through Geom, Geom2, kagan_pairs.py, '
        f'exact_geometry.py, exact_all3.py and Stiff (radius {radius:g} km), then Build (budget {bud:g} km, the run\'s other rules)')
    cfg = dict(DEFAULT, dist=bud, cumjump=bud, thr=st['thr'], turn=st['turn'], kagan=st['kagan'], minper=st['minper'],
               tol=st['tol'], connection=st['connection'], glob=int(st['glob']), noindirect=int(st['noindirect']), leastjump=int(bool(st.get('leastjump'))), landroom=int(bool(st.get('land_room'))), ljdirect=int(bool(st.get('ljdirect'))), plusclosest=int(bool(st.get('plus_closest'))),
               mumax=st['mumax'], taper=st['taper'], selectall=int(st['selectall']), landing=st['landing'],
               prob='empirical', post=1, maxpath=None, slip='unit', runlen=0)
    # the subset's own pairs within 15 km on the traces (the frame's angles and distances are compared over these)
    dirs, tabs, builds = {}, {}, {}
    for vname, feats, back in variants:
        t0 = time.time()
        d = pipeline(a, classes, feats, vname.split()[0], near_km, radius, bud)
        idmap = np.full(n, -1)
        idmap[np.arange(n)] = back            # cache id (the variant's) -> the subset's own id
        dirs[vname] = d
        tabs[vname] = tables(d, d, idmap, n)
        bt = tempfile.mkdtemp(prefix='build_', dir=a.tmp)
        for jp in ('upper_edge_ends', 'edge_midpoints'):
            res, log = java_build(d, 'all', dict(cfg, jpts=jp), classes, a.jar, threads=a.threads, tmp=bt, stiff_dir=d, mem='3g')
            if res is None:
                raise RuntimeError(f'Build on {vname} ({jp}) failed: {log[-1500:]}')
            builds[(vname, jp)] = build_keyed(res, back)
        say(f'     {vname}: {time.time() - t0:.0f} s; ruptures (upper-edge ends / edge midpoints) '
            f'{len(builds[(vname, "upper_edge_ends")][0]):,} / {len(builds[(vname, "edge_midpoints")][0]):,}')
    # the run's own caches, with the subset file
    t0 = time.time()
    rmap = np.full(int(pd.read_csv(os.path.join(st['work'], 'geom2.csv')).id.max()) + 1, -1)
    rmap[real] = np.arange(n)
    tabs['run caches'] = tables(st['work'], st['stiff'], rmap, n)
    bt = tempfile.mkdtemp(prefix='build_run_', dir=a.tmp)
    sf = os.path.join(SCRIPTS, 'subsets', f'subset_{sub}.txt')
    for jp in ('upper_edge_ends', 'edge_midpoints'):
        res, log = java_build(st['work'], sf, dict(cfg, jpts=jp), classes, a.jar, threads=a.threads, tmp=bt, stiff_dir=st['stiff'], mem='4g')
        if res is None:
            raise RuntimeError(f'Build on the run\'s caches ({jp}) failed: {log[-1500:]}')
        builds[('run caches', jp)] = build_keyed(res, rmap)
    say(f'     the run\'s caches with the subset file: {time.time() - t0:.0f} s')
    td = pd.read_csv(os.path.join(dirs['own caches'], 'trace_dist.csv'))
    pairs = td[td.trace_km <= 15.0][['i', 'j']].values
    # tolerances: what each change can move. relabelled and the run's caches: nothing (file rounding; near.csv aside, below).
    # Moved along a parallel: nothing on the sphere; Geom2's frame (fixed centre) distorts lengths by up to ~0.3% over the
    # model (1e: so up to ~45 m over the 15 km pairs compared) and angles by ~0.2 deg; Stiff's patches move with UTM (2b).
    # Turned: also a constant DipDir per subsection only approximates a turned surface (tens of metres at depth on dipping
    # faults), and kagan_pairs.py's local frames turn by up to ~d/R between faults d km apart (1e).
    fr = dict(flen=0.003, fang=0.3, fdist=0.05)
    tol = {'relabelled': dict(d3=0.0011, tr=0.0011, kag=0.011, geom=0.0011, flen=1e-6, fang=1e-3, fdist=0.0011, st=1e-5, P=1e-9),
           'run caches': dict(d3=0.0011, tr=0.0011, kag=0.011, geom=0.0011, flen=1e-6, fang=1e-3, fdist=0.0011, st=1e-5, P=1e-9),
           'moved 4 deg west': dict(d3=0.002, tr=0.002, kag=0.011, geom=0.002, st=0.01, P=None, **fr),
           'turned 50 deg': dict(d3=0.1, tr=0.002, kag=1.0, geom=0.002, st=0.03, P=None, **fr)}
    for vname in ('relabelled', 'run caches', 'moved 4 deg west', 'turned 50 deg'):
        r = compare_tables(tabs['own caches'], tabs[vname], pairs)
        t = tol[vname]
        bad = []
        if vname == 'relabelled' and r['near.csv'][0] > t['d3']:
            notes.append(f'3: OpenSHA\'s 3D distance (near.csv) depends on the pair\'s order: relabelling the {sub} subsection '
                         f'swaps some pairs\' order (Geom measures i < j only) and moves a distance by up to {r["near.csv"][0] * 1000:.0f} m '
                         '(within its 1 km grid\'s reach). It reaches Build through Stiff\'s receivers, the candidates\' superset, '
                         '\'closest\' and the running length (3D), not through this run\'s rules: its ruptures did not change')
        for name, key in (('near.csv', 'd3'), ('contacts.csv', 'd3'), ('edge_gaps.csv', 'd3'), ('trace_dist.csv', 'tr'), ('kagan.csv', 'kag')):
            if name == 'near.csv' and vname == 'relabelled':
                continue
            dmax, ma, mb = r[name]
            if dmax > t[key] or ((ma or mb) and t[key] < 0.01):
                bad.append(f'{name} {dmax:g}' + (f' ({ma} pairs only in the subset\'s own, {mb} only here)' if ma or mb else ''))
        for name, key in (('geom.csv', 'geom'), ('frame lengths', 'flen'), ('frame angles', 'fang'), ('frame distances', 'fdist')):
            if r[name] > t[key]:
                bad.append(f'{name} {r[name]:g}')
        if 'stiff' in r and (r['stiff'][0] > t['st'] or r['stiff'][1] or r['stiff'][2]):
            bad.append(f'stresses {r["stiff"][0]:.2%} of the largest' + (f' ({r["stiff"][1]}, {r["stiff"][2]} pairs missing)' if r['stiff'][1] or r['stiff'][2] else ''))
        say(f'  {vname}, the caches against the subset\'s own: distances (near, contacts, edge gaps; m) '
            f'{r["near.csv"][0] * 1000:.1f}, {r["contacts.csv"][0] * 1000:.1f}, {r["edge_gaps.csv"][0] * 1000:.1f}; on the traces '
            f'{r["trace_dist.csv"][0] * 1000:.1f} m; Kagan {r["kagan.csv"][0]:.2f} deg; geom.csv {r["geom.csv"]:.3g}; Geom2\'s frame: '
            f'lengths {r["frame lengths"]:.2e}, angles {r["frame angles"]:.3f} deg, distances {r["frame distances"] * 1000:.1f} m'
            + (f'; stresses {r["stiff"][0]:.3%} of the largest' if 'stiff' in r else ''))
        if bad:
            flags.append(f'3: {vname}: the caches change beyond what the change can explain: ' + '; '.join(bad))
        for jp in ('upper_edge_ends', 'edge_midpoints'):
            c = compare_builds(builds[('own caches', jp)], builds[(vname, jp)])
            same = not (c['counters'] or c['only_a'] or c['only_b'])
            say(f'     Build ({jp}): ' + ('the same ruptures and counters' if same else
                f'{len(c["only_a"])} ruptures only in the subset\'s own ({c["P_only_a"]:.3%} of its P), {len(c["only_b"])} only '
                f'here ({c["P_only_b"]:.3%}); counters differing: {c["counters"] or "none"}') +
                f'; P of the common ones: {c["n_P10"]} of {c["n"] - len(c["only_a"]):,} change by over 10%, the most by x{c["P_ratio"]:.3g}')
            if t['P'] is not None and (not same or c['P'] > t['P']):
                flags.append(f'3: {vname} ({jp}): Build\'s result changes ({len(c["only_a"])} + {len(c["only_b"])} ruptures, '
                             f'counters {c["counters"]}, P within {c["P"]:.1e}) where nothing physical did: an order or '
                             'context dependence')
            elif t['P'] is None and not same:
                share = max(c['P_only_a'], c['P_only_b'])
                (flags if share > 0.01 else notes).append(
                    f'3: {vname} ({jp}): {len(c["only_a"])} + {len(c["only_b"])} of {c["n"]:,} ruptures change '
                    f'({share:.3%} of P), decisions at a threshold moved by the frames\' small changes above')
            if t['P'] is None and c['n_P10']:
                notes.append(
                    f'3: {vname} ({jp}): {c["n_P10"]} of the ruptures in both change P by over 10%, the most by x{c["P_ratio"]:.3g}. A '
                    'rupture\'s P is the highest over the paths the walk takes, either direction; Build\'s tests are directional (the '
                    'stress test on the sources so far, bestpair\'s landing per direction), so many ruptures are built one way only, '
                    'and the two directions\' P can differ many-fold (w from the departing subsection\'s rake, g from the direction '
                    'of travel): where a small change lets the other direction pass, P jumps')


# ======================================================================================== 4. known answers
def antiplane(y, z, W):
    """Delta tau (MPa per m of slip) on planes parallel to a long vertical strike-slip fault from the surface to depth W
    (km), in its slip's sense, at distance y and depth z (km): screw dislocations with their images"""
    return -(MU / (2 * math.pi)) * ((W - z) / (y ** 2 + (W - z) ** 2) + (W + z) / (y ** 2 + (W + z) ** 2)) / 1000.0


def part4(a, st, classes, ctx, say, flags, notes):
    lo0, la0, lo1, la1 = extent(st)
    anchor = ((lo0 + lo1) / 2, (la0 + la1) / 2)
    Wd = 19.98
    sy = Synth()
    src = sy.fault('long source', anchor, [(-20 * SUB, 0.0), (20 * SUB, 0.0)], 90.0, 180.0, Wd)
    rec = {}
    for y in (-3.0, -8.0, -20.0):
        rec[y] = sy.fault(f'receiver {y:g} km', anchor, [(-SUB / 10, y), (SUB / 10, y)], 90.0, 180.0, Wd)
    rec['below'] = sy.fault('receiver below', anchor, [(-SUB / 10, 0.0), (SUB / 10, 0.0)], 90.0, 180.0, Wd + 1 + 9.98, up=Wd + 1)
    # the plane-strain field (b): a vertical strike-slip source 4 subsections long and DEEP km deep, ending at x = 0 (east), 40 km
    # south of the long one; one-patch-wide receivers as deep (parallel, the same mechanism), their centres R4 km from the
    # source's east end in the directions below; compared at mid-depth, far from the free surface and the bottom edge
    lob, DEEP, R4 = (0.0, -40.0), 199.6, 6.0
    lsrc = sy.fault('deep source', anchor, [(lob[0] - 4 * SUB, lob[1]), lob], 90.0, 180.0, DEEP)
    lrec = {}
    for deg in (0.0, 20.0, -20.0, 90.0, -90.0, 160.0, -160.0):
        xc, yc = R4 * math.cos(math.radians(deg)), R4 * math.sin(math.radians(deg))
        lrec[deg] = sy.fault(f'deep receiver {deg:g}', anchor, [(lob[0] + xc - SUB / 10, lob[1] + yc), (lob[0] + xc + SUB / 10, lob[1] + yc)],
                             90.0, 180.0, DEEP)
    sy.pins(lo0, la0, lo1, la1)
    t0 = time.time()
    S, zl = run_stiff(a, classes, sy.feats, [j for r in list(rec.values()) + list(lrec.values()) for j in r], 260, 'known')
    say(f'  a. the antiplane solution: a {40 * SUB:g} km vertical strike-slip fault (0-{Wd:g} km) at {anchor[0]:.2f}E '
        f'{abs(anchor[1]):.2f}S; one-patch-wide receivers at its middle: {time.time() - t0:.0f} s; {zl}')
    for y, r in rec.items():
        T, Sg = receiver_arrays(S, r, src)
        up, low = (Wd + 1, Wd + 1 + 9.98) if y == 'below' else (0.0, Wd)
        nz = len(T)
        z = up + (np.arange(nz) + 0.5) * (low - up) / nz
        exp = antiplane(0.0 if y == 'below' else y, z, Wd)
        dev = np.abs(np.sort(T) - np.sort(exp)).max() / np.abs(exp).max()
        sig = np.abs(Sg).max() / np.abs(exp).max()
        say(f'     {"below the fault (" + f"{up:g}-{low:g} km)" if y == "below" else f"{-y:g} km beside it"}: tau '
            f'{T.min():+.4f} to {T.max():+.4f} MPa per m, expected {exp.min():+.4f} to {exp.max():+.4f}: within {dev:.2%}; '
            f'|sigma| at most {sig:.2%} of the largest tau (expected 0)')
        if dev > KNOWN_TOL or sig > KNOWN_TOL:
            flags.append(f'4a: Stiff departs from the antiplane solution {"below" if y == "below" else f"{-y:g} km beside"} '
                         f'a long strike-slip fault: tau by {dev:.0%}, sigma {sig:.0%} of tau (units, mu, the free surface or a sign)')
    # b. plane strain: uniform right-lateral slip s (its north side east) on x in (-L, 0), y = 0 is a pair of edge
    # dislocations, +b at the east end and -b at the west (b = s along x); each gives (x, y from it, tension positive)
    # sigma_xy = D x (x2 - y2) / r4, sigma_yy = D y (x2 - y2) / r4, D = mu s / (2 pi (1 - nu)), nu = 0.25 (lambda = mu).
    # On a parallel receiver with the same mechanism Stiff's tau is sigma_xy (positive: right-lateral loading) and its
    # sigma -sigma_yy (compression positive). So: ahead on the line loaded, no normal stress; beside the end tension on
    # the south (releasing) side, compression on the north. (A uniform-slip end is a dislocation, 1/r, not a crack tip,
    # 1/sqrt(r): sigma_yy vanishes at 45 and 135 deg from the line, where the first version of this test looked.)
    L, D = 4 * SUB * 1000, 3e4 / (2 * math.pi * 0.75)
    def plane(x, y):                                   # x, y in m from the east end; MPa per m of slip
        tx = ty = 0.0
        for x0, sg in ((0.0, 1.0), (-L, -1.0)):
            u, r4 = x - x0, ((x - x0) ** 2 + y ** 2) ** 2
            tx += sg * D * u * (u * u - y * y) / r4
            ty += sg * D * y * (u * u - y * y) / r4
        return tx, -ty
    say(f'  b. plane strain: a vertical strike-slip source {4 * SUB:g} km long and {DEEP:g} km deep, parallel receivers as deep '
        f'{R4:g} km from its east end, at mid-depth (Stiff\'s sigma positive in compression):')
    worst = 0.0
    for deg, r in lrec.items():
        T, Sg = receiver_arrays(S, r, lsrc)
        k = len(T) // 2
        xc, yc = R4 * 1000 * math.cos(math.radians(deg)), R4 * 1000 * math.sin(math.radians(deg))
        te, se = plane(xc, yc)
        big = max(abs(te), abs(se))
        dev = max(abs(T[k] - te), abs(Sg[k] - se)) / big
        worst = max(worst, dev)
        side = '' if deg in (0.0, 180.0) else (' (south: releasing)' if deg < 0 else ' (north: restraining)')
        say(f'     {deg:+4.0f} deg{side}: tau {T[k]:+.4f} (expected {te:+.4f}), sigma {Sg[k]:+.4f} (expected {se:+.4f}) MPa per m: '
            f'within {dev:.1%} of the larger')
        if dev > KNOWN_TOL:
            flags.append(f'4b: Stiff departs from the plane-strain dislocation solution {deg:+.0f} deg from a strike-slip fault\'s end '
                         f'by {dev:.0%} (tau {T[k]:+.4f} against {te:+.4f}, sigma {Sg[k]:+.4f} against {se:+.4f}): a sign '
                         'convention, nu or the patch geometry')
    ctx['plane_dev'] = worst
    S2, inst = ctx.get('S2'), ctx.get('inst2')
    if S2 is not None:
        d = inst[('C', 'as built')]
        T, Sg = receiver_arrays(S2, d['rec'][:1], d['src'])
        ok = T.mean() > 0
        say(f'     thrust (2b\'s C), 2 km ahead along strike: loaded: tau mean {T.mean():+.4f} MPa per m: {"as expected" if ok else "WRONG"}')
        if not ok:
            flags.append(f'4b: a thrust\'s continuation along strike is unloaded (tau mean {T.mean():+.4f}): a sign convention in Stiff')


# ======================================================================================== 5. spec against code
def part5(a, st, classes, ctx, say, flags, notes):
    consts = ctx.get('consts')
    build_src = open(os.path.join(SCRIPTS, 'java', 'Build.java')).read()
    if 'muMax must be in' not in build_src or 'taperFrom' not in build_src:
        flags.append('5: Build has no guard against a friction sweep beyond its grid, or a taper at or above it')
    say(f'  a. Build\'s guards on its friction grid: {"present" if "muMax must be in" in build_src and "taperFrom" in build_src else "MISSING"}')
    if consts:
        patch, lam, mu, _ = consts
        doc = open(os.path.join(SCRIPTS, '..', 'README.md')).read()
        want_doc = [f'{float(patch):g} km × {float(patch):g} km patches', f'λ = μ = {float(lam) / 1000:g} GPa', 'No patch-pair cap', 'step 0.01']
        miss = [w for w in want_doc if w not in doc]
        say('     README.md\'s statement of Stiff\'s constants: ' + ('matches Stiff.java' if not miss else f'missing {miss}'))
        if miss:
            flags.append(f'5: README.md does not state Stiff\'s constants as the code has them: {miss}')
    W, k = st['work'], st['raw']['knobs']
    tol = k['MAPPING_TOL_KM']
    say(f'  b. decisions near fixed thresholds (MAPPING_TOL_KM {tol * 1000:g} m, MAX_KAGAN_DEG {st["kagan"]:g}):')
    e = pd.read_csv(os.path.join(W, 'edge_gaps.csv'))
    g = e.gap_km.values
    cnt = {f: int((g <= tol * f).sum()) for f in (0.5, 0.8, 1.0, 1.25, 2.0)}
    below = g[(g > 0) & (g <= tol)].max() if ((g > 0) & (g <= tol)).any() else 0
    above = g[g > tol].min()
    say(f'     junction edge pairs (edge_gaps.csv) at x0.5 / x0.8 / x1 / x1.25 / x2 the tolerance: '
        + ' / '.join(str(v) for v in cnt.values()) + f'; nearest gaps either side {below * 1000:.0f} m and {above * 1000:.0f} m')
    near_tol = np.sort(g[(g > 0.8 * tol) & (g <= 1.25 * tol)]) * 1000
    if len(near_tol):
        notes.append(f'5: the junction test\'s edge gaps run continuously through MAPPING_TOL_KM ({tol * 1000:g} m): '
                     f'{len(near_tol)} edge pairs within -20%/+25% of it ({", ".join(f"{x:.0f}" for x in near_tol[:12])} m), so a '
                     f'small change of tolerance moves junctions. (Trace ends that should meet do separate cleanly; the '
                     f'edges, top to bottom, do not.)')
    c = pd.read_csv(os.path.join(W, 'contacts.csv')).dist_km.values
    td = ctx.get('trace_dist')
    if td is None:
        td = pd.read_csv(os.path.join(W, 'trace_dist.csv'))
    t = td.trace_km.values
    band = lambda x: int(((x > 0.8 * tol) & (x <= 1.25 * tol)).sum())
    say(f'     within -20%/+25% of it: {band(c)} of {len(c):,} contacts (touching) and {band(t)} of {(t <= st["dist"]).sum():,} '
        f'trace distances within the budget (0 within it)')
    kg, near = ctx.get('kagan'), None
    if kg is not None and st['kagan'] < 180:
        kk = kg.merge(td, on=['i', 'j'])
        kk = kk[kk.trace_km <= st['dist']]
        say(f'     Kagan angles of pairs within the budget within 1 deg of MAX_KAGAN_DEG: {int((np.abs(kk.kagan_deg - st["kagan"]) <= 1).sum()):,} '
            f'of {len(kk):,}')
    log = os.path.join(a.run, 'build.log')
    if os.path.exists(log):
        s = open(log).read()
        m1 = re.search(r'jump path tested (\d+), at a junction[^)]*\) (\d+); within 10 deg of a limit \(tested\) (\d+)', s)
        m0 = re.search(r'candidate landings \(subsection x direction\): (\d+)', s)
        if m1:
            fe = ctx.get('frame_angle_err')
            say(f'     Build\'s own count (build.log): {int(m1.group(3)):,} candidate jump tests within 10 deg of a limit, of '
                f'{int(m0.group(1)) if m0 else 0:,} candidate landings kept' + (f'; Geom2\'s frame moves angles by at most {fe:.3f} deg (1e)' if fe else ''))
        # reversal: a jump's path test (jump vector against the pre-jump direction, < MAXPATH) is its reverse's pivot test
        # (jump vector against the post-jump direction, < 90), exactly (both vectors negated); with MAXPATH 90 and both
        # directions of travel enumerated, the two failure counts must be equal (upper-edge jump points; at mid-depth the
        # path tests are skipped at junctions, which edge_gaps.csv lists symmetrically, so the same holds)
        m2 = re.search(r'jump path ([\d.]+) deg or more from the direction of travel (\d+), post-jump direction [\d.]+ deg or more from it \d+, pivot of 90 deg or more (\d+)', s)
        if m2 and float(m2.group(1)) == 90.0:
            npath, npiv = int(m2.group(2)), int(m2.group(3))
            say(f'  c. reversal: landings failing the jump-path test {npath:,}, the pivot test {npiv:,} (the path limit 90 deg: '
                'a jump\'s path test is its reverse\'s pivot test, so the two must be equal)')
            if npath != npiv:
                flags.append(f'5c: Build judges a jump and its reverse differently: {npath:,} landings fail the path test and '
                             f'{npiv:,} the pivot test with both limits at 90 deg (they must be equal)')
        elif m2:
            say(f'  c. reversal: not testable from the log (the path limit {m2.group(1)} deg, not 90)')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run')
    ap.add_argument('--threads', type=int, default=2)
    ap.add_argument('--jar', default=None)
    ap.add_argument('--skip-build', action='store_true', help='leave out part 3 (the geometry caches and Build on the subset)')
    ap.add_argument('--keep', default=None, help='keep the temporary folders here')
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    a.run = os.path.abspath(a.run)
    st = run_settings(a.run)
    if not st['caches_known']:
        sys.exit('this run predates labeled caches: its caches may have changed since')
    a.jar = a.jar or st['raw']['run_settings'].get('JAR') or DEFAULT_JAR
    a.tmp = a.keep or tempfile.mkdtemp(prefix='principles_')
    os.makedirs(a.tmp, exist_ok=True)
    lines, flags, notes, ctx = [], [], [], {}
    say = lambda s: (lines.append(s), print(s, flush=True))
    t0 = time.time()
    classes = compile_classes(a)
    parts = [('1. SHARED INPUTS AND CONVENTIONS', part1), ('2. INVARIANCE OF THE STRESSES', part2),
             ('3. INVARIANCE OF THE GEOMETRY CACHES AND OF BUILD', part3), ('4. KNOWN ANSWERS', part4),
             ('5. SPEC AGAINST CODE', part5)]
    for title, fn in parts:
        say(title)
        t1 = time.time()
        try:
            fn(a, st, classes, ctx, say, flags, notes)
        except Exception as e:
            flags.append(f'{title.split(".")[0]}: could not run: {e}')
            say(traceback.format_exc())
        say(f'  ({time.time() - t1:.0f} s)')
    say(f'principles took {time.time() - t0:.0f} s')
    head = [f'PRINCIPLES of {os.path.basename(a.run)}: ' + ('nothing flagged' if not flags else f'{len(flags)} FLAG(S)')]
    head += ['  FLAG ' + f for f in flags] + ['  NOTE ' + n for n in notes] + ['']
    print('\n'.join(head))
    open(a.out or os.path.join(a.run, 'principles_report.txt'), 'w').write('\n'.join(head + lines) + '\n')
    if not a.keep:
        shutil.rmtree(a.tmp, ignore_errors=True)
    sys.exit(1 if flags else 0)


if __name__ == '__main__':
    main()
