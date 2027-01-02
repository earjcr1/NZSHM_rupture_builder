"""Shared pieces of the rupture builder's checks (2026-12-07): readers for the work directory's caches and a run's
outputs, and the quantities the rules are stated in, written here independently of Build.java (from the rules in the
notebook's first cell), so that the checks can compare against it.

Conventions (as the caches store them):
  geom2.csv   each subsection's centroid and the mid-depth midpoints of its start edge (S, first column along the trace)
              and end edge (E, last column), km in a local frame; travelling forward (d = 0) goes S -> E
  near.csv    subsection pairs on different faults with their 3D surface distance (km): exact since 2026-12-29 (OpenSHA's
              before; exact3_all.csv holds both)
  kagan.csv   Kagan angle per near.csv pair (rounded to 0.01 deg); mech.csv each subsection's strike, dip, rake
  contacts.csv / edge_gaps.csv   exact closest approaches (exact_geometry.py): surfaces; edges (0 start, 1 end)
  traces.csv  each subsection's trace ends, first (x0, y0) and last (x1, y1), km in geom2.csv's frame (map view; 2026-12-18)
  trace_dist.csv  per near.csv pair, the closest approach of the two surface traces in map view (km; exact_geometry.py)
  stiff_*.bin per (receiver j, source i): j, i, L (receiver patches), a flag byte (always 0 since 2026-12-08, when the
              patch-pair cap was dropped; 1 marked a capped pair), then L tau sums and L sigma sums (1 m of slip on every
              source patch)
  ruptures.bin per rupture: its length, then its subsections in order of travel (big-endian int16)
"""
import glob
import json
import math
import os
import re
import struct
from collections import defaultdict

import numpy as np

NM = 101        # the friction grid: 0..1.0, step 0.01


def read_ruptures(path, max_bytes=None):
    """Ruptures of a Build .bin, each a tuple of subsections in order of travel."""
    raw = np.fromfile(path, dtype='>i2', count=-1 if max_bytes is None else max_bytes // 2).astype(np.int64)
    out, o = [], 0
    while o < len(raw):
        L = int(raw[o])
        if o + 1 + L > len(raw):
            break
        out.append(tuple(int(x) for x in raw[o + 1:o + 1 + L]))
        o += 1 + L
    return out


def read_csv_rows(path):
    with open(path) as f:
        head = f.readline().strip().split(',')
        rows = [l.rstrip('\n').split(',') for l in f if l.strip()]
    return head, rows


class Work:
    """A geometry cache (work) and stiffness cache (stiff_dir, default work), optionally restricted to a subset of fault
    sections (parents)."""

    def __init__(self, work, subset=None, stiff_dir=None):
        self.work = work
        self.stiff_dir = stiff_dir or work
        h, rows = read_csv_rows(os.path.join(work, 'geom2.csv'))
        self.n = len(rows)
        self.parent = np.zeros(self.n, int)
        self.S = np.zeros((self.n, 3))
        self.E = np.zeros((self.n, 3))
        self.C = np.zeros((self.n, 3))   # (2026-12-31) the centroids (the walk check's steps between near ones)
        for t in rows:
            i = int(t[0])
            self.parent[i] = int(t[1])
            self.C[i] = [float(x) for x in t[3:6]]
            self.S[i] = [float(x) for x in t[6:9]]
            self.E[i] = [float(x) for x in t[9:12]]
        par = self.parent
        self.psize = np.bincount(par)[par]
        self.prev = np.array([i - 1 if i > 0 and par[i - 1] == par[i] else -1 for i in range(self.n)])
        self.next = np.array([i + 1 if i < self.n - 1 and par[i + 1] == par[i] else -1 for i in range(self.n)])
        if subset is None or subset == 'all':
            self.ins = np.ones(self.n, bool)
        else:
            keep = {int(l) for l in open(subset).read().split()}
            self.ins = np.array([p in keep for p in par])
        self._stiff = None

    # ---- geometry: directions of travel, edges ----
    def travel(self, s, d):
        v = self.E[s] - self.S[s]
        return v if d == 0 else -v

    def lead(self, s, d):      # the edge a rupture leaves s by
        return self.E[s] if d == 0 else self.S[s]

    def trail(self, j, e):     # the edge a rupture enters j by
        return self.S[j] if e == 0 else self.E[j]

    def near(self, dist):
        """Neighbour lists in near.csv's order (each line adds j to i's list and i to j's), within dist km."""
        nb = [[] for _ in range(self.n)]
        for t in read_csv_rows(os.path.join(self.work, 'near.csv'))[1]:
            dk = float(t[2])
            if dk > dist:
                continue
            i, j, dm = int(t[0]), int(t[1]), int(round(dk * 1000))
            nb[i].append((j, dm))
            nb[j].append((i, dm))
        return nb

    def traces(self):
        """Each subsection's trace ends (2026-12-18): arrays first (n, 2) and last (n, 2), km east and north."""
        first, last = np.full((self.n, 2), np.nan), np.full((self.n, 2), np.nan)
        for t in read_csv_rows(os.path.join(self.work, 'traces.csv'))[1]:
            i = int(t[0])
            first[i] = [float(t[1]), float(t[2])]
            last[i] = [float(t[3]), float(t[4])]
        if np.isnan(first).any():
            raise ValueError('traces.csv lacks a trace for some subsection')
        return first, last

    def trace_dists(self, tol):
        """{(i, j): the closest approach of the traces in metres} both ways (2026-12-18), 0 within tol km; rounded half
        up, as Java's Math.round."""
        out = {}
        for t in read_csv_rows(os.path.join(self.work, 'trace_dist.csv'))[1]:
            i, j, km = int(t[0]), int(t[1]), float(t[2])
            m = 0 if km <= tol else int(math.floor(km * 1000 + 0.5))
            out[(i, j)] = m
            out[(j, i)] = m
        return out

    def kagan_pairs(self):
        k = {}
        for t in read_csv_rows(os.path.join(self.work, 'kagan.csv'))[1]:
            i, j, a = int(t[0]), int(t[1]), float(t[2])
            k[(i, j)] = a
            k[(j, i)] = a
        return k

    def mechanisms(self):
        mech = np.zeros((self.n, 3))
        for t in read_csv_rows(os.path.join(self.work, 'mech.csv'))[1]:
            mech[int(t[0])] = [float(x) for x in t[1:4]]
        return mech

    def touching(self, tol):
        out = set()
        for t in read_csv_rows(os.path.join(self.work, 'contacts.csv'))[1]:
            if float(t[2]) <= tol:
                a, b = self.parent[int(t[0])], self.parent[int(t[1])]
                out.add((a, b))
                out.add((b, a))
        return out

    def junctions(self, tol):
        out = set()
        for t in read_csv_rows(os.path.join(self.work, 'edge_gaps.csv'))[1]:
            if float(t[4]) <= tol:
                i, ei, j, ej = (int(x) for x in t[:4])
                out.add((i, ei, j, ej))
                out.add((j, ej, i, ei))
        return out

    # ---- stiffness ----
    def stiffness(self):
        """{receiver: {source: (values float64: L tau sums then L sigma sums, L)}} for receivers and sources in the
        subset. A cache with capped pairs (made before 2026-12-08) is refused, as Build refuses it."""
        if self._stiff is None:
            self._stiff = read_stiffness(self.stiff_dir, self.ins)
        return self._stiff


def read_stiffness(stiff_dir, ins=None):
    """A stiffness folder's stiff_*.bin as {receiver: {source: (L tau sums then L sigma sums, float64; L)}}, for
    receivers and sources with ins[] True (all if None). Capped pairs (caches before 2026-12-08) are refused."""
    rec = defaultdict(dict)
    for f in sorted(glob.glob(os.path.join(stiff_dir, 'stiff_*.bin'))):
        b = open(f, 'rb').read()
        p = 0
        while p < len(b):
            j, i, L = struct.unpack_from('>iii', b, p)
            if b[p + 12] == 1:
                raise ValueError(f'{stiff_dir} has patch pairs stored capped (made before 2026-12-08): '
                                 'build a new stiffness cache')
            p += 13
            k = 2 * L
            if ins is None or (ins[j] and ins[i]):
                rec[j][i] = (np.frombuffer(b, dtype='>f4', count=k, offset=p).astype(np.float64), L)
            p += 4 * k
    return dict(rec)


def friction_weights(nmu, taper_from):
    """Integer weight of each friction value 0..(nmu-1)/100 in the pooled median: with a taper from taper_from, full
    weight (M - T) up to it, then M - m, falling linearly to 0 at the last value (as Build.java); None: no taper."""
    M, T = nmu - 1, (int(round(taper_from * 100)) if taper_from else None)
    if T is None or T <= 0 or T >= M:
        return None
    return np.array([M - T if m <= T else M - m for m in range(nmu)], dtype=np.int64)


KSLIP = 0.07462403795227798   # m per sqrt(km2): 10^(1.5 x 4.2 + 9.05) / (3e10 x 1e6), as Build


def slip_of(area, sources):
    """STRESS_SLIP 'area' (2026-12-21): the average slip (m) of a rupture made of the sources, KSLIP sqrt(A) (M = log10 A
    + 4.2, mu 3e10 Pa), A their areas (km2) summed in the order given, as Build sums them; None (area None): 1 m, unscaled."""
    if area is None:
        return None
    A = 0.0
    for x in sources:
        A += area[x]
    return KSLIP * math.sqrt(A)


def slip_areas(st):
    """The subsection areas (km2) STRESS_SLIP 'area' scales by, from a run_settings dict; None under 'unit' (1 m)."""
    if st.get('slip', 'unit') != 'area':
        return None
    with open(st['areas']) as f:
        f.readline()
        return [float(l.split(',')[1]) for l in f if l.strip()]


def receiver_sums(stiff, recs, sources, area=None):
    """(T, S): each receiver patch's tau and sigma summed over the sources, for receiver j (an int) or receivers recs
    (their patches one after another, pooled as one receiver's: LANDING_RECEIVER 'minimum'); None if any has no stiffness.
    With area (STRESS_SLIP 'area'), times the sources' average slip (slip_of; Build scales its sums the same way)."""
    recs = [recs] if isinstance(recs, (int, np.integer)) else list(recs)
    Ts, Ss = [], []
    for j in recs:
        d = stiff.get(j)
        if not d:
            return None
        T, S = sums(d, sources)
        Ts.append(T)
        Ss.append(S)
    T, S = (Ts[0], Ss[0]) if len(recs) == 1 else (np.concatenate(Ts), np.concatenate(Ss))
    D = slip_of(area, sources) if len(sources) else None
    return (T, S) if D is None else (T * D, S * D)


def pooled_median(stiff, j, sources, nmu, wt=None, area=None):
    """Median over receiver j's patches (or receivers j's, pooled) x friction 0..(nmu-1)/100 of the dCFF from 1 m of slip
    on each source (with area, the sources' average slip: slip_of), summed over the sources in the order given (None if a
    receiver has no stiffness)."""
    r = receiver_sums(stiff, j, sources, area)
    if r is None:
        return None
    T, S = r
    mus = 0.01 * np.arange(nmu)
    pool = T[:, None] - mus[None, :] * S[:, None]
    L = len(T)
    if wt is None:
        return float(np.median(pool))
    # weighted median (friction taper): halfway between the smallest value whose cumulative weight reaches half the total
    # and the smallest that exceeds it
    v = pool.ravel()
    w = np.tile(wt, L)
    o = np.argsort(v)       # (ties' order cannot change the result)
    s, c = v[o], np.cumsum(w[o])
    W = c[-1]
    return float(0.5 * (s[np.argmax(2 * c >= W)] + s[np.argmax(2 * c > W)]))


def shear_unclamp_medians(stiff, j, sources, area=None):
    """Medians over receiver j's patches (or receivers j's, pooled) of the shear stress change and of the unclamping
    (normal stress change, tension positive) from 1 m of slip on each source (with area, their average slip: slip_of)
    (None if a receiver has no stiffness)."""
    r = receiver_sums(stiff, j, sources, area)
    if r is None:
        return None
    T, S = r
    return float(np.median(T)), float(np.median(-S))


def mu_medians(stiff, j, sources, nmu, area=None):
    """Per friction 0.01 m (m = 0..nmu-1), the median over receiver j's patches (or receivers j's, pooled) of dCFF =
    tau - mu sigma from 1 m of slip on each source (with area, their average slip: slip_of); None if a receiver has no
    stiffness."""
    r = receiver_sums(stiff, j, sources, area)
    if r is None:
        return None
    T, S = r
    mu = 0.01 * np.arange(nmu)                   # (2026-12-10: one median call over patches x friction, the same values)
    return np.median(T[:, None] - mu[None, :] * S[:, None], axis=0).tolist()


def cff01_score(stiff, j, path, nmu, area=None):
    """STRESS_TEST 'cff_01' (2026-12-10): the highest over the frictions of min(model 1, model 2), each the median dCFF
    over the patches at that friction (model 1 from every subsection of path, model 2 without the last; one friction for
    both): passes at >= thr; -inf without a model 2; None if no stiffness. (Since 2026-12-14 a pass/fail test only:
    'bestpair' ranks by the 'cff' score.)"""
    m1 = mu_medians(stiff, j, path, nmu, area)
    if m1 is None:
        return None
    if len(path) <= 1:
        return -math.inf
    m2 = mu_medians(stiff, j, path[:-1], nmu, area)
    if m2 is None:
        return None
    return max(min(a, b) for a, b in zip(m1, m2))


def sums(d, sources):
    """Each receiver patch's tau and sigma summed over the sources (d: a receiver's {source: (values, L)})."""
    L = next(iter(d.values()))[1]
    T, S = np.zeros(L), np.zeros(L)
    for s in sources:
        x = d.get(s)
        if x is not None:
            T += x[0][:L]
            S += x[0][L:]
    return T, S


def angle(a, b):
    """Angle between two vectors, degrees."""
    na, nb = math.sqrt(a @ a), math.sqrt(b @ b)
    return math.degrees(math.acos(max(-1.0, min(1.0, float(a @ b) / (na * nb)))))


def dc_axes(strike, dip, rake):
    """T, P, B axes (north, east, down) of a double couple (Aki & Richards)."""
    phi, dl, lam = np.radians([strike, dip, rake])
    n = np.array([-math.sin(dl) * math.sin(phi), math.sin(dl) * math.cos(phi), -math.cos(dl)])
    u = np.array([math.cos(lam) * math.cos(phi) + math.cos(dl) * math.sin(lam) * math.sin(phi),
                  math.cos(lam) * math.sin(phi) - math.cos(dl) * math.sin(lam) * math.cos(phi),
                  -math.sin(lam) * math.sin(dl)])
    T, P = (n + u) / math.sqrt(2), (n - u) / math.sqrt(2)
    return np.vstack([T, P, np.cross(T, P)])


def kagan_from_tensors(m1, m2):
    """Kagan angle (deg) from two (strike, dip, rake) triples, by a different route from Build.java's: the moment tensors'
    eigenvectors, and the smallest rotation angle over the double couple's four-fold symmetry."""
    def frame(m):
        strike, dip, rake = np.radians(m)
        n = np.array([-math.sin(dip) * math.sin(strike), math.sin(dip) * math.cos(strike), -math.cos(dip)])
        u = np.array([math.cos(rake) * math.cos(strike) + math.cos(dip) * math.sin(rake) * math.sin(strike),
                      math.cos(rake) * math.sin(strike) - math.cos(dip) * math.sin(rake) * math.cos(strike),
                      -math.sin(rake) * math.sin(dip)])
        M = np.outer(n, u) + np.outer(u, n)
        w, V = np.linalg.eigh(M)                 # ascending: P, B, T
        V = V[:, [2, 0, 1]]
        if np.linalg.det(V) < 0:
            V[:, 2] = -V[:, 2]
        return V
    A, B = frame(m1), frame(m2)
    best = 180.0
    for sg in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)):
        R = B @ np.diag(sg) @ A.T
        best = min(best, math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(R) - 1) / 2)))))
    return best


def run_settings(run_dir):
    """settings.json of a run folder, with the build's arguments as Build read them, and the caches it used: work (the
    geometry cache) and stiff (the stiffness cache), from settings.json's 'caches' (labeled caches, since 2026-12-07);
    for an earlier run, WORK_DIR itself, which may have changed since (caches_known False)."""
    s = json.load(open(os.path.join(run_dir, 'settings.json')))
    k, f, r = s['knobs'], s['fixed_rules'], s['run_settings']
    c = s.get('caches')
    if c and c.get('geometry'):
        work, stiff = (os.path.join(r['WORK_DIR'], 'caches', c[x]) for x in ('geometry', 'stiffness'))
    else:
        work = stiff = r['WORK_DIR']
    tj = k.get('TOTAL_JUMP_KM', k.get('CUM_JUMP_KM'))     # (CUM_JUMP_KM: its first name, 2026-12-07)
    jl = k.get('JUMP_LIMIT', 'distance')                 # (JUMP_LIMIT 'stress', 2026-12-08 to 12-14: recorded only to refuse its runs)
    stress = jl == 'stress'
    rule = k.get('STRESS_TEST') or f.get('STRESS_TEST') or 'cff'   # a knob until 2026-12-11, then a fixed rule ('cff_01')
    # the candidates' reach: DIST_KM, a knob until 2026-12-14 (a number), then a fixed rule 'TOTAL_JUMP_KM' (settings.json's
    # fixed_rules), and a knob again from 2026-12-19: 'RUNNING_LENGTH' (the running-length rule, the reach then the budget;
    # runlen 1, the length since the last jump, from that evening; that afternoon, the whole length, as the build log says),
    # 'RUNNING_LENGTH_TOTAL' (runlen 2, the whole length so far), 'TOTAL_JUMP_KM' or a number
    dk = k.get('DIST_KM', f.get('DIST_KM'))
    runlen = {'RUNNING_LENGTH': 1, 'RUNNING_LENGTH_TOTAL': 2}.get(dk, 0) if isinstance(dk, str) else 0
    dist = tj if dk is None or isinstance(dk, str) else dk
    return dict(dist=dist, runlen=runlen, cumjump=None if stress else tj, jump_limit=jl,
                landing=k.get('LANDING_RECEIVER', 'subsection'),
                taper=f.get('FRICTION_TAPER_FROM'),
                thr=k['DCFF_MIN_MPA'] if 'DCFF_MIN_MPA' in k else f['DCFF_MIN_MPA'],   # (a fixed rule at 0 since 2026-12-16)
                rule=rule, turn=k['MAX_TURN_DEG'],
                kagan=k.get('MAX_KAGAN_DEG', f.get('MAX_KAGAN_DEG', 180.0)),   # (a fixed rule from 2027-01-01, 180: off)
                # the jump tests' points and the jump vector's limit (2026-12-20, fixed rules JUMP_POINTS and
                # MAX_JUMP_PATH_DEG; before, the edge midpoints at mid-depth, the jump path limited by MAX_TURN_DEG)
                jump_points=f.get('JUMP_POINTS', 'edge_midpoints'),
                maxpath=float(f['MAX_JUMP_PATH_DEG']) if f.get('MAX_JUMP_PATH_DEG') is not None else float(k['MAX_TURN_DEG']),
                pfloor=r.get('BUILD_PRUNE_P'),   # (2026-12-21) Build's -Dpfloor: the walk pruned at this P (None: not)
                bend_tol=k.get('BEND_TOL'),   # (2026-12-21) Build's -Dbendtol: 'mapping', turns within the mapping error not charged (None: every turn)
                # (2026-12-21) Build's -Ddscap: the dip-slip cap, km (None: off), and its exact 3D distances, written in the run folder
                ds_cap=k.get('DS_MAX_3D_KM'),
                # (2026-12-22) the strike-slip share w: 'component' (fixed rule STRIKE_SLIP_SHARE), 'cos2' before it
                w_share=f.get('STRIKE_SLIP_SHARE') or 'cos2',
                ds_exact=os.path.join(run_dir, 'ds_cap_exact_dist3.csv') if k.get('DS_MAX_3D_KM') else None,
                # (2027-01-02, the user's test) Build's -Ddscapall: the cap on every jump's whole 3D distance, every mechanism
                ds_cap_all=bool(k.get('CAP_STRIKE_SLIP')),
                minper=k['MIN_PER_FAULT'], tol=k['MAPPING_TOL_KM'], mumax=f['FRICTION_MAX'], connection=f['CONNECTION'],
                glob=bool(f['GLOBAL_CHECKS']), noindirect=bool(f['NO_INDIRECT']), subset=r['SUBSET'],
                # (2026-12-22) Build's -Dleastjump: least jumping, part of no indirect paths (a fixed rule)
                leastjump=bool(f.get('LEAST_JUMPING', False)),
                # (2026-12-22 late) Build's -Dlandroom and -Dljdirect: landing room, direct crossings (fixed rules)
                land_room=bool(f.get('LANDING_ROOM', False)), ljdirect=bool(f.get('DIRECT_CROSSINGS', False)),
                plus_closest=bool(f.get('PLUS_CLOSEST', False)),   # (2026-12-23) Build's -Dplusclosest
                from_start=f.get('FROM_START') or None,   # (2026-12-27) Build's -Dfromstart: least jumping from each start, by its route order ('trace'; 'trace_or_3d', 2026-12-28)
                # (2026-12-28) Build's -Dfsexact under 'trace_or_3d': the exact 3D distances' cache (settings.json's caches 'exact3';
                # since 2026-12-29 the geometry cache's own exact3_all.csv)
                fs_exact=(os.path.join(r['WORK_DIR'], 'caches', c['exact3'], 'exact3_all.csv') if c and c.get('exact3') else
                          os.path.join(r['WORK_DIR'], 'caches', c['geometry'], 'exact3_all.csv')
                          if c and c.get('geometry') and f.get('FROM_START') in ('trace_or_3d', 'pareto') else None),
                # (2026-12-29) Build's -Dbudgetby: the jump budget and reach 'trace_or_3d' (on the traces or in 3D) or 'trace'
                budget_by=f.get('JUMP_BUDGET_BY') or 'trace',
                # (2026-12-29) Build's -Dfspool: pooled minima under 'trace_or_3d' (LEAST_JUMPING_MINIMA 'pooled'; 'own' or
                # absent: each least from its own search)
                fs_pool=f.get('LEAST_JUMPING_MINIMA') == 'pooled',
                # (2026-12-30) Build's -Dfspmax: the most P, with pooled minima (LEAST_JUMPING_MAX_P; absent: off)
                fs_pmax=bool(f.get('LEAST_JUMPING_MAX_P')),
                # (2026-12-30) Build's -Dwalkcheck ('off', 'model1', 'both') and -Djumpland (WALK_CHECK, JUMP_ONLY_LANDINGS;
                # absent: off)
                walk_check=f.get('WALK_CHECK') or 'off', jump_land=bool(f.get('JUMP_ONLY_LANDINGS')),
                work=work, stiff=stiff, caches_known=bool(c and c.get('geometry')), fault_sections=r['FAULT_SECTIONS'],
                # selectall (2026-12-10) and the width rule (2026-12-11): fixed rules of the notebook, recorded in
                # settings.json; the length rule (2026-12-08 to 2026-12-11, retired): recorded only to refuse its runs
                selectall=bool(f.get('SELECTALL', False)), length_rule=f.get('LENGTH_RULE'),
                widths=os.path.join(run_dir, 'section_widths.csv') if (k.get('WIDTH_RULE') or f.get('WIDTH_RULE')) else None,
                # (WIDTH_RULE: 'departure' the first day, = 'total'; a knob since 2026-12-11: 'total' or 'single')
                width_mode=k.get('WIDTH_RULE') or f.get('WIDTH_RULE') or 'total',
                # the probability (2026-12-15): 'relative' (before then, the only one), 'conserved' or (2026-12-16) 'empirical', with its parameters
                # (fixed rules) and the subsection areas the notebook writes in the run folder
                prob=k.get('PROBABILITY') or 'relative',
                prob_params=dict(f.get('PROB_CONSERVED') or {}, **({'PHI': k['PRESTRESS_PHI']} if k.get('PRESTRESS_PHI') is not None else {})),
                areas=os.path.join(run_dir, 'section_areas.csv') if k.get('PROBABILITY') == 'conserved' or f.get('STRESS_SLIP') == 'area' else None,
                # the stress test's slip (2026-12-21, fixed rule STRESS_SLIP; before, 1 m always): 'unit' or 'area' (the
                # average slip of a rupture of the sources' area, from the areas the notebook writes in the run folder)
                slip=f.get('STRESS_SLIP', 'unit'),
                # parameter nodes (2026-12-15): PROB_CONSERVED's NODES, which the notebook writes as prob_nodes.csv
                pnodes=os.path.join(run_dir, 'prob_nodes.csv') if k.get('PROBABILITY') == 'conserved' and 'NODES' in (f.get('PROB_CONSERVED') or {}) else None,
                # the empirical probability (2026-12-16): the length scales' posterior, which the notebook writes as prob_posterior.csv
                posterior=os.path.join(run_dir, 'prob_posterior.csv') if k.get('PROBABILITY') == 'empirical' else None,
                # the weight on dip-slip bends charged (2026-12-18 late, PROB_EMPIRICAL's DS_BEND_CHARGED; 1 before: all charged)
                ds_bend_charged=float((f.get('PROB_EMPIRICAL') or {}).get('DS_BEND_CHARGED', 1.0)),
                raw=s)


def build_counts(log_path):
    """The build log's counters: starts done, emitted, unique, jump tests, passed, seconds."""
    for l in open(log_path):
        m = re.search(r'starts done (\d+)/(\d+); emitted (\d+), unique (\d+); jump tests (\d+), passed (\d+); (\d+) s', l)
        if m:
            g = [int(x) for x in m.groups()]
            out = dict(starts=g[0], starts_total=g[1], emitted=g[2], unique=g[3], tests=g[4], passed=g[5], seconds=g[6])
            for l2 in open(log_path):   # the width rule 'total' (2026-12-11): ruptures removed after the walk (unique: before)
                mw = re.search(r'width rule \(total\): (\d+) of \d+ ruptures removed', l2)
                if mw:
                    out['width_removed'] = int(mw.group(1))
            return out
    return None
