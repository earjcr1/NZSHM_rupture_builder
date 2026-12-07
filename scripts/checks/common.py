"""Shared pieces of the rupture builder's checks (2026-12-07): readers for the work directory's caches and a run's
outputs, and the quantities the rules are stated in, written here independently of Build.java (from the rules in the
notebook's first cell), so that the checks can compare against it.

Conventions (as the caches store them):
  geom2.csv   each subsection's centroid and the mid-depth midpoints of its start edge (S, first column along the trace)
              and end edge (E, last column), km in a local frame; travelling forward (d = 0) goes S -> E
  near.csv    subsection pairs on different faults with OpenSHA's 3D surface distance (km)
  kagan.csv   Kagan angle per near.csv pair (rounded to 0.01 deg); mech.csv each subsection's strike, dip, rake
  contacts.csv / edge_gaps.csv   exact closest approaches (exact_geometry.py): surfaces; edges (0 start, 1 end)
  stiff_*.bin per (receiver j, source i): j, i, L (receiver patches), capped flag, then either L tau sums and L sigma
              sums (1 m of slip on every source patch), or L x 101 capped dCFF sums (friction 0..1.0 step 0.01)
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

NM = 101        # stored friction grid: 0..1.0, step 0.01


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
        for t in rows:
            i = int(t[0])
            self.parent[i] = int(t[1])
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
        """{receiver: {source: (capped, values float64, L)}} for receivers and sources in the subset."""
        if self._stiff is None:
            rec = defaultdict(dict)
            for f in sorted(glob.glob(os.path.join(self.stiff_dir, 'stiff_*.bin'))):
                b = open(f, 'rb').read()
                p = 0
                while p < len(b):
                    j, i, L = struct.unpack_from('>iii', b, p)
                    cap = b[p + 12] == 1
                    p += 13
                    k = L * NM if cap else 2 * L
                    if self.ins[j] and self.ins[i]:
                        rec[j][i] = (cap, np.frombuffer(b, dtype='>f4', count=k, offset=p).astype(np.float64), L)
                    p += 4 * k
            self._stiff = dict(rec)
        return self._stiff


def friction_weights(nmu, taper_from):
    """Integer weight of each friction value 0..(nmu-1)/100 in the pooled median: with a taper from taper_from, full
    weight (M - T) up to it, then M - m, falling linearly to 0 at the last value (as Build.java); None: no taper."""
    M, T = nmu - 1, (int(round(taper_from * 100)) if taper_from else None)
    if T is None or T <= 0 or T >= M:
        return None
    return np.array([M - T if m <= T else M - m for m in range(nmu)], dtype=np.int64)


def pooled_median(stiff, j, sources, nmu, wt=None):
    """Median over receiver j's patches x friction 0..(nmu-1)/100 of the dCFF from 1 m of slip on each source,
    summed over the sources in the order given (None if j has no stiffness)."""
    d = stiff.get(j)
    if not d:
        return None
    L = next(iter(d.values()))[2]
    T, S = np.zeros(L), np.zeros(L)
    C, anycap = None, False
    for s in sources:
        x = d.get(s)
        if x is None:
            continue
        cap, v, _ = x
        if cap:
            if not anycap:
                C, anycap = np.zeros(L * NM), True
            C += v
        else:
            T += v[:L]
            S += v[L:]
    mus = 0.01 * np.arange(nmu)
    pool = T[:, None] - mus[None, :] * S[:, None]
    if anycap:
        pool = pool + C.reshape(L, NM)[:, :nmu]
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


def shear_unclamp_medians(stiff, j, sources):
    """Medians over receiver j's patches of the shear stress change and of the unclamping (normal stress change, tension
    positive) from 1 m of slip on each source (None if j has no stiffness). Pairs the cap binds on (stored as the capped
    dCFF at each friction): shear the capped dCFF at friction 0, unclamping the capped dCFF at 1.0 minus that at 0."""
    d = stiff.get(j)
    if not d:
        return None
    L = next(iter(d.values()))[2]
    T, S, C0, C1 = np.zeros(L), np.zeros(L), np.zeros(L), np.zeros(L)
    for s in sources:
        x = d.get(s)
        if x is None:
            continue
        cap, v, _ = x
        if cap:
            c = v.reshape(L, NM)
            C0 += c[:, 0]
            C1 += c[:, NM - 1]
        else:
            T += v[:L]
            S += v[L:]
    return float(np.median(T + C0)), float(np.median(-S + (C1 - C0)))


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
    return dict(dist=k.get('DIST_KM', tj), cumjump=tj, taper=f.get('FRICTION_TAPER_FROM'), thr=k['DCFF_MIN_MPA'],
                rule=k.get('STRESS_TEST', 'cff'), turn=k['MAX_TURN_DEG'], kagan=k['MAX_KAGAN_DEG'],
                minper=k['MIN_PER_FAULT'], tol=k['MAPPING_TOL_KM'], mumax=f['FRICTION_MAX'], connection=f['CONNECTION'],
                glob=bool(f['GLOBAL_CHECKS']), noindirect=bool(f['NO_INDIRECT']), subset=r['SUBSET'],
                work=work, stiff=stiff, caches_known=bool(c and c.get('geometry')), fault_sections=r['FAULT_SECTIONS'], raw=s)


def build_counts(log_path):
    """The build log's counters: starts done, emitted, unique, jump tests, passed, seconds."""
    for l in open(log_path):
        m = re.search(r'starts done (\d+)/(\d+); emitted (\d+), unique (\d+); jump tests (\d+), passed (\d+); (\d+) s', l)
        if m:
            g = [int(x) for x in m.groups()]
            return dict(starts=g[0], starts_total=g[1], emitted=g[2], unique=g[3], tests=g[4], passed=g[5], seconds=g[6])
    return None
