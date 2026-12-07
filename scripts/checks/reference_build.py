"""Reference rupture builder (2026-12-07): the rules of rupture_builder.ipynb's first cell, implemented a second time in
Python, independently of Build.java, for differential testing on small regions (Wellington, lower North Island). Slow
(pure Python), exact: it reproduces Build.java's numbers to the last bit where the rules are the same, so that any
difference in the ruptures, or in the counters (emitted, jump tests, passed), is a difference in the rules as coded.

Where the rules leave an order open (ties between equal scores, which of two equal candidates a plan keeps), this follows
Build.java's documented order: candidates in near.csv's order, the first of equals kept.

    python reference_build.py WORK_DIR SUBSET OUT.json [--dist 15] [--thr 0.1] [--turn 135] [--connection bestpair]
        [--minper 2] [--kagan 180] [--global 1] [--noindirect 1] [--tol 0.15] [--mumax 1.0]

Writes OUT.json: the ruptures (each as its subsections in order of travel), and the counters.
"""
import argparse
import json
import math
import sys
import time

import numpy as np

from common import Work, angle, dc_axes, friction_weights, pooled_median, shear_unclamp_medians

sys.setrecursionlimit(100000)


def kagan_axes(A, B):
    """Kagan angle (deg) between two double couples given by their T, P, B axes, as rows."""
    best = 180.0
    for sg in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)):
        tr = sum(sg[k] * float(B[k] @ A[k]) for k in range(3))
        best = min(best, math.degrees(math.acos(max(-1.0, min(1.0, (tr - 1) / 2)))))
    return best


class Reference:
    def __init__(self, work, subset, dist=15.0, thr=0.1, turn=135.0, connection='bestpair', minper=2, kagan=180.0,
                 glob=True, noindirect=True, tol=0.15, mumax=1.0, stiff=None, stiff_dir=None, cumjump=None, taper=None,
                 rule='cff'):
        W = self.W = Work(work, subset, stiff_dir)
        if rule not in ('cff', 'shear_or_unclamping'):
            raise ValueError(f'rule {rule!r}: cff or shear_or_unclamping')
        # the stress test (2026-12-08): 'cff' the pooled dCFF median >= thr; 'shear_or_unclamping' the larger of the median
        # shear and the median unclamping >= thr
        self.rule = rule
        self.thr, self.turn, self.connection, self.minper = thr, turn, connection, minper
        self.kagan, self.glob, self.noindirect = kagan, glob, noindirect
        # the most a rupture may jump in total, metres (the sum of its jumps' near.csv distances); None: no limit
        self.capm = int(round(cumjump * 1000)) if cumjump else None
        self.nmu = int(round(mumax * 100)) + 1
        self.wt = friction_weights(self.nmu, taper)   # friction taper weights (None: plain median)
        self.stiff = stiff if stiff is not None else W.stiffness()
        self.touch = W.touching(tol)
        junction = self.junction = W.junctions(tol)
        kag = W.kagan_pairs() if kagan < 180 else {}
        self.counts = dict(emitted=0, tests=0, passed=0)
        # each subsection's unit direction (forward), for the checks against the whole rupture
        self.U = [(W.E[i] - W.S[i]) / math.sqrt(float((W.E[i] - W.S[i]) @ (W.E[i] - W.S[i]))) for i in range(W.n)]
        # Kagan angles between fault sections (each its first subsection's mechanism), stored as float32 as Build does
        self.KP = None
        if glob and kagan < 180:
            mech = W.mechanisms()
            first = {}
            for i in range(W.n):
                first.setdefault(W.parent[i], i)
            self.KP = {}
            ax = {p: dc_axes(*mech[i]) for p, i in first.items()}
            ps = sorted(ax)
            for a in ps:
                for b in ps:
                    if b >= a:
                        v = float(np.float32(kagan_axes(ax[a], ax[b])))
                        self.KP[(a, b)] = self.KP[(b, a)] = v
        # candidate landings: for each departure s and direction d, each (j, e) passing the jump tests
        nb = W.near(dist)
        cand = {}
        for s in range(W.n):
            for d in (0, 1):
                v = W.travel(s, d)
                lst = []
                for j, dm in nb[s]:
                    if not W.ins[j] or not W.ins[s]:
                        continue
                    if kagan < 180 and kag.get((s, j), 0.0) > kagan:
                        continue
                    for e in (0, 1):
                        path = W.trail(j, e) - W.lead(s, d)
                        aD = angle(v, W.travel(j, e))
                        at_junction = (s, 1 if d == 0 else 0, j, 0 if e == 0 else 1) in junction
                        aE = 0.0 if at_junction else angle(v, path)
                        aF = 0.0 if at_junction else angle(path, W.travel(j, e))
                        if aE < turn and aD < turn and aF < 90:
                            lst.append((j, e, dm, 0 if at_junction else dm))   # a junction jump counts 0 toward the total
                cand[(s, d)] = lst
        if connection == 'closest':      # per (departing fault, direction, landing fault): the closest pair(s)
            best = {}
            for (s, d), lst in cand.items():
                for j, e, dm, _ in lst:
                    k = (W.parent[s], d, W.parent[j])
                    best[k] = min(best.get(k, 10**12), dm)
            cand = {(s, d): [x for x in lst if x[2] == best[(W.parent[s], d, W.parent[x[0]])]]
                    for (s, d), lst in cand.items()}
        self.cand = {k: [(x[0], x[1]) for x in v] for k, v in cand.items()}
        self.candm = {k: [x[3] for x in v] for k, v in cand.items()}   # each entry's jump distance toward the total, metres (0 at a junction)
        self.jumpm = {(s, j): dm for s in range(W.n) for j, dm in nb[s]}      # every pair's jump distance, metres
        self.seen = set()
        self.out = []

    # ---- the rules at a switch ----
    def whole_ok(self, path, dirs, j, e):
        """No indirect paths; direction and Kagan against every subsection so far."""
        par = self.W.parent
        if self.noindirect:
            cur = par[path[-1]]
            for p in path:
                if par[p] != cur and (par[p], par[j]) in self.touch:
                    return False
        if not self.glob:
            return True
        cl = math.cos(math.radians(self.turn))
        sj = 1.0 if e == 0 else -1.0
        for p, dp in zip(path, dirs):
            sp = 1.0 if dp == 0 else -1.0
            if sp * sj * float(self.U[p] @ self.U[j]) <= cl:
                return False
            if self.KP is not None and self.KP[(par[p], par[j])] > self.kagan:
                return False
        return True

    def score(self, j, sources):
        """One model's stress-test score on j (passes at >= thr): the pooled dCFF median ('cff'), or the larger of the
        median shear and the median unclamping ('shear_or_unclamping'); None if j has no stiffness."""
        if self.rule == 'cff':
            return pooled_median(self.stiff, j, sources, self.nmu, self.wt)
        r = shear_unclamp_medians(self.stiff, j, sources)
        return None if r is None else max(r)

    def coulomb(self, path, j):
        """(model 1, model 2): scores from every subsection so far, and without the last one."""
        m1 = self.score(j, path)
        m2 = self.score(j, path[:-1]) if len(path) > 1 else None
        return m1, m2

    def has_stiff(self, j):
        return j in self.stiff

    # ---- the walk ----
    def emit(self, path):
        self.counts['emitted'] += 1
        key = tuple(sorted(path))
        if key not in self.seen:
            self.seen.add(key)
            self.out.append([int(x) for x in path])

    def run(self):
        W = self.W
        for s0 in range(W.n):
            if not W.ins[s0]:
                continue
            for d0 in (0, 1):
                self.explore([s0], [d0], {W.parent[s0]}, s0, d0, 1, None, 0)
        return self

    def fits(self, cum, dm):
        return self.capm is None or cum + dm <= self.capm

    def plan(self, path, dirs, visited, s0, d, cum=0):
        """'bestpair': on entering a fault at s0, for each neighbouring fault the departure point ahead and landing with
        the highest min(model 1, model 2), if at least the threshold."""
        W = self.W
        best = {}
        p, ds = list(path), list(dirs)
        x, cl = s0, 1
        while True:
            if cl >= min(self.minper, W.psize[x]) and len(p) > 1:
                scored = set()
                for (j, e), dm in zip(self.cand[(x, d)], self.candm[(x, d)]):
                    if W.parent[j] in visited or not self.has_stiff(j) or j in scored:
                        continue
                    if not self.fits(cum, dm):
                        continue
                    if not any(self.whole_ok(p, ds, jj, ee) for jj, ee in self.cand[(x, d)] if jj == j):
                        continue
                    scored.add(j)
                    self.counts['tests'] += 1
                    m1 = self.score(j, p)
                    m2 = 0.0 if m1 < self.thr else self.score(j, p[:-1])
                    v = min(m1, m2)
                    if v >= self.thr:
                        b = best.get(W.parent[j])
                        if b is None or v > b[2]:
                            best[W.parent[j]] = (x, j, v)
            nx = W.next[x] if d == 0 else W.prev[x]
            if nx < 0 or not W.ins[nx]:
                break
            p.append(nx)
            ds.append(d)
            x = nx
            cl += 1
        pl = {}
        for dep, j, _ in best.values():
            for (jj, e), dm in zip(self.cand[(dep, d)], self.candm[(dep, d)]):
                if jj == j:
                    pl.setdefault(dep, []).append((j, e, dm))
        return pl

    def explore(self, path, dirs, visited, s, d, clen, plan, cum):
        W = self.W
        if self.connection == 'bestpair' and clen == 1:
            plan = self.plan(path, dirs, visited, s, d, cum)
        ok = clen >= min(self.minper, W.psize[s])
        if len(path) >= 2 and ok:
            self.emit(path)
        nx = W.next[s] if d == 0 else W.prev[s]
        if nx >= 0 and W.ins[nx]:
            self.explore(path + [nx], dirs + [d], visited, nx, d, clen + 1, plan, cum)
        if not ok:
            return
        jumps = []
        if self.connection == 'bestpair':
            for j, e, dm in plan.get(s, []):
                if W.parent[j] in visited or not self.whole_ok(path, dirs, j, e):
                    continue
                self.counts['passed'] += 1
                jumps.append((j, e, dm))
        elif self.connection == 'beststress':
            bestJ, scored = {}, set()
            for (j, e), dm in zip(self.cand[(s, d)], self.candm[(s, d)]):
                if W.parent[j] in visited or not self.has_stiff(j) or j in scored:
                    continue
                if not self.fits(cum, dm):
                    continue
                if not any(self.whole_ok(path, dirs, jj, ee) for jj, ee in self.cand[(s, d)] if jj == j):
                    continue
                scored.add(j)
                self.counts['tests'] += 1
                m1 = self.score(j, path)
                m2 = 0.0 if m1 < self.thr else (self.score(j, path[:-1]) if len(path) > 1 else -math.inf)   # no model 2: fails
                v = min(m1, m2)
                if v >= self.thr:
                    b = bestJ.get(W.parent[j])
                    if b is None or v > b[1]:
                        bestJ[W.parent[j]] = (j, v)
            for j, _ in bestJ.values():
                self.counts['passed'] += 1
                for (jj, e), dm in zip(self.cand[(s, d)], self.candm[(s, d)]):
                    if jj == j and self.whole_ok(path, dirs, j, e):
                        jumps.append((j, e, dm))
        else:                                          # 'closest' and 'all': every passing candidate
            for (j, e), dm in zip(self.cand[(s, d)], self.candm[(s, d)]):
                if W.parent[j] in visited or not self.has_stiff(j):
                    continue
                if not self.fits(cum, dm):
                    continue
                if not self.whole_ok(path, dirs, j, e):
                    continue
                self.counts['tests'] += 1
                m1 = self.score(j, path)
                if m1 < self.thr:
                    continue
                m2 = self.score(j, path[:-1]) if len(path) > 1 else -math.inf   # no model 2 after one subsection: fails
                if m2 < self.thr:
                    continue
                self.counts['passed'] += 1
                jumps.append((j, e, dm))
        for j, e, dm in jumps:
            self.explore(path + [j], dirs + [e], visited | {W.parent[j]}, j, e, 1, plan, cum + dm)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('work', help='the geometry cache folder'); ap.add_argument('subset'); ap.add_argument('out')
    ap.add_argument('--stiff', default=None, help='the stiffness cache folder (default: work)')
    ap.add_argument('--dist', type=float, default=15.0); ap.add_argument('--thr', type=float, default=0.1)
    ap.add_argument('--turn', type=float, default=135.0); ap.add_argument('--connection', default='bestpair')
    ap.add_argument('--minper', type=int, default=2); ap.add_argument('--kagan', type=float, default=180.0)
    ap.add_argument('--global', dest='glob', type=int, default=1); ap.add_argument('--noindirect', type=int, default=1)
    ap.add_argument('--tol', type=float, default=0.15); ap.add_argument('--mumax', type=float, default=1.0)
    ap.add_argument('--cumjump', type=float, default=None, help='the most a rupture may jump in total, km (default: no limit)')
    ap.add_argument('--taper', type=float, default=None, help='friction from which weights taper linearly to 0 at mumax (default: none)')
    ap.add_argument('--rule', default='cff', help="the stress test: cff (default) or shear_or_unclamping")
    a = ap.parse_args()
    t0 = time.time()
    R = Reference(a.work, a.subset, a.dist, a.thr, a.turn, a.connection, a.minper, a.kagan, bool(a.glob),
                  bool(a.noindirect), a.tol, a.mumax, stiff_dir=a.stiff, cumjump=a.cumjump, taper=a.taper,
                  rule=a.rule).run()
    json.dump(dict(ruptures=R.out, counts=R.counts, unique=len(R.out), seconds=time.time() - t0), open(a.out, 'w'))
    print(f'reference: emitted {R.counts["emitted"]}, unique {len(R.out)}, jump tests {R.counts["tests"]}, '
          f'passed {R.counts["passed"]}; {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
