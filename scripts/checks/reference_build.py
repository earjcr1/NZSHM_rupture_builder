"""Reference rupture builder (2026-12-07): the rules of rupture_builder.ipynb's first cell, implemented a second time in
Python, independently of Build.java, for differential testing on small regions (Wellington, lower North Island). Slow
(pure Python), exact: it reproduces Build.java's numbers to the last bit where the rules are the same, so that any
difference in the ruptures, or in the counters (emitted, jump tests, passed), is a difference in the rules as coded.

Where the rules leave an order open (ties between equal scores, which of two equal candidates a plan keeps), this follows
Build.java's documented order: candidates in near.csv's order, the first of equals kept.

    python reference_build.py WORK_DIR SUBSET OUT.json [--dist 15] [--thr 0.1] [--turn 135] [--connection bestpair]
        [--minper 2] [--kagan 180] [--global 1] [--noindirect 1] [--tol 0.15] [--mumax 1.0]
        [--jump-limit stress --pmin 0.001 --sdrop 3 --areas AREAS.csv --pscore coulomb] [--landing subsection|minimum]

Writes OUT.json: the ruptures (each as its subsections in order of travel), and the counters.
"""
import argparse
import json
import math
import sys
import time

import numpy as np

from common import Work, angle, cff01_score, dc_axes, friction_weights, pooled_median, shear_unclamp_medians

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
                 rule='cff', jump_limit='distance', pmin=None, sdrop=3.0, areas=None, pscore='coulomb', landing='subsection',
                 selectall=False, widths=None, width_mode='total'):
        W = self.W = Work(work, subset, stiff_dir)
        if rule not in ('cff', 'shear_or_unclamping', 'cff_01', 'cff_01_C'):
            raise ValueError(f'rule {rule!r}: cff, shear_or_unclamping, cff_01 or cff_01_C')
        # 'cff_01_C' (2026-12-11): 'cff_01' with each model's sources slipping by that model's average slip (common.slip_of,
        # from areas) instead of 1 m. Below, self.rule 'cff_01' stands for both, self.slip_area tells them apart.
        if rule == 'cff_01_C' and jump_limit == 'stress':
            raise ValueError("cff_01_C with jump_limit 'stress' is not supported (the slip would apply twice)")
        self.c01c = rule == 'cff_01_C'
        rule = 'cff_01' if self.c01c else rule
        # 'cff_01' (2026-12-10): the median dCFF over the patches at the most favourable friction of the sweep, the same in
        # both models (common.cff01_score); scored on both models together, not one model at a time
        # the stress test (2026-12-08): 'cff' the pooled dCFF median >= thr; 'shear_or_unclamping' the larger of the median
        # shear and the median unclamping >= thr
        self.rule = rule
        # the jump limit (2026-12-08): 'distance' the total jump distance (cumjump); 'stress' the product over switches of
        # P = min(1, D x c / sdrop) >= pmin, c the lower of the two models' scores (pscore 'coulomb': the pooled dCFF median;
        # 'stress_test': the run's own test score), D the slip so far (M = log10 A + 4.2, the export's scaling); P = 1 at a
        # junction. The budget state ('cum' below) is then the sum of log10 P so far.
        if jump_limit not in ('distance', 'stress') or pscore not in ('coulomb', 'stress_test'):
            raise ValueError(f'jump_limit {jump_limit!r}, pscore {pscore!r}')
        self.plimit = jump_limit == 'stress'
        if self.plimit or self.c01c:
            if self.plimit:
                self.lmin, self.sdrop, self.pscore_test = math.log10(pmin), sdrop, pscore == 'stress_test'
            if isinstance(areas, str):
                with open(areas) as f:
                    f.readline()
                    areas = [float(l.split(',')[1]) for l in f if l.strip()]
            self.area = list(areas)
        self.slip_area = self.area if self.c01c else None
        # the landing's receivers (2026-12-08): 'subsection' the landing subsection alone; 'minimum' the first minper
        # subsections of the landing fault in the direction of travel (fewer where it, or the subset, ends), pooled. A
        # landing's score then depends on its direction: 'bestpair' and 'beststress' rank a landing by the higher of its
        # passing directions' scores, and keep only the directions that pass.
        if landing not in ('subsection', 'minimum'):
            raise ValueError(f'landing {landing!r}: subsection or minimum')
        self.landing = landing
        # selectall (Build's -Dselectall=true, 2026-12-09): 'bestpair' and 'beststress' choose each neighbouring fault's
        # landing among all candidates, the jump budget then applied to the one chosen (a larger budget keeps every
        # rupture of a smaller one: nested sets); off, landings beyond the budget left are not candidates
        self.selectall = bool(selectall)
        # the width rule (Build's args 26-27, 2026-12-11): widths, a csv of id,width_km,length_km (section_areas.write_widths).
        # width_mode 'total': after the walk, a rupture is removed when its smallest total jump (m) exceeds 1000 x its
        # length-weighted mean width (meanwidth_m); the walk's budget is capped at the widest subsection of the subset.
        # 'single': a jump may be no longer than the departure subsection's width, checked where the jump budget is.
        # Not with the stress jump limit.
        self.width_m = self.width_len = None
        if widths is not None:
            with open(widths) as f:
                f.readline()
                rows = [l.split(',') for l in f if l.strip()]
            self.width_m = [float(t[1]) * 1000 for t in rows]
            self.width_len = [float(t[2]) for t in rows]
        if self.width_m is not None and self.plimit:
            raise ValueError('the width rule works with the distance jump limit only')
        if width_mode not in ('total', 'single'):
            raise ValueError(f'width_mode {width_mode!r}: total or single')
        self.width_single = width_mode == 'single'
        # strictly above the threshold passes (2026-12-11), as Build does it: one double above thr, so >= self.thr is > thr
        self.thr_in = thr
        self.thr, self.turn, self.connection, self.minper = math.nextafter(thr, math.inf), turn, connection, minper
        self.kagan, self.glob, self.noindirect = kagan, glob, noindirect
        # the most a rupture may jump in total, metres (the sum of its jumps' near.csv distances); None: no limit
        self.capm = int(round(cumjump * 1000)) if cumjump else None
        if self.width_m is not None and not self.width_single:   # past the widest subsection no rupture can pass
            cap = math.floor(max(self.width_m[i] for i in range(W.n) if W.ins[i]))
            self.capm = cap if self.capm is None else min(self.capm, cap)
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
                            lst.append((j, e, dm, 0 if at_junction else dm, at_junction))   # a junction jump counts 0 toward the total
                cand[(s, d)] = lst
        if connection == 'closest':      # per (departing fault, direction, landing fault): the closest pair(s)
            best = {}
            for (s, d), lst in cand.items():
                for j, e, dm, _, _ in lst:
                    k = (W.parent[s], d, W.parent[j])
                    best[k] = min(best.get(k, 10**12), dm)
            cand = {(s, d): [x for x in lst if x[2] == best[(W.parent[s], d, W.parent[x[0]])]]
                    for (s, d), lst in cand.items()}
        self.cand = {k: [(x[0], x[1]) for x in v] for k, v in cand.items()}
        self.candm = {k: [x[3] for x in v] for k, v in cand.items()}   # each entry's jump distance toward the total, metres (0 at a junction)
        self.candj = {k: [x[4] for x in v] for k, v in cand.items()}   # each entry at a junction?
        self.jumpm = {(s, j): dm for s in range(W.n) for j, dm in nb[s]}      # every pair's jump distance, metres
        self.seen = set()
        self.out = []
        self.best = {}   # set of subsections -> (its smallest total jump, metres, and the paths that have it); Build stores one of those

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

    def run_of(self, j, e):
        """The receivers scored for a landing on j continuing in direction e."""
        if self.landing == 'subsection':
            return (j,)
        W, k, r, x = self.W, min(self.minper, self.W.psize[j]), [], j
        while len(r) < k:
            r.append(x)
            x = W.next[x] if e == 0 else W.prev[x]
            if x < 0 or not W.ins[x]:
                break
        return tuple(r)

    def run_ok(self, j, e):
        return all(x in self.stiff for x in self.run_of(j, e))

    def score(self, j, sources):
        """One model's stress-test score on receiver j, or receivers j pooled (passes at >= thr): the pooled dCFF median
        ('cff'), or the larger of the median shear and the median unclamping ('shear_or_unclamping'); None if a receiver
        has no stiffness."""
        if self.rule == 'cff':
            return pooled_median(self.stiff, j, sources, self.nmu, self.wt)
        r = shear_unclamp_medians(self.stiff, j, sources)
        return None if r is None else max(r)

    def pair_score(self, r, path):
        """A landing's score with receivers r after path: min(model 1, model 2) ('cff', 'shear_or_unclamping'), or the
        cff_01 score; None if a receiver has no stiffness; -inf without a model 2 (fails)."""
        if self.rule == 'cff_01':
            return cff01_score(self.stiff, r, path, self.nmu, self.slip_area)
        m1 = self.score(r, path)
        if m1 is None:
            return None
        if len(path) <= 1:
            return -math.inf
        m2 = self.score(r, path[:-1])
        return None if m2 is None else min(m1, m2)

    def coulomb(self, path, j, e=0):
        """(model 1, model 2): scores of a landing on j in direction e from every subsection so far, and without the last."""
        r = self.run_of(j, e)
        m1 = self.score(r, path)
        m2 = self.score(r, path[:-1]) if len(path) > 1 else None
        return m1, m2

    def score_dirs(self, x, d, j, path, dirs, cum):
        """'bestpair' and 'beststress': {e: min(model 1, model 2)} for a landing on j from x (direction d) in each direction
        with an entry, scored where its receivers have stiffness and it passes the whole-rupture checks; a direction
        failing those shares the other's score when their receivers are the same (always so under 'subsection'). Then
        {e: log10 P} (JUMP_LIMIT 'stress'), and the landing's score: the highest of the directions that pass (>= thr, and
        an entry at a junction or the budget left), or None."""
        has = {e for jj, e in self.cand[(x, d)] if jj == j}
        ok = {e for e in has if self.run_ok(j, e) and self.whole_ok(path, dirs, j, e)}
        ve = {}
        for e in (0, 1):
            if e not in ok:
                continue
            if e == 1 and 0 in ok and self.run_of(j, 1) == self.run_of(j, 0):
                ve[1] = ve[0]
                continue
            r = self.run_of(j, e)
            if self.rule == 'cff_01':
                ve[e] = cff01_score(self.stiff, r, path, self.nmu, self.slip_area)
                continue
            m1 = self.score(r, path)
            m2 = 0.0 if m1 < self.thr else (self.score(r, path[:-1]) if len(path) > 1 else -math.inf)   # no model 2: fails
            ve[e] = min(m1, m2)
        for e in (0, 1):
            if e in has and e not in ve and (1 - e) in ve and self.run_of(j, e) == self.run_of(j, 1 - e):
                ve[e] = ve[1 - e]
        lpe, v = {}, None
        for e in (0, 1):
            if e not in ve or ve[e] < self.thr:
                continue
            if self.plimit:
                lpe[e] = self.jump_lp(j, e, path, ve[e])
                if not self.any_within(x, d, j, e, cum, lpe[e]):
                    continue
            if v is None or ve[e] > v:
                v = ve[e]
        return ve, lpe, v

    def jump_lp(self, j, e, path, v):
        """JUMP_LIMIT 'stress': log10 P of a switch to j from path, its stress-test score v = min(model 1, model 2) given."""
        if self.rule == 'cff' or self.pscore_test:
            c = v
        else:
            r = self.run_of(j, e)
            c = min(pooled_median(self.stiff, r, path, self.nmu, self.wt), pooled_median(self.stiff, r, path[:-1], self.nmu, self.wt))
        A = 0.0
        for x in path:
            A += self.area[x]
        M = math.log10(A) + 4.2
        D = 10 ** (1.5 * M + 9.05) / (3e10 * A * 1e6)
        k = D * c / self.sdrop
        return 0.0 if k >= 1 else (math.log10(k) if k > 0 else -math.inf)

    def any_within(self, x, d, j, e, cum, lpj):
        """An entry (j, e) (from x, d) at a junction (P = 1), or the budget left for lpj."""
        return cum + lpj >= self.lmin or any(jn for (jj, ee), jn in zip(self.cand[(x, d)], self.candj[(x, d)]) if jj == j and ee == e)

    def has_stiff(self, j):
        return j in self.stiff

    # ---- the walk ----
    def emit(self, path, cum=0):
        self.counts['emitted'] += 1
        key = tuple(sorted(path))
        c = 0 if self.plimit else cum   # Build keys a path by its total jump in metres (0 under the stress limit: the first stays)
        if key not in self.seen:
            self.seen.add(key)
            self.out.append([int(x) for x in path])
            self.best[key] = (c, {tuple(int(x) for x in path)})
        else:
            b = self.best[key]
            if c < b[0]:
                self.best[key] = (c, {tuple(int(x) for x in path)})
            elif c == b[0]:
                b[1].add(tuple(int(x) for x in path))

    def run(self):
        W = self.W
        for s0 in range(W.n):
            if not W.ins[s0]:
                continue
            for d0 in (0, 1):
                self.explore([s0], [d0], {W.parent[s0]}, s0, d0, 1, None, 0.0 if self.plimit else 0)
        if self.width_m is not None and not self.width_single:   # the width rule 'total', on each complete rupture
            keep = [p for p in self.out if self.best[tuple(sorted(p))][0] <= self.meanwidth_m(p)]
            self.counts['width_removed'] = len(self.out) - len(keep)
            self.out = keep
        return self

    def meanwidth_m(self, sub):
        """The length-weighted mean down-dip width (m) of a set of subsections, summed in increasing id order, as Build does."""
        lw = l = 0.0
        for x in sorted(int(v) for v in sub):
            lw += self.width_len[x] * self.width_m[x]
            l += self.width_len[x]
        return lw / l

    def fits(self, cum, dm, s):
        """The jump budget and the width rule: may a jump of dm metres from subsection s be taken?"""
        if self.plimit:
            return True
        if self.capm is not None and cum + dm > self.capm:
            return False
        return self.width_m is None or not self.width_single or dm <= self.width_m[s]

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
                    if not self.selectall and not self.fits(cum, dm, x):
                        continue
                    if not any(self.run_ok(jj, ee) and self.whole_ok(p, ds, jj, ee) for jj, ee in self.cand[(x, d)] if jj == j):
                        continue
                    scored.add(j)
                    self.counts['tests'] += 1
                    ve, lpe, v = self.score_dirs(x, d, j, p, ds, cum)
                    if v is not None:
                        b = best.get(W.parent[j])
                        if b is None or v > b[2]:
                            best[W.parent[j]] = (x, j, v, ve, lpe)
            nx = W.next[x] if d == 0 else W.prev[x]
            if nx < 0 or not W.ins[nx]:
                break
            p.append(nx)
            ds.append(d)
            x = nx
            cl += 1
        pl = {}
        for dep, j, _, ve, lpe in best.values():
            for (jj, e), dm, jn in zip(self.cand[(dep, d)], self.candm[(dep, d)], self.candj[(dep, d)]):
                if jj == j and e in ve and ve[e] >= self.thr:      # only the directions that pass
                    if self.plimit:
                        if not jn and cum + lpe[e] < self.lmin:
                            continue
                        pl.setdefault(dep, []).append((j, e, 0.0 if jn else lpe[e]))
                    else:
                        pl.setdefault(dep, []).append((j, e, dm))
        return pl

    def explore(self, path, dirs, visited, s, d, clen, plan, cum):
        W = self.W
        if self.connection == 'bestpair' and clen == 1:
            plan = self.plan(path, dirs, visited, s, d, cum)
        ok = clen >= min(self.minper, W.psize[s])
        if len(path) >= 2 and ok:
            self.emit(path, cum)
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
                if not self.plimit and not self.fits(cum, dm, s):   # (the plan's budget: under selectall, here)
                    continue
                jumps.append((j, e, dm))
        elif self.connection == 'beststress':
            bestJ, scored = {}, set()
            for (j, e), dm in zip(self.cand[(s, d)], self.candm[(s, d)]):
                if W.parent[j] in visited or not self.has_stiff(j) or j in scored:
                    continue
                if not self.selectall and not self.fits(cum, dm, s):
                    continue
                if not any(self.run_ok(jj, ee) and self.whole_ok(path, dirs, jj, ee) for jj, ee in self.cand[(s, d)] if jj == j):
                    continue
                scored.add(j)
                self.counts['tests'] += 1
                ve, lpe, v = self.score_dirs(s, d, j, path, dirs, cum)
                if v is not None:
                    b = bestJ.get(W.parent[j])
                    if b is None or v > b[1]:
                        bestJ[W.parent[j]] = (j, v, ve, lpe)
            for j, _, ve, lpe in bestJ.values():
                self.counts['passed'] += 1
                for (jj, e), dm, jn in zip(self.cand[(s, d)], self.candm[(s, d)], self.candj[(s, d)]):
                    if jj == j and e in ve and ve[e] >= self.thr and self.whole_ok(path, dirs, j, e):
                        if not self.fits(cum, dm, s):
                            continue
                        if self.plimit:
                            if not jn and cum + lpe[e] < self.lmin:
                                continue
                            jumps.append((j, e, 0.0 if jn else lpe[e]))
                        else:
                            jumps.append((j, e, dm))
        else:                                          # 'closest' and 'all': every passing candidate
            for (j, e), dm, jn in zip(self.cand[(s, d)], self.candm[(s, d)], self.candj[(s, d)]):
                if W.parent[j] in visited or not self.run_ok(j, e):
                    continue
                if not self.fits(cum, dm, s):
                    continue
                if not self.whole_ok(path, dirs, j, e):
                    continue
                self.counts['tests'] += 1
                r = self.run_of(j, e)
                if self.rule == 'cff_01':
                    v = cff01_score(self.stiff, r, path, self.nmu, self.slip_area)
                    if v < self.thr:
                        continue
                else:
                    m1 = self.score(r, path)
                    if m1 < self.thr:
                        continue
                    m2 = self.score(r, path[:-1]) if len(path) > 1 else -math.inf   # no model 2 after one subsection: fails
                    if m2 < self.thr:
                        continue
                    v = min(m1, m2)
                if self.plimit:
                    dm = 0.0 if jn else self.jump_lp(j, e, path, v)
                    if cum + dm < self.lmin:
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
    ap.add_argument('--rule', default='cff', help="the stress test: cff (default), shear_or_unclamping, cff_01 or cff_01_C")
    ap.add_argument('--jump-limit', default='distance'); ap.add_argument('--pmin', type=float, default=None)
    ap.add_argument('--sdrop', type=float, default=3.0); ap.add_argument('--areas', default=None)
    ap.add_argument('--pscore', default='coulomb')
    ap.add_argument('--landing', default='subsection', help="the landing's receivers: subsection (default) or minimum")
    ap.add_argument('--selectall', type=int, default=0, help="1: Build's -Dselectall=true")
    ap.add_argument('--widths', default=None, help='the width rule: a csv of id,width_km (section_areas.write_widths)')
    ap.add_argument('--width-mode', default='total', help='the width rule: total (default) or single')
    a = ap.parse_args()
    t0 = time.time()
    R = Reference(a.work, a.subset, a.dist, a.thr, a.turn, a.connection, a.minper, a.kagan, bool(a.glob),
                  bool(a.noindirect), a.tol, a.mumax, stiff_dir=a.stiff, cumjump=a.cumjump, taper=a.taper,
                  rule=a.rule, jump_limit=a.jump_limit, pmin=a.pmin, sdrop=a.sdrop, areas=a.areas, pscore=a.pscore,
                  landing=a.landing, selectall=a.selectall, widths=a.widths, width_mode=a.width_mode).run()
    json.dump(dict(ruptures=R.out, counts=R.counts, unique=len(R.out), seconds=time.time() - t0), open(a.out, 'w'))
    print(f'reference: emitted {R.counts["emitted"]}, unique {len(R.out)}, jump tests {R.counts["tests"]}, '
          f'passed {R.counts["passed"]}; {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
