"""The checkup (2026-12-07): a built run's health check, the notebook's last step. Read-only, from the run's own outputs
and the work directory's caches; it re-derives every rule independently of Build.java (common.py, reference_build.py)
and checks the run's ruptures against them.

    python checkup.py RUN_DIR [--sample 2000] [--seed 0]

Writes RUN_DIR/checkup_report.txt (flags first) and prints it. Parts:
1. The run: settings.json against the build log's own statement of its rules; the build complete (every start done,
   not stopped by MAX_MINUTES or MAX_RUPTURES); ruptures.bin's count against the log's unique count.
2. Shape, every rupture (vectorised): runs along each fault contiguous and one-way, no fault twice, at least
   MIN_PER_FAULT subsections on each fault (all of a smaller one), at least 2 subsections, only faults in the subset,
   no duplicates (order-free 128-bit keys).
3. The rules at every switch, on SAMPLE multi-fault ruptures (all if fewer): the landing a candidate (within DIST_KM,
   Kagan, jump path, pivot and turn tests or a junction; the closest pair under 'closest'); the checks against the whole
   rupture so far (direction, Kagan, no indirect paths, no detour); the Coulomb test (both models above DCFF_MIN_MPA); under
   'bestpair', the switch the best-scoring pair for its next fault, planned on entering the departing fault.
   And prefix closure: Build records a rupture at every step once its last fault has MIN_PER_FAULT subsections, so
   every such prefix of a rupture must be in the set too.
4. Margins: the Coulomb scores' distance above the threshold (in MPa); the odds that Build's 64-bit dedupe hash dropped a rupture
   (a collision); the size of the set.
5. The exported rupture set, rupture_set/ (2026-12-08; what the Gibbs sampler reads): the files an NZSHM22 rupture set
   has; indices.csv the same ruptures as ruptures.bin, in order of travel; the build's fault sections; average slips as
   the Gibbs workflow checks them.
6. The thinning (2026-12-11; runs with ruptures_all.bin and thinning.npz, scripts/thinning.py): parts 1-3 then check the
   build's own set, ruptures_all.bin, and part 2 the thinned ruptures.bin too; here: the rule recomputed from
   scalars_all.npz (sum of P = exp(-R / r0), N, R_cut the N-th smallest R, the kept set every rupture with R <= R_cut);
   ruptures.bin the kept rows of ruptures_all.bin; the total jumps thinning.py computed against the reference's at the
   sampled ruptures of part 3; M against log10(area) + 4.2 on 20,000 ruptures. A run thinned by the Jaccard thinning
   (2026-12-10 to 2026-12-11, retired) is flagged: check it with the code of its own commit.
   The relative Coulomb thinning (2026-12-14; thinning.npz with log10_P_cut, relative_p.npz from scripts/relative_p.py):
   N, P_cut and the kept set recomputed from relative_p.npz (every rupture with P >= the N-th highest P), its P the
   higher of the two orders (the reversed only where buildable), and the relative P of 200 sampled ruptures, both orders,
   recomputed with the reference builder's plans (relp_reference), with the stored order's switches all planned.
Selectall (2026-12-10) and the width rule (2026-12-11): the reference builds with them as settings.json records them. A run with the length rule (2026-12-08
to 2026-12-11, retired) is refused: check it with the code of its own commit. So is a run with JUMP_LIMIT 'stress' or
STRESS_TEST 'cff_01_C' (both removed 2026-12-14), and a 'bestpair' or 'beststress' run ranked before 2026-12-14 (by
min(model 1, model 2) of its own test's score, not model 1's pooled dCFF median: its build.log has no 'ranking:' line).
"""
import argparse
import math
import multiprocessing as mp
import os
import re
import random
import sys
import time
from collections import Counter

import numpy as np
import numba as nb

from common import build_counts, run_settings
from reference_build import Reference

BIG_SET = 5_000_000           # flag: more ruptures than this
BIG_FAULTS = 20               # flag: ruptures with more faults than this


_G = {}      # what the worker processes read (forked: the reference, the build), set before the pool starts


def _switch_job(q):
    """Part 3 for one sampled rupture: check_switches, and the total jump after each switch checked."""
    info = {}
    v, k, sc = check_switches(_G['ref'], rupture(_G['buf'], _G['off'], q), _G['ref'].thr, _G.setdefault('plans', {}), info)
    return v, k, sc, info.get('cum', [])


def _relp_job(x):
    """Part 6 for one sampled rupture: its relative P by the reference, in its stored order and reversed."""
    r = rupture(_G['buf'], _G['off'], x)
    return relp_reference(_G['ref'], r) + relp_reference(_G['ref'], r[::-1])


def pmap(fn, items, threads):
    """fn over items, in order, on this many processes (forked, so they share _G; 1: here)."""
    items = list(items)
    if threads <= 1 or len(items) < 2:
        return [fn(x) for x in items]
    with mp.get_context('fork').Pool(min(threads, len(items))) as pool:
        return pool.map(fn, items, chunksize=max(1, len(items) // (8 * threads)))


def read_raw(path):
    """A .bin's values (native int16): per rupture its length, then its subsections in order of travel."""
    buf = np.fromfile(path, dtype=np.int16)
    buf.byteswap(inplace=True)
    return buf


@nb.njit(cache=True)
def offsets(buf):
    """Where each rupture's length value sits in buf."""
    n = 0
    k = 0
    while k < len(buf):
        n += 1
        k += 1 + buf[k]
    off = np.empty(n, np.int64)
    k = 0
    for i in range(n):
        off[i] = k
        k += 1 + buf[k]
    return off


def read_flat(path):
    """ruptures.bin as one flat array of subsections, each rupture's start offset and length."""
    raw = read_raw(path)
    off = offsets(raw)
    lens = raw[off].astype(np.int64)
    keep = np.ones(len(raw), bool)
    keep[off] = False
    return raw[keep].astype(np.int32), off - np.arange(len(off)), lens


def rupture(buf, off, i):
    """Rupture i of a .bin's values, as a tuple of subsections in order of travel."""
    k = int(off[i])
    return tuple(int(x) for x in buf[k + 1:k + 1 + int(buf[k])])


SHAPE = ('a run along a fault not contiguous', 'a run along a fault reversing direction',
         'a fault with fewer than MIN_PER_FAULT subsections', 'a fault visited twice', 'fewer than 2 subsections',
         'a fault outside the subset')


@nb.njit(cache=True)
def shape_pass(buf, off, parent, nxt, prv, psize, ins, minper, c1, c2):
    """Every rupture's shape, one pass (no per-subsection arrays: 20 million ruptures fit): per rupture a bit per
    violation in SHAPE's order, its number of runs (faults), and its order-free 128-bit key (the wrapping sums of two
    random 64-bit codes per subsection)."""
    n = len(off)
    bad = np.zeros(n, np.int8)
    nruns = np.zeros(n, np.int32)
    k1 = np.zeros(n, np.uint64)
    k2 = np.zeros(n, np.uint64)
    seen = np.full(int(parent.max()) + 1, -1, np.int64)     # the last rupture that visited each fault
    for r in range(n):
        k0 = off[r]
        m = buf[k0]
        b = 0
        if m < 2:
            b |= 16
        a1 = np.uint64(0)
        a2 = np.uint64(0)
        prev = -1
        first = -1
        runlen = 0
        dprev = -1
        runs = 0
        for q in range(m):
            s = np.int64(buf[k0 + 1 + q])
            if not ins[s]:
                b |= 32
            a1 += c1[s]
            a2 += c2[s]
            if q == 0 or parent[s] != parent[prev]:
                if q > 0 and runlen < min(minper, psize[first]):
                    b |= 4
                runs += 1
                if seen[parent[s]] == r:
                    b |= 8
                seen[parent[s]] = r
                first = s
                runlen = 1
                dprev = -1
            else:
                fwd = nxt[prev] == s
                bwd = prv[prev] == s
                if not fwd and not bwd:
                    b |= 1
                d = 0 if fwd else 1
                if dprev >= 0 and d != dprev:
                    b |= 2
                dprev = d
                runlen += 1
            prev = s
        if m > 0 and runlen < min(minper, psize[first]):
            b |= 4
        bad[r] = b
        nruns[r] = runs
        k1[r] = a1
        k2[r] = a2
    return bad, nruns, k1, k2


@nb.njit(cache=True)
def rows_equal(a, off_a, b, off_b, rows):
    """Rupture k of b is rupture rows[k] of a, for every k; returns the number that differ."""
    nd = 0
    for k in range(len(off_b)):
        x = off_a[rows[k]]
        y = off_b[k]
        m = b[y]
        if a[x] != m:
            nd += 1
            continue
        for q in range(1, m + 1):
            if a[x + q] != b[y + q]:
                nd += 1
                break
    return nd


def shape_report(name, buf, off, W, minper, c1, c2, say, flags):
    """Part 2 for one .bin: the violations, faults per rupture, duplicates; returns (runs per rupture, sorted keys)."""
    bad, nruns, k1, k2 = shape_pass(buf, off, W.parent.astype(np.int64), W.next.astype(np.int64), W.prev.astype(np.int64),
                                    W.psize.astype(np.int64), W.ins.astype(np.bool_), minper, c1, c2)
    viol = {SHAPE[i]: int(((bad >> i) & 1).sum()) for i in range(len(SHAPE))}
    order = np.lexsort((k2, k1))
    ks = np.stack([k1[order], k2[order]], 1)
    viol['duplicate rupture'] = int(np.all(ks[1:] == ks[:-1], axis=1).sum())
    viol = {k: v for k, v in viol.items() if v}
    nf = dict(zip(*[x.tolist() for x in np.unique(nruns, return_counts=True)]))
    say(f'  {name}: {len(off):,} ruptures; faults per rupture: ' + ', '.join(f'{k}: {v:,}' for k, v in sorted(nf.items())))
    if viol:
        flags.append(f'shape ({name}): ' + '; '.join(f'{v:,} ruptures with {k}' for k, v in viol.items()))
    say(f'  violations: {viol if viol else "none"}')
    return nruns, nf, ks


def runs_of(r, par):
    out = [[r[0]]]
    for a, b in zip(r[:-1], r[1:]):
        if par[a] == par[b]:
            out[-1].append(b)
        else:
            out.append([b])
    return out


def run_direction(x, W):
    """Direction of travel along a run (0 forward, 1 backward); None for a one-subsection run."""
    return (0 if x[1] == W.next[x[0]] else 1) if len(x) >= 2 else None


def check_switches(ref, r, thr, plans=None, info=None):
    """Check every fault switch of rupture r (subsections in order of travel) against the rules.
    Returns (violation or None, switch index, [Coulomb scores at the switches checked]). info (a dict): 'cum', the total
    jump after each switch checked (metres)."""
    W, par = ref.W, ref.W.parent
    rs = runs_of(r, par)
    # a one-subsection run's direction is the one its switch was validated under (tried both ways)
    rdir = [run_direction(x, W) for x in rs]
    scores, pos = [], 0
    cum = 0                              # cum: the jump distance so far, metres
    hist = []                            # the faults left so far: (departure subsection, cum before it, its plan's crossings)
    for k in range(1, len(rs)):
        dep_run, land_run = rs[k - 1], rs[k]
        pos += len(dep_run)
        prefix = list(r[:pos])
        s, j = prefix[-1], land_run[0]
        ds = [rdir[k - 1]] if rdir[k - 1] is not None else [0, 1]
        es = [rdir[k]] if rdir[k] is not None else [0, 1]

        def dirs_for(dsel):
            out = []
            for q, x in enumerate(rs[:k]):
                out += [rdir[q] if rdir[q] is not None else dsel] * len(x)
            return out
        okc = [(d, e) for d in ds for e in es if (j, e) in ref.cand.get((s, d), [])]
        if not okc:
            return 'landing not a candidate (distance, Kagan, jump path, pivot, turn, connection rule)', k, scores
        okw = [(d, e) for d, e in okc if ref.whole_ok(prefix, dirs_for(d), j, e)]
        if not okw:
            return 'fails a check against the whole rupture so far (direction, Kagan, no indirect paths)', k, scores
        okw = [(d, e) for d, e in okw if ref.detour_ok(hist, cum, j, ref.entry_m(s, d, j, e))]
        if not okw:
            return 'no detour: a fault left earlier had a planned crossing to this fault shorter than the jumps taken', k, scores
        # the stress test per landing direction (under LANDING_RECEIVER 'minimum' the receivers depend on it): the
        # directions left are those that pass
        sce = {}
        for e in sorted({e for _, e in okw}):
            v = ref.pair_score(ref.run_of(j, e), prefix)     # min(model 1, model 2) (pass/fail), or the cff_01 score
            sce[e] = None if v is None or v == -math.inf else v
        known = [v for v in sce.values() if v is not None]
        scores.append(max(known) if known else None)
        okw = [(d, e) for d, e in okw if sce[e] is not None and sce[e] >= thr]
        if not okw:
            return 'Coulomb score not above the threshold', k, scores
        if ref.connection == 'bestpair':
            entry = pos - len(dep_run)
            pref0 = list(r[:entry + 1])
            vis = {par[x] for x in pref0}
            hit = False
            pls = {}
            for d in sorted({d for d, _ in okw}):
                key = (tuple(pref0), d, cum, tuple((a, c0) for a, c0, _ in hist))
                pl = plans.get(key) if plans is not None else None
                if pl is None:
                    pl = ref.plan(pref0, dirs_for(d)[:entry + 1], vis, pref0[-1], d, cum, tuple(hist))
                    if plans is not None:
                        plans[key] = pl
                pls[d] = pl
                es_d = {e for dd, e in okw if dd == d}
                hit |= any(x[0] == j and x[1] in es_d for x in pl.get(s, []))
            if not hit:
                return 'bestpair: not the best-scoring pair for its next fault', k, scores
        if rdir[k - 1] is None:
            rdir[k - 1] = okw[0][0]
        if rdir[k] is None:
            rdir[k] = next(e for d, e in okw if d == rdir[k - 1])
        junc = (s, 1 if rdir[k - 1] == 0 else 0, j, 0 if rdir[k] == 0 else 1) in ref.junction
        dmj = 0 if junc else ref.jumpm[(s, j)]       # a junction jump counts 0 toward the total
        hist.append((s, cum, ref.plan_dm(pls[rdir[k - 1]]) if ref.connection == 'bestpair' else {}))
        cum += dmj
        if info is not None:
            info.setdefault('cum', []).append(cum)
        if ref.capm is not None and cum > ref.capm:
            return 'total jump distance over the limit', k, scores
        if ref.width_m is not None and ref.width_single and dmj > ref.width_m[s]:   # the width rule 'single': s, the departure subsection
            return 'width rule (single): a jump longer than the departure subsection\'s down-dip width', k, scores
    if ref.width_m is not None and not ref.width_single and cum > ref.meanwidth_m(r):   # 'total': the complete rupture
        return 'width rule (total): total jump past the rupture\'s mean down-dip width', len(rs) - 1, scores
    return None, None, scores


EXPORT_FILES = ('README', 'modules.json', 'ruptures/modules.json', 'ruptures/indices.csv', 'ruptures/properties.csv',
                'ruptures/average_slips.csv', 'ruptures/fault_sections.geojson', 'ruptures/named_faults.json',
                'ruptures/logic_tree_branch.json')


def check_export(run, st, flat, lens, say, flags):
    """5. The exported rupture set, rupture_set/ (what the Gibbs sampler reads): an NZSHM22 rupture set's files; indices.csv
    the same ruptures as ruptures.bin, in order and in order of travel; the fault sections the build's own; average slips
    as the Gibbs workflow checks them (cru_common.rupture_slips: 10^(1.5 M + 9.05) / (3e10 A), to 1e-9)."""
    rs = os.path.join(run, 'rupture_set')
    say('5. THE EXPORTED RUPTURE SET (rupture_set/, for the Gibbs sampler)')
    if not os.path.isdir(rs):
        say('  none: a run from before 2026-12-08, or the notebook\'s export step not run')
        return
    miss = [f for f in EXPORT_FILES if not os.path.isfile(os.path.join(rs, f))]
    if miss:
        flags.append(f'rupture_set/ lacks {", ".join(miss)}')
    r = os.path.join(rs, 'ruptures')
    bad = []
    if os.path.isfile(os.path.join(r, 'indices.csv')):
        with open(os.path.join(r, 'indices.csv')) as f:
            f.readline()
            rows = [l.split(',') for l in f.read().splitlines()]
        rl = np.array([len(x) - 2 for x in rows], np.int64)
        same = (len(rows) == len(lens) and np.array_equal(rl, lens)
                and all(int(x[0]) == i and int(x[1]) == len(x) - 2 for i, x in enumerate(rows))
                and np.array_equal(np.array([int(v) for x in rows for v in x[2:]], np.int32), flat))
        if not same:
            bad.append(f'indices.csv is not ruptures.bin ({len(rows):,} rows, {len(lens):,} ruptures)')
    fs = st.get('fault_sections')
    if fs and os.path.isfile(fs) and os.path.isfile(os.path.join(r, 'fault_sections.geojson')):
        import filecmp
        if not filecmp.cmp(fs, os.path.join(r, 'fault_sections.geojson'), shallow=False):
            bad.append('fault_sections.geojson is not the build\'s FAULT_SECTIONS (REFERENCE_RUPSET on other sections?)')
    if all(os.path.isfile(os.path.join(r, f)) for f in ('properties.csv', 'average_slips.csv')):
        P = np.loadtxt(os.path.join(r, 'properties.csv'), delimiter=',', skiprows=1, ndmin=2)
        D = np.loadtxt(os.path.join(r, 'average_slips.csv'), delimiter=',', skiprows=1, ndmin=2)
        if not (len(P) == len(D) == len(lens) and np.array_equal(P[:, 0], np.arange(len(P)))
                and np.array_equal(D[:, 0], np.arange(len(D)))):
            bad.append('properties.csv or average_slips.csv: not one row per rupture, indexed 0, 1, 2, ...')
        else:
            err = float(np.max(np.abs(10.0 ** (1.5 * P[:, 1] + 9.05) / (3e10 * P[:, 3]) / D[:, 1] - 1)))
            say(f'  average slips against 10^(1.5 M + 9.05) / (3e10 A): largest relative difference {err:.1e}')
            if err > 1e-9:
                bad.append(f'average slips are not NZSHM22\'s scaling (largest relative difference {err:.1e}): '
                           'the Gibbs sampler refuses MOMENT_CONSTANT other than 9.05 on them')
    flags += [f'rupture_set/: {b}' for b in bad]
    say(f'  {rs}: ' + ('the files an NZSHM22 rupture set has; indices.csv = ruptures.bin; the build\'s fault sections'
                       if not miss and not bad else 'see the flags'))


def relp_reference(ref, r):
    """The relative Coulomb probability of rupture r in this order of travel (relative_p.py's rule), recomputed with the
    reference builder: (log10 P, -inf for P = 0; every switch one of bestpair's planned options). relative_p.py's
    conventions: a run's direction is unknown while it has one subsection; then its plan is made at that subsection in
    both directions (per landing fault the higher score; direction 0 first), its direction in the path forward (0)."""
    W, par = ref.W, ref.W.parent
    rs = runs_of(r, par)
    rdir = [run_direction(x, W) for x in rs]
    start = np.cumsum([0] + [len(x) for x in rs])
    dirs = [rdir[k] if rdir[k] is not None else 0 for k in range(len(rs)) for _ in rs[k]]
    logp, planned, cum, hist, plans = 0.0, True, 0, [], {}

    def plan(k, dk):
        """Fault k's plan, entered with direction dk (None: unknown), as {landing fault: (departure, landing,
        {direction: (jump, takeable)}, score)}."""
        if (k, dk) in plans:
            return plans[(k, dk)]
        pref0 = list(r[:start[k] + 1]); s0 = pref0[-1]; vis = {par[x] for x in pref0}
        merged = {}
        if dk is not None:
            pl = ref.plan(pref0, dirs[:start[k]] + [dk], vis, s0, dk, cum, tuple(hist))
            for dep, lst in pl.items():
                path = list(pref0)
                while path[-1] != dep:
                    path.append(W.next[path[-1]] if dk == 0 else W.prev[path[-1]])
                for j in dict.fromkeys(x[0] for x in lst):
                    merged[par[j]] = (dep, j, {e: (dm, tk) for jj, e, dm, tk in lst if jj == j}, ref.score((j,), path))
        else:                                          # at s0 only, in each direction (as Build's plan.ln scan in relative_p)
            for dd in (0, 1):
                ds = dirs[:start[k]] + [dd]
                scored = set()
                for (j, e), dm in zip(ref.cand[(s0, dd)], ref.candm[(s0, dd)]):
                    if par[j] in vis or not ref.has_stiff(j) or j in scored:
                        continue
                    if not any(ref.run_ok(jj, ee) and ref.whole_ok(pref0, ds, jj, ee) and ref.detour_ok(tuple(hist), cum, jj, mm)
                               for (jj, ee), mm in zip(ref.cand[(s0, dd)], ref.candm[(s0, dd)]) if jj == j):
                        continue
                    scored.add(j)
                    ve, v, okd = ref.score_dirs(s0, dd, j, pref0, ds, tuple(hist), cum)
                    if v is None:
                        continue
                    b = merged.get(par[j])
                    if b is None or v > b[3]:
                        es = {ee: (mm, ee in okd) for (jj, ee), mm in zip(ref.cand[(s0, dd)], ref.candm[(s0, dd)])
                              if jj == j and ve.get(ee) is not None}
                        merged[par[j]] = (s0, j, es, v)
        plans[(k, dk)] = merged
        return merged

    def passes(x, prefix):
        if x < 0 or not W.ins[x] or not ref.has_stiff(x):
            return None
        m1, m2 = ref.score((x,), prefix), ref.score((x,), prefix[:-1])
        return m1 if min(m1, m2) >= ref.thr else None

    def ratio(v, mx):
        return 0.0 if v == mx else (math.log10(v / mx) if v > 0 and mx > 0 else -math.inf)

    for q in range(1, len(r)):
        prefix = list(r[:q]); s, t = r[q - 1], r[q]
        k = int(np.searchsorted(start, q - 1, side='right')) - 1         # the fault of s
        c = q - start[k]
        cont = par[t] == par[s]
        if q < 2 or c < min(ref.minper, int(W.psize[s])):
            if not cont:
                planned = False; logp = -math.inf
            continue
        if cont and k == 0:
            continue
        dk = rdir[k] if c >= 2 else None
        opts = {f: (j, {e: dm for e, (dm, tk) in es.items() if tk and ref.fits(cum, dm, s)}, v)
                for f, (dep, j, es, v) in plan(k, dk).items() if dep == s}
        opts = {f: o for f, o in opts.items() if o[1]}
        mx = max((v for _, _, v in opts.values()), default=-math.inf)
        if cont:
            vc = passes(t, prefix)
            logp += ratio(vc, max(mx, vc)) if vc is not None else -math.inf
            continue
        if dk is not None:
            vc = passes(W.next[s] if dk == 0 else W.prev[s], prefix)
            if vc is not None:
                mx = max(mx, vc)
        o = opts.get(par[t]); e = rdir[k + 1]
        if o is None or o[0] != t or (e is not None and e not in o[1]):
            planned = False; logp = -math.inf
        else:
            logp += ratio(o[2], mx)
        ds_ = [rdir[k]] if rdir[k] is not None else [0, 1]
        es_ = [e] if e is not None else [0, 1]
        junc = any((s, 1 if d_ == 0 else 0, t, 0 if e_ == 0 else 1) in ref.junction for d_ in ds_ for e_ in es_)
        pm = {}
        for f, (_, _, es, _) in plan(k, dk).items():
            for dm_, tk in es.values():
                if tk:
                    pm[f] = min(pm.get(f, dm_), dm_)
        hist.append((s, cum, pm))
        cum += 0 if junc else ref.jumpm[(s, t)]
    return logp, planned


def check_relp(run, t, kept, n, buf, off, ref, say, bad, seed, n_relp, threads=1):
    """The relative-P thinning: N, P_cut and the kept set recomputed from relative_p.npz (plain numpy); relative_p.npz's P
    against relp_reference at n_relp sampled ruptures, both orders, and the combination."""
    z = np.load(os.path.join(run, 'relative_p.npz'))
    L = z['logP']
    if len(L) != n:
        bad.append(f'relative_p.npz has {len(L):,} ruptures for {n:,}')
        return
    P_sum = math.fsum((10.0 ** L).tolist())
    N = int(round(P_sum))
    srt = np.sort(L)[::-1]
    cut = float(srt[N - 1]) if N else math.inf
    want = np.flatnonzero(L >= cut)
    say(f'  relative Coulomb P: sum {P_sum:,.3f}, N = {N:,}, P_cut {10 ** cut:.4g}, {int((L == cut).sum()):,} at it; '
        f'kept {len(kept):,} of {n:,}; P = 0 for {int(np.isneginf(L).sum()):,}')
    if abs(P_sum - float(t['P_sum'])) > 1e-6 * max(1.0, P_sum) or N != int(t['N']) or cut != float(t['log10_P_cut']):
        bad.append(f'sum of P, N, P_cut recomputed {P_sum:.6f}, {N}, {cut}; thinning.npz {float(t["P_sum"]):.6f}, '
                   f'{int(t["N"])}, {float(t["log10_P_cut"])}')
    if not np.array_equal(want, kept):
        bad.append(f'the kept set is not every rupture with P >= P_cut: {len(np.setdiff1d(want, kept)):,} missing, '
                   f'{len(np.setdiff1d(kept, want)):,} extra')
    Ls, Lr, rok = z['logP_stored'], z['logP_reversed'], z['reversed_ok']
    comb = np.where(rok, np.maximum(Ls, Lr), Ls)
    if not np.array_equal(comb, L):
        bad.append('logP is not the higher of the two orders (the reversed only where buildable)')
    if ref is None or ref.connection != 'bestpair':
        return
    rng = np.random.default_rng(seed + 7)
    smp = np.sort(rng.choice(n, min(n_relp, n), replace=False))
    mis = []
    _G.update(ref=ref, buf=buf, off=off)
    for x, (a, pa, b, pb) in zip(smp, pmap(_relp_job, smp, threads)):
        for nm, got, want_ in (('stored', Ls[x], a), ('reversed', Lr[x], b)):
            if not ((math.isinf(got) and math.isinf(want_)) or abs(got - want_) <= 1e-9):
                mis.append((int(x), nm, float(got), want_))
        if not pa:
            mis.append((int(x), 'stored order: a switch not planned', 0, 0))
        if pb != bool(rok[x]):
            mis.append((int(x), 'reversed order buildable', bool(rok[x]), pb))
    say(f'  relative P against the reference builder\'s plans at {len(smp):,} sampled ruptures, both orders: '
        f'{len(mis)} differ' + (f'; e.g. {mis[:3]}' if mis else ''))
    if mis:
        bad.append(f'{len(mis)} relative P values differ from the reference\'s ({len(smp):,} ruptures sampled)')


def check_thinning(run, st, buf, off, tbuf, toff, cums, say, flags, seed, n_mag=20000, ref=None, n_relp=200, threads=1):
    """6. The thinning: P = exp(-R / r0), N = round(sum of P), every rupture with R at most the N-th smallest R kept;
    recomputed here from scalars_all.npz, plain numpy; ruptures.bin the kept rows; thinning.py's total jumps against the
    reference's; M against log10(area) + 4.2 on a sample."""
    say('6. THE THINNING (thinning.npz, scripts/thinning.py)')
    t = np.load(os.path.join(run, 'thinning.npz'))
    sc = np.load(os.path.join(run, 'scalars_all.npz'))
    kept = t['kept'].astype(np.int64)
    n = len(off)
    bad = []
    if 'R_cut_m' not in t.files and 'log10_P_cut' not in t.files:
        flags.append('thinning: thinning.npz is from the Jaccard thinning (retired 2026-12-11): check it with the code of its own commit')
        return
    relp = 'log10_P_cut' in t.files
    if np.any(np.diff(kept) <= 0) or (len(kept) and (kept[0] < 0 or kept[-1] >= n)):
        bad.append('kept is not ascending rows of ruptures_all.bin, each once')
    if len(toff) != len(kept):
        bad.append(f'ruptures.bin has {len(toff):,} ruptures, thinning.npz keeps {len(kept):,}')
    else:
        nd = rows_equal(buf, off, tbuf, toff, kept)
        if nd:
            bad.append(f'{nd:,} rows of ruptures.bin are not the kept rows of ruptures_all.bin')
    R = sc['R_m'].astype(np.int64)
    Msc = sc['M']
    if len(R) != n:
        bad.append(f'scalars_all.npz has {len(R):,} rows for {n:,} ruptures')
    elif relp:
        check_relp(run, t, kept, n, buf, off, ref, say, bad, seed, n_relp, threads)
    else:
        # the rule, recomputed: the sum of P (math.fsum over each R's count), N, the N-th smallest R, the kept set
        r0 = float(t['r0_km'])
        vals, cnt = np.unique(R, return_counts=True)
        P_sum = math.fsum((cnt * np.exp(-vals / (r0 * 1000.0))).tolist())
        N = int(round(P_sum))
        R_cut = int(vals[np.searchsorted(np.cumsum(cnt), N)]) if N else -1
        want = np.flatnonzero(R <= R_cut)
        say(f'  P = exp(-R / {r0:g} km): sum {P_sum:,.3f}, N = {N:,}, R_cut {R_cut / 1000:.3f} km, '
            f'{int((R == R_cut).sum()):,} at R_cut; kept {len(kept):,} of {n:,}')
        if r0 != 3.0:
            say(f'  (r0 {r0:g} km, not the default 3 km)')
        if abs(P_sum - float(t['P_sum'])) > 1e-6 * max(1.0, P_sum) or N != int(t['N']) or R_cut != int(t['R_cut_m']):
            bad.append(f'sum of P, N, R_cut recomputed {P_sum:.6f}, {N}, {R_cut}; thinning.npz {float(t["P_sum"]):.6f}, '
                       f'{int(t["N"])}, {int(t["R_cut_m"])}')
        if not np.array_equal(want, kept):
            bad.append(f'the kept set is not every rupture with R <= R_cut: {len(np.setdiff1d(want, kept)):,} missing, '
                       f'{len(np.setdiff1d(kept, want)):,} extra')
        if N and not (int((R < R_cut).sum()) < N <= len(want)):
            bad.append(f'R_cut is not the N-th smallest R')
    # thinning.py's total jumps against the reference's (part 3's sample)
    if len(R) == n and cums:
        q = np.array(sorted(cums))
        mis = int(np.sum(R[q] != np.array([cums[x] for x in q])))
        say(f'  total jumps: thinning.py against the reference at {len(q):,} sampled ruptures: {mis} differ')
        if mis:
            bad.append(f'{mis} of {len(q):,} sampled ruptures: thinning.py\'s total jump is not the reference\'s')
    # M against the subsection areas (section_areas.py) on a sample
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
    from section_areas import section_areas
    area = np.array(section_areas(st['fault_sections']))
    rng = np.random.default_rng(seed)
    merr = 0.0
    smp = rng.choice(n, min(n_mag, n), replace=False) if len(Msc) == n else []
    for x in smp:
        merr = max(merr, abs(math.log10(float(area[sorted(set(rupture(buf, off, x)))].sum())) + 4.2 - Msc[x]))
    say(f'  {len(smp):,} ruptures: M against log10(area) + 4.2, largest difference {merr:.1e}')
    if merr > 1e-9:
        bad.append(f'M off by {merr:.1e}')
    flags += [f'thinning: {b}' for b in bad]
    if not bad:
        say('  the thinning: consistent')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run')
    ap.add_argument('--sample', type=int, default=2000)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--threads', type=int, default=os.cpu_count() or 1,
                    help='processes for the sampled ruptures of parts 3 and 6 (default: every core)')
    a = ap.parse_args()
    t0 = time.time()
    st = run_settings(a.run)
    if st['length_rule']:
        sys.exit(f'{a.run}: built with the length rule ({st["length_rule"]}), retired 2026-12-11; check it with the code '
                 'of its commit (settings.json records it)')
    log0 = open(os.path.join(a.run, 'build.log')).read()
    if st['jump_limit'] == 'stress' or 'jump limit: product' in log0:
        sys.exit(f'{a.run}: built with JUMP_LIMIT stress, removed 2026-12-14; check it with the code of its commit (settings.json records it)')
    if st['rule'] == 'cff_01_C' or 'stress test: cff_01_C:' in log0:
        sys.exit(f'{a.run}: built with STRESS_TEST cff_01_C, removed 2026-12-14; check it with the code of its commit (settings.json records it)')
    if st['connection'] in ('bestpair', 'beststress') and 'ranking: model 1' not in log0:
        sys.exit(f'{a.run}: a {st["connection"]} run ranked before 2026-12-14 (by min(model 1, model 2) of its own test\'s score); '
                 'check it with the code of its commit (settings.json records it), or rebuild it')
    flags, lines = [], []
    say = lines.append

    # ---- 1. the run ----
    cnt = build_counts(os.path.join(a.run, 'build.log'))
    log = open(os.path.join(a.run, 'build.log')).read()
    say('1. THE RUN')
    say('  settings: ' + ', '.join(f'{k} {st[k]}' for k in ('connection', 'dist', 'cumjump', 'thr',
                                                            'turn', 'kagan', 'minper', 'tol', 'mumax', 'taper', 'glob',
                                                            'noindirect', 'rule', 'landing'))

        + (f'; subset {os.path.basename(st["subset"])}' if st['subset'] else ''))
    expect = [f'connection: {st["connection"]};', f'at least {st["minper"]} subsections per fault',
              f'Kagan angle at a switch <= {float(st["kagan"])}', f'mapping tolerance {st["tol"]} km',
              f'friction sweep 0..{st["mumax"]}']
    if st['cumjump']:
        expect.append(f'total jump distance <= {float(st["cumjump"])} km')
    if st['noindirect'] and st['connection'] == 'bestpair':
        expect.append('no detour: no landing on a fault that an earlier fault\'s plan crossed to directly in less jump distance')
    if st['taper']:
        expect.append(f'weighted median: full weight up to {float(st["taper"])},')
    if st['rule'] == 'shear_or_unclamping':
        expect.append(f'stress test: median shear change or median unclamping > {float(st["thr"])} MPa')
    elif st['rule'] == 'cff_01':
        expect.append(f'stress test: cff_01: at some friction 0..{float(st["mumax"])} (step 0.01), the same in both models, '
                      f'the median dCFF over the landing subsection\'s patches > {float(st["thr"])} MPa')
    elif 'stress test:' in log:   # builds before 2026-12-08 do not state the test (always the pooled dCFF)
        expect.append(f'stress test: pooled median dCFF > {float(st["thr"])} MPa')
    if st['landing'] == 'minimum':
        expect.append(f'landing receivers: the first {st["minper"]} subsections of the landing fault')
    elif 'landing receivers:' in log:
        flags.append('the build pooled the landing fault\'s first subsections (LANDING_RECEIVER minimum), which settings.json does not record')
    if st['rule'] != 'shear_or_unclamping' and 'stress test: median shear' in log:
        flags.append('the build used the shear-or-unclamping test, which settings.json does not record')
    if st['rule'] != 'cff_01' and 'stress test: cff_01:' in log:
        flags.append('the build used the cff_01 test, which settings.json does not record')
    if st['selectall']:
        expect.append('selectall: bestpair and beststress choose each fault\'s landing among all candidates')
    elif 'selectall:' in log:
        flags.append('the build used selectall, which settings.json does not record')
    if st['widths']:
        if st['width_mode'] not in ('total', 'single'):
            sys.exit(f'{a.run}: built with the first width rule ({st["width_mode"]}, 2026-12-11, retired the same day); check it with the '
                     'code of its commit')
        expect.append("width rule (single): a jump may be no longer than the departure subsection's down-dip width" if st['width_mode'] == 'single'
                      else "width rule (total): a rupture is removed when its total jump distance exceeds its length-weighted mean down-dip width")
        if not os.path.isfile(st['widths']):
            flags.append('the width rule: the run folder has no section_widths.csv')
    elif 'width rule' in log:
        flags.append('the build used the width rule, which settings.json does not record')
    if 'length rule:' in log:
        flags.append('the build used the length rule (retired 2026-12-11), which settings.json does not record')
    miss = [e for e in expect if e not in log]
    if not st['taper'] and 'weighted median' in log:
        flags.append('the build used a friction taper that settings.json does not record')
    if miss:
        flags.append(f'build log does not state these settings: {miss}')
    if cnt is None:
        flags.append('build log has no final count line (the build did not finish)')
        cnt = {}
    elif cnt['starts'] < cnt['starts_total']:
        flags.append(f'build stopped early: {cnt["starts"]} of {cnt["starts_total"]} starts (MAX_MINUTES or MAX_RUPTURES)')
    say(f'  build: {cnt.get("unique", 0):,} ruptures ({cnt.get("emitted", 0):,} emitted), {cnt.get("tests", 0):,} jump tests, '
        f'{cnt.get("passed", 0):,} passed, {cnt.get("seconds", 0)} s')
    thinned = os.path.isfile(os.path.join(a.run, 'thinning.npz'))     # the build's set is then ruptures_all.bin
    built_bin = os.path.join(a.run, 'ruptures_all.bin' if thinned else 'ruptures.bin')
    buf = read_raw(built_bin)
    off = offsets(buf)
    n = len(off)
    if cnt and n != cnt['unique'] - cnt.get('width_removed', 0):
        flags.append(f'{os.path.basename(built_bin)} has {n:,} ruptures, the log says {cnt["unique"]:,} less {cnt.get("width_removed", 0):,} removed by the width rule')
    if cnt.get('width_removed') is not None:
        say(f'  the width rule (total) removed {cnt["width_removed"]:,} of {cnt["unique"]:,} ruptures')

    ref = Reference(st['work'], st['subset'], st['dist'], st['thr'], st['turn'], st['connection'], st['minper'],
                    st['kagan'], st['glob'], st['noindirect'], st['tol'], st['mumax'], stiff_dir=st['stiff'],
                    cumjump=st['cumjump'], taper=st['taper'], rule=st['rule'], landing=st['landing'],
                    selectall=st['selectall'], widths=st['widths'], width_mode=st['width_mode'])
    # the caches read here against those the build read: its own counts of what it loaded
    say(f'  caches: {os.path.basename(st["work"])}, {os.path.basename(st["stiff"])}' if st['caches_known'] else
        '  caches: not recorded (a run from before labeled caches): checked against WORK_DIR as it is now')
    seen_c = dict(touching=len(ref.touch) // 2, junction=len(ref.W.junctions(st['tol'])) // 2,
                  landings=sum(len(v) for v in ref.cand.values()))
    m1 = re.search(r'(\d+) touching fault-section pairs; (\d+) junction edge pairs', log)
    m2 = re.search(r'connections kept: (\d+) of', log)
    if m1 and m2:
        built = dict(touching=int(m1.group(1)), junction=int(m1.group(2)), landings=int(m2.group(1)))
        if built != seen_c:
            flags.append(f'the caches differ from those the build read (build: {built}; caches now: {seen_c}): '
                         'rule checks below use the caches now, and may flag ruptures that were legal then')
        say(f'  geometry the build read: {built}; the caches now: {seen_c}')

    # ---- 2. shape (every rupture, one pass) ----
    W = ref.W
    par = W.parent
    rng0 = np.random.default_rng(12345)
    c1 = rng0.integers(0, 2 ** 63, W.n, dtype=np.uint64) * np.uint64(2) + np.uint64(1)
    c2 = rng0.integers(0, 2 ** 63, W.n, dtype=np.uint64) * np.uint64(2) + np.uint64(1)
    say('2. SHAPE (every rupture)')
    runs_per, nf, ks = shape_report(os.path.basename(built_bin), buf, off, W, st['minper'], c1, c2, say, flags)
    if thinned:
        tbuf = read_raw(os.path.join(a.run, 'ruptures.bin'))
        toff = offsets(tbuf)
        _, nf, _ = shape_report('ruptures.bin (thinned)', tbuf, toff, W, st['minper'], c1, c2, say, flags)

    # ---- 3. the rules at every switch, and prefix closure ----
    rng = random.Random(a.seed)
    multi = np.nonzero(runs_per > 1)[0].tolist()
    cums = {}                                  # sampled rupture -> its total jump (m), for part 6
    pick = multi if len(multi) <= a.sample else sorted(rng.sample(multi, a.sample))
    viol, examples, scores, plans, nj = Counter(), {}, [], {}, 0
    sk1, sk2 = ks[:, 0], ks[:, 1]

    def in_set(sub):
        with np.errstate(over='ignore'):
            q1, q2 = c1[sub].sum(dtype=np.uint64), c2[sub].sum(dtype=np.uint64)
        i = np.searchsorted(sk1, q1)
        while i < len(sk1) and sk1[i] == q1:
            if sk2[i] == q2:
                return True
            i += 1
        return False
    missing_prefix = width_prefix = 0
    _G.update(ref=ref, buf=buf, off=off)
    for q, (v, k, sc, cj) in zip(pick, pmap(_switch_job, pick, a.threads)):
        r = rupture(buf, off, q)
        if v is None:
            cums[q] = cj[-1] if cj else 0
        nj += len(runs_of(r, par)) - 1
        scores += sc
        if v:
            viol[v] += 1
            examples.setdefault(v, (r, k))
        # prefix closure: every prefix whose last fault has min(MINPER, its size) subsections, length >= 2 (the width rule
        # 'total': only a prefix whose total jump along this path is within its own mean width must be there: one past it
        # may still pass by a path with a smaller total jump, or not, so it is not looked for)
        rs = runs_of(r, par)
        pos = 0
        wtotal = ref.width_m is not None and not ref.width_single
        for t, x in enumerate(rs):
            if wtotal and t > len(cj):
                break                                   # (the total along the path is known only as far as the switches were checked)
            need = min(st['minper'], int(W.psize[x[0]]))
            for m in range(need, len(x) + 1):
                L = pos + m
                if not 2 <= L < len(r):
                    continue
                if wtotal and (cj[t - 1] if t else 0) > ref.meanwidth_m(r[:L]):
                    width_prefix += 1
                    continue
                if not in_set(np.array(r[:L])):
                    missing_prefix += 1
                    examples.setdefault('prefix missing', (r, L))
            pos += len(x)
    if missing_prefix:
        viol['a prefix that Build should have recorded is not in the set'] = missing_prefix
    say(f'3. THE RULES AT EVERY SWITCH, AND PREFIX CLOSURE ({len(pick):,} of {len(multi):,} multi-fault ruptures of '
        f'{os.path.basename(built_bin)}, {nj:,} switches)')
    if width_prefix:
        say(f'  prefixes past their own mean width along this path (the width rule, total; not looked for): {width_prefix:,}')
    say(f'  violations: {dict(viol) if viol else "none"}')
    if viol:
        flags.append('rules: ' + '; '.join(f'{v:,} x {k}' for k, v in viol.items()))
        for k2_, ex in examples.items():
            say(f'    e.g. ({k2_}): {ex}')

    # ---- 4. margins ----
    say('4. MARGINS')
    s = np.array([x for x in scores if x is not None])
    if len(s):
        thr = ref.thr
        say(f'  {dict(cff="Coulomb", shear_or_unclamping="shear-or-unclamping").get(ref.rule, "cff_01")} scores at the switches (min of the two models): min {s.min():.4f}, 10% {np.percentile(s, 10):.4f}, '
            f'median {np.median(s):.4f} MPa')
        # absolute margins (a relative one means nothing at a threshold of 0): the share of passing switches whose score
        # a small change in the stresses (sources left out beyond SOURCE_RADIUS_KM) could flip
        say('  within this much above the threshold: ' + ', '.join(f'{e:g} MPa {np.mean(s - thr < e):.2%}'
                                                                     for e in (1e-4, 1e-3, 1e-2)))
    pc = n * (n - 1) / 2 / 2.0 ** 64          # pairs of distinct ruptures x the chance one pair shares a 64-bit key
    say(f'  Build\'s 64-bit dedupe hash: expected collisions (each would drop a rupture silently) {pc:.1e}')
    if pc > 1e-3:
        flags.append(f'dedupe hash collision odds {pc:.1e}: a rupture may have been dropped (128-bit keys would fix it)')
    big = sum(v for k, v in nf.items() if k > BIG_FAULTS)          # of the set used (the thinned one, after thinning)
    n_used = sum(nf.values())
    if n_used > BIG_SET or big:
        flags.append(f'large set: {n_used:,} ruptures, {big:,} with more than {BIG_FAULTS} faults')

    if thinned:
        check_thinning(a.run, st, buf, off, tbuf, toff, cums, say, flags, a.seed, ref=ref, threads=a.threads)
        del buf
    flat, starts, lens = read_flat(os.path.join(a.run, 'ruptures.bin'))
    check_export(a.run, st, flat, lens, say, flags)
    say(f'  checkup took {time.time() - t0:.0f} s')

    head =[f'CHECKUP of {os.path.basename(os.path.normpath(a.run))}: ' + (f'{len(flags)} flags' if flags else 'nothing flagged')]
    head += [f'  FLAG: {f}' for f in flags] + ['']
    text = '\n'.join(head + lines) + '\n'
    open(os.path.join(a.run, 'checkup_report.txt'), 'w').write(text)
    print(text)
    sys.exit(1 if flags else 0)


if __name__ == '__main__':
    main()
