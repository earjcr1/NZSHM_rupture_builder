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
   rupture so far (direction, Kagan, no indirect paths); the Coulomb test (both models above DCFF_MIN_MPA); under
   'bestpair', the switch the best-scoring pair for its next fault, planned on entering the departing fault.
   And prefix closure: Build records a rupture at every step once its last fault has MIN_PER_FAULT subsections, so
   every such prefix of a rupture must be in the set too.
4. Margins: the Coulomb scores' distance above the threshold (in MPa); the odds that Build's 64-bit dedupe hash dropped a rupture
   (a collision); the size of the set.
5. The exported rupture set, rupture_set/ (2026-12-08; what the Gibbs sampler reads): the files an NZSHM22 rupture set
   has; indices.csv the same ruptures as ruptures.bin, in order of travel; the build's fault sections; average slips as
   the Gibbs workflow checks them.
6. The thinning (2026-12-10; runs with ruptures_all.bin and thinning.npz, scripts/thinning.py): parts 1-3 then check the
   build's own set, ruptures_all.bin, and part 2 the thinned ruptures.bin too; here: every rupture kept or pruned, once;
   ruptures.bin the kept rows of ruptures_all.bin; every stand-in kept, in the same or a lower cell of total jump; on a
   sample of pruned ruptures, the area-weighted J to the stand-in recomputed (above 10^-0.1, magnitudes within 0.1); on
   a sample of kept ruptures, no other kept rupture a neighbour (brute force over the kept set); the total jumps
   thinning.py computed against the reference's at the sampled ruptures of part 3.
Selectall (2026-12-10) and the width rule (2026-12-11): the reference builds with them as settings.json records them. A run with the length rule (2026-12-08
to 2026-12-11, retired) is refused: check it with the code of its own commit.
"""
import argparse
import math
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
    jump after each switch checked (metres; under JUMP_LIMIT 'stress' the sum of log10 P)."""
    W, par = ref.W, ref.W.parent
    rs = runs_of(r, par)
    # a one-subsection run's direction is the one its switch was validated under (tried both ways)
    rdir = [run_direction(x, W) for x in rs]
    scores, pos = [], 0
    cum = 0.0 if ref.plimit else 0       # cum: the jump distance so far, metres; under JUMP_LIMIT 'stress', sum of log10 P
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
        # the stress test per landing direction (under LANDING_RECEIVER 'minimum' the receivers depend on it): the
        # directions left are those that pass
        sce = {}
        for e in sorted({e for _, e in okw}):
            v = ref.pair_score(ref.run_of(j, e), prefix)     # min(model 1, model 2), or the cff_01 score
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
            for d in sorted({d for d, _ in okw}):
                key = (tuple(pref0), d, cum)
                pl = plans.get(key) if plans is not None else None
                if pl is None:
                    pl = ref.plan(pref0, dirs_for(d)[:entry + 1], vis, pref0[-1], d, cum)
                    if plans is not None:
                        plans[key] = pl
                es_d = {e for dd, e in okw if dd == d}
                hit |= any(x[0] == j and x[1] in es_d for x in pl.get(s, []))
            if not hit:
                return 'bestpair: not the best-scoring pair for its next fault', k, scores
        if rdir[k - 1] is None:
            rdir[k - 1] = okw[0][0]
        if rdir[k] is None:
            rdir[k] = next(e for d, e in okw if d == rdir[k - 1])
        junc = (s, 1 if rdir[k - 1] == 0 else 0, j, 0 if rdir[k] == 0 else 1) in ref.junction
        if ref.plimit:                                # P = min(1, slip so far x score / sdrop); a junction P = 1
            cum += 0.0 if junc else ref.jump_lp(j, rdir[k], prefix, sce[rdir[k]])
            if cum < ref.lmin:
                return 'product of jump probabilities below P_MIN', k, scores
            continue
        dmj = 0 if junc else ref.jumpm[(s, j)]       # a junction jump counts 0 toward the total
        cum += dmj
        if info is not None:
            info.setdefault('cum', []).append(cum)
        if ref.capm is not None and cum > ref.capm:
            return 'total jump distance over the limit', k, scores
        if ref.width_m is not None and ref.width_single and dmj > ref.width_m[s]:   # the width rule 'single': s, the departure subsection
            return 'width rule (single): a jump longer than the departure subsection\'s down-dip width', k, scores
    if ref.width_m is not None and not ref.width_single and not ref.plimit and cum > ref.meanwidth_m(r):   # 'total': the complete rupture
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


J_EDGE = 10 ** -0.1      # thinning.py's neighbour edge: area-weighted J above it (magnitudes within 0.1)


def check_thinning(run, st, buf, off, tbuf, toff, cums, say, flags, seed, n_pruned=20000, n_kept=200):
    """6. The thinning: bookkeeping; J to the stand-in recomputed on a sample of pruned ruptures; no two kept ruptures
    neighbours, by brute force on a sample of kept ones; thinning.py's total jumps against the reference's."""
    say('6. THE THINNING (thinning.npz, scripts/thinning.py)')
    t = np.load(os.path.join(run, 'thinning.npz'))
    sc = np.load(os.path.join(run, 'scalars_all.npz'))
    kept, pr, si = (t[k].astype(np.int64) for k in ('kept', 'pruned', 'stand_in'))
    J = t['J'].astype(float)
    cell = int(t['cell_m'])
    n = len(off)
    bad = []
    if len(kept) + len(pr) != n or not np.array_equal(np.sort(np.concatenate([kept, pr])), np.arange(n)):
        bad.append('kept and pruned are not every rupture of ruptures_all.bin, once each')
    if np.any(np.diff(kept) <= 0):
        bad.append('kept is not in ascending order')
    if len(toff) != len(kept):
        bad.append(f'ruptures.bin has {len(toff):,} ruptures, thinning.npz keeps {len(kept):,}')
    else:
        nd = rows_equal(buf, off, tbuf, toff, kept)
        if nd:
            bad.append(f'{nd:,} rows of ruptures.bin are not the kept rows of ruptures_all.bin')
    alive = np.zeros(n, bool)
    alive[kept] = True
    if not alive[si].all():
        bad.append(f'{int((~alive[si]).sum()):,} stand-ins not kept')
    R = sc['R_m'].astype(np.int64)
    Msc = sc['M']   # read once (2026-12-10: sc['M'] in the loop below re-read the array from the .npz each time: ~15 min)
    if len(R) != n:
        bad.append(f'scalars_all.npz has {len(R):,} rows for {n:,} ruptures')
    elif np.any(R[si] // cell > R[pr] // cell):
        bad.append(f'{int((R[si] // cell > R[pr] // cell).sum()):,} stand-ins in a higher cell of total jump than the rupture they stand in for')
    if cell != int(round(math.sqrt(2) * st['tol'] * 1000)):
        bad.append(f'cells of {cell} m, not sqrt(2) x MAPPING_TOL_KM')
    # thinning.py's total jumps against the reference's (part 3's sample)
    if len(R) == n and cums:
        q = np.array(sorted(cums))
        mis = int(np.sum(R[q] != np.array([cums[x] for x in q])))
        say(f'  total jumps: thinning.py against the reference at {len(q):,} sampled ruptures: {mis} differ')
        if mis:
            bad.append(f'{mis} of {len(q):,} sampled ruptures: thinning.py\'s total jump is not the reference\'s')
    # the stand-ins' J, recomputed from the subsection areas (section_areas.py)
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
    from section_areas import section_areas
    area = np.array(section_areas(st['fault_sections']))
    rng = np.random.default_rng(seed)
    jerr = dmax = merr = 0.0
    low = 0
    smp = rng.choice(len(pr), min(n_pruned, len(pr)), replace=False) if len(pr) else []
    for i in smp:
        x, y = set(rupture(buf, off, pr[i])), set(rupture(buf, off, si[i]))
        ax, ay, sh = (float(area[sorted(v)].sum()) for v in (x, y, x & y))
        Jx = sh / (ax + ay - sh)
        jerr = max(jerr, abs(Jx - J[i]))
        low += not Jx > J_EDGE * (1 - 1e-9)
        dmax = max(dmax, abs(math.log10(ax) - math.log10(ay)))
        merr = max(merr, abs(math.log10(ax) + 4.2 - Msc[pr[i]]))
    say(f'  {len(smp):,} pruned ruptures: J to the stand-in recomputed, largest difference {jerr:.1e}; {low} at or below '
        f'{J_EDGE:.4f}; largest magnitude difference {dmax:.3f}; M against log10(area) + 4.2: {merr:.1e}')
    if jerr > 1e-6 or low or dmax >= 0.1 + 1e-9 or merr > 1e-9:
        bad.append(f'stand-ins: J recomputed differs by {jerr:.1e}, {low} at or below the edge, magnitudes {dmax:.3f} apart, M off by {merr:.1e}')
    # no two kept ruptures neighbours: brute force over the kept set for a sample of kept ruptures
    lens = tbuf[toff].astype(np.int64)
    keep = np.ones(len(tbuf), bool)
    keep[toff] = False
    flat = tbuf[keep].astype(np.int64)
    rid = np.repeat(np.arange(len(toff)), lens)
    o = np.argsort(flat, kind='stable')
    ptr = np.searchsorted(flat[o], np.arange(len(area) + 1))
    Ak = np.bincount(rid, weights=area[flat], minlength=len(toff))
    st0 = np.concatenate([[0], np.cumsum(lens)[:-1]])
    jmax = 0.0
    nbad = 0
    ks = rng.choice(len(toff), min(n_kept, len(toff)), replace=False)
    for k in ks:
        subs = flat[st0[k]:st0[k] + lens[k]]
        ent = np.concatenate([o[ptr[x]:ptr[x + 1]] for x in subs])
        cand, inv = np.unique(rid[ent], return_inverse=True)
        I = np.bincount(inv, weights=area[flat[ent]])
        Jk = I / (Ak[k] + Ak[cand] - I)
        Jk[cand == k] = 0
        jmax = max(jmax, float(Jk.max()) if len(Jk) else 0.0)
        nbad += int(np.sum(Jk > J_EDGE * (1 + 1e-9)))
    say(f'  {len(ks):,} kept ruptures against every kept rupture: the most similar other kept rupture J {jmax:.4f} '
        f'(edge {J_EDGE:.4f}); {nbad} neighbours')
    if nbad:
        bad.append(f'{nbad} pairs of kept ruptures are neighbours (J above {J_EDGE:.4f})')
    fam = np.bincount(si, minlength=n)[kept] + 1
    say(f'  kept {len(kept):,} of {n:,}; cells of {cell} m; stand-in J median {np.median(J) if len(J) else 1:.3f}; '
        f'family size median {np.median(fam):.0f}, max {fam.max():,}')
    flags += [f'thinning: {b}' for b in bad]
    if not bad:
        say('  the thinning: consistent')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run')
    ap.add_argument('--sample', type=int, default=2000)
    ap.add_argument('--seed', type=int, default=0)
    a = ap.parse_args()
    t0 = time.time()
    st = run_settings(a.run)
    if st['length_rule']:
        sys.exit(f'{a.run}: built with the length rule ({st["length_rule"]}), retired 2026-12-11; check it with the code '
                 'of its commit (settings.json records it)')
    flags, lines = [], []
    say = lines.append

    # ---- 1. the run ----
    cnt = build_counts(os.path.join(a.run, 'build.log'))
    log = open(os.path.join(a.run, 'build.log')).read()
    say('1. THE RUN')
    say('  settings: ' + ', '.join(f'{k} {st[k]}' for k in ('connection', 'dist', 'cumjump', 'jump_limit', 'pmin', 'pscore', 'thr',
                                                            'turn', 'kagan', 'minper', 'tol', 'mumax', 'taper', 'glob',
                                                            'noindirect', 'rule', 'landing'))

        + (f'; subset {os.path.basename(st["subset"])}' if st['subset'] else ''))
    expect = [f'connection: {st["connection"]};', f'at least {st["minper"]} subsections per fault',
              f'Kagan angle at a switch <= {float(st["kagan"])}', f'mapping tolerance {st["tol"]} km',
              f'friction sweep 0..{st["mumax"]}']
    if st['cumjump']:
        expect.append(f'total jump distance <= {float(st["cumjump"])} km')
    if st['jump_limit'] == 'stress':
        sc_name = 'stress-test score' if st['pscore'] == 'stress_test' and st['rule'] == 'shear_or_unclamping' else 'Coulomb score'
        expect += ['no total jump limit', f'jump limit: product of P = min(1, slip so far x {sc_name} / {float(st["sdrop"])} MPa) >=']
        mp = re.search(r'jump limit: product of P .* >= (\S+) \(log10', log)
        if mp and not math.isclose(float(mp.group(1)), float(st['pmin']), rel_tol=1e-9):
            flags.append(f'the build used P_MIN {mp.group(1)}, settings.json says {st["pmin"]}')
        if not os.path.isfile(st['areas']):
            flags.append(f'JUMP_LIMIT stress: the run folder has no section_areas.csv')
    if st['rule'] == 'cff_01_C' and not os.path.isfile(st['areas']):
        flags.append('STRESS_TEST cff_01_C: the run folder has no section_areas.csv')
    elif 'jump limit: product' in log:
        flags.append('the build used JUMP_LIMIT stress, which settings.json does not record')
    if st['taper']:
        expect.append(f'weighted median: full weight up to {float(st["taper"])},')
    if st['rule'] == 'shear_or_unclamping':
        expect.append(f'stress test: median shear change or median unclamping > {float(st["thr"])} MPa')
    elif st['rule'] in ('cff_01', 'cff_01_C'):
        expect.append(f'stress test: {st["rule"]}: at some friction 0..{float(st["mumax"])} (step 0.01), the same in both models, '
                      f'the median dCFF over the landing subsection\'s patches > {float(st["thr"])} MPa')
        if st['rule'] == 'cff_01_C':
            expect.append('each model\'s sources slipping by its average slip D = 0.07462403795227798 sqrt(A km2) m')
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
    if st['rule'] != 'cff_01_C' and 'stress test: cff_01_C:' in log:
        flags.append('the build used the cff_01_C test, which settings.json does not record')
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
                    cumjump=st['cumjump'], taper=st['taper'], rule=st['rule'], jump_limit=st['jump_limit'], pmin=st['pmin'],
                    sdrop=st['sdrop'], areas=st['areas'], pscore=st['pscore'], landing=st['landing'],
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
    for q in pick:
        r = rupture(buf, off, q)
        info = {}
        v, k, sc = check_switches(ref, r, ref.thr, plans, info)
        cj = info.get('cum', [])
        if v is None and not ref.plimit:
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
        wtotal = ref.width_m is not None and not ref.width_single and not ref.plimit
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
        say(f'  {dict(cff="Coulomb", shear_or_unclamping="shear-or-unclamping").get(ref.rule, "cff_01_C" if ref.c01c else "cff_01")} scores at the switches (min of the two models): min {s.min():.4f}, 10% {np.percentile(s, 10):.4f}, '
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
        check_thinning(a.run, st, buf, off, tbuf, toff, cums, say, flags, a.seed)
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
