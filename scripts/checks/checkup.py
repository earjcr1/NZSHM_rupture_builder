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
   rupture so far (direction, Kagan, no indirect paths); the Coulomb test (both models at least DCFF_MIN_MPA); under
   'bestpair', the switch the best-scoring pair for its next fault, planned on entering the departing fault.
   And prefix closure: Build records a rupture at every step once its last fault has MIN_PER_FAULT subsections, so
   every such prefix of a rupture must be in the set too.
4. Margins: the Coulomb scores' distance above the threshold (in MPa); the odds that Build's 64-bit dedupe hash dropped a rupture
   (a collision); the size of the set.
5. The exported rupture set, rupture_set/ (2026-12-08; what the Gibbs sampler reads): the files an NZSHM22 rupture set
   has; indices.csv the same ruptures as ruptures.bin, in order of travel; the build's fault sections; average slips as
   the Gibbs workflow checks them.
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

from common import build_counts, run_settings
from reference_build import Reference

BIG_SET = 5_000_000           # flag: more ruptures than this
BIG_FAULTS = 20               # flag: ruptures with more faults than this


def read_flat(path):
    """ruptures.bin as one flat array of subsections, each rupture's start offset and length."""
    raw = np.fromfile(path, dtype='>i2').astype(np.int32)
    starts, lens = [], []
    o, n = 0, len(raw)
    # lengths chain through the file: walk them in blocks of python ints (fast enough: one step per rupture)
    L = raw.tolist()
    while o < n:
        k = L[o]
        starts.append(o + 1)
        lens.append(k)
        o += 1 + k
    starts, lens = np.array(starts, np.int64), np.array(lens, np.int64)
    keep = np.ones(n, bool)
    keep[starts - 1] = False
    return raw[keep], starts - np.arange(1, len(starts) + 1), lens


def keys_of(flat, rid, nsub, seed=12345):
    """Order-free 128-bit key per rupture: the wrapping sum of two random 64-bit codes per subsection."""
    rng = np.random.default_rng(seed)
    c1 = rng.integers(0, 2 ** 63, nsub, dtype=np.uint64) * np.uint64(2) + np.uint64(1)
    c2 = rng.integers(0, 2 ** 63, nsub, dtype=np.uint64) * np.uint64(2) + np.uint64(1)
    n = int(rid[-1]) + 1
    k1, k2 = np.zeros(n, np.uint64), np.zeros(n, np.uint64)
    with np.errstate(over='ignore'):
        np.add.at(k1, rid, c1[flat])
        np.add.at(k2, rid, c2[flat])
    return k1, k2, c1, c2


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


def check_switches(ref, r, thr, plans=None):
    """Check every fault switch of rupture r (subsections in order of travel) against the rules.
    Returns (violation or None, switch index, [Coulomb scores at the switches checked])."""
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
            m1, m2 = ref.coulomb(prefix, j, e)
            sce[e] = None if m1 is None or m2 is None else min(m1, m2)
        known = [v for v in sce.values() if v is not None]
        scores.append(max(known) if known else None)
        okw = [(d, e) for d, e in okw if sce[e] is not None and sce[e] >= thr]
        if not okw:
            return 'Coulomb score below the threshold', k, scores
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
        cum += 0 if junc else ref.jumpm[(s, j)]      # a junction jump counts 0 toward the total
        if ref.capm is not None and cum > ref.capm:
            return 'total jump distance over the limit', k, scores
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run')
    ap.add_argument('--sample', type=int, default=2000)
    ap.add_argument('--seed', type=int, default=0)
    a = ap.parse_args()
    t0 = time.time()
    st = run_settings(a.run)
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
    elif 'jump limit: product' in log:
        flags.append('the build used JUMP_LIMIT stress, which settings.json does not record')
    if st['taper']:
        expect.append(f'weighted median: full weight up to {float(st["taper"])},')
    if st['rule'] == 'shear_or_unclamping':
        expect.append(f'stress test: median shear change or median unclamping >= {float(st["thr"])} MPa')
    elif 'stress test:' in log:   # builds before 2026-12-08 do not state the test (always the pooled dCFF)
        expect.append(f'stress test: pooled median dCFF >= {float(st["thr"])} MPa')
    if st['landing'] == 'minimum':
        expect.append(f'landing receivers: the first {st["minper"]} subsections of the landing fault')
    elif 'landing receivers:' in log:
        flags.append('the build pooled the landing fault\'s first subsections (LANDING_RECEIVER minimum), which settings.json does not record')
    if st['rule'] != 'shear_or_unclamping' and 'stress test: median shear' in log:
        flags.append('the build used the shear-or-unclamping test, which settings.json does not record')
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
    flat, starts, lens = read_flat(os.path.join(a.run, 'ruptures.bin'))
    n = len(lens)
    if cnt and n != cnt['unique']:
        flags.append(f'ruptures.bin has {n:,} ruptures, the log says {cnt["unique"]:,}')

    ref = Reference(st['work'], st['subset'], st['dist'], st['thr'], st['turn'], st['connection'], st['minper'],
                    st['kagan'], st['glob'], st['noindirect'], st['tol'], st['mumax'], stiff_dir=st['stiff'],
                    cumjump=st['cumjump'], taper=st['taper'], rule=st['rule'], jump_limit=st['jump_limit'], pmin=st['pmin'],
                    sdrop=st['sdrop'], areas=st['areas'], pscore=st['pscore'], landing=st['landing'])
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

    # ---- 2. shape (vectorised) ----
    W = ref.W
    par = W.parent
    rid = np.repeat(np.arange(n), lens)
    first = np.zeros(len(flat), bool)
    first[starts] = True
    p = par[flat]
    same = ~first[1:] & (p[1:] == p[:-1])                      # consecutive elements on one fault
    fwd = W.next[flat[:-1]] == flat[1:]
    bwd = W.prev[flat[:-1]] == flat[1:]
    bad = Counter()
    bad['a run along a fault not contiguous'] = len(np.unique(rid[1:][same & ~fwd & ~bwd]))
    # one-way: within a run, consecutive steps go the same way
    step_dir = np.where(fwd, 0, 1)
    turn = same[1:] & same[:-1] & (step_dir[1:] != step_dir[:-1])
    bad['a run along a fault reversing direction'] = len(np.unique(rid[2:][turn]))
    run_start = first.copy()
    run_start[1:] |= ~same
    run_id = np.cumsum(run_start) - 1
    run_len = np.bincount(run_id)
    run_first = flat[run_start]
    run_rid = rid[run_start]
    short = run_len < np.minimum(st['minper'], W.psize[run_first])
    bad['a fault with fewer than MIN_PER_FAULT subsections'] = len(np.unique(run_rid[short]))
    runs_per = np.bincount(run_rid, minlength=n)
    pairs = np.unique(run_rid.astype(np.int64) * (int(par.max()) + 1) + par[run_first])
    distinct = np.bincount(pairs // (int(par.max()) + 1), minlength=n)
    bad['a fault visited twice'] = int(np.sum(distinct != runs_per))
    bad['fewer than 2 subsections'] = int(np.sum(lens < 2))
    bad['a fault outside the subset'] = len(np.unique(rid[~W.ins[flat]]))
    k1, k2, c1, c2 = keys_of(flat, rid, W.n)
    key = np.stack([k1, k2], 1)
    order = np.lexsort((k2, k1))
    ks = key[order]
    dup = np.all(ks[1:] == ks[:-1], axis=1)
    bad['duplicate rupture'] = int(dup.sum())
    bad = Counter({k: v for k, v in bad.items() if v})
    nf = Counter(np.bincount(runs_per).nonzero()[0].tolist())
    nf = {f: int(c) for f, c in zip(*np.unique(runs_per, return_counts=True))}
    say('2. SHAPE (every rupture)')
    say('  faults per rupture: ' + ', '.join(f'{k}: {v:,}' for k, v in sorted(nf.items())))
    if bad:
        flags.append('shape: ' + '; '.join(f'{v:,} ruptures with {k}' for k, v in bad.items()))
    say(f'  violations: {dict(bad) if bad else "none"}')

    # ---- 3. the rules at every switch, and prefix closure ----
    rng = random.Random(a.seed)
    multi = np.nonzero(runs_per > 1)[0].tolist()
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
    missing_prefix = 0
    for q in pick:
        r = tuple(int(x) for x in flat[starts[q]:starts[q] + lens[q]])
        v, k, sc = check_switches(ref, r, ref.thr, plans)
        nj += len(runs_of(r, par)) - 1
        scores += sc
        if v:
            viol[v] += 1
            examples.setdefault(v, (r, k))
        # prefix closure: every prefix whose last fault has min(MINPER, its size) subsections, length >= 2
        rs = runs_of(r, par)
        pos = 0
        for x in rs:
            need = min(st['minper'], int(W.psize[x[0]]))
            for m in range(need, len(x) + 1):
                L = pos + m
                if 2 <= L < len(r) and not in_set(np.array(r[:L])):
                    missing_prefix += 1
                    examples.setdefault('prefix missing', (r, L))
            pos += len(x)
    if missing_prefix:
        viol['a prefix that Build should have recorded is not in the set'] = missing_prefix
    say(f'3. THE RULES AT EVERY SWITCH, AND PREFIX CLOSURE ({len(pick):,} of {len(multi):,} multi-fault ruptures, {nj:,} switches)')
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
        say(f'  {"Coulomb" if ref.rule == "cff" else "shear-or-unclamping"} scores at the switches (min of the two models): min {s.min():.4f}, 10% {np.percentile(s, 10):.4f}, '
            f'median {np.median(s):.4f} MPa')
        # absolute margins (a relative one means nothing at a threshold of 0): the share of passing switches whose score
        # a small change in the stresses (sources left out beyond SOURCE_RADIUS_KM) could flip
        say('  within this much above the threshold: ' + ', '.join(f'{e:g} MPa {np.mean(s - thr < e):.2%}'
                                                                     for e in (1e-4, 1e-3, 1e-2)))
    pc = n * (n - 1) / 2 / 2.0 ** 64          # pairs of distinct ruptures x the chance one pair shares a 64-bit key
    say(f'  Build\'s 64-bit dedupe hash: expected collisions (each would drop a rupture silently) {pc:.1e}')
    if pc > 1e-3:
        flags.append(f'dedupe hash collision odds {pc:.1e}: a rupture may have been dropped (128-bit keys would fix it)')
    big = sum(v for k, v in nf.items() if k > BIG_FAULTS)
    if n > BIG_SET or big:
        flags.append(f'large set: {n:,} ruptures, {big:,} with more than {BIG_FAULTS} faults')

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
