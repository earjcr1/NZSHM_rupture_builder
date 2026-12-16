"""The audit (2026-12-07): probes of the approximations and of the rules' internal consistency, for a built run. Where the
checkup asks "did Build follow the rules?", the audit asks "are the rules and their approximations what we think?".

    python audit.py RUN_DIR [--far-receivers 120 | --far-csv FILE] [--threads 7] [--skip-far]

Writes RUN_DIR/audit_report.txt (flags first). Parts:
A. Far sources. Stiff leaves out sources farther than SOURCE_RADIUS_KM from the receiver (centroids). For a sample of the
   run's switches whose rupture so far reaches beyond that radius, Stiff is rerun with a 2,000 km radius (every source)
   on their landing subsections, and both Coulomb models rescored: how far the truncation moves a score, and whether any
   decision flips. The pairs within the radius must come out bit-identical to the cache (Stiff reproducible). Under
   LANDING_RECEIVER 'minimum' a switch's receivers are the landing fault's first MIN_PER_FAULT subsections, as Build's.
(B, the cap's friction grid, was dropped with the patch-pair cap on 2026-12-08: Stiff stores raw tau and sigma sums.)
C. Consistency: Stiff's constants (patch size, Lame constants, no cap) as caches.py and README.md state them; Build's
   friction grid and its guards; the run's settings (DIST_KM = TOTAL_JUMP_KM; 2026-12-10 to 12-14, at least it with selectall; NEAR_KM,
   FRICTION_MAX, the taper); the caches cover what the run needs (stiffness receivers, Kagan pairs); and how sharply
   MAPPING_TOL_KM separates the edge gaps the junction test reads.
D. Margins: how many of the run's switch decisions lie close enough to the threshold for A to flip them.
E. Position (2026-12-15): the stresses must not depend on where a pair of faults lies. Three synthetic pairs (a 2 km
   collinear gap, a 1 km releasing step, a 3 km restraining step with a 2 km gap) are placed at nine points spread
   over the fault model's extent, with two tiny pin faults at its corners so Stiff picks the run's UTM zone, and Stiff
   is run on them: each receiver subsection's score (the pooled dCFF median, from its own pair's source only) must agree
   across the nine to within 3% of the largest. Stiff without its grid-north correction spread them by 20-40% over
   NZ; with it, under 1%.
"""
import argparse
import glob
import json
import os
import random
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import time
from collections import defaultdict

import numpy as np
import pandas as pd

from common import (Work, cff01_score, friction_weights, pooled_median, read_stiffness, receiver_sums, run_settings,
                    shear_unclamp_medians)
from checkup import read_flat

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(HERE, '..')
FAR_KM = 2000.0


def java_cmd(jar, classes, mem='12g'):
    return ['java', f'-Xmx{mem}', '-cp', f'{jar}:{classes}']


def pool(stiff, j, sources, nmu):
    """Receiver j's (or receivers j's, pooled) patches x friction dCFF from 1 m on each source (as common.pooled_median
    builds it)."""
    T, S = receiver_sums(stiff, j, sources)
    mus = 0.01 * np.arange(nmu)
    return T[:, None] - mus[None, :] * S[:, None]


def wmedian(p, wt):
    if wt is None:
        return float(np.median(p))
    v = p.ravel()
    w = np.tile(wt, p.shape[0])
    o = np.argsort(v)       # (ties' order cannot change the result)
    s, c = v[o], np.cumsum(w[o])
    W = c[-1]
    return float(0.5 * (s[np.argmax(2 * c >= W)] + s[np.argmax(2 * c > W)]))


def score(stiff, j, prefix, nmu, wt, st=None):
    """(model 1, model 2) scores of the run's stress test: the pooled dCFF median, or (STRESS_TEST 'shear_or_unclamping')
    the larger of the median shear and the median unclamping (each passes above DCFF_MIN_MPA: >= thr_of(st))."""
    if st is not None and st['rule'] == 'shear_or_unclamping':
        return tuple(max(shear_unclamp_medians(stiff, j, x)) for x in (prefix, prefix[:-1]))
    if st is not None and st['rule'] == 'cff_01':   # scored on both models together: the one score twice
        v = cff01_score(stiff, j, prefix, nmu)
        return v, v
    m1 = wmedian(pool(stiff, j, prefix, nmu), wt)
    m2 = wmedian(pool(stiff, j, prefix[:-1], nmu), wt)
    return m1, m2


def receivers(r, p, par, psize, st):
    """The receivers Build scored for the switch landing at r[p] (r in order of travel): the landing subsection, or under
    LANDING_RECEIVER 'minimum' the landing fault's first MIN_PER_FAULT subsections in the direction of travel (fewer where
    the fault ends): the start of the rupture's run on that fault."""
    j = r[p]
    if st['landing'] != 'minimum':
        return [j]
    k, out = min(st['minper'], psize[j]), []
    for x in r[p:]:
        if par[x] != par[j] or len(out) == k:
            break
        out.append(x)
    return out


def thr_of(st):
    """The score a switch needs, as compared with >=: one double above DCFF_MIN_MPA (2026-12-11: strictly above passes)."""
    import math
    return math.nextafter(st['thr'], math.inf)


def switches(flat, starts, lens, par):
    """(rupture index, position of the landing subsection) for every fault switch."""
    isf = np.zeros(len(flat), bool)
    isf[starts] = True
    sw = np.nonzero(~isf[1:] & (par[flat][1:] != par[flat][:-1]))[0] + 1
    rid = np.repeat(np.arange(len(lens)), lens)
    return rid[sw], sw - starts[rid[sw]]


def part_far(a, st, say, flags, notes, out):
    if a.far_csv:                                  # a saved part A (audit_far_sources.csv of an earlier audit)
        df = pd.read_csv(a.far_csv)
        out['far'], ad = df, df.d.abs()
        out['far_max'], out['far_q99'] = float(ad.max()), float(ad.quantile(0.99))
        say(f'  from {a.far_csv}: {len(df)} switches; change in the score: median {ad.median():.2e}, 99% {ad.quantile(0.99):.2e}, '
            f'max {ad.max():.2e} MPa')
        return
    W = Work(st['work'], None, st['stiff'])
    g2 = pd.read_csv(os.path.join(st['work'], 'geom2.csv'))
    C = g2[['cx', 'cy', 'cz']].values
    flat, starts, lens = read_flat(os.path.join(a.run, 'ruptures.bin'))
    par = W.parent
    rq, rpos = switches(flat, starts, lens, par)
    R = float(st['raw']['fixed_rules']['SOURCE_RADIUS_KM'])
    # switches whose rupture so far reaches beyond R from the landing subsection
    rng = random.Random(0)
    by_rec = defaultdict(list)
    order = list(range(len(rq)))
    rng.shuffle(order)
    for k in order[:400_000]:
        q, p = rq[k], rpos[k]
        r = flat[starts[q]:starts[q] + lens[q]]
        j = int(r[p])
        far = np.linalg.norm(C[r[:p]] - C[j], axis=1) > R
        if far.any() and len(by_rec[j]) < 8:
            by_rec[j].append((int(q), int(p)))
    recs = sorted(by_rec)
    rng.shuffle(recs)
    recs = sorted(recs[:a.far_receivers])
    nsw = sum(len(by_rec[j]) for j in recs)
    rv = {(q, p): receivers([int(x) for x in flat[starts[q]:starts[q] + lens[q]]], p, par, W.psize, st)
          for j in recs for q, p in by_rec[j]}
    allrec = sorted({x for v in rv.values() for x in v})
    say(f'  {len(by_rec):,} landing subsections have switches whose rupture so far reaches beyond {R:g} km; sampled '
        f'{len(recs)} of them ({nsw} switches); Stiff rerun with a {FAR_KM:g} km radius on those')
    if not recs:
        return
    tmp = tempfile.mkdtemp(prefix='audit_far_')
    try:
        shutil.copy(os.path.join(st['work'], 'near.csv'), os.path.join(tmp, 'near.csv'))
        keep = set(allrec)
        with open(os.path.join(tmp, 'receivers.txt'), 'w') as f:     # Stiff computes only the receivers not listed here
            f.write('\n'.join(str(i) for i in range(W.n) if i not in keep) + '\n')
        t0 = time.time()
        r = subprocess.run(java_cmd(a.jar, os.path.join(SCRIPTS, 'classes')) +
                           ['Stiff', st['fault_sections'], tmp, str(FAR_KM), str(a.threads), '100', 'far'],
                           capture_output=True, text=True)
        if r.returncode:
            flags.append('A: Stiff with the far radius failed: ' + (r.stdout + r.stderr).strip().splitlines()[-1])
            return
        say(f'  Stiff ({FAR_KM:g} km, {len(allrec)} receivers): {time.time() - t0:.0f} s')
        Wf = Work(st['work'], None, tmp)
        full = Wf.stiffness()
        near = {j: W.stiffness()[j] for j in allrec if j in W.stiffness()}
        # reproducibility: every cached pair identical in the far run
        diff, npairs = 0, 0
        for j in allrec:
            for s, (v, L) in near.get(j, {}).items():
                npairs += 1
                x = full[j].get(s)
                if x is None or not np.array_equal(x[0], v):
                    diff += 1
        say(f'  the cache\'s {npairs:,} pairs for these receivers recomputed: {diff} differ')
        if diff:
            flags.append(f'A: {diff} of {npairs:,} cached stiffness pairs differ when Stiff recomputes them (Stiff not reproducible, or the cache is stale)')
        nmu = int(round(st['mumax'] * 100)) + 1
        wt = friction_weights(nmu, st['taper'])
        thr = thr_of(st)
        rows = []
        for j in recs:
            for q, p in by_rec[j]:
                r = [int(x) for x in flat[starts[q]:starts[q] + lens[q]]]
                pre = r[:p]
                n1, n2 = score(near, rv[(q, p)], pre, nmu, wt, st)
                f1, f2 = score(full, rv[(q, p)], pre, nmu, wt, st)
                nfar = int((np.linalg.norm(C[pre] - C[j], axis=1) > R).sum())
                rows.append((j, q, p, nfar, min(n1, n2), min(f1, f2), f1 - n1, f2 - n2))
        df = pd.DataFrame(rows, columns=['receiver', 'rupture', 'pos', 'far_sources', 'score', 'score_full', 'd1', 'd2'])
        df['d'] = df.score_full - df.score
        out['far'] = df
        ad = df.d.abs()
        say(f'  change in the score (min of the two models) from adding every source beyond {R:g} km: median '
            f'{ad.median():.2e}, 90% {ad.quantile(0.9):.2e}, 99% {ad.quantile(0.99):.2e}, max {ad.max():.2e} MPa '
            f'(far sources per switch: median {df.far_sources.median():.0f}, max {df.far_sources.max()})')
        fl = df[(df.score >= thr) != (df.score_full >= thr)]
        say(f'  decisions flipped among these switches: {len(fl)} of {len(df)}')
        if len(fl):
            flags.append(f'A: leaving out sources beyond {R:g} km flips {len(fl)} of {len(df)} sampled switch decisions '
                         f'(scores {", ".join(f"{x:.2e}" for x in fl.score[:5])} -> {", ".join(f"{x:.2e}" for x in fl.score_full[:5])})')
        out['far_max'] = float(ad.max())
        out['far_q99'] = float(ad.quantile(0.99))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def part_consistency(a, st, say, flags, notes, out):
    stiff_src = open(os.path.join(SCRIPTS, 'java', 'Stiff.java')).read()
    build_src = open(os.path.join(SCRIPTS, 'java', 'Build.java')).read()
    m = re.search(r'new SubSectStiffnessCalculator\(s, ([\d.]+)d, ([\deE.+-]+), ([\deE.+-]+), ([\d.]+), PatchAlignment\.(\w+), ([\d.]+)d\)', stiff_src)
    nm_b = re.search(r'static int n, NM = (\d+)', build_src)
    capped = 'writeByte(0)' not in stiff_src or 'Math.min(cp' in stiff_src
    if not (m and nm_b):
        flags.append('C: could not read Stiff.java\'s or Build.java\'s constants (update audit.py)')
        return
    patch, lam, mu, _, align, _ = m.groups()
    say(f'  Stiff.java: {float(patch):g} km patches ({align}), lambda {float(lam):g} MPa, mu {float(mu):g} MPa, '
        f'{"a cap in the code" if capped else "raw tau and sigma sums, no cap"}; Build\'s friction grid 0..{(int(nm_b.group(1)) - 1) / 100:g}')
    if capped:
        flags.append('C: Stiff.java looks to cap patch pairs again; the checks and Build assume raw sums (update them)')
    cj = json.load(open(os.path.join(st['stiff'], 'cache.json')))
    stated = cj.get('fixed_in_code', '')
    want = [f'{float(patch):g} km patches', f'lambda = mu = {float(lam) / 1000:g} GPa' if lam == mu else 'lambda', 'no cap']
    miss = [w for w in want if w not in stated]
    say(f'  the stiffness cache states: "{stated}"' + (f'; missing: {miss}' if miss else ': matches Stiff.java'))
    if miss:
        flags.append(f'C: the stiffness cache\'s statement of Stiff\'s constants does not match Stiff.java: {miss}')
    doc = open(os.path.join(SCRIPTS, '..', 'README.md')).read()
    want_doc = [f'{float(patch):g} km × {float(patch):g} km patches', f'λ = μ = {float(lam) / 1000:g} GPa', 'No patch-pair cap', 'step 0.01']
    miss = [w for w in want_doc if w not in doc]
    say('  README.md\'s description: ' + ('matches Stiff.java' if not miss else f'missing {miss}'))
    if miss:
        flags.append(f'C: README.md does not state Stiff\'s constants as the code has them: {miss}')
    if 'muMax must be in' not in build_src or 'taperFrom' not in build_src:
        flags.append('C: Build has no guard against a friction sweep beyond its grid, or a taper at or above it')
    # the run's settings
    k = st['raw']['knobs']
    fr = st['raw']['fixed_rules']
    gc = json.load(open(os.path.join(st['work'], 'cache.json')))
    # (the reach: DIST_KM = TOTAL_JUMP_KM since 2026-12-14, the user's choice, recorded as fixed_rules DIST_KM 'TOTAL_JUMP_KM';
    # from 2026-12-10 to 12-14 a knob, at least TOTAL_JUMP_KM with selectall, bestpair choosing among every candidate within it;
    # before, DIST_KM = TOTAL_JUMP_KM)
    dist = st['dist']
    old_reach = fr.get('SELECTALL') and fr.get('DIST_KM') != 'TOTAL_JUMP_KM'
    checks = [('DIST_KM >= TOTAL_JUMP_KM (selectall, 2026-12-10 to 12-14)', dist >= k.get('TOTAL_JUMP_KM')) if old_reach else
              ('DIST_KM = TOTAL_JUMP_KM', dist == k.get('TOTAL_JUMP_KM')),
              (f'NEAR_KM ({gc["near_km"]:g}) >= DIST_KM', gc['near_km'] >= dist),
              (f'FRICTION_MAX ({fr["FRICTION_MAX"]}) <= {(int(nm_b.group(1)) - 1) / 100:g}', fr['FRICTION_MAX'] <= (int(nm_b.group(1)) - 1) / 100),
              ('FRICTION_TAPER_FROM below FRICTION_MAX', not fr.get('FRICTION_TAPER_FROM') or fr['FRICTION_TAPER_FROM'] < fr['FRICTION_MAX'])]
    for name, ok in checks:
        if not ok:
            flags.append(f'C: setting check failed: {name}')
    say('  settings: ' + ', '.join(f'{n} {"ok" if ok else "FAILS"}' for n, ok in checks))
    # coverage
    near = pd.read_csv(os.path.join(st['work'], 'near.csv'))
    nd = near[near.dist_km <= dist]
    need = set(nd.i) | set(nd.j)
    if st['landing'] == 'minimum':           # and the receivers after each landing along its fault (MIN_PER_FAULT in all)
        par = pd.read_csv(os.path.join(st['work'], 'geom2.csv')).parent.values
        need |= {x + o for x in list(need) for o in range(-(st['minper'] - 1), st['minper'])
                 if 0 <= x + o < len(par) and par[x + o] == par[x]}
    have = {int(x) for x in open(os.path.join(st['stiff'], 'receivers.txt')).read().split()}
    say(f'  stiffness receivers: {len(need):,} needed (within DIST_KM of another fault'
        + (', and the MIN_PER_FAULT receivers along each landing\'s fault' if st['landing'] == 'minimum' else '') + f'), {len(need - have)} missing')
    if need - have:
        flags.append(f'C: {len(need - have)} candidate landing subsections have no stiffness (Build would fail them)')
    kg = pd.read_csv(os.path.join(st['work'], 'kagan.csv'))          # subsection pairs, as near.csv
    kp = set(zip(kg.i, kg.j)) | set(zip(kg.j, kg.i))
    missing = sum(1 for x in zip(near.i, near.j) if x not in kp)
    say(f'  Kagan angles: {len(near):,} subsection pairs within NEAR_KM, {missing} missing from kagan.csv')
    if missing:
        flags.append(f'C: {missing} subsection pairs within NEAR_KM have no Kagan angle (Build stops on one)')
    # the junction tolerance
    tol = k['MAPPING_TOL_KM']
    e = pd.read_csv(os.path.join(st['work'], 'edge_gaps.csv'))
    g = e.gap_km.values
    cnt = {f: int((g <= tol * f).sum()) for f in (0.5, 0.8, 1.0, 1.25, 2.0)}
    below = g[(g > 0) & (g <= tol)].max() if ((g > 0) & (g <= tol)).any() else 0
    above = g[g > tol].min()
    say(f'  MAPPING_TOL_KM {tol:g}: junction edge pairs at x0.5 / x0.8 / x1 / x1.25 / x2 the tolerance: '
        + ' / '.join(str(v) for v in cnt.values()) + f'; nearest gaps either side {below * 1000:.0f} m and {above * 1000:.0f} m')
    near_tol = np.sort(g[(g > 0.8 * tol) & (g <= 1.25 * tol)]) * 1000
    if len(near_tol):
        notes.append(f'C: the junction test\'s edge gaps run continuously through MAPPING_TOL_KM ({tol * 1000:g} m): '
                     f'{len(near_tol)} edge pairs within -20%/+25% of it ({", ".join(f"{x:.0f}" for x in near_tol[:12])} m), so a '
                     f'small change of tolerance moves junctions. (Trace ends that should meet do separate cleanly, 8-114 m '
                     f'then 230 m; the edges, top to bottom, do not.)')


def part_margins(a, st, say, flags, notes, out):
    W = Work(st['work'], None, st['stiff'])
    flat, starts, lens = read_flat(os.path.join(a.run, 'ruptures.bin'))
    rq, rpos = switches(flat, starts, lens, W.parent)
    rng = np.random.default_rng(2)
    pick = rng.choice(len(rq), size=min(a.margin_sample, len(rq)), replace=False)
    nmu = int(round(st['mumax'] * 100)) + 1
    wt = friction_weights(nmu, st['taper'])
    stiff = W.stiffness()
    C = pd.read_csv(os.path.join(st['work'], 'geom2.csv'))[['cx', 'cy', 'cz']].values
    R = float(st['raw']['fixed_rules']['SOURCE_RADIUS_KM'])
    sc, far = [], []
    for k in pick:
        q, p = rq[k], rpos[k]
        r = [int(x) for x in flat[starts[q]:starts[q] + lens[q]]]
        sc.append(min(score(stiff, receivers(r, p, W.parent, W.psize, st), r[:p], nmu, wt, st)))
        far.append(bool((np.linalg.norm(C[r[:p]] - C[r[p]], axis=1) > R).any()))
    sc, far = np.array(sc) - thr_of(st), np.array(far)
    nfar = far.mean() * len(rq)
    say(f'  {len(sc):,} random switches of the run: score above the threshold: median {np.median(sc):.3f}, '
        f'10% {np.percentile(sc, 10):.4f}, 1% {np.percentile(sc, 1):.5f} MPa; {far.mean():.1%} have a rupture so far reaching '
        f'beyond {R:g} km (~{nfar:,.0f} of the run\'s {len(rq):,} switches; only these can move under A)')
    for name, eps, sub in (('A (far sources, max seen)', out.get('far_max'), far), ('A (far sources, 99%)', out.get('far_q99'), far)):
        if eps is None:
            continue
        share = float(np.mean(sub & (sc < eps)))
        say(f'  within {eps:.2e} MPa of the threshold and open to {name}: {share:.3%} of switches, '
            f'~{share * len(rq):,.0f} of the run\'s {len(rq):,}')
        out.setdefault('margin', {})[name] = share
    if 'far' in out:
        df = out['far']
        nf = int(((df.score >= thr_of(st)) != (df.score_full >= thr_of(st))).sum())
        hi = (nf + 3) / len(df)          # ~95% upper bound on the flip rate (rule of three when none flipped)
        say(f'  flip rate measured in A: {nf} of {len(df)} far-reaching switches (95% bound {hi:.2%}); mean change '
            f'{df.d.mean():+.2e} MPa (adding the far sources {"raises" if df.d.mean() > 0 else "lowers"} scores on average)')
        est = hi * nfar
        (flags if est > 0.01 * len(rq) else notes).append(
            f'A/D: leaving out sources beyond {R:g} km moves scores by up to {df.d.abs().max():.1e} MPa (median {df.d.abs().median():.1e}); '
            f'{nf} of {len(df)} sampled decisions flipped, so at most ~{est:,.0f} of the run\'s {len(rq):,} switch decisions '
            f'({est / len(rq):.2%}) would change with every source included, and about as many just-failed switches could pass. '
            + ('A larger SOURCE_RADIUS_KM would settle them.' if est > 0.01 * len(rq) else 'Small.'))


POSITION_TOL = 0.03


def part_position(a, st, say, flags, notes, out):
    import math
    fs = json.load(open(st['fault_sections']))['features']
    lon = [p[0] for f in fs for p in f['geometry']['coordinates']]
    lat = [p[1] for f in fs for p in f['geometry']['coordinates']]
    (lo0, lo1), (la0, la1) = (min(lon), max(lon)), (min(lat), max(lat))
    # vertical right-lateral faults, 0-20 km, 10 km subsections: an 80 km source ending at the origin heading east, a
    # 40 km receiver starting x0 km ahead and w km to the side (south: releasing; north: restraining)
    pairs = [('2 km collinear gap', 2.0, 0.0), ('1 km releasing step', 0.0, -1.0), ('3 km restraining step, 2 km gap', 2.0, 3.0)]
    spots = [(lo0 + fx * (lo1 - lo0), la0 + fy * (la1 - la0)) for fx in (0.1, 0.5, 0.9) for fy in (0.1, 0.5, 0.9)]
    feats, cfg = [], []

    def fault(lon0, lat0, pts, name):
        pid = len(cfg) * 2 + (1 if name.endswith('receiver') else 0)    # one parent per fault
        ids = []
        for k in range(len(pts) - 1):
            (x0, y0), (x1, y1) = pts[k], pts[k + 1]
            ll = lambda x, y: [lon0 + x / (111.32 * math.cos(math.radians(lat0))), lat0 + y / 111.32]
            az = math.degrees(math.atan2(x1 - x0, y1 - y0)) % 360
            i = len(feats)
            feats.append(dict(type='Feature', id=i, properties=dict(
                FaultID=i, FaultName=f'{name}, Subsection {k}', DipDeg=90.0, Rake=180.0, LowDepth=20.0, UpDepth=0.0,
                DipDir=(az + 90) % 360, AseismicSlipFactor=0.0, CouplingCoeff=1.0, SlipRate=10.0, ParentID=pid,
                ParentName=name, SubSectIndex=k, SubSectIndexAlong=k, SubSectIndexDown=-1, SlipRateStdDev=1.0,
                Partition='CRUSTAL', Domain='0'), geometry=dict(type='LineString', coordinates=[ll(x0, y0), ll(x1, y1)])))
            ids.append(i)
        return ids
    for name, x0, w in pairs:
        for lo, la in spots:
            src = fault(lo, la, [(-10.0 * (8 - k), 0.0) for k in range(9)], f'{name} at {lo:.1f} {la:.1f}, source')
            rec = fault(lo, la, [(x0 + 10.0 * k, w) for k in range(5)], f'{name} at {lo:.1f} {la:.1f}, receiver')
            cfg.append(dict(name=name, src=src, rec=rec))
    for k, (x, y) in enumerate(((lo0, la0), (lo1, la1))):   # pins: the model's extent, so Stiff picks its UTM zone
        i = len(feats)
        feats.append(dict(type='Feature', id=i, properties=dict(
            FaultID=i, FaultName=f'pin {k}, Subsection 0', DipDeg=90.0, Rake=180.0, LowDepth=2.0, UpDepth=0.0, DipDir=90.0,
            AseismicSlipFactor=0.0, CouplingCoeff=1.0, SlipRate=1.0, ParentID=2 * len(cfg) + k, ParentName=f'pin {k}', SubSectIndex=0,
            SubSectIndexAlong=0, SubSectIndexDown=-1, SlipRateStdDev=1.0, Partition='CRUSTAL', Domain='0'),
            geometry=dict(type='LineString', coordinates=[[x, y], [x, y + 0.01 * (1 if k == 0 else -1)]])))
    tmp = tempfile.mkdtemp(prefix='audit_position_')
    try:
        gj = os.path.join(tmp, 'sections.geojson')
        json.dump(dict(type='FeatureCollection', features=feats), open(gj, 'w'))
        with open(os.path.join(tmp, 'near.csv'), 'w') as f:
            f.write('i,j,dist_km\n' + ''.join(f'{j},{j},0.0\n' for c in cfg for j in c['rec']))
        t0 = time.time()
        r = subprocess.run(java_cmd(a.jar, os.path.join(SCRIPTS, 'classes'), '4g') +
                           ['Stiff', gj, tmp, '200', str(a.threads), '100', 'pos'], capture_output=True, text=True)
        if r.returncode:
            flags.append('E: Stiff on the position test failed: ' + (r.stdout + r.stderr).strip().splitlines()[-1])
            return
        zl = [l for l in r.stdout.splitlines() if l.startswith('UTM zone')]
        S = read_stiffness(tmp)
        say(f'  Stiff on {len(cfg)} synthetic pairs ({len(spots)} places in lon {lo0:.2f}..{lo1:.2f}, lat {la0:.2f}..{la1:.2f}): '
            f'{time.time() - t0:.0f} s; ' + (zl[0] if zl else 'no grid-north line in its output (the correction is gone?)'))
        worst = 0.0
        for name, _, _ in pairs:
            A = []
            for c in (c for c in cfg if c['name'] == name):
                A.append([pooled_median(S, j, c['src'], 101) for j in c['rec']])
            A = np.array(A)
            ref = np.median(A, axis=0)
            dev = float(np.abs(A - ref).max() / np.abs(ref).max())
            worst = max(worst, dev)
            say(f'  {name}: best landing {A.max(1).min():.3f} to {A.max(1).max():.3f} per m over the {len(A)} places; '
                f'largest departure {dev:.1%} of the largest score')
        out['position_dev'] = worst
        if worst > POSITION_TOL:
            flags.append(f'E: the same pair of faults gets stresses differing by up to {worst:.0%} with where it lies in the '
                         f'model (over {POSITION_TOL:.0%}): a projection problem in Stiff (its grid-north correction, 2026-12-15)')
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run')
    ap.add_argument('--far-receivers', type=int, default=120)
    ap.add_argument('--margin-sample', type=int, default=4000)
    ap.add_argument('--threads', type=int, default=7)
    ap.add_argument('--jar', default=None)
    ap.add_argument('--skip-far', action='store_true')
    ap.add_argument('--far-csv', default=None, help='reuse part A from an earlier audit (its audit_far_sources.csv)')
    a = ap.parse_args()
    st = run_settings(a.run)
    if st['rule'] == 'cff_01_C' or st['jump_limit'] == 'stress':
        sys.exit(f"{a.run}: built with {'STRESS_TEST cff_01_C' if st['rule'] == 'cff_01_C' else 'JUMP_LIMIT stress'}, removed "
                 "2026-12-14; audit it with the code of its commit (settings.json records it)")
    a.jar = a.jar or st['raw']['run_settings'].get('JAR')
    if not st['caches_known']:
        sys.exit('this run predates labeled caches: its caches may have changed since')
    lines, flags, notes, out = [], [], [], {}
    say = lambda s: (lines.append(s), print(s, flush=True))
    t0 = time.time()
    parts = [('C. CONSISTENCY', part_consistency, False), ('A. FAR SOURCES', part_far, a.skip_far),
             ('D. MARGINS', part_margins, False), ('E. POSITION', part_position, False)]
    for title, fn, skip in parts:
        say(title + (' (skipped)' if skip else ''))
        if not skip:
            fn(a, st, say, flags, notes, out)
    say(f'audit took {time.time() - t0:.0f} s')
    head = [f'AUDIT of {os.path.basename(a.run)}: ' + ('nothing flagged' if not flags else f'{len(flags)} FLAG(S)')]
    head += ['  FLAG ' + f for f in flags] + ['  NOTE ' + n for n in notes] + ['']
    print('\n'.join(head))
    open(os.path.join(a.run, 'audit_report.txt'), 'w').write('\n'.join(head + lines) + '\n')
    if 'far' in out:
        out['far'].to_csv(os.path.join(a.run, 'audit_far_sources.csv'), index=False)
    sys.exit(1 if flags else 0)


if __name__ == '__main__':
    main()
