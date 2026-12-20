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
D. Margins: how many of the run's switch decisions lie close enough to the threshold for A to flip them.
(C, consistency, and E, position, moved to principles.py on 2026-12-21: its parts 1 and 5, and 2a.)
"""
import argparse
import glob
import os
import random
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
                    shear_unclamp_medians, slip_areas)
from checkup import read_flat

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(HERE, '..')
FAR_KM = 2000.0


def java_cmd(jar, classes, mem='12g'):
    return ['java', f'-Xmx{mem}', '-cp', f'{jar}:{classes}']


def pool(stiff, j, sources, nmu, area=None):
    """Receiver j's (or receivers j's, pooled) patches x friction dCFF from 1 m on each source (with area, STRESS_SLIP
    'area': their average slip) (as common.pooled_median builds it)."""
    T, S = receiver_sums(stiff, j, sources, area)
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
    area = None if st is None else st.get('slip_area')   # (STRESS_SLIP 'area', 2026-12-21: set by main from the run's areas)
    if st is not None and st['rule'] == 'shear_or_unclamping':
        return tuple(max(shear_unclamp_medians(stiff, j, x, area)) for x in (prefix, prefix[:-1]))
    if st is not None and st['rule'] == 'cff_01':   # scored on both models together: the one score twice
        v = cff01_score(stiff, j, prefix, nmu, area)
        return v, v
    m1 = wmedian(pool(stiff, j, prefix, nmu, area), wt)
    m2 = wmedian(pool(stiff, j, prefix[:-1], nmu, area), wt)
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
    st['slip_area'] = slip_areas(st)   # (STRESS_SLIP 'area': the scores in MPa of the sources' average slip; None: 1 m)
    if st['rule'] == 'cff_01_C' or st['jump_limit'] == 'stress':
        sys.exit(f"{a.run}: built with {'STRESS_TEST cff_01_C' if st['rule'] == 'cff_01_C' else 'JUMP_LIMIT stress'}, removed "
                 "2026-12-14; audit it with the code of its commit (settings.json records it)")
    a.jar = a.jar or st['raw']['run_settings'].get('JAR')
    if not st['caches_known']:
        sys.exit('this run predates labeled caches: its caches may have changed since')
    lines, flags, notes, out = [], [], [], {}
    say = lambda s: (lines.append(s), print(s, flush=True))
    t0 = time.time()
    parts = [('A. FAR SOURCES', part_far, a.skip_far), ('D. MARGINS', part_margins, False)]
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
