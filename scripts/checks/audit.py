"""The audit (2026-12-07): probes of the approximations and of the rules' internal consistency, for a built run. Where the
checkup asks "did Build follow the rules?", the audit asks "are the rules and their approximations what we think?".

    python audit.py RUN_DIR [--far-receivers 120 | --far-csv FILE] [--cap-csv FILE | --cap-receivers 60] [--threads 7]
                            [--skip-far] [--skip-cap]

Writes RUN_DIR/audit_report.txt (flags first). Parts:
A. Far sources. Stiff leaves out sources farther than SOURCE_RADIUS_KM from the receiver (centroids). For a sample of the
   run's switches whose rupture so far reaches beyond that radius, Stiff is rerun with a 2,000 km radius (every source)
   on their landing subsections, and both Coulomb models rescored: how far the truncation moves a score, and whether any
   decision flips. The pairs within the radius must come out bit-identical to the cache (Stiff reproducible).
B. The cap's friction grid. Stiff decides whether a source -> receiver pair needs the patch-pair cap by testing every 4th
   friction value; StiffCapProbe tests all of them and reports the pairs stored uncapped that should be capped, with
   the largest error in a receiver patch's dCFF. (Slow: ~4 s per receiver per core. A probe of every receiver kept beside the stiffness cache as
   cap_probe_all_receivers.csv is used if present; --cap-csv gives another.)
C. Consistency: Stiff's constants (patch size, Lame constants, cap, friction grid) as caches.py and the notebook state
   them; Build's friction grid within Stiff's and its guards; the run's settings (DIST_KM = TOTAL_JUMP_KM, NEAR_KM,
   FRICTION_MAX, the taper); the caches cover what the run needs (stiffness receivers, Kagan pairs); and how sharply
   MAPPING_TOL_KM separates the edge gaps the junction test reads.
D. Margins: how many of the run's switch decisions lie close enough to the threshold for A or B to flip them.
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

from common import NM, Work, friction_weights, run_settings, shear_unclamp_medians
from checkup import read_flat

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(HERE, '..')
FAR_KM = 2000.0


def java_cmd(jar, classes, mem='12g'):
    return ['java', f'-Xmx{mem}', '-cp', f'{jar}:{classes}']


def pool(stiff, j, sources, nmu):
    """Receiver j's patches x friction dCFF from 1 m on each source (as common.pooled_median builds it)."""
    d = stiff.get(j)
    L = next(iter(d.values()))[2]
    T, S, C = np.zeros(L), np.zeros(L), np.zeros(L * NM)
    for s in sources:
        x = d.get(s)
        if x is None:
            continue
        cap, v, _ = x
        if cap:
            C += v
        else:
            T += v[:L]
            S += v[L:]
    mus = 0.01 * np.arange(nmu)
    return T[:, None] - mus[None, :] * S[:, None] + C.reshape(L, NM)[:, :nmu]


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
    the larger of the median shear and the median unclamping (each passes at >= thr_of(st))."""
    if st is not None and st['rule'] == 'shear_or_unclamping':
        return tuple(max(shear_unclamp_medians(stiff, j, x)) for x in (prefix, prefix[:-1]))
    m1 = wmedian(pool(stiff, j, prefix, nmu), wt)
    m2 = wmedian(pool(stiff, j, prefix[:-1], nmu), wt)
    return m1, m2


def thr_of(st):
    """The score a switch needs: DCFF_MIN_MPA, under either stress test."""
    return st['thr']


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
    say(f'  {len(by_rec):,} landing subsections have switches whose rupture so far reaches beyond {R:g} km; sampled '
        f'{len(recs)} of them ({nsw} switches); Stiff rerun with a {FAR_KM:g} km radius on those')
    if not recs:
        return
    tmp = tempfile.mkdtemp(prefix='audit_far_')
    try:
        shutil.copy(os.path.join(st['work'], 'near.csv'), os.path.join(tmp, 'near.csv'))
        keep = set(recs)
        with open(os.path.join(tmp, 'receivers.txt'), 'w') as f:     # Stiff computes only the receivers not listed here
            f.write('\n'.join(str(i) for i in range(W.n) if i not in keep) + '\n')
        t0 = time.time()
        r = subprocess.run(java_cmd(a.jar, os.path.join(SCRIPTS, 'classes')) +
                           ['Stiff', st['fault_sections'], tmp, str(FAR_KM), str(a.threads), '100', 'far'],
                           capture_output=True, text=True)
        if r.returncode:
            flags.append('A: Stiff with the far radius failed: ' + (r.stdout + r.stderr).strip().splitlines()[-1])
            return
        say(f'  Stiff ({FAR_KM:g} km, {len(recs)} receivers): {time.time() - t0:.0f} s')
        Wf = Work(st['work'], None, tmp)
        full = Wf.stiffness()
        near = {j: W.stiffness()[j] for j in recs if j in W.stiffness()}
        # reproducibility: every cached pair identical in the far run
        diff, npairs = 0, 0
        for j in recs:
            for s, (cap, v, L) in near.get(j, {}).items():
                npairs += 1
                x = full[j].get(s)
                if x is None or x[0] != cap or not np.array_equal(x[1], v):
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
                n1, n2 = score(near, j, pre, nmu, wt, st)
                f1, f2 = score(full, j, pre, nmu, wt, st)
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


def part_cap(a, st, say, flags, notes, out):
    saved = os.path.join(st['stiff'], 'cap_probe_all_receivers.csv')   # a probe of every receiver, kept beside the cache
    if not a.cap_csv and os.path.exists(saved):
        a.cap_csv = saved
    if a.cap_csv:
        f = a.cap_csv
        say(f'  from {f}' + (' (every receiver of this cache)' if f.endswith('cap_probe_all_receivers.csv') else ''))
        lg = f[:-4] + '.log'
        if os.path.exists(lg):
            say('  ' + [l for l in open(lg).read().splitlines() if l.startswith('receivers')][-1])
    else:
        recs = sorted(random.Random(1).sample(sorted(Work(st['work'], None, st['stiff']).stiffness()), a.cap_receivers))
        tmp = tempfile.mkdtemp(prefix='audit_cap_')
        cls = os.path.join(tmp, 'cls')
        os.makedirs(cls)
        r = subprocess.run(['javac', '-nowarn', '-sourcepath', '', '-implicit:none', '-cp', a.jar, '-d', cls,
                            os.path.join(HERE, 'StiffCapProbe.java')], capture_output=True, text=True)
        if r.returncode:
            flags.append('B: StiffCapProbe does not compile: ' + r.stderr.strip().splitlines()[0])
            return
        f = os.path.join(tmp, 'cap.csv')
        t0 = time.time()
        R = st['raw']['fixed_rules']['SOURCE_RADIUS_KM']
        r = subprocess.run(java_cmd(a.jar, cls) + ['StiffCapProbe', st['fault_sections'], str(R), str(a.threads),
                                                   ','.join(map(str, recs)), f], capture_output=True, text=True)
        if r.returncode:
            flags.append('B: StiffCapProbe failed: ' + (r.stdout + r.stderr).strip().splitlines()[-1])
            return
        say(f'  StiffCapProbe on {len(recs)} random receivers: {time.time() - t0:.0f} s; ' + r.stdout.strip().splitlines()[-1])
    c = pd.read_csv(f)
    out['cap'] = c
    if len(c) == 0:
        say('  pairs stored uncapped that should be capped: none')
        return
    per = c.groupby('receiver').max_err_mpa_per_m.sum()
    say(f'  pairs stored uncapped that should be capped: {len(c)} (on {c.receiver.nunique()} receivers); their error in a '
        f'patch\'s dCFF: median {c.max_err_mpa_per_m.median():.2e}, max {c.max_err_mpa_per_m.max():.2e} MPa per m of slip; '
        f'summed per receiver (a bound on the score\'s error) max {per.max():.2e}')
    out['cap_bound'] = float(per.max())
    if per.max() > 1e-3:
        flags.append(f'B: Stiff\'s every-4th-friction cap test misses binding pairs worth up to {per.max():.2e} MPa on a receiver '
                     f'(fix: test every friction value in Stiff.java; the cache would need recomputing)')
    else:
        notes.append(f'B: Stiff\'s every-4th-friction cap test misses {len(c)} binding pairs, but they move a patch\'s dCFF by at most '
                     f'{c.max_err_mpa_per_m.max():.1e} MPa')


def part_consistency(a, st, say, flags, notes, out):
    stiff_src = open(os.path.join(SCRIPTS, 'java', 'Stiff.java')).read()
    build_src = open(os.path.join(SCRIPTS, 'java', 'Build.java')).read()
    m = re.search(r'new SubSectStiffnessCalculator\(s, ([\d.]+)d, ([\deE.+-]+), ([\deE.+-]+), ([\d.]+), PatchAlignment\.(\w+), ([\d.]+)d\)', stiff_src)
    nm_s = re.search(r'static final int NM = (\d+);', stiff_src)
    nm_b = re.search(r'static int n, NM = (\d+)', build_src)
    if not (m and nm_s and nm_b):
        flags.append('C: could not read Stiff.java\'s or Build.java\'s constants (update audit.py)')
        return
    patch, lam, mu, _, align, cap = m.groups()
    say(f'  Stiff.java: {float(patch):g} km patches ({align}), lambda {float(lam):g} MPa, mu {float(mu):g} MPa, cap {float(cap):g} x self, '
        f'friction 0..{(int(nm_s.group(1)) - 1) / 100:g} step 0.01; Build reads {nm_b.group(1)} stored friction values')
    cj = json.load(open(os.path.join(st['stiff'], 'cache.json')))
    stated = cj.get('fixed_in_code', '')
    want = [f'{float(patch):g} km patches', f'lambda = mu = {float(lam) / 1000:g} GPa' if lam == mu else 'lambda',
            f'friction 0..{(int(nm_s.group(1)) - 1) / 100:.1f} step 0.01', f'cap {float(cap):g}x self-stiffness']
    miss = [w for w in want if w not in stated]
    say(f'  the stiffness cache states: "{stated}"' + (f'; missing: {miss}' if miss else ': matches Stiff.java'))
    if miss:
        flags.append(f'C: the stiffness cache\'s statement of Stiff\'s constants does not match Stiff.java: {miss}')
    nb = json.load(open(os.path.join(SCRIPTS, '..', 'rupture_builder.ipynb')))
    doc = ''.join(nb['cells'][0]['source'])
    want_doc = [f'{float(patch):g} km × {float(patch):g} km patches', f'λ = μ = {float(lam) / 1000:g} GPa', f'±{float(cap):g}×', 'step 0.01']
    miss = [w for w in want_doc if w not in doc]
    say('  the notebook\'s description: ' + ('matches Stiff.java' if not miss else f'missing {miss}'))
    if miss:
        flags.append(f'C: the notebook\'s description does not state Stiff\'s constants as the code has them: {miss}')
    if nm_s.group(1) != nm_b.group(1):
        flags.append(f'C: Build reads {nm_b.group(1)} friction values per patch, Stiff stores {nm_s.group(1)}')
    if 'muMax must be in' not in build_src or 'taperFrom' not in build_src:
        flags.append('C: Build has no guard against a friction sweep beyond the stored grid, or a taper at or above it')
    # the run's settings
    k = st['raw']['knobs']
    fr = st['raw']['fixed_rules']
    gc = json.load(open(os.path.join(st['work'], 'cache.json')))
    checks = [('DIST_KM = TOTAL_JUMP_KM', k.get('DIST_KM') == k.get('TOTAL_JUMP_KM')),
              (f'NEAR_KM ({gc["near_km"]:g}) >= DIST_KM', gc['near_km'] >= k['DIST_KM']),
              (f'FRICTION_MAX ({fr["FRICTION_MAX"]}) <= {(int(nm_s.group(1)) - 1) / 100:g}', fr['FRICTION_MAX'] <= (int(nm_s.group(1)) - 1) / 100),
              ('FRICTION_TAPER_FROM below FRICTION_MAX', not fr.get('FRICTION_TAPER_FROM') or fr['FRICTION_TAPER_FROM'] < fr['FRICTION_MAX'])]
    for name, ok in checks:
        if not ok:
            flags.append(f'C: setting check failed: {name}')
    say('  settings: ' + ', '.join(f'{n} {"ok" if ok else "FAILS"}' for n, ok in checks))
    # coverage
    near = pd.read_csv(os.path.join(st['work'], 'near.csv'))
    nd = near[near.dist_km <= k['DIST_KM']]
    need = set(nd.i) | set(nd.j)
    have = {int(x) for x in open(os.path.join(st['stiff'], 'receivers.txt')).read().split()}
    say(f'  stiffness receivers: {len(need):,} needed (within DIST_KM of another fault), {len(need - have)} missing')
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
        sc.append(min(score(stiff, r[p], r[:p], nmu, wt, st)))
        far.append(bool((np.linalg.norm(C[r[:p]] - C[r[p]], axis=1) > R).any()))
    sc, far = np.array(sc) - thr_of(st), np.array(far)
    nfar = far.mean() * len(rq)
    say(f'  {len(sc):,} random switches of the run: score above the threshold: median {np.median(sc):.3f}, '
        f'10% {np.percentile(sc, 10):.4f}, 1% {np.percentile(sc, 1):.5f} MPa; {far.mean():.1%} have a rupture so far reaching '
        f'beyond {R:g} km (~{nfar:,.0f} of the run\'s {len(rq):,} switches; only these can move under A)')
    for name, eps, sub in (('A (far sources, max seen)', out.get('far_max'), far), ('A (far sources, 99%)', out.get('far_q99'), far),
                           ('B (cap grid, bound)', out.get('cap_bound'), np.ones(len(sc), bool))):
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
    ap.add_argument('--cap-receivers', type=int, default=60)
    ap.add_argument('--cap-csv', default=None, help='a StiffCapProbe output to use instead of running it')
    ap.add_argument('--margin-sample', type=int, default=4000)
    ap.add_argument('--threads', type=int, default=7)
    ap.add_argument('--jar', default=None)
    ap.add_argument('--skip-far', action='store_true')
    ap.add_argument('--far-csv', default=None, help='reuse part A from an earlier audit (its audit_far_sources.csv)')
    ap.add_argument('--skip-cap', action='store_true')
    a = ap.parse_args()
    st = run_settings(a.run)
    a.jar = a.jar or st['raw']['run_settings'].get('JAR')
    if not st['caches_known']:
        sys.exit('this run predates labeled caches: its caches may have changed since')
    lines, flags, notes, out = [], [], [], {}
    say = lambda s: (lines.append(s), print(s, flush=True))
    t0 = time.time()
    parts = [('C. CONSISTENCY', part_consistency, False), ('A. FAR SOURCES', part_far, a.skip_far),
             ('B. THE CAP\'S FRICTION GRID', part_cap, a.skip_cap), ('D. MARGINS', part_margins, False)]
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
