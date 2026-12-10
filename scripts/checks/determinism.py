"""RETIRED 2026-12-10 (not in the_works.py; see CHECKS.md). Determinism and reproducibility (2026-12-07): rebuild a run with the code and caches as they are now, at several thread
counts, and compare each rebuild with the run's own ruptures.bin and with the others.

    python determinism.py RUN_DIR [--threads 1,2,7] [--classes DIR] [--jar JAR]

Build's work is split across threads by start subsection, and every start's walk is independent, so the set of ruptures
and the counters (emitted, unique, jump tests, passed) must not depend on the thread count. What may differ: when both
directions of travel build the same rupture, which one is stored first (the dedupe keeps the first to arrive), so a
rupture's subsections can be stored in reverse order. The report counts those, and flags anything else:
- a rebuild whose set or counters differ from another thread count's (a race);
- a rebuild whose set differs from the run's own (the code or caches changed since the run, or the run is not
  reproducible). With labeled caches the caches cannot have changed under a run, so this means the code did.
"""
import argparse
import os
import re
import sys
import tempfile
import time

from common import run_settings
import differential as D


def key(r):
    return tuple(sorted(r))


def oriented(r):
    return tuple(r) if r[0] <= r[-1] else tuple(reversed(r))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run')
    ap.add_argument('--threads', default='1,2,7')
    ap.add_argument('--classes', default=os.path.join(D.HERE, '..', 'classes'))
    ap.add_argument('--jar', default=D.JAR)
    a = ap.parse_args()
    st = run_settings(a.run)
    if not st['caches_known']:
        sys.exit('this run predates labeled caches: its caches may have changed since, so a rebuild proves nothing')
    cfg = {k: st[k] for k in D.DEFAULT}
    cfg['glob'], cfg['noindirect'] = int(st['glob']), int(st['noindirect'])
    subset = st['subset'] or 'all'
    own = D.read_ruptures(os.path.join(a.run, 'ruptures.bin'))
    log = open(os.path.join(a.run, 'build.log')).read()
    m = re.search(r'emitted (\d+), unique (\d+); jump tests (\d+), passed (\d+)', log)
    own_counts = dict(emitted=int(m.group(1)), unique=int(m.group(2)), tests=int(m.group(3)), passed=int(m.group(4)))
    own_set = {key(r) for r in own}
    own_or = {key(r): oriented(r) == tuple(r) for r in own}
    lines, flags, sets = [], [], {}
    say = lambda s: (lines.append(s), print(s))
    say(f'DETERMINISM of {os.path.basename(a.run)}: {len(own):,} ruptures; the run\'s counters {own_counts}')
    for th in [int(x) for x in a.threads.split(',')]:
        with tempfile.TemporaryDirectory() as tmp:
            t0 = time.time()
            res, out = D.java_build(st['work'], subset, cfg, a.classes, a.jar, threads=th, tmp=tmp, stiff_dir=st['stiff'])
        if res is None:
            flags.append(f'{th} threads: the build failed: {out.strip().splitlines()[-1] if out.strip() else ""}')
            continue
        rup, cnt = res
        s = {key(r) for r in rup}
        sets[th] = (s, cnt)
        flipped = sum(1 for r in rup if key(r) in own_or and (oriented(r) == tuple(r)) != own_or[key(r)])
        say(f'  {th} thread(s): {len(rup):,} ruptures in {time.time() - t0:.0f} s; counters {cnt}; '
            f'vs the run: {len(s - own_set):,} new, {len(own_set - s):,} missing, {flipped:,} stored in the other direction')
        if s != own_set:
            flags.append(f'{th} threads: the set differs from the run\'s ({len(s - own_set):,} new, {len(own_set - s):,} missing)')
        if cnt != own_counts:
            flags.append(f'{th} threads: counters differ from the run\'s: {cnt} vs {own_counts}')
    ths = sorted(sets)
    for t1, t2 in zip(ths, ths[1:]):
        if sets[t1][0] != sets[t2][0] or sets[t1][1] != sets[t2][1]:
            flags.append(f'{t1} vs {t2} threads: different sets or counters (a race)')
    head = f'DETERMINISM: {"nothing flagged" if not flags else f"{len(flags)} FLAG(S)"}'
    lines.insert(0, head); print(head)
    for f in flags:
        lines.insert(1, '  FLAG ' + f); print('  FLAG ' + f)
    open(os.path.join(a.run, 'determinism_report.txt'), 'w').write('\n'.join(lines) + '\n')
    sys.exit(1 if flags else 0)


if __name__ == '__main__':
    main()
