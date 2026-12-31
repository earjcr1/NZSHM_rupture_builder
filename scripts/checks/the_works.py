"""The works (2026-12-07): every check of the rupture builder in one go, with one summary. See CHECKS.md for what each
part checks and when to run it.

    python the_works.py RUN_DIR [--quick] [--skip NAME,NAME]

RUN_DIR: a built run (its settings name the caches and the fault sections). Parts, in order:
  geometry      test_geometry.py: exact geometry primitives; OpenSHA's edges, distances and pre-filter; Kagan angles
  differential  differential.py: Build against the reference builder on small regions, ~100 settings (--quick: Wellington only)
  mutation      mutation.py: deliberately broken Builds must each fail a differential case (~1 h; not with --quick)
  checkup       checkup.py RUN_DIR: the run's every rupture shape-checked, rules re-derived at every switch of a sample
                (least jumping from each start: the search from every start of the sample; the notebook's and --quick:
                those of 50 start subsections)
  survey        survey.py RUN_DIR: odd decisions of least jumping from each start by trace or 3D, ranked for a person to
                judge (fails only where Build's records of them disagree with the run; --quick: no reasons from the
                reference for one-way ruptures). Not run (passes) on a run without Build's records: since 2026-12-31 the
                notebook's Pareto rule and landings from a jump only make none
  audit         audit.py RUN_DIR: far sources and margins (--quick: margins only)
  principles    principles.py RUN_DIR: shared inputs and conventions, invariance of the stresses and of the geometry
                caches and Build, known answers, spec against code (--quick: without part 3, Build's invariance)
Build is compiled afresh from java/Build.java into a temporary folder for the differential part (scripts/
classes is only as fresh as the notebook's last compile; a stale copy there once made the works test this morning's Build).
Writes RUN_DIR/the_works_report.txt: one line per part (passed / FAILED, time), then each part's last lines.
"""
import argparse
import os
import subprocess
import sys
import tempfile
import time

from common import run_settings
from differential import JAR

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run')
    ap.add_argument('--quick', action='store_true')
    ap.add_argument('--skip', default='')
    a = ap.parse_args()
    run = os.path.abspath(a.run)
    st = run_settings(run)
    if not st['caches_known']:
        sys.exit('this run predates labeled caches; build a new run first')
    skip = set(x for x in a.skip.split(',') if x)
    tmpcls = tempfile.TemporaryDirectory()
    cls = tmpcls.name
    r = subprocess.run(['javac', '-nowarn', '-d', cls, '-cp', JAR, '-sourcepath', '', '-implicit:none',
                        os.path.join(HERE, '..', 'java', 'Build.java')], capture_output=True, text=True)
    if r.returncode:
        sys.exit('Build.java does not compile:\n' + r.stderr)
    print(f'Build compiled afresh from java/Build.java', flush=True)
    parts = [
        ('geometry', [PY, 'test_geometry.py', st['fault_sections'], st['work']]),
        ('differential', [PY, 'differential.py', st['work'], '--stiff', st['stiff'], '--classes', cls] +
         (['--quick'] if a.quick else [])),
        ('mutation', None if a.quick else [PY, 'mutation.py', st['work'], '--stiff', st['stiff']]),
        ('checkup', [PY, 'checkup.py', run] + (['--fs-starts', '50'] if a.quick else [])),
        ('survey', [PY, 'survey.py', run] + (['--reasons', '0'] if a.quick else [])),
        ('audit', [PY, 'audit.py', run] + (['--skip-far'] if a.quick else [])),
        ('principles', [PY, 'principles.py', run] + (['--skip-build'] if a.quick else [])),
    ]
    summary, tails = [], []
    t_all = time.time()
    for name, cmd in parts:
        if cmd is None or name in skip:
            summary.append(f'  {name:13s} skipped')
            print(summary[-1], flush=True)
            continue
        t0 = time.time()
        print(f'---- {name}: {" ".join(os.path.basename(c) if i < 2 else c for i, c in enumerate(cmd))}', flush=True)
        r = subprocess.run(cmd, cwd=HERE, capture_output=True, text=True)
        out = (r.stdout + ('\n' + r.stderr if r.returncode and r.stderr else '')).strip().splitlines()
        ok = r.returncode == 0
        summary.append(f'  {name:13s} {"passed" if ok else "FAILED"}  ({time.time() - t0:.0f} s)')
        print(summary[-1], flush=True)
        tails.append(f'---- {name} ----\n' + '\n'.join(out[-25:]))
    nfail = sum('FAILED' in s for s in summary)
    head = f'THE WORKS on {os.path.basename(run)}: ' + ('all passed' if not nfail else f'{nfail} FAILED') + \
           f' ({(time.time() - t_all) / 60:.0f} min{", quick" if a.quick else ""})'
    text = '\n'.join([head] + summary + [''] + tails) + '\n'
    open(os.path.join(run, 'the_works_report.txt'), 'w').write(text)
    print(head)
    sys.exit(1 if nfail else 0)


if __name__ == '__main__':
    main()
