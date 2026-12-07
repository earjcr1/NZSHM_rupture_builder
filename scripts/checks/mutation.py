"""Mutation tests (2026-12-07): broken copies of Build.java, each with one plausible bug in a rule-critical line, must
each be caught by the differential tests (differential.py). A mutant that survives means the tests cannot see that
kind of bug: add a case that would.

    python mutation.py GEOMETRY_CACHE [--stiff STIFFNESS_CACHE] [--jar JAR]
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile

import differential as D

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, '..', 'java', 'Build.java')

# (name, text in Build.java, replacement): each text must occur exactly once
MUTANTS = [
    ('Coulomb: model 2 keeps the last subsection (bestpair plan)',
     'm2 = m1 < THR ? 0 : score(j, path, len-1, T, S, Cc, pool);',
     'm2 = m1 < THR ? 0 : score(j, path, len, T, S, Cc, pool);'),
    ('Coulomb: model 2 drops the first subsection, not the last',
     'double m1 = score(j, path, len, T, S, Cc, pool); if (m1 < THR) continue;',
     'double m1 = score(j, path, len, T, S, Cc, pool); if (m1 < THR) continue; if (len > 1) { int t0 = path[0]; path[0] = path[len-1]; path[len-1] = t0; }'),
    ('Coulomb: friction step 0.0125, not 0.01',
     'pool[l*NMU+m] = T[l] - 0.01*m*S[l]',
     'pool[l*NMU+m] = T[l] - 0.0125*m*S[l]'),
    ('Coulomb: threshold strict (>, not >=)',
     'if (v >= THR) { double[] b = best.get(parent[j]);',
     'if (v > THR + 1e-3) { double[] b = best.get(parent[j]);'),
    ('Junction: departing edge index flipped',
     'junction.contains(((long)s*n+j)*4 + (d==0 ? 1 : 0)*2 + (e==0 ? 0 : 1))',
     'junction.contains(((long)s*n+j)*4 + (d==0 ? 0 : 1)*2 + (e==0 ? 0 : 1))'),
    ('Jump path: from the trailing edge of the departure',
     'double[] ed = sub(trail(j,e), lead(s,d));',
     'double[] ed = sub(trail(j,e), trail(s,d));'),
    ('Pivot limit 135, not 90',
     'nopivot = aF < 90;',
     'nopivot = aF < 135;'),
    ('Turn test: landing direction not reversed for e = 1',
     'double aD = ang(v, travel(j,e));',
     'double aD = ang(v, travel(j,0));'),
    ('MIN_PER_FAULT off by one in the plan',
     'if (cl >= Math.min(MINPER, parentSize[x]) && len > 1) {',
     'if (cl > Math.min(MINPER, parentSize[x]) && len > 1) {'),
    ('bestpair keeps the worst pair',
     'if (b == null || v > b[2]) best.put(parent[j], new double[]{x, j, v});',
     'if (b == null || v < b[2]) best.put(parent[j], new double[]{x, j, v});'),
    ('Global direction check ignores the subsection\'s own direction',
     'if (sp*sj*(U[p][0]*U[j][0]+U[p][1]*U[j][1]+U[p][2]*U[j][2]) <= cl) return false;',
     'if (sj*(U[p][0]*U[j][0]+U[p][1]*U[j][1]+U[p][2]*U[j][2]) <= cl) return false;'),
    ('Global Kagan check off',
     'if (KP != null && KP[pidx[p]][pidx[j]] > MAXKAGAN) return false; }',
     'if (KP != null && KP[pidx[p]][pidx[j]] > 180) return false; }'),
    ('No indirect paths: the current fault not exempt',
     'if (pq != cur && touching.contains((long)pq*1000003L+parent[j])) return false; } }',
     'if (touching.contains((long)pq*1000003L+parent[j])) return false; } }'),
    ('Duplicates kept: hash of the path in order of travel',
     'int[] srt = Arrays.copyOf(path, len); Arrays.sort(srt);',
     'int[] srt = Arrays.copyOf(path, len);'),
    ('Growth along a fault skips the last subsection',
     'int nx = d==0 ? nextS[s] : prevS[s];\n      if (nx >= 0 && inSubset[nx])',
     'int nx = d==0 ? nextS[s] : prevS[s]; if (nx >= 0 && (d==0 ? nextS[nx] : prevS[nx]) < 0) nx = -1;\n      if (nx >= 0 && inSubset[nx])'),
    ('closest: farthest pair kept',
     'best.merge(key, cl[q+3], Math::min);',
     'best.merge(key, cl[q+3], Math::max);'),
    ('Cumulative jump: the bestpair plan ignores the remaining budget',
     '            if (cumM + candM[x][d][q/3] > CUMJUMP_M) continue;   // beyond the rupture\'s remaining jump budget\n',
     ''),
    ('Total jump: a junction jump counted at its distance, not 0',
     'm2.add(cl[q+2] == 1 ? 0 : cl[q+3]);',
     'm2.add(cl[q+3]);'),
    ('Friction taper: weights one step off (M - m + 1)',
     'WT[m] = m <= T0 ? M-T0 : M-m;',
     'WT[m] = m <= T0 ? M-T0 : M-m+1;'),
    ('Friction taper: the weighted median takes the lower middle value only',
     'return 0.5*(lo+hi); }\n  static double wselect',
     'return lo; }\n  static double wselect'),
    ('Shear or unclamping: AND, not OR',
     'return Math.max(sh, un); }',
     'return Math.min(sh, un); }'),
    ('Unclamping: sign flipped (compression counted as unclamping)',
     'pool[l] = -S[l] + (anyCap ? Cc[l*NM+NM-1] - Cc[l*NM] : 0);',
     'pool[l] = S[l] + (anyCap ? Cc[l*NM+NM-1] - Cc[l*NM] : 0);'),
    ('Shear: the friction-1.0 dCFF of capped pairs, not friction 0',
     'pool[l] = T[l] + (anyCap ? Cc[l*NM] : 0);',
     'pool[l] = T[l] + (anyCap ? Cc[l*NM+NM-1] : 0);'),
    ('Shear or unclamping: the mode switch ignored (always Coulomb)',
     'if (a[19].equals("shear_or_unclamping")) RULE = 1;',
     'if (a[19].equals("shear_or_unclamping")) RULE = 0;'),
    ('Shear or unclamping: unclamping alone',
     'return Math.max(sh, un); }',
     'return un; }'),
    ('No model 2 after one subsection counted as 0 (passes at THR 0)',
     'double m2 = len > 1 ? score(j, path, len-1, T, S, Cc, pool) : -Double.MAX_VALUE; if (m2 < THR) continue;',
     'double m2 = len > 1 ? score(j, path, len-1, T, S, Cc, pool) : 0; if (m2 < THR) continue;'),
    ('Cumulative jump: the running total not restored after a bestpair branch',
     'explore(j, e, 1); visitedParent[parent[j]] = false; len--; cumM -= je[2]; }',
     'explore(j, e, 1); visitedParent[parent[j]] = false; len--; }'),
]

# the cases each mutant faces (a subset of differential.CASES chosen to reach every rule)
CASES = [c for c in D.CASES if c[0] in ('default', 'thr 0.01', 'kagan 60, thr 0.01', 'minper 1', 'closest', 'tol 1.0, thr 0.01',
                                         'cumjump 5, thr 0.01', 'cumjump 5, closest, thr 0.01', 'cumjump 0.01, thr 0.01',
                                         'taper 0.8, thr 0.01', 'taper 0.8, closest, thr 0',
                                         'shear-or-unclamping, thr 0', 'shear-or-unclamping, thr 0.03',
                                         'shear-or-unclamping, thr 0.05, closest', 'closest, thr 0, minper 1')]


def compile_mutant(src_text, jar, outdir):
    os.makedirs(os.path.join(outdir, 'src'), exist_ok=True)
    os.makedirs(os.path.join(outdir, 'cls'), exist_ok=True)
    f = os.path.join(outdir, 'src', 'Build.java')
    open(f, 'w').write(src_text)
    r = subprocess.run(['javac', '-nowarn', '-d', os.path.join(outdir, 'cls'), '-cp', jar, '-sourcepath', '', '-implicit:none', f],
                       capture_output=True, text=True)
    return r.returncode == 0, r.stderr


def run(work, jar, log=print, stiff_dir=None):
    src = open(SRC).read()
    stiff = {}
    out = []
    for name, old, new in MUTANTS:
        if src.count(old) != 1:
            log(f'  SKIP  {name}: its line is not in Build.java exactly once (update mutation.py)')
            out.append(dict(mutant=name, status='stale'))
            continue
        with tempfile.TemporaryDirectory() as tmp:
            ok, err = compile_mutant(src.replace(old, new), jar, tmp)
            if not ok:
                log(f'  SKIP  {name}: does not compile: {err.strip().splitlines()[0] if err.strip() else ""}')
                out.append(dict(mutant=name, status='no compile'))
                continue
            res = D.run_cases(work, os.path.join(tmp, 'cls'), jar, CASES, log=lambda *a: None, stiff_cache=stiff, stiff_dir=stiff_dir)
        caught = [r['case'] for r in res if not r['ok']]
        status = 'caught' if caught else 'SURVIVED'
        log(f'  {"OK  " if caught else "FAIL"}  {name}: {status}' + (f' (by {", ".join(caught)})' if caught else ''))
        out.append(dict(mutant=name, status=status, caught_by=caught))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('work', help='the geometry cache folder')
    ap.add_argument('--stiff', default=None, help='the stiffness cache folder (default: work)')
    ap.add_argument('--jar', default=D.JAR)
    a = ap.parse_args()
    print(f'mutation tests: {len(MUTANTS)} mutants x {len(CASES)} cases')
    res = run(a.work, a.jar, stiff_dir=a.stiff)
    surv = [r for r in res if r['status'] != 'caught']
    print(f'{len(res) - len(surv)} of {len(res)} mutants caught' + (f'; {len(surv)} not' if surv else ''))
    sys.exit(1 if surv else 0)


if __name__ == '__main__':
    main()
