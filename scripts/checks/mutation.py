"""Mutation tests (2026-12-07): broken copies of Build.java, each with one plausible bug in a rule-critical line, must
each be caught by the differential tests (differential.py). A mutant that survives means the tests cannot see that
kind of bug: add a case that would.

    python mutation.py GEOMETRY_CACHE [--stiff STIFFNESS_CACHE] [--jar JAR] [--only TEXT]

--only: the mutants whose names contain TEXT (e.g. 'Width rule').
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
    ('Coulomb: model 2 keeps the last subsection',
     'int L2 = sums(r, plen-1, T2, S2);\n      double v2',
     'int L2 = sums(r, plen, T2, S2);\n      double v2'),
    ('Coulomb: model 2 drops the first subsection, not the last',
     'int L2 = sums(r, plen-1, T2, S2);\n      double v2',
     'int t0 = path[0]; path[0] = path[plen-1]; int L2 = sums(r, plen-1, T2, S2); path[0] = t0;\n      double v2'),
    ('Coulomb: friction step 0.0125, not 0.01 (the fast median\'s values near the median)',
     'pool[k] = val(t, s, m); w[k] = wm;',
     'pool[k] = t - 0.0125*m*s; w[k] = wm;'),
    ('Fast median: the run of values <= x one friction value short (sigma > 0)',
     '    return m; }\n  static void countLE',
     '    return s > 0 ? Math.min(K, m+1) : m; }\n  static void countLE'),
    ('Fast median: the taper\'s weights counted from the wrong end (sigma > 0)',
     'if (s > 0) { w += WPRE[K] - WPRE[m]; c += K - m; }',
     'if (s > 0) { w += WPRE[K-m]; c += K - m; }'),
    ('Fast median: the selection\'s target not less the weight below the bracket',
     'double lo = wselect(pool, w, k, W - 2*wa);',
     'double lo = wselect(pool, w, k, W - wa);'),
    ('Fast median: exactly half the weight up to lo taken as more (no next value)',
     'if (2*r[0] > W) return 0.5*(lo+lo);',
     'if (2*r[0] >= W) return 0.5*(lo+lo);'),
    ('Fast median: the next value above lo one friction value too far (sigma > 0)',
     'for (int q=m-1;q>=0;q--) if (WT == null || WT[q] > 0)',
     'for (int q=m-2;q>=0;q--) if (WT == null || WT[q] > 0)'),
    ('Best path: a set kept by the first path to arrive, not its smallest total jump',
     'if (x < v[i]) { v[i] = x; return 2; } return 0; }', 'return 0; }'),
    ('Best path: a set kept by its largest total jump',
     'if (x < v[i]) { v[i] = x; return 2; } return 0; }', 'if (x > v[i]) { v[i] = x; return 2; } return 0; }'),
    ('Lazy best: a landing taken as not beating the best when model 1 does',
     'int L1 = sums(r, plen, T, S); if (!above(L1, T, S, pool, x)) return false;',
     'int L1 = sums(r, plen, T, S); if (above(L1, T, S, pool, x)) return false;'),
    # (a mutant that makes a landing beat the best more often changes nothing: the full score is then computed and compared;
    # 'at or below, not above' survived as such on 2026-12-09. Only a stricter comparison can change the result.)
    ('Lazy best: model 2 must beat the best by 1e-3',
     'int L2 = sums(r, plen-1, T2, S2); return above(L2, T2, S2, pool, x); }',
     'int L2 = sums(r, plen-1, T2, S2); return above(L2, T2, S2, pool, x + 1e-3); }'),
    ('Sign test: friction step 0.0125 in the values it weighs',
     'return t - 0.01*m*s; }', 'return t - 0.0125*m*s; }'),
    ('Sign test: exactly half the weight below THR passes (without the full median)',
     'return 2*Wb < W ? 1 : (2*Wb > W ? -1 : 0); }', 'return 2*Wb <= W ? 1 : -1; }'),
    # (no mutant for a value exactly at THR in the sign test, < vs <=: a value equals THR only where a patch's summed stress
    # is exactly zero, no source in reach, which a stress test never meets: the last subsection before a jump is always a
    # source; such a mutant survived on 2026-12-09, as the exact threshold would, hence the 1e-3 in the threshold mutant)
    ('Sign test: the run below THR one friction value short (sigma > 0)',
     'Wb += WPRE[K] - WPRE[m]; }', 'Wb += WPRE[K] - WPRE[Math.min(K, m+1)]; }'),
    ('Sign test: the run below THR one friction value short (sigma < 0)',
     'Wb += WPRE[m]; } }', 'Wb += WPRE[Math.max(0, m-1)]; } }'),
    ('Sign test: the taper\'s weights ignored',
     'WPRE[m+1] = WPRE[m] + (WT == null ? 1 : WT[m])', 'WPRE[m+1] = WPRE[m] + 1'),
    ('Coulomb: threshold strict (>, not >=)',
     'if (v >= THR) { if (b == null || v > b[2])',
     'if (v > THR + 1e-3) { if (b == null || v > b[2])'),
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
     'if (b == null || v > b[2]) best.put(parent[j], new double[]{x, j, v,',
     'if (b == null || v < b[2]) best.put(parent[j], new double[]{x, j, v,'),
    ('Global direction check ignores the subsection\'s own direction',
     'if (sp*sj*(U[p][0]*U[j][0]+U[p][1]*U[j][1]+U[p][2]*U[j][2]) <= cl) return false;',
     'if (sj*(U[p][0]*U[j][0]+U[p][1]*U[j][1]+U[p][2]*U[j][2]) <= cl) return false;'),
    ('Global Kagan check off',
     'if (KP != null && KP[pidx[p]][pidx[j]] > MAXKAGAN) return false; }',
     'if (KP != null && KP[pidx[p]][pidx[j]] > 180) return false; }'),
    ('No indirect paths: the current fault not exempt',
     'if (pq != cur && tj[tpar[path[q]]]) return false; } }',
     'if (tj[tpar[path[q]]]) return false; } }'),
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
     '            if (!PLIMIT && !SELECTALL && over(x, candM[x][d][q/3])) continue;   // beyond the rupture\'s remaining jump budget (or its width rule)\n',
     ''),
    ('Total jump: a junction jump counted at its distance, not 0',
     'm2.add(cl[q+2] == 1 ? 0 : cl[q+3]);',
     'm2.add(cl[q+3]);'),
    ('Friction taper: weights one step off (M - m + 1)',
     'WT[m] = m <= T0 ? M-T0 : M-m;',
     'WT[m] = m <= T0 ? M-T0 : M-m+1;'),
    ('Friction taper: the weighted median takes the lower middle value only (the fast median)',
     'return 0.5*(lo+nxt); }', 'return lo; }'),
    ('Shear or unclamping: AND, not OR',
     'return Math.max(sh, un); }',
     'return Math.min(sh, un); }'),
    ('Unclamping: sign flipped (compression counted as unclamping)',
     'for (int l=0;l<L;l++) pool[l] = -S[l];',
     'for (int l=0;l<L;l++) pool[l] = S[l];'),
    ('Shear: friction creeps in (tau - sigma, the dCFF at friction 1)',
     'for (int l=0;l<L;l++) pool[l] = T[l];',
     'for (int l=0;l<L;l++) pool[l] = T[l] - S[l];'),
    ('Shear or unclamping: the mode switch ignored (always Coulomb)',
     'if (a[19].equals("shear_or_unclamping")) RULE = 1;',
     'if (a[19].equals("shear_or_unclamping")) RULE = 0;'),
    ('Shear or unclamping: unclamping alone',
     'return Math.max(sh, un); }',
     'return un; }'),
    ('No model 2 after one subsection counted as 0 (passes at THR 0)',
     'if (!(v1 >= THR)) return FAIL;\n      if (plen <= 1) return FAIL;',
     'if (!(v1 >= THR)) return FAIL;\n      if (plen <= 1) return 0 >= THR ? (needValue ? Math.min(v1, 0) : Double.MAX_VALUE) : FAIL;'),
    ('Cumulative jump: the running total not restored after a bestpair branch',
     'if (over(s, dm)) continue; cumM += dm; pdir[len] = e; push(j); visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; cumM -= dm; }',
     'if (over(s, dm)) continue; cumM += dm; pdir[len] = e; push(j); visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; }'),
    # JUMP_LIMIT 'stress' (2026-12-08)
    ('Stress limit: a junction jump not free (bestpair plan)',
     'new double[]{j, e, jn ? 0 : b[5+e]}', 'new double[]{j, e, b[5+e]}'),
    ('Stress limit: a junction jump not free (beststress)', 'lp += jn ? 0 : b[4+e];', 'lp += b[4+e];'),
    ('Stress limit: a junction jump not free (all, closest)', 'if (PLIMIT && cl[q+2] != 1) {', 'if (PLIMIT) {'),
    ('Stress limit: P score swapped (stress test <-> Coulomb)', '(RULE == 0 || PSCORE_TEST) ? v :', '(RULE == 0 || !PSCORE_TEST) ? v :'),
    ('Stress limit: no slip scaling', 'k = D * c / SDROP;', 'k = c / SDROP;'),
    ('Stress limit: area without the last subsection', 'for (int q=0;q<plen;q++) A += AREA[path[q]];', 'for (int q=0;q<plen-1;q++) A += AREA[path[q]];'),
    ('Stress limit: P not capped at 1', 'return k >= 1 ? 0 :', 'return k >= 1 ? Math.log10(k) :'),
    # (not a mutant: dropping the plan's per-entry budget check, 'if (!jn && lp + b[3] < LMIN) continue;', changes nothing
    # on this fault model. It matters only where a landing has both a junction entry and a non-junction one from the same
    # departure: one place in the whole 387k model, Jordan -> Hope: Conway, where the non-junction landing turns back off
    # the fault's end subsection and adds no rupture. Checked 2026-12-08; the check stays in Build as a guard.)
    ('Stress limit: the running product not restored after a bestpair branch', 'double lp0 = lp; lp += je[2];', 'double lp0 = lp + je[2]; lp += je[2];'),
    ('Stress limit: the running product not restored after a branch (all, closest)', 'double lp0 = lp; lp += inc;', 'double lp0 = lp + inc; lp += inc;'),
    # LANDING_RECEIVER 'minimum' (2026-12-08)
    ('Landing receivers: the run goes against the direction of travel',
     'x = e==0 ? nextS[x] : prevS[x]; if (x < 0 || !inSubset[x]) break; }', 'x = e==0 ? prevS[x] : nextS[x]; if (x < 0 || !inSubset[x]) break; }'),
    ('Landing receivers: one more than the minimum', 'int k = Math.min(MINPER, parentSize[j]);', 'int k = Math.min(MINPER+1, parentSize[j]);'),
    ('Landing receivers: every receiver summed onto the first\'s patches',
     'for (int l=0;l<L;l++) { T[o+l]+=v[l]; S[o+l]+=v[L+l]; } }', 'for (int l=0;l<L;l++) { T[l]+=v[l]; S[l]+=v[L+l]; } }'),
    ('Landing receivers: one score per landing (direction 0\'s for both)',
     'if (e == 1 && okE[0] && RUN[j][1] == RUN[j][0]) { ve[1] = ve[0]; continue; }', 'if (e == 1 && okE[0]) { ve[1] = ve[0]; continue; }'),
    ('Landing receivers: a landing ranked by its lower passing direction', 'if (!(v >= ve[e])) v = ve[e]; }', 'if (!(v <= ve[e])) v = ve[e]; }'),
    ('Landing receivers: the bestpair plan keeps a failing direction',
     'int e = cand_[q+1]; if (!(b[3+e] >= THR)) continue;', 'int e = cand_[q+1];'),
    ('Landing receivers: beststress keeps a failing direction',
     'if (!(b[2+e] >= THR) || (!PLIMIT', 'if (((!PLIMIT'),
    ('Landing receivers: all and closest score the landing subsection alone', 'double vv = test(RUN[j][e], len, PLIMIT);', 'double vv = test(new int[]{j}, len, PLIMIT);'),
    ('Landing receivers: the stress limit\'s Coulomb P score on the landing subsection alone',
     'int[] r = RUN[j][e];\n      double c =', 'int[] r = new int[]{j};\n      double c ='),
    # cff_01 (2026-12-10), its default code path: testFast / exceedsFast (FASTC01; testBest is the -Dfastc01=false path)
    ('cff_01: no model 2 after one subsection counted as 0 (passes at THR 0)',
     'if (plen <= 1) return FAIL;                               // no model 2 after one subsection: fails (cff_01, fast)',
     'if (plen <= 1) return 0 >= THR ? (needValue ? 0 : Double.MAX_VALUE) : FAIL;'),
    ('cff_01: model 2 at friction 0 in the score (no shared friction)',
     'if (b != 0) y2 = muMedian(L2, T2, S2, bm);',
     'if (b != 0) y2 = muMedian(L2, T2, S2, 0);'),
    ('cff_01: a tie median taken as its upper middle value',
     'else if (u > lo) lo = u; }\n      return 0.5*(lo+hi); }',
     'else if (u > lo) lo = u; }\n      return hi; }'),
    # Left out (2026-12-11, both survived 51 cases and cannot change a result on real stress values): a tie median with
    # a value exactly equal to x put on the other side (needs a patch value == x at an even-count tie: at THR 0 a
    # receiver's patches are all exactly 0 or none are, and in the score search x is itself a median); the score search
    # ruling out frictions by model 1's count alone (more frictions tried, each still exact, so the same maximum, slower).
    ('cff_01: the score search stops at the first friction tried',
     'x = v; strict = true; cnt(L1, T, S, x, true, c1); cnt(L2, T2, S2, x, true, c2); }',
     'break; }'),
    # cff_01_C (2026-12-11): the slip of each model's sources (sumsD, push's area prefix, KSLIP)
    ('cff_01_C: model 2 slipping by model 1\'s slip (the area of the whole path)',
     'double D = KSLIP * Math.sqrt(Ap[ns]);', 'double D = KSLIP * Math.sqrt(Ap[len]);'),
    ('cff_01_C: the slip from one subsection less of area',
     'double D = KSLIP * Math.sqrt(Ap[ns]);', 'double D = KSLIP * Math.sqrt(Ap[ns-1]);'),
    ('cff_01_C: slip proportional to the area, not its square root',
     'double D = KSLIP * Math.sqrt(Ap[ns]);', 'double D = KSLIP * Ap[ns];'),
    ('cff_01_C: the slip applied to the shear stress only',
     'T[l] *= D; S[l] *= D;', 'T[l] *= D;'),
    ('cff_01_C: C = 4.1, not 4.2 (KSLIP x 10^-0.15)',
     'KSLIP = 0.07462403795227798;', 'KSLIP = 0.05282977308203711;'),
    ('cff_01_C: lazy best\'s "beats" from unscaled model 1 stresses',
     'int L1 = sumsD(r, plen, T, S); cnt(L1, T, S, x, true, c1);', 'int L1 = sums(r, plen, T, S); cnt(L1, T, S, x, true, c1);'),
    ('globalOK: touching looked up for the landing fault against itself',
     'boolean[] tj = TOUCH[tpar[j]];',
     'boolean[] tj = TOUCH[tpar[path[plen-1]]];'),
    ('cff_01: the friction grid stops one short of FRICTION_MAX',
     '      for (int m=0;m<NMU;m++) {\n        int a = side(c1[m], L1); if (a < 0) continue;\n        int b = side(c2[m], L2); if (b < 0) continue;\n        if (!needValue) {',
     '      for (int m=0;m<NMU-1;m++) {\n        int a = side(c1[m], L1); if (a < 0) continue;\n        int b = side(c2[m], L2); if (b < 0) continue;\n        if (!needValue) {'),
    ('cff_01: clamping counted as unclamping (tau + mu sigma) in the medians',
     '      for (int l=0;l<L;l++) pool[l] = val(T[l], S[l], m); return median(pool, L); }',
     '      for (int l=0;l<L;l++) pool[l] = T[l] + 0.01*m*S[l]; return median(pool, L); }'),
    ('cff_01: model 1 alone in pass/fail (no model 2)',
     '        int b = side(c2[m], L2); if (b < 0) continue;\n        if (!needValue) {',
     '        int b = 1;\n        if (!needValue) {'),
    ('cff_01: a tie (exactly half of an even count) taken as passing, without the median',
     'return 2*c > L ? 1 : (2*c < L ? -1 : 0); }',
     'return 2*c >= L ? 1 : -1; }'),
    ('cff_01: an odd count passes one patch short of half',
     'if (L % 2 == 1) return 2*c > L ? 1 : -1;',
     'if (L % 2 == 1) return 2*c >= L-1 ? 1 : -1;'),
    ('cff_01: a patch counted one friction value too far (s > 0)',
     'if (s > 0) { c[0]++; c[b]--; }',
     'if (s > 0) { c[0]++; c[Math.min(b+1, K)]--; }'),
    ('cff_01: a patch counted from one friction value too late (s < 0)',
     'else { c[b]++; c[K]--; } }',
     'else { c[Math.min(b+1, K)]++; c[K]--; } }'),
    ('cff_01: beats the best decided at the first friction only (lazy best)',
     '        if ((a > 0 || tieMedian(L1, T, S, m, x, true) > x) && (b > 0 || tieMedian(L2, T2, S2, m, x, true) > x)) return true; }\n      return false; }',
     '        return (a > 0 || tieMedian(L1, T, S, m, x, true) > x) && (b > 0 || tieMedian(L2, T2, S2, m, x, true) > x); }\n      return false; }'),
    ('cff_01: the pass/fail path stops at the first friction where model 1 passes',
     "          if ((a > 0 || tieMedian(L1, T, S, m, THR, false) >= THR) && (b > 0 || tieMedian(L2, T2, S2, m, THR, false) >= THR)) return Double.MAX_VALUE;\n          continue; }",
     "          return (a > 0 || tieMedian(L1, T, S, m, THR, false) >= THR) && (b > 0 || tieMedian(L2, T2, S2, m, THR, false) >= THR) ? Double.MAX_VALUE : FAIL; }"),
    # selectall (2026-12-10)
    ('selectall: the bestpair plan still skips landings beyond the budget left',
     'if (!PLIMIT && !SELECTALL && over(x, candM[x][d][q/3]))', 'if (!PLIMIT && over(x, candM[x][d][q/3]))'),
    ('selectall: bestpair\'s chosen landing taken beyond the budget',
     'long dm = (long)je[2]; if (over(s, dm)) continue;', 'long dm = (long)je[2];'),
    # the width rule (2026-12-11); (not a mutant: the plan's width taken at the fault's entry subsection, not the departure:
    # every subsection of a fault has the same width on this fault model)
    ('Width rule: widths read as hundreds of metres (km x 100)', 'WIDM[i] *= 1000;', 'WIDM[i] *= 100;'),
    ('Width rule single: the total checked instead of the jump', '(WIDSINGLE && dm > WIDM[s])', '(WIDSINGLE && cumM + dm > WIDM[s])'),
    ('Width rule total: the filter off', 'if (WIDM != null && !WIDSINGLE && cm > meanWidthM(buf, L)) { nWDrop++; continue; }', ''),
    ('Width rule total: an unweighted mean width', 'lw += LENW[x] * WIDM[x]; l += LENW[x];', 'lw += WIDM[x]; l += 1;'),
    ('Width rule total: the largest width instead of the mean', 'lw += LENW[x] * WIDM[x]; l += LENW[x];', 'lw = Math.max(lw, WIDM[x]); l = 1;'),
    ('Width rule total: the walk capped 1 km short of the widest subsection', 'long cap = (long)Math.floor(mx);', 'long cap = (long)Math.floor(mx) - 1000;'),
    ('Width rule total: checked during the walk too (the departure width)', 'return cumM + dm > CUMJUMP_M || (WIDSINGLE && dm > WIDM[s]);',
     'return cumM + dm > CUMJUMP_M || (WIDM != null && (WIDSINGLE ? dm : cumM + dm) > WIDM[s]);'),
    ('Width rule single: read as total', 'if (a[27].equals("single")) WIDSINGLE = true;', 'if (a[27].equals("single")) WIDSINGLE = false;'),
    ('Width rule: bestpair\'s chosen crossing not checked (selectall)', 'long dm = (long)je[2]; if (over(s, dm)) continue;', 'long dm = (long)je[2]; if (cumM + dm > CUMJUMP_M) continue;'),
    ('Width rule: the bestpair plan ignores it (no selectall)', 'if (!PLIMIT && !SELECTALL && over(x, candM[x][d][q/3])) continue;', 'if (!PLIMIT && !SELECTALL && cumM + candM[x][d][q/3] > CUMJUMP_M) continue;'),
    ('Width rule: beststress ignores it on scoring (no selectall)', 'if (!PLIMIT && !SELECTALL && over(s, candM[s][d][q/3])) continue;', 'if (!PLIMIT && !SELECTALL && cumM + candM[s][d][q/3] > CUMJUMP_M) continue;'),
    ('Width rule: beststress ignores it on the jump', '(!PLIMIT && over(s, dm)) || !globalOK(j, e, len)', '(!PLIMIT && cumM + dm > CUMJUMP_M) || !globalOK(j, e, len)'),
    ('Width rule: closest and all ignore it', '        if (!PLIMIT && over(s, dm)) continue;', '        if (!PLIMIT && cumM + dm > CUMJUMP_M) continue;'),
]

# the cases each mutant faces (a subset of differential.CASES chosen to reach every rule)
CASES = [c for c in D.CASES if c[0] in ('default', 'thr 0.01', 'kagan 60, thr 0.01', 'minper 1', 'closest', 'tol 1.0, thr 0.01',
                                         'cumjump 5, thr 0.01', 'cumjump 5, closest, thr 0.01', 'cumjump 0.01, thr 0.01',
                                         'taper 0.8, thr 0.01', 'taper 0.8, closest, thr 0',
                                         'shear-or-unclamping, thr 0', 'shear-or-unclamping, thr 0.03',
                                         'shear-or-unclamping, thr 0.05, closest', 'closest, thr 0, minper 1',
                                         'stress pmin 0.01', 'stress pmin 0.001, sdrop 1, thr 0.01',
                                         'stress pmin 0.3, sdrop 0.05, thr 0.01 (P often capped at 1)',
                                         'stress pmin 0.01, closest, thr 0.01', 'stress pmin 0.01, beststress, thr 0.01',
                                         'stress pmin 0.01, all', 'stress pmin 0.01, shear-or-unclamping, thr 0.03, P coulomb',
                                         'stress pmin 0.01, shear-or-unclamping, thr 0.03, P stress_test',
                                         'minimum', 'minimum, thr 0.01', 'minimum, minper 3, thr 0.01', 'minimum, closest, thr 0.01',
                                         'minimum, beststress, thr 0.01', 'minimum, shear-or-unclamping, thr 0.03',
                                         'minimum, stress pmin 0.01, thr 0.01', 'minimum, stress pmin 0.01, beststress, thr 0.01',
                                         'minimum, stress pmin 0.01, shear-or-unclamping, thr 0.03, P coulomb',
                                         'kaikoura minimum (dist 21, cumjump 21, taper 0.8, kagan 90, thr 0)', 'kaikoura minimum, thr 0.01',
                                         'kaikoura minimum, beststress, thr 0.01', 'kaikoura minimum, shear-or-unclamping, thr 0.03',
                                         'kaikoura minimum, shear-or-unclamping, thr 0',
                                         'cff_01, thr 0', 'cff_01, thr 0.03', 'cff_01, closest, thr 0', 'cff_01, minper 1, thr 0', 'cff_01, closest, minper 1, thr 0',
                                         'lower NI cff_01 (dist 21, cumjump 21, kagan 90, thr 0)',
                                         'cff_01_C, thr 0', 'cff_01_C, thr 0.1', 'cff_01_C, thr 0.3, closest', 'cff_01_C, beststress, thr 0.05',
                                         'kaikoura cff_01_C, selectall (dist 100, cumjump 50, thr 0.1)',
                                         'kaikoura cff_01, selectall (dist 100, cumjump 50, thr 0)',
                                         'selectall, cumjump 5, thr 0.01', 'selectall, cumjump 1.5, thr 0.01',
                                         'selectall, cumjump 5, beststress, thr 0.01',
                                         'kaikoura notebook 2026-12-10 (selectall, dist 100, cumjump 50, shear-or-unclamping, thr 0)',
                                         'widths, dist 30, thr 0.01', 'widths, dist 30, closest, thr 0.01',
                                         'widths, dist 30, beststress, thr 0.01', 'widths, selectall, dist 30, thr 0.01',
                                         'widths, selectall, dist 30, beststress, thr 0.01',
                                         'widths, selectall, cumjump 12, dist 30, thr 0.01',
                                         'lower NI widths, cff_01, selectall (dist 50, kagan 90, thr 0)',
                                         'kaikoura notebook 2026-12-11 (cff_01, selectall, widths, dist 100, kagan 90, thr 0)',
                                         'widths single, cumjump 30, dist 30, thr 0.01', 'widths single, selectall, cumjump 30, dist 30, thr 0.01',
                                         'widths single, closest, cumjump 30, dist 30, thr 0.01', 'widths single, beststress, cumjump 30, dist 30, thr 0.01',
                                         'widths single, selectall, beststress, cumjump 30, dist 30, thr 0.01')]


def compile_mutant(src_text, jar, outdir):
    os.makedirs(os.path.join(outdir, 'src'), exist_ok=True)
    os.makedirs(os.path.join(outdir, 'cls'), exist_ok=True)
    f = os.path.join(outdir, 'src', 'Build.java')
    open(f, 'w').write(src_text)
    r = subprocess.run(['javac', '-nowarn', '-d', os.path.join(outdir, 'cls'), '-cp', jar, '-sourcepath', '', '-implicit:none', f],
                       capture_output=True, text=True)
    return r.returncode == 0, r.stderr


def run(work, jar, log=print, stiff_dir=None, workers=4, threads=2, mutants=None):
    """Each mutant against the cases until one fails (caught) or none does (survived). The reference's result for each case
    is computed once, before the mutants, and shared; mutants run `workers` at a time, each Build with `threads` threads;
    each mutant tries first the cases that have caught the most mutants so far (2026-12-09: ~3 h -> minutes)."""
    import threading, time
    from concurrent.futures import ThreadPoolExecutor
    src = open(SRC).read()
    stiff, refs = {}, {}
    t0 = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        for name, sub, ch in CASES:
            refs[name] = D.reference(work, name, sub, ch, tmp, stiff, stiff_dir)
    log(f'  references for {len(CASES)} cases: {time.time() - t0:.0f} s')
    catches = {c[0]: 0 for c in CASES}; lock = threading.Lock()
    order = {c[0]: k for k, c in enumerate(CASES)}

    def one(m):
        name, old, new = m
        if src.count(old) != 1:
            return dict(mutant=name, status='stale'), f'  SKIP  {name}: its line is not in Build.java exactly once (update mutation.py)'
        with tempfile.TemporaryDirectory() as tmp:
            ok, err = compile_mutant(src.replace(old, new), jar, tmp)
            if not ok:
                return dict(mutant=name, status='no compile'), f'  SKIP  {name}: does not compile: {err.strip().splitlines()[0] if err.strip() else ""}'
            with lock:
                cases = sorted(CASES, key=lambda c: (-catches[c[0]], order[c[0]]))
            res = D.run_cases(work, os.path.join(tmp, 'cls'), jar, cases, log=lambda *a: None, stiff_cache=stiff,
                              stiff_dir=stiff_dir, ref_cache=refs, stop_on_fail=True, threads=threads,
                              timeout=300)   # every case takes seconds; a mutant that hangs counts as caught
        caught = [r['case'] for r in res if not r['ok']]
        if caught:
            with lock:
                catches[caught[0]] += 1
        status = 'caught' if caught else 'SURVIVED'
        return (dict(mutant=name, status=status, caught_by=caught, cases_run=len(res)),
                f'  {"OK  " if caught else "FAIL"}  {name}: {status}' + (f' (by {caught[0]}, case {len(res)} of {len(CASES)})' if caught else ''))

    mutants = MUTANTS if mutants is None else mutants
    out = [None] * len(mutants)
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(one, m): k for k, m in enumerate(mutants)}
        for f in futs:
            r, line = f.result(); out[futs[f]] = r; log(line)
    log(f'  {time.time() - t0:.0f} s in all')
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('work', help='the geometry cache folder')
    ap.add_argument('--stiff', default=None, help='the stiffness cache folder (default: work)')
    ap.add_argument('--jar', default=D.JAR)
    ap.add_argument('--workers', type=int, default=4, help='mutants at a time')
    ap.add_argument('--only', default=None, help='the mutants whose names contain this text')
    a = ap.parse_args()
    ms = [m for m in MUTANTS if a.only is None or a.only in m[0]]
    print(f'mutation tests: {len(ms)} mutants x {len(CASES)} cases')
    res = run(a.work, a.jar, log=lambda *x: print(*x, flush=True), stiff_dir=a.stiff, workers=a.workers, mutants=ms)
    surv = [r for r in res if r['status'] != 'caught']
    print(f'{len(res) - len(surv)} of {len(res)} mutants caught' + (f'; {len(surv)} not' if surv else ''))
    sys.exit(1 if surv else 0)


if __name__ == '__main__':
    main()
