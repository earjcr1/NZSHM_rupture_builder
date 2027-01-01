"""Mutation tests (2026-12-07): broken copies of Build.java, each with one plausible bug in a rule-critical line, must
each be caught by the differential tests (differential.py). A mutant that survives means the tests cannot see that
kind of bug: add a case that would.

    python mutation.py GEOMETRY_CACHE [--stiff STIFFNESS_CACHE] [--jar JAR] [--only TEXT] [--cases TEXT]

--only: the mutants whose names contain TEXT (e.g. 'Empirical P'). --cases: only the cases whose names contain TEXT
(e.g. 'from each start'), the references computed for those only.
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

# (name, text in Build.java, replacement): each text must occur exactly once. (2026-12-19) Or (name, [texts], [replacements]):
# several edits, applied in order, for a bug that moves a rule from one place to another
MUTANTS = [
    # the search from each start (2026-12-27, -Dfromstart=true; under -Dfsorder=pareto since 2026-12-31): where
    # crossings start, the room on a landing, the budget, the crossings' checks, the stress results' cache, the
    # exposures, the faults marked and the touching rule. (2026-12-31) Left out, as they change only the retired trace
    # order's code, which no case reaches (the notebook allows only LEAST_JUMPING_BY 'pareto'): the queue in order of
    # arrival (FS_BYKEY; Pareto's queue is FS_BYP), and a floored path ending its walk or written (that line comes after
    # Pareto's own floor, which has already ended the walk). All three survived the 32 cases.
    ('From each start: crossings only where the walk first has room (not from every subsection after)',
     'svEmit(clen); } } fsCross(pq, s, d, kl); }', 'svEmit(clen); } } if (clen == Math.min(MINPER, parentSize[s])) fsCross(pq, s, d, kl); }'),
    ('From each start: no room needed on a landing',
     'if (visitedParent[parent[j]] || !RUNOK[j][e] || (!walk && !ljRoom(j, e))) continue;', 'if (visitedParent[parent[j]] || !RUNOK[j][e]) continue;'),
    ('From each start: without the budget',
     'if ((over(s, dm) && !(BUDGET3D && fsK3 + candX[s][d][q/3] <= CUMJUMP_M)) || !reachOK(s, d, q) || !globalOK(j, e, len)) continue;', 'if (!reachOK(s, d, q) || !globalOK(j, e, len)) continue;'),
    ('From each start: without the whole-rupture checks (turn, Kagan)',
     'if ((over(s, dm) && !(BUDGET3D && fsK3 + candX[s][d][q/3] <= CUMJUMP_M)) || !reachOK(s, d, q) || !globalOK(j, e, len)) continue;', 'if ((over(s, dm) && !(BUDGET3D && fsK3 + candX[s][d][q/3] <= CUMJUMP_M)) || !reachOK(s, d, q)) continue;'),
    ('From each start: stress results shared along a walk (once per landing, not per departure)',
     ['fsStampV++; int[] cl = cand[s][d];', 'int len1 = len, s = path[len-1], d = pdir[len-1], clen = 1;'],
     ['int[] cl = cand[s][d];', 'fsStampV++; int len1 = len, s = path[len-1], d = pdir[len-1], clen = 1;']),
    ('From each start: the landing\'s exposures from before the jump',
     'Arrays.copyOfRange(xAt, (len-1)*NX, len*NX), svCur, pAt[len-1]));', 'Arrays.copyOfRange(xAt, (len-2)*NX, (len-1)*NX), svCur, pAt[len-1]));'),
    # (2026-12-28) the landing's fault, not path[1]'s: q=2 (path[1]'s fault left marked) survived D's 9 cases and is
    # equivalent: path[1] is always on the start's fault, which stays marked through the start's search (no crossing
    # from a lone first subsection passes the stress test: passes() fails it, there being no second model; 0 of the
    # benchmark's 342,445 ruptures jump straight after their first); built on the whole model, its set, P and counts
    # equal the benchmark's
    ('From each start: the landing\'s fault left marked after its arrival',
     'for (int q=1;q<a.path.length;q++) visitedParent[parent[a.path[q]]] = false;', 'for (int q=1;q<a.path.length-1;q++) visitedParent[parent[a.path[q]]] = false;'),
    ('From each start: the touching rule applied',
     'if (NOINDIRECT && !LEASTJUMP && !FROMSTART) { int cur', 'if (NOINDIRECT && !LEASTJUMP) { int cur'),
    # (2026-12-29) the jump budget and the candidates' reach on the traces or in 3D (-Dbudgetby=trace_or_3d, the user's)
    ('Budget trace or 3D: on the traces alone (the 3D total ignored)',
     'if ((over(s, dm) && !(BUDGET3D && fsK3 + candX[s][d][q/3] <= CUMJUMP_M))', 'if ((over(s, dm))'),
    ('Budget trace or 3D: both totals within it needed (and, not or)',
     'if ((over(s, dm) && !(BUDGET3D && fsK3 + candX[s][d][q/3] <= CUMJUMP_M))', 'if ((over(s, dm) || (BUDGET3D && fsK3 + candX[s][d][q/3] > CUMJUMP_M))'),
    ('Budget trace or 3D: the 3D total before this jump',
     '!(BUDGET3D && fsK3 + candX[s][d][q/3] <= CUMJUMP_M)', '!(BUDGET3D && fsK3 <= CUMJUMP_M)'),
    # (the 3D total alone, the trace total ignored, is an equivalent mutant: no pair is further apart in 3D than on the
    # traces, every subsection reaching the surface; test_geometry.py checks it on every pair)
    ('Budget trace or 3D: the 3D total with this jump\'s trace distance',
     '!(BUDGET3D && fsK3 + candX[s][d][q/3] <= CUMJUMP_M)', '!(BUDGET3D && fsK3 + dm <= CUMJUMP_M)'),
    ('Reach trace or 3D: on the traces alone (the 3D reach ignored)',
     'if (!BUDGET3D || exactM(i, j) > distM) continue; n3only++;', 'continue;'),
    ('Reach trace or 3D: in 3D by near.csv\'s distance of the swapped pair (the exact one not read)',
     'if (!BUDGET3D || exactM(i, j) > distM) continue; n3only++;', 'if (!BUDGET3D || exactM(j, i) > distM + 1000) continue; n3only++;'),
    ('Exact 3D distances: not 0 within the tolerance',
     'int v = m <= tolm ? 0 : m;', 'int v = m;'),
    # bends within the mapping error (2026-12-21, -Dbendtol=mapping): the tolerance, its two terms, the threshold, every boundary
    ('Bend tolerance: ignored (every turn charged)',
     'return BENDMAP && A <= BHALF[s] + BHALF[j] ? 0 : A;', 'return A;'),
    ('Bend tolerance: the departing subsection\'s term alone',
     'return BENDMAP && A <= BHALF[s] + BHALF[j] ? 0 : A;', 'return BENDMAP && A <= BHALF[s] ? 0 : A;'),
    ('Bend tolerance: subtracted from every turn (not a threshold)',
     'return BENDMAP && A <= BHALF[s] + BHALF[j] ? 0 : A;', 'return BENDMAP ? Math.max(0, A - BHALF[s] - BHALF[j]) : A;'),
    ('Bend tolerance: doubled (each of the four ends 150 m off)',
     'BHALF[i] = Math.toDegrees(Math.atan(TOL / norm(sub(Ex[i], Sx[i]))));', 'BHALF[i] = Math.toDegrees(Math.atan(2 * TOL / norm(sub(Ex[i], Sx[i]))));'),
    # (2026-12-31) moved from the plan-based search (explore2), which -Dfromstart never runs, to the from-start search's
    # jump crossing (fsCross)
    ('Bend tolerance: not at a switch',
     'push(j); expStep(s, dm, bendA(turn(s, d, j, e), s, j), candG[s][d][q/3]);\n        if ((fsPass == 2 || fsPass == 4)',
     'push(j); expStep(s, dm, turn(s, d, j, e), candG[s][d][q/3]);\n        if ((fsPass == 2 || fsPass == 4)'),
    # (2026-12-28) along a fault in the walk from each start (its line since 2026-12-27)
    ('Bend tolerance: not along a fault (the walk from each start)',
     'push(nx); expStep(s, 0, bendA(turn(s, d, nx, d), s, nx), 0);', 'push(nx); expStep(s, 0, turn(s, d, nx, d), 0);'),
    # the dip-slip cap (2026-12-21, -Ddscap; this rule 2026-12-22): the part tested, the rake read, the left-out candidates,
    # the exact distances where near.csv's cannot decide
    ('Dip-slip cap: the whole distance tested, not its dip-slip part (1 - w)',
     'if (v * d3 > DSCAP) { left++;', 'if (d3 > DSCAP) { left++;'),
    ('Dip-slip cap: the strike-slip part tested (w, not 1 - w)',
     'if (v * d3 > DSCAP) { left++;', 'if (WSS[s] * d3 > DSCAP) { left++;'),
    ('Dip-slip cap: the landing\'s rake, not the departing subsection\'s',
     'if (v * d3 > DSCAP) { left++;', 'if ((1 - WSS[j]) * d3 > DSCAP) { left++;'),
    ('Dip-slip cap: the steps alone tested ((1 - w)(1 - g))',
     'if (v * d3 > DSCAP) { left++;', 'if (v * (1 - candG[s][d][q/3]) * d3 > DSCAP) { left++;'),
    ('Dip-slip cap: only rake-90 departures left out (the first rule\'s left-out set, without its factor)',
     'if (v * d3 > DSCAP) { left++;', 'if (v * d3 > DSCAP && WSS[s] < 1e-12) { left++;'),
    # (2027-01-01) 'near.csv's distance alone (the exact one not read)' and 'the exact distance read only within sqrt 2
    # km over the cap (OpenSHA's quick estimates trusted)' survived the 32 cases and are left out: equivalent, as
    # near.csv is exact since the geometry cache code-ed31ac61 (in every case the exact distances the cap reads equal
    # near.csv's, -0.000 to 0.000 km), so which of the two is read changes nothing; the whole model at the
    # differential's benchmark settings (LIVE, pruned at 1e-7; the differential's own posterior, so 1,041,915 rupture
    # sets) gave the same rupture sets, P's and counts with each as without (dev/surv/full_mut13.py)
    # the stress test's two source models (Coulomb) and its friction values
    ('Coulomb: model 2 keeps the last subsection',
     'int L2 = sums(r, plen-1, T2, S2);\n      return gate(L2',
     'int L2 = sums(r, plen, T2, S2);\n      return gate(L2'),
    # (2027-01-01) 'model 2 drops the first subsection, not the last' (path[0] swapped with path[plen-1] around model
    # 2's sums) survived and is left out: it changes nothing as written, since sums() (CACHESUMS) serves model 2's sums,
    # at plen-1 straight after model 1's, from the receivers' prefix cache, whose stamps the swap (not a push) leaves
    # valid; a mutant that really dropped the first subsection would have to bypass the cache. 'Model 2 keeps the last
    # subsection' (above) and 'Walk check: model 2 under model1' are caught; the whole model at the differential's
    # benchmark settings (LIVE, pruned at 1e-7; the differential's own posterior, so 1,041,915 rupture sets) gave the
    # same rupture sets, P's and counts with it as without (dev/surv/full_mut13.py)
    ('Coulomb: friction step 0.0125, not 0.01 (the fast median\'s values near the median)',
     'pool[k] = val(t, s, m); w[k] = wm;',
     'pool[k] = t - 0.0125*m*s; w[k] = wm;'),
    ('Fast median: the run of values <= x one friction value short (sigma > 0)',
     '    return m; }\n  static void countLE',
     '    return s > 0 ? Math.min(K, m+1) : m; }\n  static void countLE'),
    ('Fast median: the selection\'s target not less the weight below the bracket',
     'double lo = wselect(pool, w, k, W - 2*wa);',
     'double lo = wselect(pool, w, k, W - wa);'),
    ('Fast median: exactly half the weight up to lo taken as more (no next value)',
     'if (2*r[0] > W) return 0.5*(lo+lo);',
     'if (2*r[0] >= W) return 0.5*(lo+lo);'),
    ('Fast median: the next value above lo one friction value too far (sigma > 0)',
     'for (int q=m-1;q>=0;q--) if (WT == null || WT[q] > 0)',
     'for (int q=m-2;q>=0;q--) if (WT == null || WT[q] > 0)'),
    # (2026-12-31) under the empirical P the path stored is the one with the highest P (at equal P the smaller exposures),
    # matched in the best-path pass by its total jump and its P; the smallest-total-jump rule's two mutants (the first path
    # to arrive, the largest total jump) changed code the empirical P no longer runs, and are replaced by these
    ('Best path: a set kept by the first path to arrive, not its most probable',
     ['if (q > p[i] || (q == p[i] && smallerX(xv, xo, id[i]))) { p[i] = q; putX(id[i], xv, xo); v[i] = x; return 2; }', 'if (t[i] == 0 || v[i] != x || (E > 0 && q != p[i])) return false;'],
     ['if (q > p[i] || (q == p[i] && smallerX(xv, xo, id[i]))) { p[i] = q; putX(id[i], xv, xo); return 2; }', 'if (t[i] == 0 || v[i] != x) return false;']),
    ('Best path: a set kept by its smallest total jump (the rule before 2026-12-31)',
     ['if (q > p[i] || (q == p[i] && smallerX(xv, xo, id[i]))) { p[i] = q; putX(id[i], xv, xo); v[i] = x; return 2; }\n        return 0; }', 'if (t[i] == 0 || v[i] != x || (E > 0 && q != p[i])) return false;'],
     ['if (q > p[i] || (q == p[i] && smallerX(xv, xo, id[i]))) { p[i] = q; putX(id[i], xv, xo); }\n        if (x < v[i]) { v[i] = x; return 2; } return 0; }', 'if (t[i] == 0 || v[i] != x) return false;']),
    ('Best path: matched by its total jump alone in the best-path pass (a path of as much jump and less P, written first, kept)',
     'if (t[i] == 0 || v[i] != x || (E > 0 && q != p[i])) return false;', 'if (t[i] == 0 || v[i] != x) return false;'),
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
    ('Coulomb: model 1 must exceed THR by 1e-3',
     'if (!(gate(L1, T, S, pool, false) >= THR)) return false;',
     'if (!(gate(L1, T, S, pool, true) > THR + 1e-3)) return false;'),
    # (2027-01-01) 'Junction: departing edge index flipped' and 'Jump path: from the trailing edge of the departure'
    # survived and are left out: both change only the mid-depth edges' branch of the jump tests, which no case runs (the
    # notebook allows only JUMP_POINTS 'upper_edge_ends'); the whole model at the differential's benchmark settings
    # (LIVE, pruned at 1e-7; the differential's own posterior, so 1,041,915 rupture sets) gave the same rupture sets,
    # P's and counts with each as without (dev/surv/full_mut13.py)
    ('Pivot limit 135, not 90',
     'nopivot = aF < 90;',
     'nopivot = aF < 135;'),
    ('Turn test: landing direction not reversed for e = 1',
     'double aD = ang(v, vj);',
     'double aD = ang(v, UPPER ? upTravel(j,0) : travel(j,0));'),
    # the jump points (2026-12-20): the upper-edge ends
    ('Jump points: from the departure\'s trailing upper-edge end',
     'sub(upTrail(j,e), upLead(s,d))',
     'sub(upTrail(j,e), upTrail(s,d))'),
    ('Jump points: to the landing\'s leading upper-edge end',
     'sub(upTrail(j,e), upLead(s,d))',
     'sub(upLead(j,e), upLead(s,d))'),
    ('Jump points: the jump vector\'s limit the turn\'s, not 90',
     '(UPPER ? 90 : MAXTURN)',
     '(UPPER ? MAXTURN : MAXTURN)'),
    ('Jump points: the jump vector\'s limit applied to the post-jump direction, the turn\'s to the vector',
     'boolean pathOK = aE < MAXPATH, dirOK = aD < MAXTURN,',
     'boolean pathOK = aE < MAXTURN, dirOK = aD < MAXPATH,'),
    ('Jump points: the path tests not skipped where the ends are within the mapping tolerance',
     'UPPER ? norm(ed) <= TOL',
     'UPPER ? norm(ed) < 0'),
    ('Jump points: the path tests skipped at an edge junction (the rule before)',
     'UPPER ? norm(ed) <= TOL',
     'UPPER ? junction.contains(((long)s*n+j)*4 + (d==0 ? 1 : 0)*2 + (e==0 ? 0 : 1))'),
    ('Jump points: the upper-edge direction not reversed for d = 1',
     'TE[s][1]-TS[s][1], 0}; if (d==1) { v[0]=-v[0]; v[1]=-v[1]; } return v; }',
     'TE[s][1]-TS[s][1], 0}; return v; }'),
    # (not a mutant: the pre-jump direction at mid-depth in place of the upper edge's survives every case, as the two differ
    # by at most 0.07 deg on this fault model, 2026-12-20)
    ('Global direction check ignores the subsection\'s own direction',
     'if (sp*sj*(U[p][0]*U[j][0]+U[p][1]*U[j][1]+U[p][2]*U[j][2]) <= cl) m |= 2;',
     'if (sj*(U[p][0]*U[j][0]+U[p][1]*U[j][1]+U[p][2]*U[j][2]) <= cl) m |= 2;'),
    ('Global Kagan check off',
     'if (KP != null && KP[pidx[p]][pidx[j]] > MAXKAGAN) m |= 4; }',
     'if (KP != null && KP[pidx[p]][pidx[j]] > 180) m |= 4; }'),
    ('Duplicates kept: hash of the path in order of travel',
     'int[] srt = Arrays.copyOf(path, len); Arrays.sort(srt);',
     'int[] srt = Arrays.copyOf(path, len);'),
    # the jumps on the fault traces (2026-12-18): the candidates, the total jump (and so the detour rule) and the empirical P
    ('Jumps on the traces: the candidates\' jumps the 3D distance, 0 at a junction (as before 2026-12-18)',
     'm2.add(traceM(s, cl[q]));',
     'm2.add(cl[q+2] == 1 ? 0 : cl[q+3]);'),
    # (2027-01-01) Three survived and are left out. 'A junction counted 0 although its traces are apart': under
    # JUMP_POINTS 'upper_edge_ends' (which the notebook allows only with every upper depth 0) a candidate is a junction
    # (kind 1) only where the two trace ends are within the mapping tolerance, so its distance on the traces is already
    # 0. 'The candidate radius by the 3D distance' and 'the candidate radius exclusive (< DIST)': under JUMP_BUDGET_BY
    # 'trace_or_3d' a pair beyond the radius on the traces is still a candidate when its exact 3D distance is within it,
    # and no pair is farther apart in 3D than on the traces (test_geometry.py), so a pair is a candidate exactly when
    # its 3D distance is within the radius, whatever the trace test; the whole model at the differential's benchmark
    # settings (LIVE, pruned at 1e-7; the differential's own posterior, so 1,041,915 rupture sets) gave the same rupture
    # sets, P's and counts with each as without (dev/surv/full_mut13.py)
    ('Jumps on the traces: the distance not taken as 0 within the mapping tolerance',
     'int m = km <= TOL ? 0 : (int)Math.round(km*1000);',
     'int m = (int)Math.round(km*1000);'),
    ('Jumps on the traces: the distance truncated to the metre, not rounded',
     'int m = km <= TOL ? 0 : (int)Math.round(km*1000);',
     'int m = km <= TOL ? 0 : (int)(km*1000);'),
    ('No model 2 after one subsection: passes',
     'if (plen <= 1) return false;                               // no model 2 after one subsection: fails\n',
     'if (plen <= 1) return true;\n'),
    # the empirical probability (2026-12-16)
    # (2026-12-31) moved from the plan-based search (explore2), which -Dfromstart never runs, to the from-start search's
    # jump crossing (fsCross)
    ("Empirical P: a jump's strike-slip share the landing subsection's, not the departing one's",
     'push(j); expStep(s, dm, bendA(turn(s, d, j, e), s, j), candG[s][d][q/3]);\n        if ((fsPass == 2 || fsPass == 4)',
     'push(j); expStep(j, dm, bendA(turn(s, d, j, e), s, j), candG[s][d][q/3]);\n        if ((fsPass == 2 || fsPass == 4)'),
    ('Empirical P: the strike-slip share the dip-slip one (|sin| / (|cos| + |sin|))',
     'WSS[Integer.parseInt(t[0])] = WSHARE.equals("cos2") ? c*c : Math.abs(c) / (Math.abs(c) + Math.abs(Math.sin(r)));',
     'WSS[Integer.parseInt(t[0])] = WSHARE.equals("cos2") ? c*c : Math.abs(Math.sin(r)) / (Math.abs(c) + Math.abs(Math.sin(r)));'),
    ('Empirical P: the strike-slip share cos^2 whatever -Dwshare (2026-12-22)',
     'WSS[Integer.parseInt(t[0])] = WSHARE.equals("cos2") ? c*c : Math.abs(c) / (Math.abs(c) + Math.abs(Math.sin(r)));',
     'WSS[Integer.parseInt(t[0])] = c*c;'),
    # (2026-12-31) moved from the plan-based search (explore2), which -Dfromstart never runs, to the from-start search's
    # walk step (fsWalk)
    ('Empirical P: no bend charged along a fault',
     'push(nx); expStep(s, 0, bendA(turn(s, d, nx, d), s, nx), 0);',
     'push(nx); expStep(s, 0, 0, 0);'),
    # (2026-12-31) moved from the plan-based search (explore2), which -Dfromstart never runs, to the from-start search's
    # walk step (fsWalk)
    ("Empirical P: the first fault section's bends free",
     'push(nx); expStep(s, 0, bendA(turn(s, d, nx, d), s, nx), 0);',
     'push(nx); expStep(s, 0, len1 == 1 ? 0 : bendA(turn(s, d, nx, d), s, nx), 0);'),
    # (2026-12-31) moved from the plan-based search (explore2), which -Dfromstart never runs, to the from-start search's
    # jump crossing (fsCross)
    ('Empirical P: no turn charged on a jump',
     'push(j); expStep(s, dm, bendA(turn(s, d, j, e), s, j), candG[s][d][q/3]);\n        if ((fsPass == 2 || fsPass == 4)',
     'push(j); expStep(s, dm, 0, candG[s][d][q/3]);\n        if ((fsPass == 2 || fsPass == 4)'),
    ('Empirical P: the dip-slip exposure from the strike-slip share',
     'xAt[o+1] = xAt[b+1] + (1 - w) * (1 - g) * dk;',
     'xAt[o+1] = xAt[b+1] + w * (1 - g) * dk;'),
    ('Empirical P: the dip-slip step exposure the whole jump (a dip-slip gap charged twice)',
     'xAt[o+1] = xAt[b+1] + (1 - w) * (1 - g) * dk;',
     'xAt[o+1] = xAt[b+1] + (1 - w) * dk;'),
    ('Empirical P: dip-slip gaps charged LAM_DS (the rule before 2026-12-19)',
     'xAt[o+1] = xAt[b+1] + (1 - w) * (1 - g) * dk; xAt[o+2] = xAt[b+2] + A; xAt[o+3] = xAt[b+3] + g * dk;',
     'xAt[o+1] = xAt[b+1] + (1 - w) * dk; xAt[o+2] = xAt[b+2] + A; xAt[o+3] = xAt[b+3] + w * g * dk;'),
    ('Empirical P: the strike-slip and dip-slip length scales swapped',
     'Math.exp(lnf(0, x[o]) + lnf(1, x[o+1])',
     'Math.exp(lnf(1, x[o]) + lnf(0, x[o+1])'),
    ('Empirical P: the table read without interpolation',
     'double fr = u - i;',
     'double fr = 0;'),
    # the gap share (2026-12-17)
    # (2026-12-31) moved from the plan-based search (explore2), which -Dfromstart never runs, to the from-start search's
    # jump crossing (fsCross)
    ('Empirical P: no gap share (gaps charged as steps)',
     'push(j); expStep(s, dm, bendA(turn(s, d, j, e), s, j), candG[s][d][q/3]);\n        if ((fsPass == 2 || fsPass == 4)',
     'push(j); expStep(s, dm, bendA(turn(s, d, j, e), s, j), 0);\n        if ((fsPass == 2 || fsPass == 4)'),
    ('Empirical P: the gap share cos, not cos^2',
     'return c > 0 ? c * c : 0; }',
     'return c > 0 ? c : 0; }'),
    ('Empirical P: the gap share kept for a path going back (cos^2 at any angle)',
     'return c > 0 ? c * c : 0; }',
     'return c * c; }'),
    ('Empirical P: the gap share from the landing\'s direction of travel, not the departing one\'s',
     'double[] v = {ls[0]-fs[0], ls[1]-fs[1]}, p = {tj[0]-ls[0], tj[1]-ls[1]};',
     'double[] v = {e==0 ? TE[j][0]-TS[j][0] : TS[j][0]-TE[j][0], e==0 ? TE[j][1]-TS[j][1] : TS[j][1]-TE[j][1]}, p = {tj[0]-ls[0], tj[1]-ls[1]};'),
    ('Empirical P: the gap share\'s path from the departing subsection\'s trailing trace end',
     'double[] v = {ls[0]-fs[0], ls[1]-fs[1]}, p = {tj[0]-ls[0], tj[1]-ls[1]};',
     'double[] v = {ls[0]-fs[0], ls[1]-fs[1]}, p = {tj[0]-fs[0], tj[1]-fs[1]};'),
    # the jumps on the fault traces (2026-12-18)
    ('Empirical P: the gap share\'s path to the landing\'s leading trace end, not its trailing one',
     'tj = e==0 ? TS[j] : TE[j];',
     'tj = e==0 ? TE[j] : TS[j];'),
    ('Empirical P: the trace ends read swapped (first as last)',
     'TS[i] = new double[]{Double.parseDouble(t[1]), Double.parseDouble(t[2])}; TE[i] = new double[]{Double.parseDouble(t[3]), Double.parseDouble(t[4])};',
     'TE[i] = new double[]{Double.parseDouble(t[1]), Double.parseDouble(t[2])}; TS[i] = new double[]{Double.parseDouble(t[3]), Double.parseDouble(t[4])};'),
    ('Empirical P: the gap share from the mid-depth edge midpoints (the candidate test\'s path), not the trace ends',
     'double[] ls = d==0 ? TE[s] : TS[s], fs = d==0 ? TS[s] : TE[s], tj = e==0 ? TS[j] : TE[j];',
     'double[] ls = d==0 ? Ex[s] : Sx[s], fs = d==0 ? Sx[s] : Ex[s], tj = e==0 ? Sx[j] : Ex[j];'),
    ('Empirical P: the gap exposure weighted by the strike-slip share (dip-slip gaps free)',
     'xAt[o+2] = xAt[b+2] + A; xAt[o+3] = xAt[b+3] + g * dk;',
     'xAt[o+2] = xAt[b+2] + A; xAt[o+3] = xAt[b+3] + w * g * dk;'),
    ('Empirical P: the step exposure the whole jump (the gap part charged twice)',
     'xAt[o] = xAt[b] + w * (1 - g) * dk;',
     'xAt[o] = xAt[b] + w * dk;'),
    ('Empirical P: the step and gap length scales swapped',
     'Math.exp(lnf(0, x[o]) + lnf(1, x[o+1]) + b + lnf(3, x[o+3]));',
     'Math.exp(lnf(3, x[o]) + lnf(1, x[o+1]) + b + lnf(0, x[o+3]));'),
    ('Empirical P: the gap table at 0.1 km',
     'EH = {0.01, 0.01, 0.1, 0.01}',
     'EH = {0.01, 0.01, 0.1, 0.1}'),
    # every mechanism's bends (2026-12-17)
    ('Empirical P: bends weighted by the strike-slip share (dip-slip bends passing)',
     'xAt[o+2] = xAt[b+2] + A;',
     'xAt[o+2] = xAt[b+2] + w * A;'),
    # dip-slip bends as a mixture (2026-12-18 late)
    # (2027-01-01) The five mutants of the dip-slip bends as a mixture (X_BEND_SS unweighted, the weights swapped, the
    # passing branch read at X_BEND, the exposures stored four per set, the weight read from the wrong argument)
    # survived and are left out: the mixture runs only when DS_BEND_CHARGED < 1, and the notebook fixes it at 1 (every
    # bend charged), so X_BEND_SS enters nothing (stored four per set, it is written as 0 in _pexp.bin, which nothing
    # reads); the whole model at the differential's benchmark settings (LIVE, pruned at 1e-7; the differential's own
    # posterior, so 1,041,915 rupture sets) gave the same rupture sets, P's and counts with each as without
    # (dev/surv/full_mut13.py)
    ('Empirical P: a set\'s exposures its first path\'s, not its best path\'s',   # (2026-12-31: on the empirical P's own branch)
     'if (q > p[i] || (q == p[i] && smallerX(xv, xo, id[i]))) { p[i] = q; putX(id[i], xv, xo); v[i] = x; return 2; }',
     'if (q > p[i] || (q == p[i] && smallerX(xv, xo, id[i]))) { p[i] = q; v[i] = x; return 2; }'),
    # (2026-12-31) The floor's mutants for the retired trace_or_3d searches are left out: the writing search's crossings
    # queued and walk on past the floor, and the floor in the least searches. Those searches never run under Pareto,
    # whose own floor is mutated below ('Pareto: walks not cut at the floor', 'Pareto: crossings at or below the floor
    # queued').
    # (2026-12-30, the user's) the walk check (-Dwalkcheck): the step checked, its turn and Kagan checks, its stress test,
    # model 1 alone, model 1 alone from a one-subsection rupture, the rupture it is checked against, the 1 km exemption
    ('Walk check: steps between centroids within 1 km stress-tested',
     'if (wcNear[Math.min(path[len-1], nx)]) {', 'if (false) {'),
    ('Walk check: every step stress-tested but the one between centroids within 1 km',
     'if (wcNear[Math.min(path[len-1], nx)]) {', 'if (!wcNear[Math.min(path[len-1], nx)]) {'),
    ('Walk check: the step not checked',
     'if (WCHK && !walkOK(nx, d)) break;', ''),
    ('Walk check: no turn or Kagan check on a step',
     'if (!globalOK(nx, d, len)) { WC_TURN.incrementAndGet(); return false; }', ''),
    ('Walk check: no stress test on a step',
     'if (!walkStress(RUN[nx][d], len)) { WC_STRESS.incrementAndGet(); return false; }', ''),
    ('Walk check: model 2 under model1',
     'if (WALKCHECK.equals("model1") || plen <= 1) return true;', 'if (plen <= 1) return true;'),
    ('Walk check: both models needed from a one-subsection rupture',
     'if (WALKCHECK.equals("model1") || plen <= 1) return true;', 'if (WALKCHECK.equals("model1")) return true; if (plen <= 1) return false;'),
    # (2026-12-31) 'the step checked against the rupture without its last subsection' (len to len-1) survived and is
    # replaced: equivalent on the fault model, as the last subsection is the step's neighbour on its section, which
    # mech.csv gives one mechanism (Kagan 0), and the largest turn between neighbours is 66.2 deg (Grampian), under
    # every turn limit used (90 deg and up); the whole model at the benchmark's settings (Pareto, walk check model1,
    # landings from a jump; reach and budget 100 km, trace or 3D; pruned at 1e-8) gave the same 1,637,310 rupture sets,
    # P's and counts with it as without (dev/pareto/full_mut_bench.py)
    ('Walk check: the step checked against the first subsection only',
     'if (!globalOK(nx, d, len)) { WC_TURN.incrementAndGet(); return false; }', 'if (!globalOK(nx, d, 1)) { WC_TURN.incrementAndGet(); return false; }'),
    # (2026-12-31) 'the step's receivers the other way' (RUN[nx][d] to RUN[nx][1-d]) survived and is left out:
    # equivalent under LANDING_RECEIVER 'subsection', where both directions share one receiver; the whole model at the
    # benchmark's settings (Pareto, walk check model1, landings from a jump; reach and budget 100 km, trace or 3D;
    # pruned at 1e-8) gave the same 1,637,310 rupture sets, P's and counts with it as without
    # (dev/pareto/full_mut_bench.py)
    # (2026-12-30, the user's) landings from a jump (-Djumpland): a walk across a junction compared, its definition, its
    # room, its stress test, its fault left marked
    ('Landings from a jump: a walk across a junction queued and compared',
     'if (walk) { if (wq == null) wq = new int[cl.length/3]; wq[nw++] = q; continue; }', ''),
    # (2027-01-01, the user's) a walk within the tolerance on the traces only: the mutant is the rule before (a contact in
    # 3D only a walk too). The mutant 'a walk only within the tolerance both on the traces and in 3D' dropped: the 3D
    # distance is never more than the traces' (every subsection reaches the surface), so it is the rule itself
    ('Landings from a jump: a contact in 3D only a walk too',
     'boolean walk = JUMPLAND && dm == 0;', 'boolean walk = JUMPLAND && (dm == 0 || (candX != null && candX[s][d][q/3] == 0));'),
    ('Landings from a jump: a walk across a junction needs room',
     'if (visitedParent[parent[j]] || !RUNOK[j][e] || (!walk && !ljRoom(j, e))) continue;', 'if (visitedParent[parent[j]] || !RUNOK[j][e] || !ljRoom(j, e)) continue;'),
    ('Landings from a jump: a walk across a junction tested as a landing',
     'ok = walk && WCHK ? walkStress(RUN[j][e], len) : passes(RUN[j][e], len);', 'ok = passes(RUN[j][e], len);'),
    # (2026-12-31) 'the start's walk sets no least or most P' (landed |= JUMPLAND removed) survived and is left out:
    # equivalent, as the labels it sets are on the start's own section, which no route returns to; the whole model at
    # the benchmark's settings (Pareto, walk check model1, landings from a jump; reach and budget 100 km, trace or 3D;
    # pruned at 1e-8) gave the same 1,637,310 rupture sets, P's and counts with it as without
    # (dev/pareto/full_mut_bench.py)
    # (2026-12-31) 'a walk's 3D jump not counted' (fsK3 = k3) survived and is left out: equivalent, as a walk is within
    # the tolerance on the traces or in 3D, and no pair is further apart in 3D than on the traces (test_geometry.py), so
    # its 3D jump is 0; the whole model at the benchmark's settings (Pareto, walk check model1, landings from a jump;
    # reach and budget 100 km, trace or 3D; pruned at 1e-8) gave the same 1,637,310 rupture sets, P's and counts with it
    # as without (dev/pareto/full_mut_bench.py)
    # (2026-12-31) 'the fault walked onto not marked' survived and is left out: it would let a later fault's crossing
    # return to that fault, which happens in none of the cases; the whole model at the benchmark's settings (Pareto,
    # walk check model1, landings from a jump; reach and budget 100 km, trace or 3D; pruned at 1e-8) gave the same
    # 1,637,310 rupture sets, P's and counts with it as without (dev/pareto/full_mut_bench.py)
    ('Landings from a jump: the fault walked onto left marked',
     'visitedParent[parent[j]] = false; fsK3 = k3; fsKL = kl0; len--; cumM -= dm; } }', 'fsK3 = k3; fsKL = kl0; len--; cumM -= dm; } }'),
    # (2026-12-30, the user's) Pareto (-Dfsorder=pareto): the refusal, each of its three counts, the order, the
    # fronts (set walking on, a route held by another, reset per start), the floor
    ('Pareto: no arrival refused',
     'if (paBeaten(L, a.pk, a.cum, a.k3)) { PA_DROP.incrementAndGet(); continue; }', 'if (false) { PA_DROP.incrementAndGet(); continue; }'),
    # (2026-12-31) 'ties refused' (the strict part dropped) survived and is left out: no two routes from a start tie
    # bitwise in P and in both totals at a subsection in the cases; the whole model at the benchmark's settings (Pareto,
    # walk check model1, landings from a jump; reach and budget 100 km, trace or 3D; pruned at 1e-8) gave the same
    # 1,637,310 rupture sets, P's and counts with it as without (dev/pareto/full_mut_bench.py)
    ('Pareto: P not compared',
     'if (q >= p && u <= t && v <= x && (q > p || u < t || v < x)) return true; }', 'if (u <= t && v <= x && (u < t || v < x)) return true; }'),
    ('Pareto: the trace total not compared',
     'if (q >= p && u <= t && v <= x && (q > p || u < t || v < x)) return true; }', 'if (q >= p && v <= x && (q > p || v < x)) return true; }'),
    ('Pareto: the 3D total not compared',
     'if (q >= p && u <= t && v <= x && (q > p || u < t || v < x)) return true; }', 'if (q >= p && u <= t && (q > p || u < t)) return true; }'),
    ('Pareto: in the trace order',
     'fsPass == 3 || fsPass == 4 ? FS_BYP', 'fsPass == 3 ? FS_BYP'),
    ('Pareto: fronts set at the landing only (not walking on)',
     'else if (landed && fsPass == 4) paAdd(s, pAt[len-1], cumM, fsK3);', 'else if (landed && fsPass == 4 && len == len1) paAdd(s, pAt[len-1], cumM, fsK3);'),
    ('Pareto: a route with less P held by one already there',
     'for (int k=0;k<m;k++) if (paP[s][k] >= p && paT[s][k] <= t && paX[s][k] <= x) return;', 'for (int k=0;k<m;k++) if (paP[s][k] >= p) return;'),
    ('Pareto: the fronts not reset between starts',
     'else if (fsPass == 4) paN[x] = 0;', 'else if (fsPass == 4) { }'),
    ('Pareto: the trace and 3D totals swapped on the fronts',
     'else if (landed && fsPass == 4) paAdd(s, pAt[len-1], cumM, fsK3);', 'else if (landed && fsPass == 4) paAdd(s, pAt[len-1], fsK3, cumM);'),
    ('Pareto: walks not cut at the floor',
     'if ((fsPass == 2 || fsPass == 4) && PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; break; }', 'if (fsPass == 2 && PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; break; }'),
    ('Pareto: crossings at or below the floor queued',
     'if ((fsPass == 2 || fsPass == 4) && PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; len--; cumM -= dm; continue; }', 'if (fsPass == 2 && PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; len--; cumM -= dm; continue; }'),
]

# the cases each mutant faces: all of the differential's (2026-12-31: thinned to the notebook's settings, every rule
# they reach covered)
CASES = list(D.CASES)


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
        tm = time.time()   # (2026-12-31) each mutant's time in its line
        olds, news = (old, new) if isinstance(old, (list, tuple)) else ([old], [new])
        txt = src
        for o, nw in zip(olds, news):   # each edit's text once in the source as the edits before it left it
            if txt.count(o) != 1:
                return dict(mutant=name, status='stale'), f'  SKIP  {name}: its line is not in Build.java exactly once (update mutation.py)'
            txt = txt.replace(o, nw)
        with tempfile.TemporaryDirectory() as tmp:
            ok, err = compile_mutant(txt, jar, tmp)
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
                f'  {"OK  " if caught else "FAIL"}  {name}: {status}' + (f' (by {caught[0]}, case {len(res)} of {len(CASES)})' if caught else '')
                + f' [{time.time() - tm:.0f} s]')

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
    ap.add_argument('--cases', default=None, help='only the cases whose names contain this text')
    a = ap.parse_args()
    if a.cases:   # (2026-12-27) only the cases whose names contain this text (e.g. 'from each start' for that rule's mutants)
        CASES[:] = [c for c in CASES if a.cases in c[0]]
    ms = [m for m in MUTANTS if a.only is None or a.only in m[0]]
    print(f'mutation tests: {len(ms)} mutants x {len(CASES)} cases')
    res = run(a.work, a.jar, log=lambda *x: print(*x, flush=True), stiff_dir=a.stiff, workers=a.workers, mutants=ms)
    surv = [r for r in res if r['status'] != 'caught']
    print(f'{len(res) - len(surv)} of {len(res)} mutants caught' + (f'; {len(surv)} not' if surv else ''))
    sys.exit(1 if surv else 0)


if __name__ == '__main__':
    main()
