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
    # least jumping from each start (2026-12-27, -Dfromstart=true -Dfsorder=trace; the benchmark's): the drop rule, the
    # walk on, the queue's order, the floor, where crossings start, the crossings' checks, the stress results' cache, the
    # exposures, the faults marked and the least jumping reset per start
    ('From each start: no arrival dropped',
     'if (fsLess(fsM[L], fsM3[L], fsML[L], a.cum, a.k3, a.kl)) { fsDrop++; continue; }', 'if (false) { fsDrop++; continue; }'),
    ('From each start: ties dropped',
     'if (fsLess(fsM[L], fsM3[L], fsML[L], a.cum, a.k3, a.kl)) { fsDrop++; continue; }', 'if (fsM[L] <= a.cum) { fsDrop++; continue; }'),
    ('From each start: the walk on not counted (least jumping set at the landing only)',
     'if (landed && fsPass < 0 && fsLess(cumM, fsK3, kl, fsM[s], fsM3[s], fsML[s]))', 'if (landed && fsPass < 0 && clen == 1 && fsLess(cumM, fsK3, kl, fsM[s], fsM3[s], fsML[s]))'),
    ('From each start: the queue in order of arrival (not best-first)',
     'static final Comparator<Arr> FS_BYKEY = (a, b) -> a.cum != b.cum ? Long.compare(a.cum, b.cum)', 'static final Comparator<Arr> FS_BYKEY = (a, b) -> false ? Long.compare(a.cum, b.cum)'),
    ('From each start: a floored path ends its walk (it sets no least jumping farther on)',
     'if (PFLOOR > 0 && pAt[len-1] <= PFLOOR) pruned++; else { emit(); if (SVOUT != null) svEmit(clen); } }', 'if (PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; break; } else { emit(); if (SVOUT != null) svEmit(clen); } }'),
    ('From each start: floored paths written',
     'if (PFLOOR > 0 && pAt[len-1] <= PFLOOR) pruned++; else { emit(); if (SVOUT != null) svEmit(clen); } }', 'if (PFLOOR > 0 && pAt[len-1] <= PFLOOR) pruned++; { emit(); if (SVOUT != null) svEmit(clen); } }'),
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
    ('From each start: least jumping not reset between starts',
     '        fsM[x] = fsM3[x] = fsML[x] = Long.MAX_VALUE; }', '        }'),
    # (2026-12-28) least jumping from each start, trace or 3D (-Dfsorder=trace_or_3d, the user's): each criterion, its ties
    # and where its search did not reach; the 3D search's order, key and walk on; what the least searches write; the
    # minima's reset; the 3D jump's sum and the tolerance
    ('Trace or 3D: the 3D criterion never met',
     'by3 = fsMX[L] != Long.MAX_VALUE && a.k3 <= fsMX[L];', 'by3 = false;'),
    ('Trace or 3D: the trace criterion never met',
     'boolean byT = fsMT[L] != Long.MAX_VALUE && a.cum <= fsMT[L], by3', 'boolean byT = false, by3'),
    ('Trace or 3D: a criterion met where its search did not reach the landing',
     'boolean byT = fsMT[L] != Long.MAX_VALUE && a.cum <= fsMT[L], by3 = fsMX[L] != Long.MAX_VALUE && a.k3 <= fsMX[L];',
     'boolean byT = a.cum <= fsMT[L], by3 = a.k3 <= fsMX[L];'),
    ('Trace or 3D: ties dropped by the trace criterion',
     'a.cum <= fsMT[L], by3', 'a.cum < fsMT[L], by3'),
    ('Trace or 3D: ties dropped by the 3D criterion',
     'a.k3 <= fsMX[L];', 'a.k3 < fsMX[L];'),
    ('Trace or 3D: the 3D search in the trace order',
     'new PriorityQueue<>(fsPass == 1 ? FS_BY3D : fsPass == 3 || fsPass == 4 ? FS_BYP : FS_BYKEY)', 'new PriorityQueue<>(fsPass == 3 || fsPass == 4 ? FS_BYP : FS_BYKEY)'),
    ('Trace or 3D: the 3D search drops by the trace jump',
     'if (fsM[L] < (fsPass == 0 ? a.cum : a.k3))', 'if (fsM[L] < a.cum)'),
    ('Trace or 3D: the 3D search\'s least set by the trace jump',
     'long kv = fsPass == 0 ? cumM : fsK3;', 'long kv = cumM;'),
    ('Trace or 3D: the walk on not counted in the least searches',
     'if (kv < fsM[s]) {', 'if (kv < fsM[s] && clen == 1) {'),
    ('Trace or 3D: the least searches write ruptures',
     'if (len >= 2 && fsPass != 0 && fsPass != 1 && fsPass != 3) {', 'if (len >= 2 && fsPass != 3) {'),
    ('Trace or 3D: the minima not reset between starts',
     'for (int k=0;k<nTE;k++) { int x = fsTE[k]; fsMT[x] = fsMX[x] = Long.MAX_VALUE; if (FSPOOL) fsPT[x] = fsPX[x] = Long.MAX_VALUE; }', 'for (int k=0;k<nTE;k++) { int x = fsTE[k]; if (FSPOOL) fsPT[x] = fsPX[x] = Long.MAX_VALUE; }'),
    ('Trace or 3D: subsections only the 3D search reached not reset',
     'if (fsMT[x] == Long.MAX_VALUE) fsTE[nTE++] = x; fsMX[x] = fsM[x];', 'fsMX[x] = fsM[x];'),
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
    ('Trace or 3D: the 3D jump not summed (the last jump only)',
     'FS3D ? fsK3 + candX[s][d][q/3] : 0', 'FS3D ? candX[s][d][q/3] : 0'),
    # (2026-12-29) pooled minima (-Dfspool, the user's): each pooling, the other total recorded, the pooling's timing,
    # its reset; the count of leasts no written route attains
    ('Pooled minima: the trace least not lowered by the 3D search\'s routes',
     'if (fsPT[x] < fsMT[x]) { fsMT[x] = fsPT[x]; fsPoolT++; }', 'if (fsPT[x] < fsMT[x]) { fsPoolT++; }'),
    ('Pooled minima: the 3D least not lowered by the trace search\'s routes',
     'if (fsPX[x] < fsMX[x]) { fsMX[x] = fsPX[x]; fsPoolX++; }', 'if (fsPX[x] < fsMX[x]) { fsPoolX++; }'),
    ('Pooled minima: each search\'s own total recorded as the other',
     'long ov = fsPass == 0 ? fsK3 : cumM;', 'long ov = fsPass == 0 ? cumM : fsK3;'),
    ('Pooled minima: the other total only where the own least falls',
     'if (FSPOOL) { long ov = fsPass == 0 ? fsK3 : cumM; if (ov < fsM3[s]) fsM3[s] = ov; } }', 'if (FSPOOL && kv <= fsM[s]) { long ov = fsPass == 0 ? fsK3 : cumM; if (ov < fsM3[s]) fsM3[s] = ov; } }'),
    ('Pooled minima: pooled before the 3D search (its routes not counted)',
     'if (fsPass == 2 && FSPOOL) fsPool();', 'if (fsPass == 1 && FSPOOL) fsPool();'),
    ('Pooled minima: the other search\'s minima not reset between starts',
     'if (FSPOOL) fsPT[x] = fsPX[x] = Long.MAX_VALUE; }', '}'),
    ('Pooled minima: leasts the writing search never reached not counted as unattained',
     'if (fsMT[x] != Long.MAX_VALUE && fsM[x] > fsMT[x]) fsUnbT++;', 'if (fsMT[x] != Long.MAX_VALUE && fsM[x] != Long.MAX_VALUE && fsM[x] > fsMT[x]) fsUnbT++;'),
    # (2026-12-30) the most P (-Dfspmax, the user's): the P search's drop, its order, what it writes, the pass order, the
    # pooling of the most P, the walk on, the writing search's bar, the reset per start, unreached
    # (2026-12-30, the user's) the P search's routes pooled into the leasts: each total, the walk on, the reset
    ('Most P: the P search\'s routes not pooled into the leasts',
     'fsPT[x] = Math.min(fsPT[x], fsM[x]); fsPX[x] = Math.min(fsPX[x], fsM3[x]); }', '}'),
    ('Most P: the P search\'s trace totals not pooled into the leasts',
     'fsPT[x] = Math.min(fsPT[x], fsM[x]);', ''),
    ('Most P: the P search\'s 3D totals not pooled into the leasts',
     'fsPX[x] = Math.min(fsPX[x], fsM3[x]);', ''),
    ('Most P: the P search\'s totals set at the landing only (not walking on)',
     'else if (landed && fsPass == 3) {', 'else if (landed && fsPass == 3 && len == len1) {'),
    ('Most P: a subsection only the P search reached not reset between starts',
     'if (fsMT[x] == Long.MAX_VALUE && fsMX[x] == Long.MAX_VALUE) fsTE[nTE++] = x;', ''),
    ('Most P: no arrival dropped in the P search',
     'if (pmCur[L] > a.pk) { PM_DROP.incrementAndGet(); continue; }', 'if (false) { PM_DROP.incrementAndGet(); continue; }'),
    # (2026-12-31) 'ties dropped in the P search' (pmCur[L] > a.pk to >=) survived and is left out: no arrival in the P
    # search ties bitwise with the most P at its landing on Wellington, the west coast or the lower North Island at three
    # settings each (dev/pmaxdef/tie_hunt.py), so the tie rule decides nothing there
    ('Most P: the P search in the trace order',
     'fsPass == 3 || fsPass == 4 ? FS_BYP : FS_BYKEY', 'fsPass == 4 ? FS_BYP : FS_BYKEY'),
    ('Most P: the P search by the least P first',
     'a.pk != b.pk ? Double.compare(b.pk, a.pk)', 'a.pk != b.pk ? Double.compare(a.pk, b.pk)'),
    ('Most P: the P search writes ruptures',
     '&& fsPass != 1 && fsPass != 3) {', '&& fsPass != 1) {'),
    ('Most P: the P search before the 3D search',
     'if (fsPass == 2 && FSPMAX) { fsPass = 3; fsRun(); fsPass = 2; }', 'if (fsPass == 1 && FSPMAX) { fsPass = 3; fsRun(); fsPass = 1; }'),
    ('Most P: the bar from the P search alone (the trace and 3D searches\' routes not pooled)',
     'else for (int k=0;k<nPmCur;k++) { int x = pmCurL[k];', 'else if (fsPass == 3) for (int k=0;k<nPmCur;k++) { int x = pmCurL[k];'),
    ('Most P: set at the landing only (not walking on)',
     'if (FSPMAX && landed && fsPass >= 0) {', 'if (FSPMAX && landed && fsPass >= 0 && clen == 1) {'),
    ('Most P: the writing search does not keep by P',
     'boolean byP = FSPMAX && pmAll[L] >= 0 && a.pk >= pmAll[L] * (1 - 1e-12);', 'boolean byP = false;'),
    ('Most P: kept by P only above the most (ties refused)',
     'a.pk >= pmAll[L] * (1 - 1e-12);', 'a.pk > pmAll[L];'),
    ('Most P: kept by P within 1e-3 of the most',
     'a.pk >= pmAll[L] * (1 - 1e-12);', 'a.pk >= pmAll[L] * (1 - 1e-3);'),
    ('Most P: the most P not reset between starts',
     'if (FSPMAX) { for (int k=0;k<nPmAll;k++) pmAll[pmAllL[k]] = -1; nPmAll = 0; }', 'if (FSPMAX) { nPmAll = 0; }'),
    # (2026-12-31) 'a landing only the P search reached counted as unreached' (the clause !(FSPMAX && pmAll[L] >= 0) cut)
    # survived and is equivalent: -Dfspmax needs -Dfspool, and every subsection the P search reaches enters the pooled
    # leasts (fsTE, fsPool), so fsMT[L] is set wherever pmAll[L] is; in its place:
    ('Trace or 3D: the drops at landings no search reached not counted',
     'if (un) fsDropU++;', 'if (false) fsDropU++;'),
    ('Exact 3D distances: not 0 within the tolerance',
     'int v = m <= tolm ? 0 : m;', 'int v = m;'),
    # landing room and direct crossings (2026-12-22 late, -Dlandroom=true, -Dljdirect=true)
    ('Landing room: a plan\'s scores without room (its candidates still need it)',
     '(!LANDROOM || ljRoom(j, e)) && globalOK(j, e, plen)', 'globalOK(j, e, plen)'),
    ('Landing room: a plan\'s candidates without room (its scores still need it)',
     '(!LANDROOM || ljRoom(j, cand_[r+1]))', 'true'),
    ('Direct crossings: not counted',
     'if (xs != null) ljDirect(xs, best, cov, d);', ''),
    ('Direct crossings: counted before the planned jumps (they drop planned jumps)',
     ['ljAccept(best, cov, d); if (xs != null) ljDirect(xs, best, cov, d);'], ['if (xs != null) ljDirect(xs, best, cov, d); ljAccept(best, cov, d);']),
    ('Direct crossings: none skipped by the coverage so far',
     'if (taken.contains((long)dep << 32 | j) || ljD(cov, j) < u[0]) continue;', 'if (taken.contains((long)dep << 32 | j)) continue;'),
    ('Direct crossings: ties skipped',
     'if (taken.contains((long)dep << 32 | j) || ljD(cov, j) < u[0]) continue;', 'if (taken.contains((long)dep << 32 | j) || ljD(cov, j) <= u[0]) continue;'),
    ('Direct crossings: longest first',
     'xs.sort((u, v) -> Long.compare(u[0], v[0]));', 'xs.sort((u, v) -> Long.compare(v[0], u[0]));'),
    ('Direct crossings: without their routes (the landing only)',
     'if (ljCover(cov, dep, d, j, e, u[0])) sw[13]++;', 'if (ljRoom(j, e)) { ljPut(cov, j, e, u[0]); sw[13]++; }'),
    ('Direct crossings: directions failing the whole-rupture checks counted',
     'if (ok(ve[e]) && okD[e]) xs.add(', 'if (ok(ve[e])) xs.add('),
    ('Direct crossings: only the walks',
     'xs.add(new long[]{candM[x][d][q/3], x, j, e});', '{ if (candM[x][d][q/3] == 0) xs.add(new long[]{0, x, j, e}); }'),
    # plus closest (2026-12-23, -Dplusclosest=true): which crossing is the closest, and how it joins the plan
    ('Plus closest: not planned',
     'if (cls != null) for (Map.Entry', 'if (false) for (Map.Entry'),
    ('Plus closest: the farthest',
     'if (c0 == null || dq < c0[7])', 'if (c0 == null || dq > c0[7])'),
    ('Plus closest: ties to the last',
     'if (c0 == null || dq < c0[7])', 'if (c0 == null || dq <= c0[7])'),
    ('Plus closest: walks too, under least jumping',
     'if (cls != null && ok(v) && !(LEASTJUMP && candM[x][d][q/3] == 0))', 'if (cls != null && ok(v))'),
    ('Plus closest: without the stress test',
     'if (cls != null && ok(v) && !(LEASTJUMP && candM[x][d][q/3] == 0))', 'if (cls != null && !(LEASTJUMP && candM[x][d][q/3] == 0))'),
    ('Plus closest: added where it is bestpair\'s own',
     'if (b == null || b[0] != c[0] || b[1] != c[1])', 'if (true)'),
    ('Plus closest: in place of bestpair\'s',
     'best.put(en.getKey() + (1 << 22), Arrays.copyOf(c, 7));', 'best.put(en.getKey(), Arrays.copyOf(c, 7));'),
    ('Plus closest: directions failing the jump tests kept',
     'new double[]{x, j, v, ve[0], ve[1], okD[0] ? 1 : 0, okD[1] ? 1 : 0, dq}', 'new double[]{x, j, v, ve[0], ve[1], 1, 1, dq}'),
    # least jumping (2026-12-22, -Dleastjump=true): the walks first, the jumps' order, coverage and its direction, room, the
    # routes and their checks, landings only, the detour rule per subsection
    ('Least jumping: jumps planned to landings a planned walk covers (then dropped by distance)',
     'if (LEASTJUMP && ph == 1 && ljD(cov, j) == 0)', 'if (false && ph == 1 && ljD(cov, j) == 0)'),
    ('Least jumping: no planned jump dropped by the walks\' and shorter jumps\' coverage',
     'if (ljD(cov, j) < u[0]) { best.remove(key);', 'if (false) { best.remove(key);'),
    ('Least jumping: planned jumps dropped at equal coverage (ties)',
     'if (ljD(cov, j) < u[0]) { best.remove(key);', 'if (ljD(cov, j) <= u[0]) { best.remove(key);'),
    ('Least jumping: planned jumps taken longest first',
     'js.sort((u, v) -> Long.compare(u[0], v[0]));', 'js.sort((u, v) -> Long.compare(v[0], u[0]));'),
    ('Least jumping: walks not kept apart from the jumps (one best crossing per fault)',
     'int bk = LEASTJUMP && candM[x][d][q/3] == 0 ? -1 - parent[j] : parent[j];', 'int bk = parent[j];'),
    ('Least jumping: no walk routes (each landing\'s own fault only)',
     'if (!LJHAS[j*2+e]) return true;', 'if (true) return true;'),
    ('Least jumping: the steps along a fault checked too (every subsection, not landings only)',
     '      if (nx >= 0 && inSubset[nx]) { pdir[len] = d; push(nx);', '      if (nx >= 0 && inSubset[nx] && detourOK(nx, 0, len)) { pdir[len] = d; push(nx);'),
    ('Least jumping: the detour rule per fault (any coverage on the fault counts)',
     'if (eb == 0 ? b <= g : g <= b) m = Math.min', 'if (true) m = Math.min'),
    ('Least jumping: coverage the wrong way from a landing',
     'if (eb == 0 ? b <= g : g <= b) m = Math.min', 'if (eb == 0 ? g <= b : b <= g) m = Math.min'),
    ('Least jumping: coverage skipped where an entry from as far back is cheaper only (direction ignored)',
     'if (e2 == eb && (x & 0x7FFFFFFFL) <= dm', 'if ((x & 0x7FFFFFFFL) <= dm'),
    ('Least jumping: no room needed for coverage',
     'if (!ljRoom(j, e)) return false;\n      ljPut(D, j, e, dm);', 'ljPut(D, j, e, dm);'),
    ('Least jumping: a planned walk covers where its direction fails the whole-rupture checks',
     'if (ok(b[3+e]) && b[5+e] == 1 && ljCover(cov, (int)b[0], d, j, e, 0)) sw[9]++;', 'if (ok(b[3+e]) && ljCover(cov, (int)b[0], d, j, e, 0)) sw[9]++;'),
    # (2026-12-22 pm) the routes, walked at plan time against the rupture: room, MINPER, the walks, each check, its sources,
    # the faults visited, the fault walked to the departure, the planned jump counted, the recursion, the landings with routes.
    # Not the running length: a walk's 3D distance never exceeds a subsection's length
    ('Least jumping: no room needed where a route lands',
     'if (ljRoom(b, eb)) ljPut(D, b, eb, dm);', 'ljPut(D, b, eb, dm);'),
    ('Least jumping: routes leave a fault after one subsection (MINPER ignored)',
     'if (c >= Math.min(MINPER, parentSize[x])) { int[] cx = cand[x][e];', 'if (true) { int[] cx = cand[x][e];'),
    ('Least jumping: routes cross where the traces come within 1 km (not the mapping tolerance)',
     'if (candM[x][e][q/3] == 0) w[k++] = q;', 'if (candM[x][e][q/3] <= 1000) w[k++] = q;'),
    ('Least jumping: routes without the stress test',
     ' || !passes(RUN[b][eb], len)) { sw[12]++; continue; }', ') { sw[12]++; continue; }'),
    ('Least jumping: routes\' stress test with the rupture alone as its sources (not the route so far)',
     '!passes(RUN[b][eb], len)) { sw[12]++;', '!passes(RUN[b][eb], ljLen0)) { sw[12]++;'),
    ('Least jumping: the touching rule still applied (deprecated under least jumping, 2026-12-22)',   # (2026-12-28: its line moved, !FROMSTART added)
     'if (NOINDIRECT && !LEASTJUMP && !FROMSTART) { int cur', 'if (NOINDIRECT && !FROMSTART) { int cur'),
    ('Least jumping: routes without the whole-rupture checks (turn, Kagan)',
     ' || globalFails(b, eb, len) != 0 || !detourOK(b, 0, ljLen0)', ' || !detourOK(b, 0, ljLen0)'),
    ('Least jumping: routes without the detour rule',
     ' || !detourOK(b, 0, ljLen0) || !passes(', ' || !passes('),
    ('Least jumping: routes through the rupture\'s faults',
     'if (visitedParent[parent[b]] || recL[b] == 0 || !RUNOK[b][eb]) continue;\n            sw[11]++;', 'if (recL[b] == 0 || !RUNOK[b][eb]) continue;\n            sw[11]++;'),
    ('Least jumping: a route may return to its faults after the first',
     'pdir[len] = eb; push(b); visitedParent[parent[b]] = true;', 'pdir[len] = eb; push(b);'),
    ('Least jumping: a route may return to its first fault',
     'push(j); visitedParent[parent[j]] = true;   // (the jump counted', 'push(j);   // (the jump counted'),
    ('Least jumping: routes from the fault\'s entry (its part to the departure not walked)',
     'for (int x = path[len-1]; x != dep; )', 'for (int x = dep; x != dep; )'),
    ('Least jumping: the planned jump not counted in its routes',
     ['cumM += dm; pdir[len] = e; push(j); visitedParent[parent[j]] = true;   // (the jump counted', 'visitedParent[parent[j]] = false; cumM -= dm; len = ljLen0;'],
     ['pdir[len] = e; push(j); visitedParent[parent[j]] = true;   // (the jump counted', 'visitedParent[parent[j]] = false; len = ljLen0;']),
    ('Least jumping: routes of one crossing',
     '            ljWalk(D, b, eb, dm);\n', ''),
    ('Least jumping: routes searched from every landing (no room needed at their first crossing)',
     'if (recL[b] > 0 && RUNOK[b][eb] && ljRoom(b, eb)) { LJHAS[j*2+e] = true; break; }', 'if (recL[b] > 0 && RUNOK[b][eb]) { LJHAS[j*2+e] = true; break; }'),
    # bends within the mapping error (2026-12-21, -Dbendtol=mapping): the tolerance, its two terms, the threshold, every boundary
    ('Bend tolerance: ignored (every turn charged)',
     'return BENDMAP && A <= BHALF[s] + BHALF[j] ? 0 : A;', 'return A;'),
    ('Bend tolerance: the departing subsection\'s term alone',
     'return BENDMAP && A <= BHALF[s] + BHALF[j] ? 0 : A;', 'return BENDMAP && A <= BHALF[s] ? 0 : A;'),
    ('Bend tolerance: subtracted from every turn (not a threshold)',
     'return BENDMAP && A <= BHALF[s] + BHALF[j] ? 0 : A;', 'return BENDMAP ? Math.max(0, A - BHALF[s] - BHALF[j]) : A;'),
    ('Bend tolerance: doubled (each of the four ends 150 m off)',
     'BHALF[i] = Math.toDegrees(Math.atan(TOL / norm(sub(Ex[i], Sx[i]))));', 'BHALF[i] = Math.toDegrees(Math.atan(2 * TOL / norm(sub(Ex[i], Sx[i]))));'),
    ('Bend tolerance: not at a switch',
     'expStep(s, dm, bendA(turn(s, d, j, e), s, j), je[5]);', 'expStep(s, dm, turn(s, d, j, e), je[5]);'),
    # (2026-12-28) along a fault in each walk: the walk with plans, and the walk from each start (its line since 2026-12-27)
    ('Bend tolerance: not along a fault (the walk with plans)',
     'if (PEMP) expStep(s, 0, bendA(turn(s, d, nx, d), s, nx), 0);', 'if (PEMP) expStep(s, 0, turn(s, d, nx, d), 0);'),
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
    ('Dip-slip cap: near.csv\'s distance alone (the exact one not read)',
     'd3 = x; exact++;', 'exact++;'),
    ('Dip-slip cap: the exact distance read only within sqrt 2 km over the cap (OpenSHA\'s quick estimates trusted)',
     'if (x != null) { d3 = x;', 'if (x != null && v * (grid - DSBAND) <= DSCAP) { d3 = x;'),
    # pruning at a P floor (2026-12-21, -Dpfloor): the cut, where it is made, and its count
    ('Pruning: at ten times the floor',
     'if (PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; return; }', 'if (PFLOOR > 0 && pAt[len-1] <= 10*PFLOOR) { pruned++; return; }'),
    ('Pruning: after the emit (a path at the floor still written)',
     ['if (PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; return; }', 'if (len >= 2 && clusterOK) emit();'],
     ['', 'if (len >= 2 && clusterOK) emit(); if (PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; return; }']),
    ('Pruning: the paths cut not counted',
     'if (PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; return; }', 'if (PFLOOR > 0 && pAt[len-1] <= PFLOOR) { return; }'),
    # the stress test's slip (2026-12-21, -Dslip=area): each model's sources by the average slip of a rupture of their area
    ('Slip: not applied (1 m)',
     'double D = KSLIP * Math.sqrt(aAt[ns-1]);', 'double D = 1;'),
    ('Slip: model 2 with model 1\'s slip (the whole rupture so far\'s area)',
     'double D = KSLIP * Math.sqrt(aAt[ns-1]);', 'double D = KSLIP * Math.sqrt(aAt[len-1]);'),
    ('Slip: proportional to the area, not its square root',
     'double D = KSLIP * Math.sqrt(aAt[ns-1]);', 'double D = KSLIP * aAt[ns-1];'),
    ('Slip: the last subsection\'s area alone',
     'double D = KSLIP * Math.sqrt(aAt[ns-1]);', 'double D = KSLIP * Math.sqrt(AREA[path[ns-1]]);'),
    ('Slip: the ranking per metre of slip (the test in MPa)',
     ['return needValue ? medianOf(sums(r, plen, T, S), T, S, pool) : Double.MAX_VALUE; }',
      'int L1 = sums(r, plen, T, S); return above(L1, T, S, pool, x); }'],
     ['return needValue ? medianOf(sums(r, plen, T, S), T, S, pool) / (SLIPAREA ? KSLIP * Math.sqrt(aAt[plen-1]) : 1) : Double.MAX_VALUE; }',
      'int L1 = sums(r, plen, T, S); return above(L1, T, S, pool, x * (SLIPAREA ? KSLIP * Math.sqrt(aAt[plen-1]) : 1)); }']),
    ('Coulomb: model 2 keeps the last subsection',
     'int L2 = sums(r, plen-1, T2, S2);\n      return gate(L2',
     'int L2 = sums(r, plen, T2, S2);\n      return gate(L2'),
    ('Coulomb: model 2 drops the first subsection, not the last',
     'int L2 = sums(r, plen-1, T2, S2);\n      return gate(L2',
     'int t0 = path[0]; path[0] = path[plen-1]; int L2 = sums(r, plen-1, T2, S2); path[0] = t0;\n      return gate(L2'),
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
     'int L1 = sums(r, plen, T, S); return above(L1, T, S, pool, x); }',
     'int L1 = sums(r, plen, T, S); return !above(L1, T, S, pool, x); }'),
    # (a mutant that makes a landing beat the best more often changes nothing: the full score is then computed and compared;
    # 'at or below, not above' survived as such on 2026-12-09. Only a stricter comparison can change the result.)
    ('Lazy best: model 1 must beat the best by 1e-3',
     'int L1 = sums(r, plen, T, S); return above(L1, T, S, pool, x); }',
     'int L1 = sums(r, plen, T, S); return above(L1, T, S, pool, x + 1e-3); }'),
    # model 1 alone ranks (2026-12-14, the user's choice): the ranking by min(model 1, model 2), as before, must be caught
    ('Ranking: by min(model 1, model 2) of the pooled median (under cff, as before 2026-12-14), not model 1 alone',
     'return needValue ? medianOf(sums(r, plen, T, S), T, S, pool) : Double.MAX_VALUE; }',
     'return needValue ? Math.min(medianOf(sums(r, plen, T, S), T, S, pool), medianOf(sums(r, plen-1, T2, S2), T2, S2, pool)) : Double.MAX_VALUE; }'),
    ('Lazy best: model 2 must beat the best too (as before 2026-12-14)',
     'int L1 = sums(r, plen, T, S); return above(L1, T, S, pool, x); }',
     'int L1 = sums(r, plen, T, S); if (!above(L1, T, S, pool, x)) return false;\n      int L2 = sums(r, plen-1, T2, S2); return above(L2, T2, S2, pool, x); }'),
    ('Lazy best: an undecided comparison decided by the test\'s own score, not the pooled median (as before 2026-12-14)',
     'if (sg != 0) return sg > 0; return medianOf(L, T, S, pool) > x; }',
     'if (sg != 0) return sg > 0; return scoreOf(L, T, S, pool) > x; }'),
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
    ('Coulomb: model 1 must exceed THR by 1e-3',
     'if (!(gate(L1, T, S, pool, false) >= THR)) return false;',
     'if (!(gate(L1, T, S, pool, true) > THR + 1e-3)) return false;'),
    ('Junction: departing edge index flipped',
     'junction.contains(((long)s*n+j)*4 + (d==0 ? 1 : 0)*2 + (e==0 ? 0 : 1))',
     'junction.contains(((long)s*n+j)*4 + (d==0 ? 0 : 1)*2 + (e==0 ? 0 : 1))'),
    ('Jump path: from the trailing edge of the departure',
     ': sub(trail(j,e), lead(s,d));',
     ': sub(trail(j,e), trail(s,d));'),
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
    ('MIN_PER_FAULT off by one in the plan',
     'if (cl >= Math.min(MINPER, parentSize[x]) && len > 1) {',
     'if (cl > Math.min(MINPER, parentSize[x]) && len > 1) {'),
    ('bestpair keeps the worst pair',   # (2026-12-28: its line moved, the key bk since least jumping)
     'if (b == null || v > b[2]) best.put(bk, new double[]{x, j, v,',
     'if (b == null || v < b[2]) best.put(bk, new double[]{x, j, v,'),
    ('Global direction check ignores the subsection\'s own direction',
     'if (sp*sj*(U[p][0]*U[j][0]+U[p][1]*U[j][1]+U[p][2]*U[j][2]) <= cl) m |= 2;',
     'if (sj*(U[p][0]*U[j][0]+U[p][1]*U[j][1]+U[p][2]*U[j][2]) <= cl) m |= 2;'),
    ('Global Kagan check off',
     'if (KP != null && KP[pidx[p]][pidx[j]] > MAXKAGAN) m |= 4; }',
     'if (KP != null && KP[pidx[p]][pidx[j]] > 180) m |= 4; }'),
    ('No indirect paths: the current fault not exempt',
     'if (pq != cur && tj[tpar[path[q]]]) { m |= 1; break; } } }',
     'if (tj[tpar[path[q]]]) { m |= 1; break; } } }'),
    ('Duplicates kept: hash of the path in order of travel',
     'int[] srt = Arrays.copyOf(path, len); Arrays.sort(srt);',
     'int[] srt = Arrays.copyOf(path, len);'),
    ('Growth along a fault skips the last subsection',
     'int nx = d==0 ? nextS[s] : prevS[s];\n      // relative P',
     'int nx = d==0 ? nextS[s] : prevS[s]; if (nx >= 0 && (d==0 ? nextS[nx] : prevS[nx]) < 0) nx = -1;\n      // relative P'),
    ('closest: farthest pair kept',
     'best.merge(key, cl[q+3], Math::min);',
     'best.merge(key, cl[q+3], Math::max);'),
    ('Cumulative jump: the bestpair plan ignores the remaining budget',
     "            if (!SELECTALL && over(x, candM[x][d][q/3])) continue;   // beyond the rupture's remaining jump budget\n",
     ''),
    # the jumps on the fault traces (2026-12-18): the candidates, the total jump (and so the detour rule) and the empirical P
    ('Jumps on the traces: the candidates\' jumps the 3D distance, 0 at a junction (as before 2026-12-18)',
     'm2.add(traceM(s, cl[q]));',
     'm2.add(cl[q+2] == 1 ? 0 : cl[q+3]);'),
    ('Jumps on the traces: a junction counted 0 although its traces are apart',
     'm2.add(traceM(s, cl[q]));',
     'm2.add(cl[q+2] == 1 ? 0 : traceM(s, cl[q]));'),
    ('Jumps on the traces: the candidate radius by the 3D distance',
     'if (traceM(i, j) > distM) {',
     'if (Math.round(Double.parseDouble(t[2])*1000) > distM) {'),
    ('Jumps on the traces: the candidate radius exclusive (< DIST)',
     'if (traceM(i, j) > distM) {',
     'if (traceM(i, j) >= distM) {'),
    ('Jumps on the traces: the distance not taken as 0 within the mapping tolerance',
     'int m = km <= TOL ? 0 : (int)Math.round(km*1000);',
     'int m = (int)Math.round(km*1000);'),
    ('Jumps on the traces: the distance truncated to the metre, not rounded',
     'int m = km <= TOL ? 0 : (int)Math.round(km*1000);',
     'int m = km <= TOL ? 0 : (int)(km*1000);'),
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
    ('No model 2 after one subsection: passes',
     'if (plen <= 1) return false;                               // no model 2 after one subsection: fails\n',
     'if (plen <= 1) return true;\n'),
    ('Cumulative jump: the running total not restored after a bestpair branch',
     'pHere * (je[4] / mx); }\n          visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; cumM -= dm; }',
     'pHere * (je[4] / mx); }\n          visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; }'),
    # (not a mutant: dropping the plan's per-entry budget check, 'if (!jn && lp + b[3] < LMIN) continue;', changes nothing
    # on this fault model. It matters only where a landing has both a junction entry and a non-junction one from the same
    # departure: one place in the whole 387k model, Jordan -> Hope: Conway, where the non-junction landing turns back off
    # the fault's end subsection and adds no rupture. Checked 2026-12-08; the check stays in Build as a guard.)


    # LANDING_RECEIVER 'minimum' (2026-12-08)
    ('Landing receivers: the run goes against the direction of travel',
     'x = e==0 ? nextS[x] : prevS[x]; if (x < 0 || !inSubset[x]) break; }', 'x = e==0 ? prevS[x] : nextS[x]; if (x < 0 || !inSubset[x]) break; }'),
    ('Landing receivers: one more than the minimum', 'int k = Math.min(MINPER, parentSize[j]);', 'int k = Math.min(MINPER+1, parentSize[j]);'),
    # (2026-12-14: on the cached sums, the path every test takes; accumulate, mutated here before, is now reached only with
    # -Dcachesums=false, since the stress limit's pooled median that called it was removed)
    ('Landing receivers: every receiver\'s sums written over the first\'s patches',
     'else { o = 0; for (int j : run) o += recvSums(j, ns, T, S, o); }',
     'else { o = 0; for (int j : run) o = Math.max(o, recvSums(j, ns, T, S, 0)); }'),
    ('Landing receivers: one score per landing (direction 0\'s for both)',
     'if (e == 1 && okE[0] && RUN[j][1] == RUN[j][0]) { ve[1] = ve[0]; continue; }', 'if (e == 1 && okE[0]) { ve[1] = ve[0]; continue; }'),
    ('Landing receivers: a landing ranked by its lower passing direction',
     'if (ok(ve[e]) && !(v >= ve[e])) v = ve[e];',
     'if (ok(ve[e]) && !(v <= ve[e])) v = ve[e];'),
    ('Landing receivers: the bestpair plan keeps a failing direction',
     'int e = cand_[q+1]; if (!ok(b[3+e])) continue;',
     'int e = cand_[q+1];'),
    ('Landing receivers: beststress keeps a failing direction',
     'if (!ok(b[2+e]) || over(s, dm)',
     'if (over(s, dm)'),
    ('Landing receivers: all and closest test the landing subsection alone',
     'if (!passes(RUN[j][e], len)) continue;',
     'if (!passes(new int[]{j}, len)) continue;'),

    # cff_01 (2026-12-10), its default code path: passFast (FASTC01; passBest, and muMedian, the -Dfastc01=false path, which
    # no case runs: a mutant there, e.g. clamping counted as unclamping in muMedian, survives, so none is listed since 2026-12-14)
    ('cff_01: no model 2 after one subsection: passes',
     'if (plen <= 1) return false;                               // no model 2 after one subsection: fails (cff_01, fast)',
     'if (plen <= 1) return true;'),
    ('cff_01: model 2 at friction 0 (no shared friction)',
     '        int b = side(c2[m], L2); if (b < 0) continue;\n        if ((a > 0 || tieMedian(L1, T, S, m, THR, false) >= THR) && (b > 0 || tieMedian(L2, T2, S2, m, THR, false) >= THR)) return true; }',
     '        int b = side(c2[0], L2); if (b < 0) continue;\n        if ((a > 0 || tieMedian(L1, T, S, m, THR, false) >= THR) && (b > 0 || tieMedian(L2, T2, S2, 0, THR, false) >= THR)) return true; }'),
    ('cff_01: a tie median taken as its upper middle value',
     'else if (u > lo) lo = u; }\n      return 0.5*(lo+hi); }',
     'else if (u > lo) lo = u; }\n      return hi; }'),
    # Left out (2026-12-11, both survived 51 cases and cannot change a result on real stress values): a tie median with
    # a value exactly equal to x put on the other side (needs a patch value == x at an even-count tie: at THR 0 a
    # receiver's patches are all exactly 0 or none are, and in the score search x is itself a median); the score search
    # ruling out frictions by model 1's count alone (more frictions tried, each still exact, so the same maximum, slower).
    # (The cff_01 score search itself was removed 2026-12-14: cff_01 now only passes or fails a landing.)

    # no detour (2026-12-14, part of NOINDIRECT; under bestpair): a landing refused when a fault left earlier had, in the plan
    # made on entering it, a crossing to the landing's fault shorter than the jumps taken from its departure
    ('Detour: the jump being taken left out of the jumps compared',
     'if (D != null && D < cumM - cumAt[q] + dm) return false; f++; }',
     'if (D != null && D < cumM - cumAt[q]) return false; f++; }'),
    ('Detour: only the first fault left checked',
     'if (D != null && D < cumM - cumAt[q] + dm) return false; f++; }',
     'if (D != null && D < cumM - cumAt[q] + dm) return false; f++; break; }'),
    ('Detour: the jumps counted from the rupture\'s start, not from the departure',
     'if (D != null && D < cumM - cumAt[q] + dm) return false; f++; }',
     'if (D != null && D < cumM + dm) return false; f++; }'),
    ('Detour: a fault left matched with the plan of the fault after it',
     'Long D = planDm.get(f).get(pj);',
     'Long D = (f+1 < planDm.size() ? planDm.get(f+1) : planDm.get(f)).get(pj);'),
    ('Detour: a fault\'s plan kept after the walk leaves it',   # (2026-12-28: its line moved, least jumping's ljDm popped beside it)
     'plans.pop(); planDm.remove(planDm.size()-1); ljDm.remove(ljDm.size()-1); }',
     'plans.pop(); ljDm.remove(ljDm.size()-1); }'),
    # (three more survived and are equivalent, 2026-12-14: no difference in sets or counts over the differential's
    # cases, 18 region settings searched, and the whole model at the notebook's 50 km settings. The detour rule not
    # applied when scoring a landing in the plan (a landing the rule refuses there is refused again when it is taken, and
    # a refused landing that outscored the taken one in the plan never wins: the rule refuses a fault's every crossing
    # from that departure alike); the crossing's longest planned direction, not its shortest, and a planned direction
    # counted that fails the whole-rupture checks (no fault in this model has two planned directions to one landing
    # fault at different distances with one of them takeable and the other not, within reach of the rule).)
    ('globalOK: touching looked up for the landing fault against itself',
     'boolean[] tj = TOUCH[tpar[j]];',
     'boolean[] tj = TOUCH[tpar[path[plen-1]]];'),
    ('cff_01: the friction grid stops one short of FRICTION_MAX',
     '      for (int m=0;m<NMU;m++) {\n        int a = side(c1[m], L1); if (a < 0) continue;',
     '      for (int m=0;m<NMU-1;m++) {\n        int a = side(c1[m], L1); if (a < 0) continue;'),
    ('cff_01: model 1 alone in pass/fail (no model 2)',
     '        int b = side(c2[m], L2); if (b < 0) continue;\n        if ((a > 0',
     '        int b = 1;\n        if ((a > 0'),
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

    ('cff_01: pass/fail decided at the first friction the counts do not rule out',
     '        if ((a > 0 || tieMedian(L1, T, S, m, THR, false) >= THR) && (b > 0 || tieMedian(L2, T2, S2, m, THR, false) >= THR)) return true; }\n      return false; }',
     '        return (a > 0 || tieMedian(L1, T, S, m, THR, false) >= THR) && (b > 0 || tieMedian(L2, T2, S2, m, THR, false) >= THR); }\n      return false; }'),
    # selectall (2026-12-10)
    ('selectall: the bestpair plan still skips landings beyond the budget left',
     'if (!SELECTALL && over(x, candM[x][d][q/3]))',
     'if (over(x, candM[x][d][q/3]))'),
    ('selectall: bestpair\'s chosen landing taken beyond the budget',
     'long dm = (long)je[2]; if (over(s, dm)) continue;', 'long dm = (long)je[2];'),
    # the ranking (2026-12-14, the user's choice): model 1's pooled dCFF median, whatever the stress test
    ("Ranking: by model 2's pooled median, not model 1's",
     'return needValue ? medianOf(sums(r, plen, T, S), T, S, pool) : Double.MAX_VALUE; }',
     'return needValue ? medianOf(sums(r, plen-1, T2, S2), T2, S2, pool) : Double.MAX_VALUE; }'),
    ('Ranking: under cff_01, by the patch median at friction 0, not the pooled median',
     'return needValue ? medianOf(sums(r, plen, T, S), T, S, pool) : Double.MAX_VALUE; }',
     'return needValue ? (RULE == 2 ? muMedian(sums(r, plen, T, S), T, S, 0) : medianOf(sums(r, plen, T, S), T, S, pool)) : Double.MAX_VALUE; }'),
    # relative Coulomb P (2026-12-14, in Build's walk; differential.py compares each rupture's P with the reference's, exactly)
    ('Relative P: continuing along the first fault section scored like any other step',
     '!scored || onFirst ? pHere',
     '!scored ? pHere'),
    ('Relative P: a failing continuation counted as 1, not 0',
     '(Double.isNaN(vc) ? 0 : pHere * (vc / mx))',
     '(Double.isNaN(vc) ? pHere : pHere * (vc / mx))'),
    ('Relative P: continuing left out of the best option',
     'if (ok(v)) { vc = v; mx = Math.max(mx, v); } } }',
     'if (ok(v)) { vc = v; } } }'),
    ('Relative P: the step\'s P the best over the taken (inverted)',
     'pHere * (je[4] / mx); }',
     'pHere * (mx / je[4]); }'),
    ('Relative P: a jump scored by its direction\'s test score, not model 1\'s pooled median',
     'b[5+e], b[2],',
     'b[5+e], b[3+e],'),
    ('Relative P: continuing scored by the sign test alone (no median)',
     'double v = test(RUN[nx][d], len, true);',
     'double v = test(RUN[nx][d], len, false);'),
    ('Relative P: the options compared include jumps to faults already in the rupture',
     'if (!visitedParent[parent[j]] && globalOK(j, e, len) && detourOK',
     'if (globalOK(j, e, len) && detourOK'),
    ('Relative P: the options compared include jumps the whole-rupture checks refuse',
     'if (!visitedParent[parent[j]] && globalOK(j, e, len) && detourOK',
     'if (!visitedParent[parent[j]] && detourOK'),
    ('Relative P: the options compared include jumps the detour rule refuses',
     '&& detourOK(j, (long)je[2], len) && !over(s, (long)je[2])) mx',
     '&& !over(s, (long)je[2])) mx'),
    ('Relative P: the options compared include jumps over the budget',
     '&& !over(s, (long)je[2])) mx',
     ') mx'),
    ('Relative P: steps scored before the fault has MIN_PER_FAULT subsections',
     'pHere > 0 && clusterOK && len >= 2',
     'pHere > 0 && len >= 2'),
    ('Relative P: a set\'s P the first path\'s, not the best',
     'if (q > p[i]) { p[i] = q;',
     'if (false) { p[i] = q;'),
    ('Relative P: a set\'s P its lowest path\'s',
     'if (q > p[i]) { p[i] = q;',
     'if (q < p[i]) { p[i] = q;'),
    ('Relative P: a set\'s P its stored (smallest total jump) path\'s',
     'if (q > p[i]) { p[i] = q; if (f != null) put(id[i], f); if (xv != null) putX(id[i], xv, xo); }\n      else if (q == p[i]) { if (f != null && larger(f, id[i])) put(id[i], f); if (xv != null && smallerX(xv, xo, id[i])) putX(id[i], xv, xo); }\n      if (x < v[i]) { v[i] = x; return 2; }',
     'if (x < v[i]) { v[i] = x; p[i] = q; if (f != null) put(id[i], f); if (xv != null) putX(id[i], xv, xo); return 2; }'),
    # the conserved probability (2026-12-15)
    ('Conserved P: the margin left out (every landing judged as if along the fault)',
     'return 1 - Math.exp(-S/(PM0[k] + PDSIG[k]*mg));',
     'return 1 - Math.exp(-S/PM0[k]);'),
    ('Conserved P: the margin from the receiver\'s P axis, not the departing subsection\'s',
     'double[] P = PA[s], nn = PN[j], u = PSV[j];',
     'double[] P = PA[j], nn = PN[s], u = PSV[s];'),
    ('Conserved P: the prestress along the T axis, not the P axis',
     'r2*(nu[0][0] - nu[1][0]), r2*(nu[0][1] - nu[1][1]), r2*(nu[0][2] - nu[1][2])',
     'r2*(nu[0][0] + nu[1][0]), r2*(nu[0][1] + nu[1][1]), r2*(nu[0][2] + nu[1][2])'),
    ('Conserved P: the margin\'s factor 2 left out',
     'return 1 + 2*(P[0]*nn[0]',
     'return 1 + (P[0]*nn[0]'),
    ('Conserved P: the slip from the departing subsection\'s area, not the rupture\'s so far',
     'double slip = slipOf(aAt[len-1]);',
     'double slip = slipOf(AREA[s]);'),
    ('Conserved P: the rupture\'s area without its first subsection',
     'aAt[len] = (len > 0 ? aAt[len-1] : 0) + AREA[x];',
     'aAt[len] = len > 0 ? aAt[len-1] + AREA[x] : 0;'),
    ('Conserved P: no stopping (the options share all of P)',
     'double go = 1 - prod;',
     'double go = 1;'),
    ('Conserved P: continuing on the first fault section not free',
     'double qc = !hasC ? 0 : (onFirst ? 1 :',
     'double qc = !hasC ? 0 : (false ? 1 :'),
    ('Conserved P: a fault landed on in both directions counted as two options',
     'if (dup) continue;',
     ''),
    ('Conserved P: the options share equally, not in proportion to q',
     'optF[q*PK+k] = sum > 0 ? go * optF[q*PK+k] / sum : 0; } }',
     'optF[q*PK+k] = sum > 0 ? go / (nOpt + (hasC ? 1 : 0)) : 0; } }'),
    ('Conserved P: with no landing option, a failing continuation off the first fault kept',
     'if (nOpt == 0) { fcK[k] = onFirst ? 1 : (Double.isNaN(vc) ? 0 : 1); continue; }',
     'if (nOpt == 0) { fcK[k] = 1; continue; }'),
    # parameter nodes (2026-12-15)
    ('Nodes: the weights ignored (the plain mean)',
     'm += PW[k]*x; }',
     'm += x / PK; }'),
    ('Nodes: the weights not normalised',
     'PW[k] = w[k] / sw;',
     'PW[k] = w[k];'),
    ('Nodes: every node with node 0\'s dsig',
     'PM0[k] + PDSIG[k]*mg',
     'PM0[k] + PDSIG[0]*mg'),
    ('Nodes: every node continuing with node 0\'s factor',
     'pK[from*PK+k] * f[fo+k];',
     'pK[from*PK+k] * f[fo];'),
    ('Nodes: a set\'s node values its first path\'s, not its best-mean path\'s',
     'if (q > p[i]) { p[i] = q; if (f != null) put(id[i], f); if (xv',
     'if (q > p[i]) { p[i] = q; if (xv'),
    ('Nodes: a jump\'s factor the first option\'s at every node',
     'else setP(len-1, len-2, of, qi*PK); }',
     'else setP(len-1, len-2, of, 0); }'),
    ('Conserved P: the options include landings over the budget',
     '|| over(s, (long)je[2])) continue;\n          boolean dup',
     ') continue;\n          boolean dup'),
    # the empirical probability (2026-12-16)
    ('Empirical P: a jump\'s strike-slip share the landing subsection\'s, not the departing one\'s',
     'if (PEMP) expStep(s, dm, bendA(turn(s, d, j, e), s, j), je[5]);',
     'if (PEMP) expStep(j, dm, bendA(turn(s, d, j, e), s, j), je[5]);'),
    ('Empirical P: the strike-slip share the dip-slip one (|sin| / (|cos| + |sin|))',
     'WSS[Integer.parseInt(t[0])] = WSHARE.equals("cos2") ? c*c : Math.abs(c) / (Math.abs(c) + Math.abs(Math.sin(r)));',
     'WSS[Integer.parseInt(t[0])] = WSHARE.equals("cos2") ? c*c : Math.abs(Math.sin(r)) / (Math.abs(c) + Math.abs(Math.sin(r)));'),
    ('Empirical P: the strike-slip share cos^2 whatever -Dwshare (2026-12-22)',
     'WSS[Integer.parseInt(t[0])] = WSHARE.equals("cos2") ? c*c : Math.abs(c) / (Math.abs(c) + Math.abs(Math.sin(r)));',
     'WSS[Integer.parseInt(t[0])] = c*c;'),
    ('Empirical P: the strike-slip share sin^2(rake) under cos2',
     'WSS[Integer.parseInt(t[0])] = WSHARE.equals("cos2") ? c*c :',
     'WSS[Integer.parseInt(t[0])] = WSHARE.equals("cos2") ? 1 - c*c :'),
    ('Empirical P: no bend charged along a fault',
     'if (PEMP) expStep(s, 0, bendA(turn(s, d, nx, d), s, nx), 0);',
     'if (PEMP) expStep(s, 0, 0, 0);'),
    ('Empirical P: the first fault section\'s bends free',
     'if (PEMP) expStep(s, 0, bendA(turn(s, d, nx, d), s, nx), 0);',
     'if (PEMP) expStep(s, 0, onFirst ? 0 : bendA(turn(s, d, nx, d), s, nx), 0);'),
    ('Empirical P: no turn charged on a jump',
     'if (PEMP) expStep(s, dm, bendA(turn(s, d, j, e), s, j), je[5]);',
     'if (PEMP) expStep(s, dm, 0, je[5]);'),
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
    ('Empirical P: no gap share (gaps charged as steps)',
     'if (PEMP) expStep(s, dm, bendA(turn(s, d, j, e), s, j), je[5]);',
     'if (PEMP) expStep(s, dm, bendA(turn(s, d, j, e), s, j), 0);'),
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
    ('Empirical P: the strike-slip bend exposure unweighted (X_BEND_SS = X_BEND)',
     'xAt[o+4] = xAt[b+4] + w * A;',
     'xAt[o+4] = xAt[b+4] + A;'),
    ('Empirical P: the dip-slip bend weights swapped (passing weighted EBC)',
     'b = m + Math.log(EBC * Math.exp(b - m) + (1 - EBC) * Math.exp(b2 - m));',
     'b = m + Math.log((1 - EBC) * Math.exp(b - m) + EBC * Math.exp(b2 - m));'),
    ('Empirical P: the passing branch read at X_BEND, not X_BEND_SS',
     'double b2 = lnf(2, x[o+4])',
     'double b2 = lnf(2, x[o+2])'),
    ('Empirical P: the exposures stored four per set (X_BEND_SS lost)',
     'LongMin seen = new LongMin(1<<seenLog2, PCONS ? PK : 1, PEMP ? NX : 0);',
     'LongMin seen = new LongMin(1<<seenLog2, PCONS ? PK : 1, PEMP ? NE : 0);'),
    ('Empirical P: the dip-slip bend weight read from the wrong argument after a posterior',
     'int ia = a[29].endsWith(".csv") ? 30 : 33;',
     'int ia = a[29].endsWith(".csv") ? 31 : 33;'),
    ('Empirical P: a set\'s exposures its first path\'s, not its best path\'s',
     'if (q > p[i]) { p[i] = q; if (f != null) put(id[i], f); if (xv != null) putX(id[i], xv, xo); }',
     'if (q > p[i]) { p[i] = q; if (f != null) put(id[i], f); }'),
    ('Ranking: a passing landing scored below THR taken as failing (cff_01, shear-or-unclamping)',
     'static boolean ok(double v) { return v > FAIL; }',
     'static boolean ok(double v) { return v >= THR; }'),
    # the running-length rule (2026-12-19): a jump no farther in 3D than the length since the rupture's last jump (RUNLEN 1,
    # that evening), or than its whole length so far (RUNLEN 2, that afternoon)
    ('Running length: the rule off',
     'return RUNLEN == 0 || cand3[s][d][q/3] <= (RUNLEN == 1 ? segAt[len-1] : lenAt[len-1]); }',
     'return true; }'),
    ('Running length: the departing subsection left out of the length',
     'return RUNLEN == 0 || cand3[s][d][q/3] <= (RUNLEN == 1 ? segAt[len-1] : lenAt[len-1]); }',
     'return RUNLEN == 0 || cand3[s][d][q/3] <= (RUNLEN == 1 ? segAt[len-1] : lenAt[len-1]) - LENM[path[len-1]]; }'),
    ('Running length: the landing subsection counted in the length',
     'return RUNLEN == 0 || cand3[s][d][q/3] <= (RUNLEN == 1 ? segAt[len-1] : lenAt[len-1]); }',
     'return RUNLEN == 0 || cand3[s][d][q/3] <= (RUNLEN == 1 ? segAt[len-1] : lenAt[len-1]) + LENM[cand[s][d][q]]; }'),
    ('Running length: the jump on the traces, not in 3D',
     'return RUNLEN == 0 || cand3[s][d][q/3] <= (RUNLEN == 1 ? segAt[len-1] : lenAt[len-1]); }',
     'return RUNLEN == 0 || candM[s][d][q/3] <= (RUNLEN == 1 ? segAt[len-1] : lenAt[len-1]); }'),
    ('Running length: the two rules swapped (since the last jump and the whole rupture)',
     'return RUNLEN == 0 || cand3[s][d][q/3] <= (RUNLEN == 1 ? segAt[len-1] : lenAt[len-1]); }',
     'return RUNLEN == 0 || cand3[s][d][q/3] <= (RUNLEN == 2 ? segAt[len-1] : lenAt[len-1]); }'),
    ('Running length (since the last jump): never restarted (the whole rupture\'s length)',
     'segAt[len] = (len > 0 && !(parent[x] != parent[path[len-1]] && cumM > cumAt[len-1]) ? segAt[len-1] : 0) + LENM[x];',
     'segAt[len] = (len > 0 ? segAt[len-1] : 0) + LENM[x];'),
    ('Running length (since the last jump): a junction (a jump within the mapping tolerance) restarts it too',
     'segAt[len] = (len > 0 && !(parent[x] != parent[path[len-1]] && cumM > cumAt[len-1]) ? segAt[len-1] : 0) + LENM[x];',
     'segAt[len] = (len > 0 && !(parent[x] != parent[path[len-1]]) ? segAt[len-1] : 0) + LENM[x];'),
    ('Running length (since the last jump): restarted without the landing subsection',
     'segAt[len] = (len > 0 && !(parent[x] != parent[path[len-1]] && cumM > cumAt[len-1]) ? segAt[len-1] : 0) + LENM[x];',
     'segAt[len] = len > 0 && !(parent[x] != parent[path[len-1]] && cumM > cumAt[len-1]) ? segAt[len-1] + LENM[x] : (len > 0 ? 0 : LENM[x]);'),
    ('Running length (whole rupture): the length on the current fault only',
     'lenAt[len] = (len > 0 ? lenAt[len-1] : 0) + LENM[x];',
     'lenAt[len] = (len > 0 && parent[path[len-1]] == parent[x] ? lenAt[len-1] : 0) + LENM[x];'),
    ('Running length: the bestpair plan measures every departure at the fault\'s entry',
     'if (!reachOK(x, d, q)) { sw[7]++;',
     'if (RUNLEN > 0 && cand3[x][d][q/3] > (RUNLEN == 1 ? segAt[len0-1] : lenAt[len0-1])) { sw[7]++;'),
    ('Running length: bestpair applies it after the plan\'s choice (an out-of-reach landing wins its fault, then is refused)',
     ['if (!reachOK(x, d, q)) { sw[7]++; sc.put(j, Double.NaN); continue; }',
      'long dm = (long)je[2]; if (over(s, dm)) continue; cumM += dm;'],
     ['',
      'long dm = (long)je[2]; if (over(s, dm)) continue; { boolean far = false; int[] c_ = cand[s][d]; for (int q=0;q<c_.length;q+=3) if (c_[q] == j && !reachOK(s, d, q)) far = true; if (far) continue; } cumM += dm;']),
    ('Running length: beststress without it',
     'if (!reachOK(s, d, q)) continue;   // RUNLEN (one distance per pair: j\'s other direction the same)',
     ''),
    ('Running length: closest and all without it',
     'if (!reachOK(s, d, q)) continue;   // RUNLEN\n',
     ''),
    ('Running length: lenkm read from the npatch column',
     'LENM[i] = (int)Math.round(Double.parseDouble(t[t.length-3])*1000);',
     'LENM[i] = (int)Math.round(Double.parseDouble(t[t.length-4])*1000);'),
    ('Running length: the candidates\' reach left at 15 km, not the budget',
     'DIST = CUMJUMP_M / 1000.0; }',
     '}'),
    # (2026-12-30) the writing search pruned at the floor (trace_or_3d): exact, as it sets no least and no most P; its cut
    # crossings, its cut walk, and the floor kept to it
    ('Pruning: the writing search queues crossings at or below the floor',
     'if ((fsPass == 2 || fsPass == 4) && PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; len--; cumM -= dm; continue; }', 'if (fsPass == 4 && PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; len--; cumM -= dm; continue; }'),
    ('Pruning: the writing search walks on past the floor',
     'if ((fsPass == 2 || fsPass == 4) && PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; break; }', 'if (fsPass == 4 && PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; break; }'),
    ('Pruning: the floor cuts the least searches\' walks too',
     'if ((fsPass == 2 || fsPass == 4) && PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; break; }', 'if (fsPass >= 0 && PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; break; }'),
    ('Pruning: the floor cuts the least searches\' crossings too',
     'if ((fsPass == 2 || fsPass == 4) && PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; len--; cumM -= dm; continue; }', 'if (fsPass >= 0 && PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; len--; cumM -= dm; continue; }'),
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
    ('Landings from a jump: a walk only within the tolerance on the traces',
     'boolean walk = JUMPLAND && (dm == 0 || (candX != null && candX[s][d][q/3] == 0));', 'boolean walk = JUMPLAND && dm == 0;'),
    ('Landings from a jump: a walk only within the tolerance both on the traces and in 3D',
     'boolean walk = JUMPLAND && (dm == 0 || (candX != null && candX[s][d][q/3] == 0));', 'boolean walk = JUMPLAND && dm == 0 && (candX == null || candX[s][d][q/3] == 0);'),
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

# the cases each mutant faces (a subset of differential.CASES chosen to reach every rule)
CASES = [c for c in D.CASES if c[0] in ('default', 'thr 0.01', 'kagan 60, thr 0.01', 'minper 1', 'closest', 'tol 1.0, thr 0.01',
                                         'edge midpoints', 'edge midpoints, turn 90, thr 0.01', 'maxpath 135',
                                         'maxpath 60, turn 100, thr 0.01', 'tol 1.0, maxpath 45, thr 0.01',
                                         'lower NI edge midpoints, empirical, posterior, selectall (dist 50, cumjump 50, kagan 90, thr 0)',
                                         'kaikoura edge midpoints, empirical, posterior, selectall (dist 100, cumjump 50, kagan 90, thr 0)',
                                         'empirical, pruned at 0.01',   # (2026-12-21) the pruning's
                                         'empirical, bends within the mapping error free',   # (2026-12-21) the bend tolerance's
                                         'empirical, dip-slip cap 5',   # (2026-12-21) the dip-slip cap's
                                         'empirical, dip-slip cap 22.85, dist 30, cumjump 30, thr 0.01', 'empirical, dip-slip cap 16.75, dist 30, cumjump 30, thr 0.01',
                                         'empirical, posterior, strike-slip share cos^2',   # (2026-12-22) the cos^2 share's
                                         # (2026-12-22) least jumping's
                                         'least jumping', 'conserved, least jumping', 'empirical, least jumping',
                                         'west coast empirical, posterior, least jumping, dip-slip cap 15, bends within the mapping error free (dist 21, cumjump 21, kagan 90, thr 0)',
                                         'west coast empirical, posterior, least jumping, minper 3 (dist 21, cumjump 21, kagan 90, thr 0)',
                                         'empirical, least jumping, minper 3, turn 110, thr 0.01', 'least jumping, no global checks',
                                         'lower NI empirical, posterior, least jumping (dist 21, cumjump 21, kagan 90, thr 0)',
                                         'kaikoura empirical, posterior, least jumping, dip-slip cap 15, bends within the mapping error free, pruned at 1e-4, selectall (dist 100, cumjump 50, kagan 90, thr 0)',
                                         'empirical, posterior, dip-slip cap 3, pruned at 0.01, bends within the mapping error free, minper 1, thr 0.01',
                                         'lower NI empirical, posterior, dip-slip cap 8 (dist 21, cumjump 21, kagan 90, thr 0)',
                                         'kaikoura empirical, posterior, dip-slip cap 15, bends within the mapping error free, pruned at 1e-4, selectall (dist 100, cumjump 50, kagan 90, thr 0)',
                                         'kaikoura empirical, posterior, bends within the mapping error free, pruned at 1e-4, selectall (dist 100, cumjump 50, kagan 90, thr 0)',
                                         'kaikoura empirical, posterior, pruned at 1e-4, selectall (dist 100, cumjump 50, kagan 90, thr 0)',
                                         'cumjump 5, thr 0.01', 'cumjump 5, closest, thr 0.01', 'cumjump 0.01, thr 0.01',
                                         'taper 0.8, thr 0.01', 'taper 0.8, closest, thr 0',
                                         'shear-or-unclamping, thr 0', 'shear-or-unclamping, thr 0.03',
                                         'shear-or-unclamping, thr 0.05, closest', 'closest, thr 0, minper 1',
                                         'minimum', 'minimum, thr 0.01', 'minimum, minper 3, thr 0.01', 'minimum, closest, thr 0.01',
                                         'minimum, beststress, thr 0.01', 'minimum, shear-or-unclamping, thr 0.03',
                                         'kaikoura minimum (dist 21, cumjump 21, taper 0.8, kagan 90, thr 0)', 'kaikoura minimum, thr 0.01',
                                         'kaikoura minimum, beststress, thr 0.01', 'kaikoura minimum, shear-or-unclamping, thr 0.03',
                                         'kaikoura minimum, shear-or-unclamping, thr 0',
                                         'cff_01, thr 0', 'cff_01, thr 0.03', 'cff_01, closest, thr 0', 'cff_01, minper 1, thr 0', 'cff_01, closest, minper 1, thr 0',
                                         'lower NI cff_01 (dist 21, cumjump 21, kagan 90, thr 0)',
                                         'kaikoura cff_01, selectall (dist 100, cumjump 50, thr 0)', 'kaikoura cff_01, selectall (dist 100, cumjump 50, thr 0.1)',
                                         'cff_01, beststress, thr 0.01', 'cff_01, selectall, dist 50, kagan 90, thr 0.1',
                                         'selectall, cumjump 5, thr 0.01', 'selectall, cumjump 1.5, thr 0.01',
                                         'selectall, cumjump 5, beststress, thr 0.01',
                                         'kaikoura notebook 2026-12-10 (selectall, dist 100, cumjump 50, shear-or-unclamping, thr 0)',
                                         'dist 30, thr 0.01', 'dist 30, closest, thr 0.01', 'dist 30, beststress, thr 0.01',
                                         'selectall, cumjump 12, dist 30, thr 0.01', 'selectall, beststress, cumjump 30, dist 30, thr 0.01',
                                         'lower NI cff_01, selectall (cumjump 30, dist 50, kagan 90, thr 0)',
                                         'kaikoura closest (dist 50, cumjump 50, shear-or-unclamping, thr 0)',
                                         'kaikoura beststress (dist 50, cumjump 50, shear-or-unclamping, thr 0)',
                                         'conserved', 'conserved, thr 0.01', 'conserved, minper 1, thr 0.01',
                                         'conserved, cumjump 5, kagan 90, thr 0.01', 'conserved, minimum, taper 0.8, thr 0',
                                         'lower NI conserved (dist 21, cumjump 21, taper 0.8, kagan 90, thr 0.01)',
                                         'kaikoura conserved (dist 21, cumjump 21, taper 0.8, kagan 90, thr 0)',
                                         'conserved, selectall, cumjump 5, thr 0.01',
                                         'kaikoura conserved, selectall (dist 21, cumjump 10, taper 0.8, kagan 90, thr 0)',
                                         'conserved, 4 nodes', 'conserved, 4 nodes, selectall, cumjump 5, thr 0.01',
                                         'lower NI conserved, 4 nodes (dist 21, cumjump 21, kagan 90, thr 0)',
                                         'kaikoura conserved, 4 nodes, selectall (dist 21, cumjump 10, kagan 90, thr 0)',
                                         'empirical', 'empirical, posterior', 'empirical, minper 1, thr 0.01',
                                         'empirical, selectall, cumjump 5, kagan 90, thr 0.01',
                                         'lower NI empirical, posterior (dist 21, cumjump 21, kagan 90, thr 0)',
                                         'kaikoura empirical, selectall (dist 21, cumjump 10, kagan 90, thr 0)',
                                         'kaikoura empirical, posterior, selectall (dist 100, cumjump 50, kagan 90, thr 0)',
                                         'lower NI empirical, posterior, selectall (dist 50, cumjump 50, kagan 90, thr 0)',
                                         'empirical, dip-slip bends 0.3 charged',
                                         'lower NI empirical, posterior, dip-slip bends 50/50 (dist 21, cumjump 21, kagan 90, thr 0)',
                                         'kaikoura empirical, posterior, dip-slip bends 50/50, selectall (dist 100, cumjump 50, kagan 90, thr 0)')
         or c[2].get('runlen') or c[2].get('slip') == 'area' or c[2].get('fromstart')]   # (2026-12-19) every running-length case; (2026-12-21) every slip case; (2026-12-27) every case of least jumping from each start (2026-12-28: trace or 3D too)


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
