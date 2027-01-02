"""Reference rupture builder (2026-12-07): the rules of rupture_builder.ipynb's first cell, implemented a second time in
Python, independently of Build.java, for differential testing on small regions (Wellington, lower North Island). Slow
(pure Python), exact: it reproduces Build.java's numbers to the last bit where the rules are the same, so that any
difference in the ruptures, or in the counters (emitted, jump tests, passed), is a difference in the rules as coded.

Where the rules leave an order open (ties between equal scores, which of two equal candidates a plan keeps), this follows
Build.java's documented order: candidates in near.csv's order, the first of equals kept.

    python reference_build.py WORK_DIR SUBSET OUT.json [--dist 15] [--thr 0.1] [--turn 135] [--connection bestpair]
        [--jump-points upper_edge_ends|edge_midpoints] [--maxpath DEG]
        [--minper 2] [--kagan 180] [--global 1] [--noindirect 1] [--tol 0.15] [--mumax 1.0]
        [--rule cff|shear_or_unclamping|cff_01] [--landing subsection|minimum]
        [--prob relative|conserved --areas AREAS.csv [--pm0 0.87] [--pdsig 8.75] [--pnodes NODES.csv]]
        [--prob empirical (--posterior POSTERIOR.csv | --plam LAM_SS LAM_DS LAM_BEND LAM_GAP) [--jumps-3d]]
        [--runlen [jump|total] --cumjump KM]   (the running-length rule, 2026-12-19: Build's distKm 'running_length', or
        'running_length_total' with total)

Writes OUT.json: the ruptures (each as its subsections in order of travel), and the counters.
"""
import argparse
import csv
import heapq
import json
import math
import os
import sys
import time

import numpy as np

from common import Work, read_csv_rows, angle, cff01_score, dc_axes, friction_weights, pooled_median, shear_unclamp_medians

sys.setrecursionlimit(100000)
PATH_P_TOL = 1e-6   # (2026-12-31) the stored path under the empirical P: within this of a set's highest P, relative (Build's
                    # P agrees with the reference's to it; differential.py)


class Plan(dict):
    """A fault's plan ('bestpair'): departure -> [(landing, direction, jump m, takeable)]. Under least jumping, cover:
    {subsection: the least jumping (metres) by which the plan's crossings and their walk routes reach it}."""


def kagan_axes(A, B):
    """Kagan angle (deg) between two double couples given by their T, P, B axes, as rows."""
    best = 180.0
    for sg in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)):
        tr = sum(sg[k] * float(B[k] @ A[k]) for k in range(3))
        best = min(best, math.degrees(math.acos(max(-1.0, min(1.0, (tr - 1) / 2)))))
    return best


class Reference:
    def __init__(self, work, subset, dist=15.0, thr=0.1, turn=135.0, connection='bestpair', minper=2, kagan=180.0,
                 glob=True, noindirect=True, tol=0.15, mumax=1.0, stiff=None, stiff_dir=None, cumjump=None, taper=None,
                 rule='cff', landing='subsection',
                 selectall=False, widths=None, width_mode='total', prob='relative', areas=None,
                 pm0=0.87, pdsig=8.75, pnodes=None, posterior=None, plam=None, jumps_on_traces=True, ds_bend_charged=1.0,
                 gaps_any_mechanism=True, runlen=False, jump_points='edge_midpoints', maxpath=None, slip='unit', pfloor=None,
                 bend_tol=None, ds_cap=None, ds_exact=None, w_share='component', leastjump=False, ds_cap_all=False,
                 land_room=False, ljdirect=False, plus_closest=False, from_start=False, fs_exact=None, budget_by='trace', fs_pool=False,
                 fs_pmax=False, walk_check='off', jump_land=False):
        W = self.W = Work(work, subset, stiff_dir)
        # the jump tests' points (2026-12-20, the user's rule; Build's -Djumppoints, the notebook's JUMP_POINTS):
        # 'upper_edge_ends', the jump vector from the departing subsection's leading upper-edge end (trace end; every upper
        # depth is 0) to the landing's trailing one, the directions along the upper edges, both vector tests skipped where
        # the two ends are within tol; 'edge_midpoints' (before), the edge midpoints at mid-depth, skipped at a junction
        # (edges within tol). maxpath: the largest angle between the jump vector and the pre-jump direction (Build's
        # -Dmaxpath; default 90 under 'upper_edge_ends', turn under 'edge_midpoints')
        if jump_points not in ('upper_edge_ends', 'edge_midpoints'):
            raise ValueError(f'jump_points {jump_points!r}: upper_edge_ends or edge_midpoints')
        self.jump_points = jump_points
        self.maxpath = (90.0 if jump_points == 'upper_edge_ends' else turn) if maxpath is None else float(maxpath)
        # the running-length rule (2026-12-19, the user's; Build's distKm 'running_length'): a jump's 3D distance (near.csv,
        # metres) may not exceed the length the rupture has travelled since its last jump (runlen 1 or True; revised that
        # evening): the summed lengths (geom.csv's lenkm, rounded to metres) of its subsections from the landing of its last
        # jump of more than tol on the traces (one the total counts: a junction within tol does not end the stretch) to the
        # departing one, included; from its start before its first such jump. runlen 2 (Build's 'running_length_total', that
        # afternoon): the rupture's whole length so far. A landing beyond it is not a candidate at that departure: left out
        # before 'bestpair' and 'beststress' choose. The candidates' reach (dist) is then the total budget (cumjump).
        self.runlen = int(runlen)
        if self.runlen not in (0, 1, 2):
            raise ValueError(f'runlen {runlen!r}: 0 (off), 1 (since the last jump) or 2 (the whole rupture)')
        if self.runlen == 1 and not jumps_on_traces:
            raise ValueError('the running-length rule since the last jump needs the jumps on the traces')
        if self.runlen:
            if not cumjump:
                raise ValueError('the running-length rule needs a total jump budget (cumjump): the candidates reach')
            dist = cumjump
            with open(os.path.join(work, 'geom.csv'), newline='') as f:
                rd = csv.reader(f)
                h = next(rd)
                k = h.index('lenkm')
                rows = [t for t in rd if t]
            self.lenm = [0] * W.n
            for t in rows:
                self.lenm[int(t[0])] = int(math.floor(float(t[k]) * 1000 + 0.5))   # as Build's Math.round
            if len(rows) != W.n:
                raise ValueError(f'geom.csv: {len(rows)} rows for {W.n} subsections')
        if rule not in ('cff', 'shear_or_unclamping', 'cff_01'):
            raise ValueError(f'rule {rule!r}: cff, shear_or_unclamping or cff_01 (cff_01_C removed 2026-12-14)')
        # 'cff_01' (2026-12-10): the median dCFF over the patches at the most favourable friction of the sweep, the same in
        # both models (common.cff01_score); scored on both models together, not one model at a time
        # the stress test (2026-12-08): 'cff' the pooled dCFF median >= thr; 'shear_or_unclamping' the larger of the median
        # shear and the median unclamping >= thr
        self.rule = rule
        # the jump limit: the total jump distance (cumjump). (JUMP_LIMIT 'stress', 2026-12-08, removed 2026-12-14.)
        # 'bestpair' and 'beststress' rank the landings that pass by model 1's pooled dCFF median (the 'cff' score, with the
        # taper if any), whatever the test (2026-12-14, the user's choice; score_dirs)
        # the landing's receivers (2026-12-08): 'subsection' the landing subsection alone; 'minimum' the first minper
        # subsections of the landing fault in the direction of travel (fewer where it, or the subset, ends), pooled. A
        # landing's score then depends on its direction: 'bestpair' and 'beststress' rank a landing by the higher of its
        # passing directions' scores, and keep only the directions that pass.
        if landing not in ('subsection', 'minimum'):
            raise ValueError(f'landing {landing!r}: subsection or minimum')
        self.landing = landing
        # selectall (Build's -Dselectall=true, 2026-12-09): 'bestpair' and 'beststress' choose each neighbouring fault's
        # landing among all candidates, the jump budget then applied to the one chosen (a larger budget keeps every
        # rupture of a smaller one: nested sets); off, landings beyond the budget left are not candidates
        self.selectall = bool(selectall)
        # the width rule (Build's args 26-27, 2026-12-11): widths, a csv of id,width_km,length_km (section_areas.write_widths).
        # width_mode 'total': after the walk, a rupture is removed when its smallest total jump (m) exceeds 1000 x its
        # length-weighted mean width (meanwidth_m); the walk's budget is capped at the widest subsection of the subset.
        # 'single': a jump may be no longer than the departure subsection's width, checked where the jump budget is.
        self.width_m = self.width_len = None
        if widths is not None:
            with open(widths) as f:
                f.readline()
                rows = [l.split(',') for l in f if l.strip()]
            self.width_m = [float(t[1]) * 1000 for t in rows]
            self.width_len = [float(t[2]) for t in rows]
        if width_mode not in ('total', 'single'):
            raise ValueError(f'width_mode {width_mode!r}: total or single')
        self.width_single = width_mode == 'single'
        # the jump distances (2026-12-18, Build's JUMP DISTANCES): jumps_on_traces, the candidates (within dist), the total
        # jump (cumjump) and the empirical P's jumps on the fault traces (trace_dist.csv's closest approach of the two
        # traces in map view, 0 within tol), the gap share from the trace ends; else (runs before 2026-12-18) all by
        # near.csv's 3D distance, a junction counting 0, the gap share at mid-depth. The width rule was retired with it.
        self.on_traces = bool(jumps_on_traces)
        if self.on_traces:
            if widths is not None:
                raise ValueError('the width rule was retired on 2026-12-18, when the jumps moved to the traces')
            self.tfirst, self.tlast = W.traces()
            self.tdist = W.trace_dists(tol)
        # strictly above the threshold passes (2026-12-11), as Build does it: one double above thr, so >= self.thr is > thr
        self.thr_in = thr
        self.thr, self.turn, self.connection, self.minper = math.nextafter(thr, math.inf), turn, connection, minper
        self.kagan, self.glob, self.noindirect = kagan, glob, noindirect
        # the most a rupture may jump in total, metres (the sum of its jumps' distances, jump_m); None: no limit
        self.capm = int(round(cumjump * 1000)) if cumjump else None
        if self.width_m is not None and not self.width_single:   # past the widest subsection no rupture can pass
            cap = math.floor(max(self.width_m[i] for i in range(W.n) if W.ins[i]))
            self.capm = cap if self.capm is None else min(self.capm, cap)
        self.nmu = int(round(mumax * 100)) + 1
        self.wt = friction_weights(self.nmu, taper)   # friction taper weights (None: plain median)
        self.stiff = stiff if stiff is not None else W.stiffness()
        self.touch = W.touching(tol)
        # least jumping (2026-12-22, the user's choice; Build's -Dleastjump): no landing on a subsection with more jumping
        # than another route would need to reach it (plan, lj_cover, detour_ok per subsection; landings only, not the steps
        # along a fault); part of no indirect paths, under 'bestpair'. Under it the touching rule is off (deprecated
        # 2026-12-22, the user's choice): elem_ok, whole_ok
        if leastjump and (not noindirect or connection != 'bestpair'):
            raise ValueError('leastjump: with noindirect, under bestpair')
        self.leastjump, self._ljr = bool(leastjump), {}
        # landing room (2026-12-22, the user's choice; Build's -Dlandroom, 'bestpair'): a plan chooses only landing
        # directions with room (lj_room; score_dirs, _plan_phase). Direct crossings (2026-12-22, the user's choice; Build's
        # -Dljdirect, under least jumping): the plan's coverage for the detour rule also takes every crossing that passes
        # in it, after the planned jumps (lj_direct)
        if land_room and connection != 'bestpair':
            raise ValueError('land_room: under bestpair')
        if ljdirect and not leastjump:
            raise ValueError('ljdirect: with leastjump')
        self.land_room, self.ljdirect = bool(land_room), bool(ljdirect)
        # plus closest (2026-12-23, the user's choice; Build's -Dplusclosest): a plan also keeps, per neighbouring fault, the closest
        # crossing that passes, beside bestpair's (_plan_phase, plan)
        if plus_closest and (connection != 'bestpair' or prob != 'empirical'):
            raise ValueError('plus_closest: under bestpair, with the empirical probability')
        self.plus_closest = bool(plus_closest)
        # least jumping from each start (2026-12-27, the user's choice for the benchmark: option D of
        # docs/PLANNING_ALTERNATIVES.md; Build's -Dfromstart with -Dfsorder=trace): no plans. From each start subsection and
        # direction, every crossing that passes the build's checks (the jump tests, turn and Kagan against the whole rupture,
        # the stress test, room on the landing, the budget, the dip-slip cap) is a candidate, and a landing is kept only
        # where no kept rupture from the same start reaches its subsection with less jumping (on the traces): by landing on
        # it, or by landing earlier on its fault section and walking on. Landings only; exact ties kept; the touching rule
        # and the detour rule off. A best-first search by the jumping so far (fs_search; exact, as the jumping never falls
        # along a route). The P floor: a path at or below it is not written but still followed (under 'trace_or_3d' by the
        # searches that set the leasts and the most P; the writing search cuts it and its extensions). (Build's parked orders
        # 'trace_3d' and 'trace_3d_length' are not implemented here: checked against a prototype, dev/trace_sys/proto_d.)
        # from_start: True or 'trace' (that order), or (2026-12-28, the user's) 'trace_or_3d' (Build's -Dfsorder=trace_or_3d,
        # with fs_exact, exact_all3.py's csv, -Dfsexact): a landing L kept where the route's total trace jump is at most the
        # least trace jump to L, or its total exact 3D jump (0 within tol) at most the least 3D jump to L, each least from
        # its own search ('trace', and the same by the 3D jump alone; a criterion counts only where its search reached L);
        # a third search writes (fs_search); or (2026-12-30, the user's) 'pareto' (Build's -Dfsorder=pareto, with fs_exact):
        # one search, best-first by P at the landing (ties: the smaller trace total, then 3D), a landing L refused where one
        # route followed before reaches L with at least its P, no more trace jump and no more 3D jump, better on one
        if from_start and (not noindirect or connection != 'bestpair' or prob != 'empirical'):
            raise ValueError('from_start: with noindirect, under bestpair, with the empirical probability')
        if from_start and (leastjump or ljdirect or plus_closest):
            raise ValueError('from_start replaces leastjump, ljdirect and plus_closest')
        self.from_start = bool(from_start)
        self.fs_order = None if not from_start else ('trace' if from_start is True else str(from_start))
        if self.fs_order not in (None, 'trace', 'trace_or_3d', 'pareto'):
            raise ValueError(f'from_start {from_start!r}: True, trace, trace_or_3d or pareto')
        if self.fs_order in ('trace_or_3d', 'pareto') and not fs_exact:
            raise ValueError(f'from_start {self.fs_order} needs fs_exact: the exact 3D distances of every near.csv pair (exact_all3.py)')
        self.fs_exact = fs_exact if self.fs_order in ('trace_or_3d', 'pareto') else None
        # the jump budget and the candidates' reach on the traces or in 3D (2026-12-29, the user's; Build's
        # -Dbudgetby=trace_or_3d, under from_start 'trace_or_3d'): a crossing refused only where the total jump would exceed
        # the budget both on the traces and in 3D (each jump its exact 3D distance from fs_exact, 0 within tol: the 3D
        # total of the 3D least jumping; fs_crossings, fits), and a landing a candidate within dist on the traces or in 3D
        # (fs_exact's exact distance, rounded to metres). 'trace': both on the traces alone
        if budget_by not in ('trace', 'trace_or_3d'):
            raise ValueError(f'budget_by {budget_by!r}: trace or trace_or_3d')
        if budget_by == 'trace_or_3d' and self.fs_order not in ('trace_or_3d', 'pareto'):
            raise ValueError("budget_by 'trace_or_3d': with from_start 'trace_or_3d' or 'pareto' (only there is the 3D jump tracked)")
        self.budget3d = budget_by == 'trace_or_3d'
        # pooled minima (2026-12-29, the user's; Build's -Dfspool): under 'trace_or_3d', each least over the routes either
        # search follows (the least trace jump to a subsection over both searches' routes, likewise the least 3D jump; each
        # search's drops still by its own total)
        if fs_pool and self.fs_order != 'trace_or_3d':
            raise ValueError("fs_pool: with from_start 'trace_or_3d' (the two searches it pools)")
        self.fs_pool = bool(fs_pool)
        # the most P (2026-12-30, the user's; Build's -Dfspmax), with fs_pool: a fourth search, best-first by P at the
        # landing, before the writing search; the writing search also keeps an arrival whose P is at least the most P at its
        # landing over the routes the trace, 3D and P searches follow (relative tolerance 1e-12)
        if fs_pmax and not self.fs_pool:
            raise ValueError("fs_pmax: with fs_pool (Build's -Dfspmax needs -Dfspool)")
        self.fs_pmax = bool(fs_pmax)
        # (2026-12-30, the user's; Build's -Dwalkcheck) every step along a fault section passes the turn and Kagan checks
        # against every subsection so far and the stress test on the next subsection's receivers: 'model1' (model 1 alone)
        # or 'both' (model 1 alone from a one-subsection rupture); 'off' the walk free
        if walk_check not in ('off', 'both', 'model1'):
            raise ValueError(f'walk_check {walk_check!r}: off, both or model1')
        if walk_check != 'off' and not from_start:
            raise ValueError('walk_check: with from_start')
        self.walk_check = walk_check
        # (2026-12-30, the user's: landings from a jump; Build's -Djumpland) a crossing within the tolerance on the traces
        # is a walk (2027-01-01, the user's: not one within it in 3D only, where faults meet at depth: a landing, its 3D
        # jump 0): followed at once, never compared, without landing room (its stress test the walk's under walk_check);
        # the leasts and the most P are then set along the start's own walk too
        if jump_land and not from_start:
            raise ValueError('jump_land: with from_start')
        self.jump_land = bool(jump_land)
        self._exm, self._tolm = None, math.floor(tol * 1000 + 0.5)
        if self.fs_exact:   # (2026-12-28) every near.csv pair's exact 3D distance, metres as Build rounds it (Math.round)
            with open(self.fs_exact) as fh:   # (csv and float(): each number parsed as Java's parseDouble does)
                rd = csv.reader(fh)
                if next(rd) != ['i', 'j', 'grid_km', 'exact_km']:
                    raise ValueError(f'{self.fs_exact}: the columns must be i, j, grid_km, exact_km')
                self._exm = {(min(int(r[0]), int(r[1])), max(int(r[0]), int(r[1]))): math.floor(float(r[3]) * 1000 + 0.5)
                             for r in rd if r}
        junction = self.junction = W.junctions(tol)
        kag = W.kagan_pairs() if kagan < 180 else {}
        self.counts = dict(emitted=0, tests=0, passed=0)
        if self.leastjump:
            self.counts.update(lj_walks=0, lj_covered=0, lj_dropped=0, lj_route_checked=0, lj_route_refused=0)
        if self.ljdirect:
            self.counts['lj_direct'] = 0
        if self.plus_closest:
            self.counts['closest_added'] = 0
        if self.fs_order == 'trace':
            self.counts.update(fs_arrivals=0, fs_dropped=0)
        elif self.fs_order == 'pareto':   # (2026-12-30) its arrivals, those refused
            self.counts.update(pa_arr=0, pa_drop=0)
        elif self.fs_order == 'trace_or_3d':   # each search's arrivals and drops; the writing search's kept by the trace, by 3D alone, dropped unreached
            self.counts.update(fs_arr_t=0, fs_drop_t=0, fs_arr_3=0, fs_drop_3=0, fs_arr_w=0, fs_drop_w=0, fs_drop_u=0,
                               fs_kept_t=0, fs_kept_3=0)
            if self.fs_pool:   # (2026-12-29) the leasts lowered by the other search's routes; those no route the writing search follows attains
                self.counts.update(fs_pool_t=0, fs_pool_x=0, fs_unb_t=0, fs_unb_x=0)
            if self.fs_pmax:   # (2026-12-30) the P search's arrivals and drops; the subsections where the other searches' routes
                # raised its most P; the writing search's arrivals kept by P alone; the most P it does not attain
                # (and the subsections where its routes lowered the trace or 3D least below both other searches')
                self.counts.update(pm_arr=0, pm_drop=0, pm_pool=0, pm_lt_t=0, pm_lt_x=0, pm_keptp=0, pm_unb=0)
        if self.walk_check != 'off':   # (2026-12-30) the walk check's steps, those stopped by the turn or Kagan checks, without receivers, by the stress test
            self.counts.update(wc_steps=0, wc_turn=0, wc_nostiff=0, wc_stress=0, wc_near=0)
            # (2026-12-31) a step along a fault section between subsections whose centroids lie within 1 km (half the
            # stiffness's 2 km patch: the patches overlap each other's centres) skips the stress test; s for the step s, s + 1
            self.wc_near_steps = {i for i in range(W.n) if W.next[i] >= 0 and float(np.linalg.norm(W.C[i] - W.C[i + 1])) < 1.0}
        if self.jump_land:   # (2026-12-30) the walks across junctions followed
            self.counts['jl_walks'] = 0
        # each subsection's unit direction (forward), for the checks against the whole rupture
        self.U = [(W.E[i] - W.S[i]) / math.sqrt(float((W.E[i] - W.S[i]) @ (W.E[i] - W.S[i]))) for i in range(W.n)]
        # Kagan angles between fault sections (each its first subsection's mechanism), stored as float32 as Build does
        self.KP = None
        if glob and kagan < 180:
            mech = W.mechanisms()
            first = {}
            for i in range(W.n):
                first.setdefault(W.parent[i], i)
            self.KP = {}
            ax = {p: dc_axes(*mech[i]) for p, i in first.items()}
            ps = sorted(ax)
            for a in ps:
                for b in ps:
                    if b >= a:
                        v = float(np.float32(kagan_axes(ax[a], ax[b])))
                        self.KP[(a, b)] = self.KP[(b, a)] = v
        # candidate landings: for each departure s and direction d, each (j, e) passing the jump tests
        if self.on_traces:   # near.csv's pairs (in its order) within dist on the traces, as Build's Math.round
            dist_m = int(math.floor(dist * 1000 + 0.5))
            nb = [[(j, dm) for j, dm in lst if self.tdist[(i, j)] <= dist_m
                   or (self.budget3d and self._exm[(min(i, j), max(i, j))] <= dist_m)]   # (2026-12-29: or in 3D)
                  for i, lst in enumerate(W.near(math.inf))]
        else:
            nb = W.near(dist)
        cand = {}
        upper = jump_points == 'upper_edge_ends'
        if upper:   # each subsection's upper-edge ends (the trace ends, z 0) and direction along it, forward
            tf, tl = W.traces()
            ufirst = [np.array([tf[i][0], tf[i][1], 0.0]) for i in range(W.n)]
            ulast = [np.array([tl[i][0], tl[i][1], 0.0]) for i in range(W.n)]
            uvec = [ulast[i] - ufirst[i] for i in range(W.n)]
        for s in range(W.n):
            for d in (0, 1):
                v = (uvec[s] if d == 0 else -uvec[s]) if upper else W.travel(s, d)
                lst = []
                for j, dm in nb[s]:
                    if not W.ins[j] or not W.ins[s]:
                        continue
                    if kagan < 180 and kag.get((s, j), 0.0) > kagan:
                        continue
                    for e in (0, 1):
                        if upper:   # from s's leading upper-edge end to j's trailing one; within tol, the path tests skipped
                            vj = uvec[j] if e == 0 else -uvec[j]
                            path = (ufirst[j] if e == 0 else ulast[j]) - (ulast[s] if d == 0 else ufirst[s])
                            at_junction = math.sqrt(float(path @ path)) <= tol
                        else:
                            vj = W.travel(j, e)
                            path = W.trail(j, e) - W.lead(s, d)
                            at_junction = (s, 1 if d == 0 else 0, j, 0 if e == 0 else 1) in junction
                        aD = angle(v, vj)
                        aE = 0.0 if at_junction else angle(v, path)
                        aF = 0.0 if at_junction else angle(path, vj)
                        if aE < self.maxpath and aD < turn and aF < 90:
                            lst.append((j, e, dm, self.jump_m(s, d, j, e, dm), at_junction))   # toward the total: on the traces, or 3D, 0 at a junction
                cand[(s, d)] = lst
        if connection == 'closest':      # per (departing fault, direction, landing fault): the closest pair(s)
            best = {}
            for (s, d), lst in cand.items():
                for j, e, dm, _, _ in lst:
                    k = (W.parent[s], d, W.parent[j])
                    best[k] = min(best.get(k, 10**12), dm)
            cand = {(s, d): [x for x in lst if x[2] == best[(W.parent[s], d, W.parent[x[0]])]]
                    for (s, d), lst in cand.items()}
        self.cand = {k: [(x[0], x[1]) for x in v] for k, v in cand.items()}
        self.candm = {k: [x[3] for x in v] for k, v in cand.items()}   # each entry's jump distance toward the total, metres (jump_m)
        self.candj = {k: [x[4] for x in v] for k, v in cand.items()}   # each entry at a junction?
        self.cand3 = {k: [x[2] for x in v] for k, v in cand.items()}   # each entry's 3D distance, metres (near.csv; the running-length rule)
        if self.fs_exact:   # (2026-12-28) trace_or_3d: each entry's exact 3D distance, metres, 0 within tol (jump3_m)
            self.candx = {(s, d): [self.jump3_m(s, j) for j, _ in v] for (s, d), v in self.cand.items()}
        self.jumpm = {(s, j): dm for s in range(W.n) for j, dm in nb[s]}      # every pair's jump distance, metres
        self.seen = set()
        self.out = []
        self.best = {}   # set of subsections -> (its smallest total jump, metres, and the paths that have it); Build stores one of those
        self.bestp = {}  # (2026-12-31) the empirical P: set of subsections -> (its highest P, {path: P} for its paths within
                         # PATH_P_TOL of it); Build stores one of those (it tabulates ln f, so near-ties may go either way)
        self.pmax = {}   # set of subsections -> its relative Coulomb P ('bestpair'): the highest over the paths that build it
        self.only = None   # pmax_of: the walk kept within these subsections
        self.only_run = None   # pmax_of: per fault, its subsections in them
        # the conserved probability (Build's args 28-31, 2026-12-15; 'bestpair'): at each step where a switch is allowed,
        # each option (continuing; each landing fault) has its own chance q = 1 - exp(-v slip / (M0 + dsig margin)), v its
        # score (model 1's pooled median, MPa per metre of slip), slip the average slip of the rupture so far (its area,
        # NZSHM22's scaling), margin how much less a compression along the departing subsection's P axis drives the landing
        # along its slip than it drives the departing subsection (phi 0, friction 0: the user's choice, 2026-12-15);
        # continuing on the first fault has q = 1, continuing that fails the stress test 0. The options
        # share 1 - prod(1 - q) in proportion to q; stopping takes the rest. With no landing option, continuing keeps P
        # (0 where it fails off the first fault), as the relative P does.
        # Parameter nodes (Build's arg 30 a csv, 2026-12-15): pnodes a csv of node,M0_MPa,dsig_MPa,weight (or a list of
        # (M0, dsig, weight)); a path carries one P per node (a tuple), its P their weighted mean (weights normalised to
        # sum 1); a set's P the highest mean over its paths, and its nodes' P that path's, as float32 log10 (at equal mean
        # the larger vector, node 0 first). Without pnodes, one node (pm0, pdsig) of weight 1.
        # the empirical probability (Build's arg 28 'empirical', 2026-12-16; 'bestpair'): each step (every subsection
        # boundary the path crosses, along its first fault too) adds to the path's exposures X_SS += w (1 - g) d,
        # X_DS += (1 - w) (1 - g) d, X_BEND += A (every mechanism's bends, 2026-12-17), X_GAP += g d (every mechanism's
        # gaps, 2026-12-19; gaps_any_mechanism False: the rule before, X_DS += (1 - w) d, X_GAP += w g d) (w the departing
        # subsection's strike-slip share, w_share, d the jump distance in km as the total counts it (jump_m: on the fault traces from
        # 2026-12-18, 0 within tol; before, 3D, 0 at a junction); 0 along a fault; A the turn between the directions of travel, degrees; g
        # the jump's gap share, 2026-12-17: cos^2 of the angle between the departing direction of travel and the jump path,
        # 0 from 90 deg: in map view from the leading trace end to the landing's trailing one (jumps_on_traces), or from
        # edge midpoint to edge midpoint at mid-depth, the candidate test's path (before 2026-12-18)); the
        # path's P is exp(-X_SS/LAM_SS - X_DS/LAM_DS - X_BEND/LAM_BEND - X_GAP/LAM_GAP) at plam, or with posterior (a csv
        # of param,lambda,weight, or a dict param -> (lambdas, weights)) its mean over the four independent posteriors, the
        # product of sum weight exp(-X/lambda) per length scale, here summed outright (Build tabulates ln f: within
        # 1e-7). A set's P the highest over its paths, and its exposures that path's (at equal P the smaller, X_SS first).
        # Three length scales (no lam_gap_km): the model from 2026-12-16 to 12-17, g = 0 and X_BEND += w A.
        # Dip-slip bends (2026-12-18 late, Build's arg after the length scales): a fifth exposure X_BEND_SS += w A, and with
        # ds_bend_charged c < 1 the bend factor f_BEND(X_BEND) is replaced by c f_BEND(X_BEND) + (1 - c) f_BEND(X_BEND_SS):
        # one choice for the whole model, dip-slip bends charged (weight c) or passing (1 - c), averaged as the posteriors.
        if prob not in ('relative', 'conserved', 'empirical'):
            raise ValueError(f'prob {prob!r}: relative, conserved or empirical')
        self.pcons = prob == 'conserved'
        self.pemp = prob == 'empirical'
        # pfloor (2026-12-21, Build's -Dpfloor): a path is neither emitted nor extended once its P is at or below it (the
        # empirical P only, which only falls along a path); counted in counts['pruned']
        self.pfloor = float(pfloor or 0)
        if self.pfloor and not (self.pemp and connection == 'bestpair'):
            raise ValueError('pfloor: only with the empirical probability (bestpair)')
        if self.pfloor:
            self.counts['pruned'] = 0
        # bend_tol (2026-12-21, Build's -Dbendtol): 'mapping', a turn within the mapping error not charged: A <= atan(tol /
        # L_s) + atan(tol / L_j), L a subsection's chord (its direction of travel), each term the angle a tol offset of one
        # end across it turns it; a larger turn charged whole. None: every turn charged
        if bend_tol not in (None, 'none', 'mapping'):
            raise ValueError(f"bend_tol {bend_tol!r}: None or 'mapping'")
        self.bend_half = None
        if bend_tol == 'mapping':
            if not (self.pemp and connection == 'bestpair'):
                raise ValueError("bend_tol 'mapping': only with the empirical probability (bestpair), which charges the turns")
            self.bend_half = [math.degrees(math.atan(tol / math.sqrt(float(v @ v)))) for v in (W.travel(s, 0) for s in range(len(W.parent)))]
        if self.pemp:
            if connection != 'bestpair':
                raise ValueError("the empirical probability needs connection 'bestpair'")
            self.epar = ('lam_ss_km', 'lam_ds_km', 'lam_bend_deg', 'lam_gap_km')
            if posterior is not None:
                if isinstance(posterior, str):
                    hdr, rows = read_csv_rows(posterior)
                    if hdr != ['param', 'lambda', 'weight']:
                        raise ValueError(f'{posterior}: the header must be param,lambda,weight')
                    post = {}
                    for t in rows:
                        post.setdefault(t[0], ([], []))
                        post[t[0]][0].append(float(t[1])); post[t[0]][1].append(float(t[2]))
                else:
                    post = posterior
                if set(post) == set(self.epar[:3]):   # a posterior from before 2026-12-17: gaps charged as steps
                    self.epar = self.epar[:3]
                elif set(post) != set(self.epar):
                    raise ValueError(f'posterior: params {sorted(post)}, not {sorted(self.epar)}')
                self.elam = [np.asarray(post[k][0], float) for k in self.epar]
                ew = [np.asarray(post[k][1], float) for k in self.epar]
                if any((l <= 0).any() or (w <= 0).any() for l, w in zip(self.elam, ew)):
                    raise ValueError('posterior: lambda and weight must be > 0')
                self.elw = [np.log(w / w.sum()) for w in ew]
                self.plam = None
            else:
                if plam is None or len(plam) not in (3, 4) or not all(x > 0 for x in plam):
                    raise ValueError('the empirical probability needs posterior or plam (four length scales > 0; three before 2026-12-17)')
                self.plam = tuple(float(x) for x in plam)
                self.epar = self.epar[:len(self.plam)]
            self.gaps = len(self.epar) == 4   # False: the model from 2026-12-16 to 12-17: gaps charged as steps, X_BEND += w A (dip-slip bends passing)
            if not 0.0 <= float(ds_bend_charged) <= 1.0:
                raise ValueError(f'ds_bend_charged {ds_bend_charged}: a weight in [0, 1]')
            self.ebc = float(ds_bend_charged)
            self.gap_all = bool(gaps_any_mechanism)
            self.lnf_cache = [{}, {}, {}, {}]
            # the strike-slip share w (2026-12-22, Build's -Dwshare): 'component' |cos| / (|cos| + |sin|) of the rake, the
            # slip vector's strike-slip component over the sum of its two; 'cos2' cos^2(rake), before
            if w_share not in ('component', 'cos2'):
                raise ValueError(f"w_share {w_share!r}: 'component' or 'cos2'")
            self.w_share = w_share
            self.wss = [None] * W.n
            for t in read_csv_rows(os.path.join(W.work, 'mech.csv'))[1]:
                r = math.radians(float(t[3])); c = math.cos(r)
                self.wss[int(t[0])] = c * c if w_share == 'cos2' else abs(c) / (abs(c) + abs(math.sin(r)))
            if any(x is None for x in self.wss):
                raise ValueError('mech.csv lacks a mechanism for some subsection')
        # the stress test's slip (2026-12-21, the user's request; Build's -Dslip, the notebook's STRESS_SLIP): 'unit' 1 m on
        # every source subsection; 'area' each model's sources by the average slip of a rupture of their area (areas: the
        # same csv as the conserved probability's), the receivers' sums scaled (common.receiver_sums), so the test's
        # threshold and the ranking are in MPa of that slip
        if slip not in ('unit', 'area'):
            raise ValueError(f"slip must be 'unit' or 'area': {slip}")
        self.slip_area = None
        if slip == 'area':
            if self.pcons:
                raise ValueError("slip 'area' with the conserved probability is not supported (its own slip would apply twice)")
            if areas is None:
                raise ValueError("slip 'area' needs the areas file (section_areas.write_areas)")
            with open(areas) as f:
                f.readline()
                self.slip_area = [float(l.split(',')[1]) for l in f if l.strip()]
            if len(self.slip_area) != W.n:
                raise ValueError(f'areas: {len(self.slip_area)} rows for {W.n} subsections')
        if self.pcons:
            if connection != 'bestpair':
                raise ValueError("the conserved probability needs connection 'bestpair'")
            if areas is None:
                raise ValueError('the conserved probability needs the areas file (section_areas.write_areas)')
            with open(areas) as f:
                f.readline()
                rows = [l.split(',') for l in f if l.strip()]
            self.area = [float(t[1]) for t in rows]
            if len(self.area) != W.n:
                raise ValueError(f'areas: {len(self.area)} rows for {W.n} subsections')
            if pnodes is None:
                nodes = [(pm0, pdsig, 1.0)]
            elif isinstance(pnodes, str):
                rows = read_csv_rows(pnodes)[1]
                if [int(t[0]) for t in rows] != list(range(len(rows))):
                    raise ValueError(f'{pnodes}: nodes out of order')
                nodes = [(float(t[1]), float(t[2]), float(t[3])) for t in rows]
            else:
                nodes = [tuple(map(float, x)) for x in pnodes]
            if not nodes or any(not (m > 0 and w > 0 and ds >= 0) for m, ds, w in nodes):
                raise ValueError('pnodes: M0 and the weight must be > 0, dsig >= 0')
            sw = 0.0
            for x in nodes:
                sw += x[2]
            self.pm0s = [x[0] for x in nodes]; self.pdsigs = [x[1] for x in nodes]; self.pw = [x[2] / sw for x in nodes]
            self.setup_prestress()
        # the dip-slip cap (2026-12-21, the user's option DS_MAX_3D_KM; Build's -Ddscap, -Ddscapexact; this rule
        # 2026-12-22): a jump's dip-slip part, (1 - w) of the closest 3D approach of its two subsections (near.csv's, or
        # ds_exact's exact one wherever it gives it and (1 - w) near.csv's is over the cap, required within (1 - w) sqrt 2
        # over it), steps and gaps alike, at most ds_cap km: the candidates over it left out before 'bestpair' chooses;
        # every other's q as without the cap.
        # ds_cap_all (2027-01-02, the user's test, CAP_STRIKE_SLIP; Build's -Ddscapall): the cap on every jump's whole
        # closest 3D approach, whatever the departing subsection's mechanism (strike-slip, dip-slip and oblique alike):
        # (1 - w) taken as 1.
        # self.nx: the exposures per rupture
        self.ds_cap = float(ds_cap or 0)
        self.ds_cap_all = bool(ds_cap_all)
        if self.ds_cap_all and not self.ds_cap:
            raise ValueError('ds_cap_all: only with ds_cap, the cap it applies to every jump')
        self.nx = 5
        if self.ds_cap:
            if not (self.ds_cap > 0 and math.isfinite(self.ds_cap)):
                raise ValueError(f'ds_cap {ds_cap!r}: a distance in km > 0 (None: off)')
            if not (self.pemp and connection == 'bestpair' and self.gaps and self.gap_all):
                raise ValueError("ds_cap: only with the empirical probability ('bestpair'; gaps charged lamGap whatever the mechanism)")
            if ds_exact is None:
                raise ValueError("ds_cap needs ds_exact: exact_dist3.py's exact 3D distances near the cap")
            hdr, rows = read_csv_rows(ds_exact)
            if hdr != ['i', 'j', 'grid_km', 'exact_km']:
                raise ValueError(f'{ds_exact}: the header must be i,j,grid_km,exact_km')
            ex = {}
            for t in rows:
                i, j, x = int(t[0]), int(t[1]), float(t[3])
                ex[(i, j)] = ex[(j, i)] = x
            band = math.sqrt(2)
            self.counts['dscap_left'] = self.counts['dscap_left90'] = 0
            for key in list(self.cand):
                s = key[0]
                v = 1.0 if self.ds_cap_all else 1 - self.wss[s]   # the departing subsection's dip-slip share (ds_cap_all: the whole jump)
                keep = []
                for q, ((j, e), d3m) in enumerate(zip(self.cand[key], self.cand3[key])):
                    grid = d3m / 1000.0
                    d3 = grid
                    if v * grid > self.ds_cap:
                        if (s, j) in ex:
                            d3 = ex[(s, j)]
                        elif v * (grid - band) <= self.ds_cap:
                            raise ValueError(f'{ds_exact} has no exact distance for subsections {s} and {j} (near.csv {grid} km)')
                    if v * d3 > self.ds_cap:
                        self.counts['dscap_left'] += 1
                        if self.wss[s] < 1e-12:
                            self.counts['dscap_left90'] += 1
                        continue
                    keep.append(q)
                for att in ('cand', 'candm', 'candj', 'cand3') + (('candx',) if self.fs_exact else ()):   # (candx: 2026-12-28)
                    lst = getattr(self, att)[key]
                    getattr(self, att)[key] = [lst[q] for q in keep]
        self.pbest = {}   # conserved, more than one node: set of subsections -> (its highest mean P, that path's float32 log10 P per node); empirical: (its P, that path's exposures)
        self.last_pnodes = None   # pmax_of: the nodes' log10 P of the path whose mean it returns (more than one node)
        self.last_pexp = None     # pmax_of, empirical: the exposures of the path whose P it returns

    # ---- the conserved probability (Build's setupPrestress, planeOf, margin, slipOf, qOf; same operations) ----
    @staticmethod
    def plane_of(strike, dip, rake):
        f, d, l = math.radians(strike), math.radians(dip), math.radians(rake)
        nn = [-math.sin(d) * math.sin(f), math.sin(d) * math.cos(f), -math.cos(d)]
        u = [math.cos(l) * math.cos(f) + math.sin(l) * math.cos(d) * math.sin(f),
             math.cos(l) * math.sin(f) - math.sin(l) * math.cos(d) * math.cos(f), -math.sin(l) * math.sin(d)]
        return nn, u

    def setup_prestress(self):
        """Per subsection: its normal, slip vector and P axis (n - u)/sqrt(2)."""
        n = self.W.n
        self.pa, self.pn, self.psv = [None] * n, [None] * n, [None] * n
        r2 = math.sqrt(0.5)
        for t in read_csv_rows(os.path.join(self.W.work, 'mech.csv'))[1]:
            i = int(t[0])
            nn, u = self.plane_of(float(t[1]), float(t[2]), float(t[3]))
            self.pn[i], self.psv[i] = nn, u
            self.pa[i] = [r2 * (nn[0] - u[0]), r2 * (nn[1] - u[1]), r2 * (nn[2] - u[2])]
        if any(x is None for x in self.pa):
            raise ValueError('mech.csv lacks a mechanism for some subsection')

    def margin(self, s, j):
        """1 + 2 (P.n)(P.u): P s's P axis, n and u j's normal and slip vector (0 for j's mechanism the same as s's)."""
        P, nn, u = self.pa[s], self.pn[j], self.psv[j]
        return 1 + 2 * (P[0] * nn[0] + P[1] * nn[1] + P[2] * nn[2]) * (P[0] * u[0] + P[1] * u[1] + P[2] * u[2])

    @staticmethod
    def slip_of(A):
        return math.pow(10, 1.5 * (math.log10(A) + 4.2) + 9.05) / (3e10 * A * 1e6)

    def q_of(self, v, slip, mg, k):
        S = v * slip
        if not S > 0:
            return 0.0
        return 1 - math.exp(-S / (self.pm0s[k] + self.pdsigs[k] * mg))

    def p_one(self):
        """A path's P at its first subsection: 1 (each node's, conserved); empirical: its exposures, (0, 0, 0, 0, 0)."""
        if self.pemp:
            return (0.0,) * self.nx
        return (1.0,) * len(self.pw) if self.pcons else 1.0

    # ---- the empirical probability (2026-12-16) ----
    def lnf(self, k, X):
        """ln of the mean over length scale k's posterior of exp(-X/lambda) (log-sum-exp); -X/lambda at plam."""
        if self.plam is not None:
            return -X / self.plam[k]
        c = self.lnf_cache[k]
        v = c.get(X)
        if v is None:
            a = self.elw[k] - X / self.elam[k]
            m = float(a.max())
            v = c[X] = m + math.log(float(np.exp(a - m).sum()))
        return v

    def p_exp(self, x):
        """A path's empirical P from its exposures (X_SS, X_DS, X_BEND, X_GAP, X_BEND_SS; four, a run's from before
        2026-12-18 late, give the charged model's P, as then)."""
        lb = self.lnf(2, x[2])
        if self.ebc < 1.0:
            if len(x) < 5:
                raise ValueError('the mixture of dip-slip bends needs X_BEND_SS (five exposures)')
            l2 = self.lnf(2, x[4]); m = max(lb, l2)
            lb = m + math.log(self.ebc * math.exp(lb - m) + (1.0 - self.ebc) * math.exp(l2 - m))
        return math.exp(sum(lb if k == 2 else self.lnf(k, x[k]) for k in range(len(self.epar))))

    def bend_a(self, A, s, j):
        """The turn the empirical P charges from s to j: 0 within the mapping error under bend_tol 'mapping' (2026-12-21)."""
        return 0.0 if self.bend_half is not None and A <= self.bend_half[s] + self.bend_half[j] else A

    def exp_step(self, x, s, dm, A, g=0.0):
        """The exposures after a step from s of dm metres (0 along a fault, at a junction), turning A degrees, gap share g."""
        dk, w = dm / 1000.0, self.wss[s]
        if self.gap_all:   # a gap charged LAM_GAP whatever the mechanism (2026-12-19), as Build: (1 - w) * (1 - g) * dk, g * dk
            xds, xgap = x[1] + (1 - w) * (1 - g) * dk, x[3] + g * dk
        else:              # before: dip-slip jumps LAM_DS whole, gaps only the strike-slip share's
            xds, xgap = x[1] + (1 - w) * dk, x[3] + w * g * dk
        return (x[0] + w * (1 - g) * dk, xds, x[2] + (A if self.gaps else w * A), xgap, x[4] + w * A)

    def gap_share(self, s, d, j, e):
        """A jump's gap share (2026-12-17): cos^2 of the angle between s's direction of travel and the jump path, 0 at 90
        deg or more: on the traces in map view (2026-12-18; s's trace first to last point, or back, and from its leading
        trace end to j's trailing one), or between the edge midpoints at mid-depth (before)."""
        if not self.gaps:
            return 0.0
        W = self.W
        if self.on_traces:
            ends = (self.tfirst, self.tlast)
            lead, back, land = ends[1 - d][s], ends[d][s], ends[e][j]
            v = (lead[0] - back[0], lead[1] - back[1]); p = (land[0] - lead[0], land[1] - lead[1])
            nv, np_ = math.hypot(*v), math.hypot(*p)
            if not (nv > 0 and np_ > 0):
                return 0.0
            c = (v[0] * p[0] + v[1] * p[1]) / (nv * np_)
            return c * c if c > 0 else 0.0
        a = angle(W.travel(s, d), W.trail(j, e) - W.lead(s, d))
        return math.cos(math.radians(a)) ** 2 if a < 90 else 0.0

    def jump_m(self, s, d, j, e, dm=None):
        """A jump's distance toward the total (and the empirical P's), metres: on the traces (2026-12-18; 0 within tol), or
        near.csv's 3D (dm, or jumpm's), 0 at a junction (before)."""
        if self.on_traces:
            return self.tdist[(s, j)]
        if (s, 1 if d == 0 else 0, j, 0 if e == 0 else 1) in self.junction:
            return 0
        return self.jumpm[(s, j)] if dm is None else dm

    def p_mean(self, pc):
        """A path's P: the relative P, the conserved nodes' weighted mean (Build's setP, in its order), or the empirical
        P from the exposures."""
        if self.pemp:
            return self.p_exp(pc)
        if not self.pcons:
            return pc
        m = 0.0
        for w, x in zip(self.pw, pc):
            m += w * x
        return m

    @staticmethod
    def log10f(x):
        """As Build writes a node's P: (float) Math.log10(x)."""
        return np.float32(-np.inf) if x == 0 else np.float32(math.log10(x))

    def conserved_shares(self, path, s, d, jl, vc):
        """The conserved probability at s: continuing's factor and {landing fault: factor}. jl: {landing fault: (its
        landing subsection, its score)} in the plan's order; vc: continuing's score (None where it fails)."""
        W = self.W
        A = 0.0
        for x in path:
            A += self.area[x]
        slip = self.slip_of(A)
        on_first = W.parent[s] == W.parent[path[0]]
        K = len(self.pw)
        if not jl:
            return (1.0 if on_first else (0.0 if vc is None else 1.0),) * K, {}
        nx = W.next[s] if d == 0 else W.prev[s]
        has_c = nx >= 0 and W.ins[nx]
        mg = {p: self.margin(s, j) for p, (j, v) in jl.items()}
        mgc = self.margin(s, nx) if has_c and not on_first and vc is not None else 0.0
        fc, fj = [], {p: [] for p in jl}
        for k in range(K):                                   # each parameter node
            qj = {p: self.q_of(v, slip, mg[p], k) for p, (j, v) in jl.items()}
            qc = 0.0 if not has_c else (1.0 if on_first else (0.0 if vc is None else self.q_of(vc, slip, mgc, k)))
            sm = qc if has_c else 0.0
            prod = 1 - qc if has_c else 1.0
            for q in qj.values():
                sm += q
                prod *= 1 - q
            go = 1 - prod
            fc.append(go * qc / sm if sm > 0 else 0.0)
            for p, q in qj.items():
                fj[p].append(go * q / sm if sm > 0 else 0.0)
        return tuple(fc), {p: tuple(v) for p, v in fj.items()}

    # ---- the rules at a switch ----
    def elem_ok(self, p, dp, j, e, cur):
        """whole_ok's checks of a landing on j (direction e) against one subsection p of the path (its direction dp), the
        path's last fault cur: no indirect paths, direction and Kagan."""
        par = self.W.parent
        if self.noindirect and not self.leastjump and not self.from_start and par[p] != cur and (par[p], par[j]) in self.touch:
            return False
        if not self.glob:
            return True
        if (1.0 if dp == 0 else -1.0) * (1.0 if e == 0 else -1.0) * float(self.U[p] @ self.U[j]) <= math.cos(math.radians(self.turn)):
            return False
        return self.KP is None or not self.KP[(par[p], par[j])] > self.kagan

    def whole_ok(self, path, dirs, j, e):
        """No indirect paths; direction and Kagan against every subsection so far."""
        par = self.W.parent
        if self.noindirect and not self.leastjump and not self.from_start:   # the touching rule (deprecated under least jumping, 2026-12-22; off from each start)
            cur = par[path[-1]]
            for p in path:
                if par[p] != cur and (par[p], par[j]) in self.touch:
                    return False
        if not self.glob:
            return True
        cl = math.cos(math.radians(self.turn))
        sj = 1.0 if e == 0 else -1.0
        for p, dp in zip(path, dirs):
            sp = 1.0 if dp == 0 else -1.0
            if sp * sj * float(self.U[p] @ self.U[j]) <= cl:
                return False
            if self.KP is not None and self.KP[(par[p], par[j])] > self.kagan:
                return False
        return True

    def plan_dm(self, plan):
        """A fault's plan as {landing fault: its crossing's jump distance toward the total, metres, the shortest of the
        planned directions that pass the whole-rupture checks}. Least jumping (2026-12-22): the plan's coverage,
        {subsection: metres}."""
        if self.leastjump:
            return plan.cover if plan else {}
        out = {}
        for lst in (plan or {}).values():
            for j, e, dm, takeable in lst:
                if takeable:
                    p = self.W.parent[j]
                    out[p] = min(out.get(p, dm), dm)
        return out

    def detour_ok(self, hist, cum, j, dm):
        """No detour (2026-12-14, part of no indirect paths; under 'bestpair'): hist, the faults left so far as (departure
        subsection, total jump before leaving, metres, the fault's plan as plan_dm gives it); cum, the total so far; dm,
        this jump (on the traces since 2026-12-18, 0 within the tolerance; before, 3D and 0 at a junction). False if a fault left had in its plan a crossing to j's fault shorter than the jumps
        taken from its departure to j, this one included."""
        if not self.noindirect or self.connection != 'bestpair' or self.from_start:
            return True
        pj = self.W.parent[j]
        for a, c0, pm in hist:
            D = pm.get(j if self.leastjump else pj)   # (least jumping: per subsection)
            if D is not None and D < cum - c0 + dm:
                return False
        return True

    # ---- least jumping (2026-12-22, the user's choice; Build's -Dleastjump) ----
    def lj_room(self, j, e):
        """Room on a landing: min(minper, its fault's size) subsections from j in direction e, in the subset."""
        W, x = self.W, j
        for _ in range(1, min(self.minper, W.psize[j])):
            x = W.next[x] if e == 0 else W.prev[x]
            if x < 0 or not W.ins[x]:
                return False
        return True

    def lj_has(self, j, e):
        """A landing on j in direction e with routes: a walk (no jump distance) leaves j's fault, after min(minper, size)
        subsections, for a landing with stiffness (run_ok) and room. Every route starts so (Build's LJHAS)."""
        r = self._ljr.get((j, e))
        if r is None:
            W, x, c, r = self.W, j, 1, False
            while not r and x >= 0 and W.ins[x]:
                if c >= min(self.minper, W.psize[x]):
                    r = any(dm == 0 and self.has_stiff(b) and self.run_ok(b, eb) and self.lj_room(b, eb)
                            for (b, eb), dm in zip(self.cand[(x, e)], self.candm[(x, e)]))
                x, c = (W.next[x] if e == 0 else W.prev[x]), c + 1
            self._ljr[(j, e)] = r
        return r

    def stress_passes(self, r, path):
        """The stress test of a landing with receivers r after path (both models), as score_dirs applies it."""
        if self.rule == 'cff':
            m1 = self.score(r, path)
            m2 = self.score(r, path[:-1]) if len(path) > 1 else -math.inf   # no model 2 after one subsection: fails
            return min(m1, m2) >= self.thr
        p = self.pair_score(r, path)
        return p is not None and p >= self.thr

    def to_dep(self, path, dirs, d, dep):
        """The rupture path (its last subsection the fault's entry), its fault walked on in direction d to dep."""
        W, p, ds, x = self.W, list(path), list(dirs), path[-1]
        while x != dep:
            x = W.next[x] if d == 0 else W.prev[x]
            p.append(x)
            ds.append(d)
        return p, ds

    def lj_walk(self, cover, j, e, dm, p, ds, visited, hist, cum):
        """The walk routes from a landing on j in direction e after the rupture p (directions ds; its fault walked to the
        landing's departure): j's fault walked from j in direction e, crossing onto other faults by walks (no jump
        distance), each walked on from its landing, after min(minper, size) subsections on a fault, onto a landing with
        stiffness (run_ok), no fault twice (the rupture's included), and checked as the build would check it against the
        rupture and the route so far: the running-length rule, whole_ok, the detour rule against the faults the rupture has
        left (the jump to j, dm, counted), and the stress test. Each landing reached with room covered at dm (2026-12-22; that morning, the routes were
        found once, with no stress test after their first crossing and nothing of the rupture but its faults)."""
        W = self.W

        def walk(y, ey, P, Pd, vis):
            x, c, P, Pd = y, 1, P + [y], Pd + [ey]
            while True:
                if c >= min(self.minper, W.psize[x]):
                    for (b, eb), mb, d3 in zip(self.cand[(x, ey)], self.candm[(x, ey)], self.cand3[(x, ey)]):
                        if mb != 0 or W.parent[b] in vis or not self.has_stiff(b) or not self.run_ok(b, eb):
                            continue
                        self.counts['lj_route_checked'] += 1
                        if not (self.reach_ok(P, d3) and self.whole_ok(P, Pd, b, eb) and self.detour_ok(hist, cum, b, dm)
                                and self.stress_passes(self.run_of(b, eb), P)):
                            self.counts['lj_route_refused'] += 1
                            continue
                        if self.lj_room(b, eb):
                            self.lj_put(cover, b, eb, dm)
                        walk(b, eb, P, Pd, vis | {W.parent[b]})
                nx = W.next[x] if ey == 0 else W.prev[x]
                if nx < 0 or not W.ins[nx]:
                    break
                x, c, P, Pd = nx, c + 1, P + [nx], Pd + [ey]
        walk(j, e, list(p), list(ds), set(visited) | {W.parent[j]})

    def lj_cover(self, cover, j, e, dm, visited, p, ds, hist, cum):
        """Add to cover the coverage of a landing on j in direction e at dm metres of jumping (j and every subsection beyond
        it, in direction e, to its fault's end), and its walk routes' (lj_walk; p, ds: the rupture, its fault walked to the
        landing's departure). False (nothing added) where the landing has no room."""
        if not self.lj_room(j, e):
            return False
        self.lj_put(cover, j, e, dm)
        if self.lj_has(j, e):
            self.lj_walk(cover, j, e, dm, p, ds, visited, hist, cum)
        return True

    def lj_put(self, cover, b, eb, dm):
        W, x = self.W, b
        while x >= 0 and W.ins[x]:
            if cover.get(x, math.inf) > dm:
                cover[x] = dm
            x = W.next[x] if eb == 0 else W.prev[x]

    def lj_accept(self, best, cover, d, visited, path, dirs, hist, cum):
        """The planned jumps (best's keys >= 0) by distance: each dropped where cover reaches its landing with less jumping;
        else its coverage added at its distance (ties: none dropped, the same in any order)."""
        js = []
        for key, (dep, j, _, ve, okd) in best.items():
            if key >= 0:
                js.append((next(m for (jj, _), m in zip(self.cand[(dep, d)], self.candm[(dep, d)]) if jj == j), key))
        for dm, key in sorted(js):
            dep, j, _, ve, okd = best[key]
            if cover.get(j, math.inf) < dm:
                del best[key]
                self.counts['lj_dropped'] += 1
                continue
            for e in (0, 1):
                if ve.get(e) is not None and e in okd:
                    self.lj_cover(cover, j, e, dm, visited, *self.to_dep(path, dirs, d, dep), hist, cum)

    def lj_direct(self, extras, best, cover, d, visited, path, dirs, hist, cum):
        """Direct crossings (Build's -Dljdirect): the crossings that pass in the plan (extras) and that it did not take (its
        departure and landing), by distance: each skipped where cover reaches its landing with less jumping; else its
        coverage, and its routes', added at its distance. After lj_accept, for the detour rule only."""
        taken = {(dep, j) for dep, j, *_ in best.values()}
        for dm, x, j, e in sorted(extras, key=lambda t: t[0]):
            if (x, j) in taken or cover.get(j, math.inf) < dm:
                continue
            if self.lj_cover(cover, j, e, dm, visited, *self.to_dep(path, dirs, d, x), hist, cum):
                self.counts['lj_direct'] += 1

    def entry_m(self, x, d, j, e):
        """The jump distance toward the total of the candidate entry (j, e) from x in direction d."""
        for (jj, ee), dm in zip(self.cand[(x, d)], self.candm[(x, d)]):
            if (jj, ee) == (j, e):
                return dm
        raise KeyError((x, d, j, e))

    def run_of(self, j, e):
        """The receivers scored for a landing on j continuing in direction e."""
        if self.landing == 'subsection':
            return (j,)
        W, k, r, x = self.W, min(self.minper, self.W.psize[j]), [], j
        while len(r) < k:
            r.append(x)
            x = W.next[x] if e == 0 else W.prev[x]
            if x < 0 or not W.ins[x]:
                break
        return tuple(r)

    def run_ok(self, j, e):
        return all(x in self.stiff for x in self.run_of(j, e))

    def score(self, j, sources):
        """One model's stress-test score on receiver j, or receivers j pooled (passes at >= thr): the pooled dCFF median
        ('cff'), or the larger of the median shear and the median unclamping ('shear_or_unclamping'); None if a receiver
        has no stiffness."""
        if self.rule == 'cff':
            return pooled_median(self.stiff, j, sources, self.nmu, self.wt, self.slip_area)
        r = shear_unclamp_medians(self.stiff, j, sources, self.slip_area)
        return None if r is None else max(r)

    def pair_score(self, r, path):
        """A landing's score with receivers r after path: min(model 1, model 2) ('cff', 'shear_or_unclamping'), or the
        cff_01 score; None if a receiver has no stiffness; -inf without a model 2 (fails)."""
        if self.rule == 'cff_01':
            return cff01_score(self.stiff, r, path, self.nmu, self.slip_area)
        m1 = self.score(r, path)
        if m1 is None:
            return None
        if len(path) <= 1:
            return -math.inf
        m2 = self.score(r, path[:-1])
        return None if m2 is None else min(m1, m2)

    def coulomb(self, path, j, e=0):
        """(model 1, model 2): scores of a landing on j in direction e from every subsection so far, and without the last."""
        r = self.run_of(j, e)
        m1 = self.score(r, path)
        m2 = self.score(r, path[:-1]) if len(path) > 1 else None
        return m1, m2

    def score_dirs(self, x, d, j, path, dirs, hist=(), cum=0, wok=None):
        """'bestpair' and 'beststress': {e: score} for a landing on j from x (direction d) in each direction with an entry,
        scored where its receivers have stiffness and it passes the whole-rupture checks; a direction failing those shares
        the other's score when their receivers are the same (always so under 'subsection'). The score, where the stress test
        passes (both models): model 1's pooled dCFF median (the 'cff' score), whatever the test (2026-12-14, the user's
        choice: model 2 only a check, and the 'cff' score ranks under 'cff_01' and 'shear_or_unclamping' too; before,
        min(model 1, model 2) of the test's own score); None where it fails. Then the landing's score: the highest of the
        directions that pass, or None; and the directions that pass the whole-rupture checks (the detour rule's crossings)."""
        has = {e for jj, e in self.cand[(x, d)] if jj == j}
        ok = {e for e in has if self.run_ok(j, e) and (not self.land_room or self.lj_room(j, e))   # (landing room)
              and (wok(j, e) if wok else self.whole_ok(path, dirs, j, e))
              and self.detour_ok(hist, cum, j, self.entry_m(x, d, j, e))}
        ve = {}
        for e in (0, 1):
            if e not in ok:
                continue
            if e == 1 and 0 in ok and self.run_of(j, 1) == self.run_of(j, 0):
                ve[1] = ve[0]
                continue
            r = self.run_of(j, e)
            if self.rule == 'cff':                 # the test's model 1 score is the ranking score
                m1 = self.score(r, path)
                m2 = self.score(r, path[:-1]) if len(path) > 1 else -math.inf   # no model 2 after one subsection: fails
                ve[e] = m1 if min(m1, m2) >= self.thr else None
            else:
                p = self.pair_score(r, path)
                ve[e] = pooled_median(self.stiff, r, path, self.nmu, self.wt, self.slip_area) if p is not None and p >= self.thr else None
        for e in (0, 1):
            if e in has and e not in ve and (1 - e) in ve and self.run_of(j, e) == self.run_of(j, 1 - e):
                ve[e] = ve[1 - e]
        v = None
        for e in (0, 1):
            if ve.get(e) is not None and (v is None or ve[e] > v):
                v = ve[e]
        return ve, v, ok

    def has_stiff(self, j):
        return j in self.stiff

    # ---- the walk ----
    def emit(self, path, cum=0, pc=0.0):
        self.counts['emitted'] += 1
        key = tuple(sorted(path))
        m = self.p_mean(pc)
        self.pmax[key] = max(self.pmax.get(key, m), m)
        if self.pcons and len(self.pw) > 1:
            f = tuple(self.log10f(x) for x in pc)
            b = self.pbest.get(key)
            if b is None or m > b[0] or (m == b[0] and f > b[1]):
                self.pbest[key] = (m, f)
        if self.pemp:
            b = self.pbest.get(key)
            if b is None or m > b[0] or (m == b[0] and tuple(pc) < b[1]):
                self.pbest[key] = (m, tuple(pc))
            t = tuple(int(x) for x in path); bp = self.bestp.get(key)
            if bp is None or m > bp[0]:
                near = {} if bp is None else {u: v for u, v in bp[1].items() if v >= m * (1 - PATH_P_TOL)}
                near[t] = m; self.bestp[key] = (m, near)
            elif m >= bp[0] * (1 - PATH_P_TOL):
                bp[1][t] = m
        c = cum   # Build keys a path by its total jump in metres
        if key not in self.seen:
            self.seen.add(key)
            self.out.append([int(x) for x in path])
            self.best[key] = (c, {tuple(int(x) for x in path)})
        else:
            b = self.best[key]
            if c < b[0]:
                self.best[key] = (c, {tuple(int(x) for x in path)})
            elif c == b[0]:
                b[1].add(tuple(int(x) for x in path))

    def run(self):
        W = self.W
        for s0 in range(W.n):
            if not W.ins[s0]:
                continue
            for d0 in (0, 1):
                if self.from_start:
                    self.fs_search(s0, d0)
                else:
                    self.explore([s0], [d0], {W.parent[s0]}, s0, d0, 1, None, 0, (), self.p_one())
        if self.width_m is not None and not self.width_single:   # the width rule 'total', on each complete rupture
            keep = [p for p in self.out if self.best[tuple(sorted(p))][0] <= self.meanwidth_m(p)]
            self.counts['width_removed'] = len(self.out) - len(keep)
            self.out = keep
        return self

    def pmax_of(self, subs):
        """The relative Coulomb P of the rupture made of the subsections subs ('bestpair'): the walk from each of them, in
        each direction, kept within subs (its plans and options still made against the whole fault model), and the highest
        P over the paths that build exactly subs; None if none does.
        Only paths that can build subs are walked (2026-12-14; exact: the steps' options and plans are still made against
        the whole fault model): a path covers each fault's run in subs from one end to the other before it leaves, so it
        starts at an end of a run, heading into it, lands on a fault only at an end of its run, heading into it
        (entry_ok), and jumps off a fault only once it has covered the run."""
        key = tuple(sorted(int(x) for x in subs))
        if self.from_start:
            return self.fs_pmax_of(key)
        saved = (self.seen, self.out, self.best, self.bestp, self.pmax, self.pbest, dict(self.counts))
        self.seen, self.out, self.best, self.bestp, self.pmax, self.pbest, self.only = set(), [], {}, {}, {}, {}, set(key)
        self.only_run = {}
        for x in key:
            self.only_run.setdefault(self.W.parent[x], set()).add(x)
        try:
            for s0 in key:
                for d0 in (0, 1):
                    if self.entry_ok(s0, d0):
                        self.explore([s0], [d0], {self.W.parent[s0]}, s0, d0, 1, None, 0, (), self.p_one())
            self.last_pnodes = self.pbest[key][1] if key in self.pbest and self.pcons else None
            self.last_pexp = self.pbest[key][1] if key in self.pbest and self.pemp else None
            return self.pmax.get(key)
        finally:
            self.seen, self.out, self.best, self.bestp, self.pmax, self.pbest, self.counts = saved
            self.only = self.only_run = None

    # ---- least jumping from each start (2026-12-27; Build's -Dfromstart, -Dfsorder=trace) ----
    def fs_crossings(self, path, dirs, vis, x, d, cum, pc, cum3=0):
        """Every crossing the rupture path (its last subsection x, direction d, where a switch is allowed) may take, as
        Build's fsCross: [(j, e, jump m on the traces, the exposures after it, the exact 3D jump m (trace_or_3d; else 0),
        a walk (jump_land: within the tolerance on the traces; 2027-01-01, not in 3D only))]. The stress test once per receivers at this
        departure (both directions share it where their receivers are the same), counted as Build counts it."""
        W, out, tested = self.W, [], {}
        cx = self.candx[(x, d)] if self.fs_exact else [0] * len(self.cand[(x, d)])
        for (j, e), dm, d3, x3 in zip(self.cand[(x, d)], self.candm[(x, d)], self.cand3[(x, d)], cx):
            wk = self.jump_land and dm == 0   # (2027-01-01, the user's: a contact in 3D only is a landing; before, a walk too)
            if W.parent[j] in vis or not self.run_ok(j, e) or (not wk and not self.lj_room(j, e)):
                continue
            if not self.fits(cum, dm, x, cum3 + x3 if self.budget3d else None) or not self.reach_ok(path, d3) \
                    or not self.whole_ok(path, dirs, j, e):
                continue
            r = self.run_of(j, e)
            ok = tested.get((r, wk))
            if ok is None:
                self.counts['tests'] += 1
                ok = tested[(r, wk)] = self.walk_stress(r, path) if wk and self.walk_check != 'off' else self.stress_passes(r, path)
            if not ok:
                continue
            self.counts['passed'] += 1
            pj = self.exp_step(pc, x, dm, self.bend_a(angle(W.travel(x, d), W.travel(j, e)), x, j),
                               self.gap_share(x, d, j, e) if dm > 0 else 0.0)
            out.append((j, e, dm, pj, x3, wk))
        return out

    def walk_stress(self, r, p):
        """(walk_check) The walk's stress test of receivers r after the rupture p: model 1, and under 'both' model 2 where
        there is one (from a one-subsection rupture model 1 alone)."""
        if self.rule != 'cff':
            return self.stress_passes(r, p)
        if self.score(r, p) < self.thr:
            return False
        if self.walk_check == 'model1' or len(p) <= 1:
            return True
        return self.score(r, p[:-1]) >= self.thr

    def walk_step_ok(self, p, ds, nx, d):
        """(walk_check) Does the step from the rupture p onto nx (direction d) pass the turn and Kagan checks against every
        subsection so far and the stress test on nx's receivers? Counted as Build counts it."""
        C = self.counts
        C['wc_steps'] += 1
        if not self.whole_ok(p, ds, nx, d):
            C['wc_turn'] += 1
            return False
        if not self.run_ok(nx, d):
            C['wc_nostiff'] += 1
            return False
        if min(p[-1], nx) in self.wc_near_steps:   # (2026-12-31) centroids within 1 km: no stress test
            C['wc_near'] += 1
            return True
        C['tests'] += 1
        if not self.walk_stress(self.run_of(nx, d), p):
            C['wc_stress'] += 1
            return False
        return True

    def fs_walk(self, path, dirs, pc):
        """The walk along path's last fault section from its last subsection: (path so far, directions, exposures, its
        subsections on this fault so far) at each subsection."""
        W = self.W
        p, ds, x, d, clen = list(path), list(dirs), path[-1], dirs[-1], 1
        while True:
            yield p, ds, pc, clen
            nx = W.next[x] if d == 0 else W.prev[x]
            if nx < 0 or not W.ins[nx]:
                return
            if self.walk_check != 'off' and not self.walk_step_ok(p, ds, nx, d):   # (walk_check: the step itself checked)
                return
            pc = self.exp_step(pc, x, 0, self.bend_a(angle(W.travel(x, d), W.travel(nx, d)), x, nx))
            p, ds, x, clen = p + [nx], ds + [d], nx, clen + 1

    def fs_search(self, s0, d0, routes=None):
        """The search from (s0, d0): each kept rupture emitted, or (routes, a dict) recorded there as
        {path: (P, total jump m, exposures)}. 'trace': best-first by the trace jump; an arrival at a landing L is dropped
        when a kept rupture from the start reached L with less (landing on it, or walking on to it after landing earlier
        on its fault section). 'trace_or_3d': that search, the same by the exact 3D jump alone, then the writing search,
        keeping an arrival at L whose trace jump is at most the first's least at L or whose 3D jump is at most the
        second's (each only where its search reached L); with fs_pool, each least the smaller of the two searches' (the
        least over the routes either follows); with fs_pmax (2026-12-30), before the writing search a fourth, best-first
        by P at the landing, and the writing search also keeps an arrival whose P is at least the most P at L over the
        routes the three searches follow; the P search's routes count toward the leasts too (each least over the routes
        the three searches follow)."""
        if self.fs_order in ('trace', 'pareto'):
            self._fs_pass(s0, d0, self.fs_order, routes)
            return
        mt, ox, pa = self._fs_pass(s0, d0, 'least_t', None)   # (ox: the trace search's least 3D jump at each subsection; pa: its most P)
        mx, ot, p3 = self._fs_pass(s0, d0, 'least_3', None)   # (ot: the 3D search's least trace jump)
        C = self.counts
        pm = None
        if self.fs_pmax:   # the most P: the trace and 3D searches' most P, the P search's, pooled
            pm = dict(pa)
            for x, v in p3.items():
                if v > pm.get(x, -1.0):
                    pm[x] = v
            qt, qx, pp = self._fs_pass(s0, d0, 'most_p', None)   # (qt, qx: the P search's least trace and 3D totals)
            C['pm_lt_t'] += sum(1 for x, v in qt.items() if v < min(mt.get(x, math.inf), ot.get(x, math.inf)))
            C['pm_lt_x'] += sum(1 for x, v in qx.items() if v < min(mx.get(x, math.inf), ox.get(x, math.inf)))
            for o, q in ((ot, qt), (ox, qx)):   # pooled into the leasts with the other searches' (below)
                for x, v in q.items():
                    if v < o.get(x, math.inf):
                        o[x] = v
            C['pm_pool'] += sum(1 for x, v in pm.items() if pp.get(x, -1.0) < v)
            for x, v in pp.items():
                if v > pm.get(x, -1.0):
                    pm[x] = v
        if self.fs_pool:   # pooled minima: each least lowered to the other search's
            for least, other, k in ((mt, ot, 'fs_pool_t'), (mx, ox, 'fs_pool_x')):
                for x, v in other.items():
                    if v < least.get(x, math.inf):
                        least[x] = v
                        C[k] += 1
        wt, w3, wp = self._fs_pass(s0, d0, 'write', routes, mt, mx, pm)
        if self.fs_pool:   # the leasts no route the writing search follows attains
            C['fs_unb_t'] += sum(1 for x, v in mt.items() if wt.get(x, math.inf) > v)
            C['fs_unb_x'] += sum(1 for x, v in mx.items() if w3.get(x, math.inf) > v)
        if self.fs_pmax:   # the most P no route the writing search follows attains
            C['pm_unb'] += sum(1 for x, v in pm.items() if wp.get(x, -1.0) < v * (1 - 1e-12))

    def _fs_pass(self, s0, d0, mode, routes, mt=None, mx=None, pm=None):
        """One search from (s0, d0) (fs_search): mode 'trace' (writes; counts fs_arrivals, fs_dropped), 'least_t' or
        'least_3' (writes nothing; returns each subsection's least trace or 3D jump over the kept ruptures reaching it,
        and with fs_pool the least of the other total), 'most_p' (2026-12-30, fs_pmax: writes nothing; best-first by P at
        the landing, an arrival dropped where a route followed before reached the landing with more P; returns its least
        trace and 3D totals, as the writing search does) or 'write' (against
        mt and mx, and with fs_pmax pm, the most P; with fs_pool returns its least trace and 3D totals). Returns (least,
        other, the most P at each subsection over the routes followed: fs_pmax's, else empty). Its heap is ordered by the
        mode's key; ties and the order within them change nothing (a drop needs a strictly smaller key, or more P, or a
        fixed bound)."""
        W, C = self.W, self.counts
        least, other, most = {}, {}, {}
        by3, byp = mode == 'least_3', mode == 'most_p'
        # heap entries: (the key, order, the trace jump so far, the 3D jump so far, path, directions, faults, exposures)
        heap, seq = [(0, 0, 0, 0, [s0], [d0], frozenset({W.parent[s0]}), self.p_one())], [1]

        def push(key, c, c3, p, ds, vis, pj):
            heapq.heappush(heap, (key, seq[0], c, c3, p, ds, vis, pj))
            seq[0] += 1

        def follow(path, dirs, pc, c, c3, vis, landed):
            self._fs_follow(mode, routes, path, dirs, pc, c, c3, vis, landed, least, other, most, push)
        while heap:
            _, _, c, c3, path, dirs, vis, pc = heapq.heappop(heap)
            if len(path) > 1:
                L = path[-1]
                if mode == 'trace':
                    C['fs_arrivals'] += 1
                    if least.get(L, math.inf) < c:
                        C['fs_dropped'] += 1
                        continue
                elif byp:
                    C['pm_arr'] += 1
                    if most.get(L, -1.0) > self.p_mean(pc):
                        C['pm_drop'] += 1
                        continue
                elif mode == 'pareto':   # (refused where one route followed before beats it: least[L], L's front)
                    C['pa_arr'] += 1
                    pv = self.p_mean(pc)
                    if any(a >= pv and b <= c and e <= c3 and (a > pv or b < c or e < c3) for a, b, e in least.get(L, ())):
                        C['pa_drop'] += 1
                        continue
                elif mode in ('least_t', 'least_3'):
                    C['fs_arr_t' if mode == 'least_t' else 'fs_arr_3'] += 1
                    if least.get(L, math.inf) < (c3 if by3 else c):
                        C['fs_drop_t' if mode == 'least_t' else 'fs_drop_3'] += 1
                        continue
                else:
                    C['fs_arr_w'] += 1
                    by_t, by_3 = L in mt and c <= mt[L], L in mx and c3 <= mx[L]
                    by_p = pm is not None and L in pm and self.p_mean(pc) >= pm[L] * (1 - 1e-12)
                    if not by_t and not by_3 and not by_p:
                        C['fs_drop_w'] += 1
                        if L not in mt and L not in mx and (pm is None or L not in pm):
                            C['fs_drop_u'] += 1
                        continue
                    C['fs_kept_t' if by_t else 'fs_kept_3' if by_3 else 'pm_keptp'] += 1
            follow(path, dirs, pc, c, c3, vis, len(path) > 1 or self.jump_land)
        return least, other, most

    def _fs_follow(self, mode, routes, path, dirs, pc, c, c3, vis, landed, least, other, most, push):
        """_fs_pass's walk from a kept arrival (or the start): each subsection's least jumping and most P (where landed:
        after a landing, or under jump_land anywhere), the rupture written, every crossing that passes queued by push, and
        (jump_land) each walk across a junction followed at once, after this departure's crossings, as a walk landed."""
        W = self.W
        by3, byp, bypa = mode == 'least_3', mode == 'most_p', mode == 'pareto'
        kv = c3 if by3 else c
        for p, ds, q, clen in self.fs_walk(path, dirs, pc):
            if mode in ('write', 'pareto') and self.pfloor and self.p_mean(q) <= self.pfloor:   # (2026-12-30) the floor, the writing
                self.counts['pruned'] += 1                                             # search: the path and the rest of the walk cut
                break
            x = p[-1]
            if landed and bypa:   # (pareto: this route on x's front, unless one there holds it; those it holds dropped)
                pv = self.p_mean(q)
                fr = least.setdefault(x, [])
                if not any(a >= pv and b <= c and e <= c3 for a, b, e in fr):
                    fr[:] = [(a, b, e) for a, b, e in fr if not (pv >= a and c <= b and c3 <= e)] + [(pv, c, c3)]
            elif landed and mode not in ('write', 'most_p') and least.get(x, math.inf) > kv:
                least[x] = kv
            if landed and self.fs_pool and mode != 'trace':   # (pooled minima: the other total too; the writing and P searches' both)
                if mode in ('write', 'most_p') and least.get(x, math.inf) > c:
                    least[x] = c
                ov = c if by3 else c3
                if other.get(x, math.inf) > ov:
                    other[x] = ov
            if landed and self.fs_pmax:   # (the most P: each search's here)
                pv = self.p_mean(q)
                if pv > most.get(x, -1.0):
                    most[x] = pv
            if clen >= min(self.minper, W.psize[x]):
                if len(p) >= 2 and mode in ('trace', 'write', 'pareto'):
                    if self.pfloor and self.p_mean(q) <= self.pfloor:   # the floor ('trace'): not written, still followed
                        self.counts['pruned'] += 1
                    elif routes is not None:
                        routes[tuple(int(v) for v in p)] = (self.p_mean(q), c, tuple(q))
                    else:
                        self.emit(p, c, q)
                walks = []
                for j, e, dm, pj, x3, wk in self.fs_crossings(p, ds, vis, x, ds[-1], c, q, c3):
                    if wk:   # (jump_land) a junction: a walk, followed once this departure's crossings are queued
                        walks.append((j, e, dm, pj, x3))
                        continue
                    if mode in ('write', 'pareto') and self.pfloor and self.p_mean(pj) <= self.pfloor:   # (the writing search, pareto: not queued)
                        self.counts['pruned'] += 1
                        continue
                    push((-self.p_mean(pj), c + dm, c3 + x3) if bypa else -self.p_mean(pj) if byp else c3 + x3 if by3 else c + dm, c + dm, c3 + x3, p + [j], ds + [e],
                         vis | {W.parent[j]}, pj)
                for j, e, dm, pj, x3 in walks:
                    self.counts['jl_walks'] += 1
                    self._fs_follow(mode, routes, p + [j], ds + [e], pj, c + dm, c3 + x3, vis | {W.parent[j]}, True,
                                    least, other, most, push)

    def fs_routes(self, s0, d0):
        """The ruptures written from (s0, d0) under least jumping from each start: {path: (P, total jump m, exposures)}
        (the counters left as they were)."""
        saved, routes = dict(self.counts), {}
        try:
            self.fs_search(s0, d0, routes)
        finally:
            self.counts = saved
        return routes

    def fs_pmax_of(self, key):
        """pmax_of under least jumping from each start: the highest P over the ruptures written that are made of exactly
        the subsections key (a path starts at an end of its first fault's run in them, heading into it), each search
        made against the whole fault model; None if none is."""
        self.only_run = {}
        for x in key:
            self.only_run.setdefault(self.W.parent[x], set()).add(x)
        best = None
        try:
            for s0 in key:
                for d0 in (0, 1):
                    if not self.entry_ok(s0, d0):
                        continue
                    for p, (pm, c, q) in self.fs_routes(s0, d0).items():
                        if tuple(sorted(p)) == key and (best is None or pm > best[0] or (pm == best[0] and q < best[1])):
                            best = (pm, q)
        finally:
            self.only_run = None
        self.last_pexp = best[1] if best else None
        self.last_pnodes = None
        return best[0] if best else None

    def entry_ok(self, j, e):
        """pmax_of: may a path build its subsections entering j's fault at j in direction e? Only at an end of the
        fault's run in them, heading into it (a one-subsection run: either way)."""
        back = self.W.prev[j] if e == 0 else self.W.next[j]
        return back < 0 or back not in self.only_run[self.W.parent[j]]

    def meanwidth_m(self, sub):
        """The length-weighted mean down-dip width (m) of a set of subsections, summed in increasing id order, as Build does."""
        lw = l = 0.0
        for x in sorted(int(v) for v in sub):
            lw += self.width_len[x] * self.width_m[x]
            l += self.width_len[x]
        return lw / l

    def jump3_m(self, s, j):
        """(2026-12-28) A jump's exact 3D distance (fs_exact's), metres, 0 within tol: its part of the 3D total."""
        m = self._exm[(min(s, j), max(s, j))]
        return 0 if m <= self._tolm else m

    def fits(self, cum, dm, s, cum3=None):
        """The jump budget and the width rule: may a jump of dm metres from subsection s be taken? cum3 (2026-12-29,
        budget_by 'trace_or_3d'): the 3D total with it, within the budget if the trace total is not."""
        if self.capm is not None and cum + dm > self.capm and not (cum3 is not None and cum3 <= self.capm):
            return False
        return self.width_m is None or not self.width_single or dm <= self.width_m[s]

    def reach_ok(self, path, d3):
        """The running-length rule: may a jump of 3D distance d3 metres leave the rupture path (its last subsection the
        departure)? Not farther than the rupture's along-strike length since its last jump of more than the mapping
        tolerance on the traces (runlen 1), or so far (runlen 2)."""
        if not self.runlen:
            return True
        k = 0
        if self.runlen == 1:   # the stretch starts at the landing of the last jump the total counts
            par = self.W.parent
            k = len(path) - 1
            while k > 0 and not (par[path[k]] != par[path[k - 1]] and self.tdist[(path[k - 1], path[k])] > 0):
                k -= 1
        return d3 <= sum(self.lenm[i] for i in path[k:])

    def plan(self, path, dirs, visited, s0, d, cum=0, hist=()):
        """'bestpair': on entering a fault at s0, for each neighbouring fault the departure point ahead and landing with
        the highest score among those that pass (score_dirs: model 1's, since 2026-12-14)."""
        W = self.W
        best = {}
        cur = W.parent[s0]
        # least jumping (2026-12-22): the walks first (phase 0), their coverage, then the jumps (phase 1)
        cover = {}
        extras = [] if self.ljdirect else None   # direct crossings: every crossing that passes, (dm, departure, landing, direction)
        closest = {} if self.plus_closest else None   # plus closest: per landing fault, (dm, best's entry)
        for ph in ((0, 1) if self.leastjump else (None,)):
            self._plan_phase(path, dirs, visited, s0, d, cum, hist, best, cur, ph, cover, extras, closest)
            if ph == 0:
                for dep, j, _, ve, okd in best.values():   # (phase 0: only walks)
                    for e in (0, 1):
                        if ve.get(e) is not None and e in okd and self.lj_cover(cover, j, e, 0, visited, *self.to_dep(path, dirs, d, dep), hist, cum):
                            self.counts['lj_walks'] += 1
        if closest is not None:   # a second planned jump where the closest is not bestpair's own
            for pj, (_, b) in closest.items():
                bb = best.get(pj)
                if bb is None or (bb[0], bb[1]) != (b[0], b[1]):
                    best[pj + (1 << 22)] = b
                    self.counts['closest_added'] += 1
        if self.leastjump:
            self.lj_accept(best, cover, d, visited, path, dirs, hist, cum)
            if extras is not None:
                self.lj_direct(extras, best, cover, d, visited, path, dirs, hist, cum)
        pl = Plan()
        pl.cover = cover
        for dep, j, _, ve, okd in best.values():
            for (jj, e), dm in zip(self.cand[(dep, d)], self.candm[(dep, d)]):
                if jj == j and ve.get(e) is not None:      # only the directions that pass; takeable: the whole-rupture checks too
                    pl.setdefault(dep, []).append((j, e, dm, e in okd))
        return pl

    def _plan_phase(self, path, dirs, visited, s0, d, cum, hist, best, cur, ph, cover, extras=None, closest=None):
        """plan's walk along the fault: ph None, every crossing; least jumping, 0 the walks, 1 the jumps (none to a landing
        a planned walk covers)."""
        W = self.W
        p, ds = list(path), list(dirs)
        x, cl = s0, 1
        memo = {}

        def wok(jj, ee):
            """whole_ok(p, ds, jj, ee), carried forward (2026-12-14): p only grows here, along this fault, and the checks are
            each subsection's own (elem_ok), so each subsection is checked once per landing, not again at every departure."""
            m = memo.get((jj, ee))
            if m is None:
                m = memo[(jj, ee)] = [0, True]
            if m[1]:
                for i in range(m[0], len(p)):
                    if not self.elem_ok(p[i], ds[i], jj, ee, cur):
                        m[1] = False
                        break
                m[0] = len(p)
            return m[1]
        while True:
            if cl >= min(self.minper, W.psize[x]) and len(p) > 1:
                scored, covd = set(), set()
                for (j, e), dm, d3 in zip(self.cand[(x, d)], self.candm[(x, d)], self.cand3[(x, d)]):
                    if W.parent[j] in visited or not self.has_stiff(j) or j in scored or j in covd:
                        continue
                    if ph is not None and (dm == 0) != (ph == 0):   # least jumping: a walk (no jump distance), or not
                        continue
                    if ph == 1 and cover.get(j) == 0:   # a landing a planned walk reaches: no jump to it
                        covd.add(j)
                        self.counts['lj_covered'] += 1
                        continue
                    if not self.reach_ok(p, d3):   # the running-length rule: not a candidate at this departure
                        continue
                    if not self.selectall and not self.fits(cum, dm, x):
                        continue
                    if not any(self.run_ok(jj, ee) and (not self.land_room or self.lj_room(jj, ee)) and wok(jj, ee) and self.detour_ok(hist, cum, jj, mm)
                               for (jj, ee), mm in zip(self.cand[(x, d)], self.candm[(x, d)]) if jj == j):
                        continue
                    scored.add(j)
                    self.counts['tests'] += 1
                    ve, v, okd = self.score_dirs(x, d, j, p, ds, hist, cum, wok)
                    if closest is not None and v is not None and not (self.leastjump and dm == 0):   # plus closest: the first at the least distance
                        c = closest.get(W.parent[j])
                        if c is None or dm < c[0]:
                            closest[W.parent[j]] = (dm, (x, j, v, ve, okd))
                    if extras is not None and v is not None:   # direct crossings: each direction that passes, whole-rupture checks too
                        extras.extend((dm, x, j, e) for e in (0, 1) if ve.get(e) is not None and e in okd)
                    if v is not None:
                        # least jumping (2026-12-22): a walk kept apart from the jumps to its fault
                        key = -1 - W.parent[j] if self.leastjump and dm == 0 else W.parent[j]
                        b = best.get(key)
                        if b is None or v > b[2]:
                            best[key] = (x, j, v, ve, okd)
            nx = W.next[x] if d == 0 else W.prev[x]
            if nx < 0 or not W.ins[nx]:
                break
            p.append(nx)
            ds.append(d)
            x = nx
            cl += 1

    def step_options(self, path, dirs, visited, s, d, plan, cum, hist):
        """The relative Coulomb probability's options at s (2026-12-14; 'bestpair', where a switch is allowed): {landing
        fault: its plan's score} for the jumps the walk takes from s, and continuing's score (the next subsection's model 1
        pooled median, where it passes the stress test; else None)."""
        W, jv, jl = self.W, {}, {}
        for j, e, dm, _ in plan.get(s, []):
            if W.parent[j] in visited or not self.whole_ok(path, dirs, j, e) or not self.detour_ok(hist, cum, j, dm) \
                    or not self.fits(cum, dm, s):
                continue
            jl.setdefault(W.parent[j], j)
            jv[W.parent[j]] = max(pooled_median(self.stiff, self.run_of(j, ee), path, self.nmu, self.wt, self.slip_area)
                                  for jj, ee, _, _ in plan[s] if jj == j)
        vc = None
        nx = W.next[s] if d == 0 else W.prev[s]
        if nx >= 0 and W.ins[nx] and self.run_ok(nx, d):
            r = self.run_of(nx, d)
            p = self.pair_score(r, path)
            if p is not None and p >= self.thr:
                vc = pooled_median(self.stiff, r, path, self.nmu, self.wt, self.slip_area)
        return jv, vc, {p: (j, jv[p]) for p, j in jl.items()}

    def explore(self, path, dirs, visited, s, d, clen, plan, cum, hist=(), pc=1.0):
        W = self.W
        if self.pfloor and self.p_mean(pc) <= self.pfloor:   # pfloor: this path and all its extensions (Build's explore)
            self.counts['pruned'] += 1
            return
        if self.connection == 'bestpair' and clen == 1:
            plan = self.plan(path, dirs, visited, s, d, cum, hist)
        ok = clen >= min(self.minper, W.psize[s])
        if len(path) >= 2 and ok:
            self.emit(path, cum, pc)
        nx = W.next[s] if d == 0 else W.prev[s]
        # relative P: where a switch is allowed (and the path's P is not already 0), the options here
        scored = self.connection == 'bestpair' and not self.pemp and self.p_mean(pc) > 0 and ok and len(path) >= 2
        if scored:
            jv, vc, jl = self.step_options(path, dirs, visited, s, d, plan, cum, hist)
            mx = max(list(jv.values()) + ([vc] if vc is not None else []), default=-math.inf)
            if self.pcons:
                fc, fj = self.conserved_shares(path, s, d, jl, vc)
        if nx >= 0 and W.ins[nx] and (self.only is None or nx in self.only):
            if self.pemp:
                pn = self.exp_step(pc, s, 0, self.bend_a(angle(W.travel(s, d), W.travel(nx, d)), s, nx))
            elif self.pcons:
                pn = tuple(p * f for p, f in zip(pc, fc)) if scored else pc
            else:
                pn = pc if not scored or W.parent[s] == W.parent[path[0]] else (0.0 if vc is None else pc * (vc / mx))
            self.explore(path + [nx], dirs + [d], visited, nx, d, clen + 1, plan, cum, hist, pn)
        if not ok:
            return
        jumps = []
        if self.connection == 'bestpair':
            for j, e, dm, _ in plan.get(s, []):
                if W.parent[j] in visited or not self.whole_ok(path, dirs, j, e) or not self.detour_ok(hist, cum, j, dm):
                    continue
                self.counts['passed'] += 1
                if not self.fits(cum, dm, s):   # (the plan's budget: under selectall, here)
                    continue
                jumps.append((j, e, dm))
        elif self.connection == 'beststress':
            bestJ, scored = {}, set()
            for (j, e), dm, d3 in zip(self.cand[(s, d)], self.candm[(s, d)], self.cand3[(s, d)]):
                if W.parent[j] in visited or not self.has_stiff(j) or j in scored:
                    continue
                if not self.selectall and not self.fits(cum, dm, s):
                    continue
                if not self.reach_ok(path, d3):
                    continue
                if not any(self.run_ok(jj, ee) and self.whole_ok(path, dirs, jj, ee) for jj, ee in self.cand[(s, d)] if jj == j):
                    continue
                scored.add(j)
                self.counts['tests'] += 1
                ve, v, _ = self.score_dirs(s, d, j, path, dirs, hist, cum)
                if v is not None:
                    b = bestJ.get(W.parent[j])
                    if b is None or v > b[1]:
                        bestJ[W.parent[j]] = (j, v, ve)
            for j, _, ve in bestJ.values():
                self.counts['passed'] += 1
                for (jj, e), dm in zip(self.cand[(s, d)], self.candm[(s, d)]):
                    if jj == j and ve.get(e) is not None and self.whole_ok(path, dirs, j, e):
                        if not self.fits(cum, dm, s):
                            continue
                        jumps.append((j, e, dm))
        else:                                          # 'closest' and 'all': every passing candidate
            for (j, e), dm, d3 in zip(self.cand[(s, d)], self.candm[(s, d)], self.cand3[(s, d)]):
                if W.parent[j] in visited or not self.run_ok(j, e):
                    continue
                if not self.fits(cum, dm, s):
                    continue
                if not self.reach_ok(path, d3):
                    continue
                if not self.whole_ok(path, dirs, j, e):
                    continue
                self.counts['tests'] += 1
                r = self.run_of(j, e)
                if self.rule == 'cff_01':
                    v = cff01_score(self.stiff, r, path, self.nmu, self.slip_area)
                    if v < self.thr:
                        continue
                else:
                    m1 = self.score(r, path)
                    if m1 < self.thr:
                        continue
                    m2 = self.score(r, path[:-1]) if len(path) > 1 else -math.inf   # no model 2 after one subsection: fails
                    if m2 < self.thr:
                        continue
                self.counts['passed'] += 1
                jumps.append((j, e, dm))
        for j, e, dm in jumps:
            if self.only is not None and (j not in self.only or clen < len(self.only_run[W.parent[s]]) or not self.entry_ok(j, e)):
                continue
            if self.pemp:
                pj = self.exp_step(pc, s, dm, self.bend_a(angle(W.travel(s, d), W.travel(j, e)), s, j), self.gap_share(s, d, j, e) if dm > 0 else 0.0)
            elif self.pcons:
                pj = tuple(p * f for p, f in zip(pc, fj[W.parent[j]])) if scored and W.parent[j] in fj else (0.0,) * len(self.pw)
            elif self.connection != 'bestpair' or not scored:
                pj = 0.0
            else:
                pj = pc * (jv[W.parent[j]] / mx)
            self.explore(path + [j], dirs + [e], visited | {W.parent[j]}, j, e, 1, plan, cum + dm,
                         hist + ((s, cum, self.plan_dm(plan)),), pj)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('work', help='the geometry cache folder'); ap.add_argument('subset'); ap.add_argument('out')
    ap.add_argument('--stiff', default=None, help='the stiffness cache folder (default: work)')
    ap.add_argument('--dist', type=float, default=15.0); ap.add_argument('--thr', type=float, default=0.1)
    ap.add_argument('--turn', type=float, default=135.0); ap.add_argument('--connection', default='bestpair')
    ap.add_argument('--minper', type=int, default=2); ap.add_argument('--kagan', type=float, default=180.0)
    ap.add_argument('--global', dest='glob', type=int, default=1); ap.add_argument('--noindirect', type=int, default=1)
    ap.add_argument('--tol', type=float, default=0.15); ap.add_argument('--mumax', type=float, default=1.0)
    ap.add_argument('--cumjump', type=float, default=None, help='the most a rupture may jump in total, km (default: no limit)')
    ap.add_argument('--taper', type=float, default=None, help='friction from which weights taper linearly to 0 at mumax (default: none)')
    ap.add_argument('--rule', default='cff', help="the stress test: cff (default), shear_or_unclamping or cff_01")
    ap.add_argument('--landing', default='subsection', help="the landing's receivers: subsection (default) or minimum")
    ap.add_argument('--selectall', type=int, default=0, help="1: Build's -Dselectall=true")
    ap.add_argument('--widths', default=None, help='the width rule: a csv of id,width_km (section_areas.write_widths)')
    ap.add_argument('--width-mode', default='total', help='the width rule: total (default) or single')
    ap.add_argument('--prob', default='relative', help="the probability: relative (default) or conserved (Build's arg 28)")
    ap.add_argument('--areas', default=None, help='conserved, or --slip area: a csv of id,area_km2 (section_areas.write_areas)')
    ap.add_argument('--pm0', type=float, default=0.87); ap.add_argument('--pdsig', type=float, default=8.75)
    ap.add_argument('--pnodes', default=None, help='conserved: a csv of node,M0_MPa,dsig_MPa,weight (in place of --pm0, --pdsig)')
    ap.add_argument('--posterior', default=None, help='empirical: a csv of param,lambda,weight (empirical_posterior.py)')
    ap.add_argument('--plam', type=float, nargs=4, default=None, help='empirical: LAM_SS km, LAM_DS km, LAM_BEND deg, LAM_GAP km (in place of --posterior)')
    ap.add_argument('--jumps-3d', action='store_true', help='empirical: jumps by the 3D distance, the gap share at mid-depth (the model before 2026-12-18)')
    ap.add_argument('--ds-bend-charged', type=float, default=1.0, help="empirical: the weight on dip-slip bends charged (Build's arg after the length scales; 1 by default)")
    ap.add_argument('--runlen', nargs='?', const='jump', default=None, choices=('jump', 'total'),
                    help="the running-length rule: jump (the default; Build's distKm 'running_length'), the length since the last "
                         "jump; total ('running_length_total'), the whole rupture's; needs --cumjump, the candidates' reach in place of --dist")
    ap.add_argument('--gaps-strike-slip-only', action='store_true', help='empirical: the rule before 2026-12-19 (a dip-slip jump charged LAM_DS whole, gap or step)')
    ap.add_argument('--jump-points', default='edge_midpoints', choices=('upper_edge_ends', 'edge_midpoints'),
                    help="the jump tests' points (Build's -Djumppoints; 2026-12-20): upper_edge_ends (the notebook's) or edge_midpoints (before)")
    ap.add_argument('--slip', default='unit', choices=('unit', 'area'),
                    help="the stress test's slip (Build's -Dslip; 2026-12-21): unit (1 m) or area (each model's sources by the average slip of a rupture of their area; needs --areas)")
    ap.add_argument('--bend-tol', default=None, choices=('mapping',), help="empirical: mapping, a turn within the mapping error not charged (Build's -Dbendtol; 2026-12-21)")
    ap.add_argument('--maxpath', type=float, default=None, help="the largest angle between the jump vector and the pre-jump direction (Build's -Dmaxpath; default 90 under upper_edge_ends, --turn under edge_midpoints)")
    ap.add_argument('--ds-cap', type=float, default=None, help="empirical: the dip-slip cap, km (Build's -Ddscap; this rule 2026-12-22): a jump's dip-slip part, (1 - w) times its closest 3D approach, at most this; candidates over it left out")
    ap.add_argument('--w-share', default='component', choices=('component', 'cos2'), help="empirical: the strike-slip share w of the rake (Build's -Dwshare; 2026-12-22): component, |cos| / (|cos| + |sin|); cos2 (before)")
    ap.add_argument('--ds-exact', default=None, help="--ds-cap: exact_dist3.py's csv of exact 3D distances where near.csv's could not decide (Build's -Ddscapexact)")
    ap.add_argument('--from-start', action='store_true', help="least jumping from each start (Build's -Dfromstart, -Dfsorder=trace; 2026-12-27); with --prob empirical, --land-room implied")
    a = ap.parse_args()
    t0 = time.time()
    R = Reference(a.work, a.subset, a.dist, a.thr, a.turn, a.connection, a.minper, a.kagan, bool(a.glob),
                  bool(a.noindirect), a.tol, a.mumax, stiff_dir=a.stiff, cumjump=a.cumjump, taper=a.taper,
                  rule=a.rule,
                  landing=a.landing, selectall=a.selectall, widths=a.widths, width_mode=a.width_mode,
                  prob=a.prob, areas=a.areas, pm0=a.pm0, pdsig=a.pdsig, pnodes=a.pnodes, posterior=a.posterior, plam=a.plam,
                  jumps_on_traces=not a.jumps_3d, ds_bend_charged=a.ds_bend_charged,
                  gaps_any_mechanism=not a.gaps_strike_slip_only, runlen={None: 0, 'jump': 1, 'total': 2}[a.runlen],
                  jump_points=a.jump_points, maxpath=a.maxpath, slip=a.slip, bend_tol=a.bend_tol,
                  ds_cap=a.ds_cap, ds_exact=a.ds_exact, w_share=a.w_share, from_start=a.from_start,
                  land_room=a.from_start).run()
    json.dump(dict(ruptures=R.out, counts=R.counts, unique=len(R.out), seconds=time.time() - t0), open(a.out, 'w'))
    print(f'reference: emitted {R.counts["emitted"]}, unique {len(R.out)}, jump tests {R.counts["tests"]}, '
          f'passed {R.counts["passed"]}; {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
