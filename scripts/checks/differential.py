"""Differential tests (2026-12-07): Build.java against the reference builder (reference_build.py), on small regions, over
a matrix of settings: each knob and fixed rule moved from the default in turn. Each case passes when both builders give
the same ruptures (as sets of subsections) and the same counters (emitted, jump tests, passed). Jump distances on the
fault traces (2026-12-18: the candidates, the total jump and the empirical probability; trace_dist.csv).

    python differential.py GEOMETRY_CACHE [--stiff STIFFNESS_CACHE] [--classes DIR] [--jar JAR] [--quick] [--cases 'NAME;NAME;...'] [--out REPORT.json]

--classes: compiled Build classes to test (default: ../classes; the works points it at mutated copies).
--quick: the Wellington cases only.
"""
import argparse
import json
import os
import subprocess
import sys
import tempfile
import time

from common import Work, read_ruptures
from reference_build import Reference

HERE = os.path.dirname(os.path.abspath(__file__))
SUBSETS = os.path.join(HERE, '..', 'subsets')
# the OpenSHA jar: the notebook's folder first (a portable copy), else its usual place
_here_jars = sorted(__import__('glob').glob(os.path.join(HERE, '..', '..', 'nzshm-opensha-all*.jar')))
JAR = _here_jars[-1] if _here_jars else os.path.expanduser('~/inversion_codes/nzshm-opensha/nzshm-opensha-all-b2754a2.jar')

FS3_COUNTS = ('fs_arr_t', 'fs_drop_t', 'fs_arr_3', 'fs_drop_3', 'fs_arr_w', 'fs_drop_w', 'fs_drop_u', 'fs_kept_t', 'fs_kept_3')   # (2026-12-28) trace_or_3d's
POOL_COUNTS = ('fs_pool_t', 'fs_pool_x', 'fs_unb_t', 'fs_unb_x')   # (2026-12-29) pooled minima's
PMAX_COUNTS = ('pm_arr', 'pm_drop', 'pm_pool', 'pm_lt_t', 'pm_lt_x', 'pm_keptp', 'pm_unb')   # (2026-12-30) the most P's
WC_COUNTS = ('wc_steps', 'wc_turn', 'wc_nostiff', 'wc_stress', 'wc_near')   # (2026-12-30) the walk check's
PA_COUNTS = ('pa_arr', 'pa_drop')   # (2026-12-30) Pareto's
DEFAULT = dict(dist=15.0, thr=0.1, turn=135.0, connection='bestpair', minper=2, kagan=180.0, glob=1, noindirect=1,
               tol=0.15, mumax=1.0, cumjump=None, taper=None, rule='cff', landing='subsection', selectall=0,
               prob='relative', pnodes=0, post=0, dsb=None, runlen=0, jpts='upper_edge_ends', maxpath=None, slip='unit',
               pfloor=None, bendtol=None, dscap=None, wshare=None, leastjump=0, landroom=0, ljdirect=0, plusclosest=0,
               fromstart=0, fsorder='trace', budgetby='trace', fspool=0, fspmax=0, survey=0, walkcheck='off', jumpland=0)
# fspmax (2026-12-30): Build's -Dfspmax (the user's; with fspool): the most P, a fourth search from each start, best-first
# by P at the landing; the writing search also keeps an arrival whose P is at least the most P at its landing over the
# routes the trace, 3D and P searches follow. Its counts compared with the reference's
# fspool (2026-12-29): Build's -Dfspool (the user's; with fromstart and fsorder 'trace_or_3d'): pooled minima, each least
# over the routes either search follows. Its counts (the leasts lowered by the other search's routes; those no route of
# the writing search attains) compared with the reference's
# budgetby (2026-12-29): Build's -Dbudgetby, 'trace_or_3d' (the user's; with fromstart and fsorder 'trace_or_3d'): a crossing
# refused only where the total jump would exceed cumjump both on the traces and in 3D (the exact distances, 0 within tol),
# and a landing a candidate within dist on the traces or in 3D; 'trace' (not passed): both on the traces alone
# fsorder (2026-12-28): with fromstart, Build's -Dfsorder: 'trace' or 'trace_or_3d' (the user's: a landing kept where its
# trace jump is at most the least there or its exact 3D jump at most the least there; -Dfsexact, the exact 3D distances'
# cache beside the geometry cache, caches.exact3_file). Its counts (each search's arrivals and drops, the writing search's
# kept by each criterion) compared with the reference's
# fromstart (2026-12-27): Build's -Dfromstart=true -Dfsorder=trace, least jumping from each start (the benchmark's from
# 2026-12-27; 'bestpair', the empirical P, no indirect paths): no plans; a landing kept only where no kept rupture from the
# same start reaches its subsection with less jumping. Its counts (arrivals taken, dropped) compared with the reference's
# landroom, ljdirect (2026-12-22 late): Build's -Dlandroom=true (a plan chooses only landings with room; 'bestpair') and
# -Dljdirect=true (under least jumping: the detour rule counts every crossing that passes in a plan, not only the plan's own)
# leastjump (2026-12-22): Build's -Dleastjump=true, least jumping (part of no indirect paths, under 'bestpair'): no
# landing on a subsection with more jumping than another route would need to reach it, walking along traces within tol
# included (landings only, not the steps along a fault); under it the touching rule is off (deprecated 2026-12-22)
# wshare (2026-12-22): Build's -Dwshare, the strike-slip share w of the rake (None: not passed, Build's default 'component',
# |cos| / (|cos| + |sin|)); 'cos2', cos^2(rake), the rule before
# dscap (2026-12-21; this rule 2026-12-22): Build's -Ddscap, the dip-slip cap in km (None: off): a jump's dip-slip part,
# (1 - w) times its closest 3D approach (steps and gaps alike), at most this, the candidates over it left out and every
# other's q as without the cap; with -Ddscapexact the exact 3D distances where near.csv's could not decide
# (exact_dist3.py, written into the temporary folder per cap and share)
# bendtol (2026-12-21): Build's -Dbendtol, 'mapping': a turn within the mapping error, atan(tol / L) of each of the two
# subsections' chords L summed, not charged in the empirical P (None: every turn charged)
# pfloor (2026-12-21): Build's -Dpfloor, a path neither written nor extended once its P is at or below it (the empirical
# P). Each such case is also checked against the same Build without it (prune_exact): the ruptures above the floor, their
# P and exposures, exactly
# slip (2026-12-21): the stress test's slip, Build's -Dslip: 'unit' (1 m, as before) or 'area' (each model's sources by the
# average slip of a rupture of their area, -Dareas: areas_file)
# jpts, maxpath (2026-12-20): the jump tests' points, Build's -Djumppoints ('upper_edge_ends', the notebook's, by default
# here; 'edge_midpoints', the rule before), and -Dmaxpath, the jump vector's limit from the pre-jump direction (None: not
# passed, Build's default, 90 under upper_edge_ends, the turn under edge_midpoints)
# runlen (2026-12-19): the running-length rule (needs cumjump, the candidates' reach): 1 the length since the last jump (Build's
# distKm 'running_length'; from that evening), 2 the whole length so far ('running_length_total'; that afternoon)
# the conserved probability's parameter nodes for the cases with pnodes 1 (Build's arg 30 a csv, 2026-12-15): M0 and dsig
# spread well past the calibration's, and weights that do not sum to 1 (Build normalises them)
TEST_NODES = [(0.6, 4.0, 1.0), (0.87, 8.75, 2.0), (1.3, 6.0, 1.0), (0.9, 14.0, 0.5)]
# the empirical probability (2026-12-16, Build's args 28-31): with post 0, one value per length scale, all different (a
# swap shows); with post 1, the calibration's posterior (empirical_posterior.py, written into the temporary folder)
TEST_PLAM = (3.0, 9.0, 20.0, 6.0)
# dsb (2026-12-18 late): the weight on dip-slip bends charged, Build's arg after the length scales (None: not passed, 1);
# 0.3 in one case so that the two weights swapped would show
# (name, subset, changes from DEFAULT)
CASES = [
    ('default', 'wellington', {}),
    ('thr 0.01', 'wellington', dict(thr=0.01)),
    ('thr 0.03', 'wellington', dict(thr=0.03)),
    ('kagan 90', 'wellington', dict(kagan=90.0)),
    ('kagan 60, thr 0.01', 'wellington', dict(kagan=60.0, thr=0.01)),
    ('turn 90', 'wellington', dict(turn=90.0)),
    ('turn 60, thr 0.01', 'wellington', dict(turn=60.0, thr=0.01)),
    # the jump tests' points (2026-12-20): the rule before (edge midpoints at mid-depth, path limit the turn) and the
    # jump vector's limit moved apart from the turn's
    ('edge midpoints', 'wellington', dict(jpts='edge_midpoints')),
    ('edge midpoints, turn 90, thr 0.01', 'wellington', dict(jpts='edge_midpoints', turn=90.0, thr=0.01)),
    ('maxpath 135', 'wellington', dict(maxpath=135.0)),
    ('maxpath 60, turn 100, thr 0.01', 'wellington', dict(maxpath=60.0, turn=100.0, thr=0.01)),
    ('tol 1.0, maxpath 45, thr 0.01', 'wellington', dict(tol=1.0, maxpath=45.0, thr=0.01)),
    ('lower NI edge midpoints, empirical, posterior, selectall (dist 50, cumjump 50, kagan 90, thr 0)', 'lowerNI', dict(jpts='edge_midpoints', prob='empirical', post=1, selectall=1, dist=50.0, cumjump=50.0, kagan=90.0, thr=0)),
    ('kaikoura edge midpoints, empirical, posterior, selectall (dist 100, cumjump 50, kagan 90, thr 0)', 'kaikoura', dict(jpts='edge_midpoints', prob='empirical', post=1, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0)),
    ('minper 1', 'wellington', dict(minper=1)),
    ('minper 3', 'wellington', dict(minper=3)),
    ('global 0', 'wellington', dict(glob=0)),
    ('global 0, kagan 90', 'wellington', dict(glob=0, kagan=90.0)),
    ('noindirect 0', 'wellington', dict(noindirect=0)),
    ('tol 0', 'wellington', dict(tol=0.0)),
    ('tol 1.0, thr 0.01', 'wellington', dict(tol=1.0, thr=0.01)),
    ('dist 8', 'wellington', dict(dist=8.0)),
    ('mumax 0.8', 'wellington', dict(mumax=0.8)),
    ('closest', 'wellington', dict(connection='closest')),
    ('closest, thr 0.01', 'wellington', dict(connection='closest', thr=0.01)),
    ('all', 'wellington', dict(connection='all')),
    ('beststress, thr 0.01', 'wellington', dict(connection='beststress', thr=0.01)),
    ('cumjump 5, thr 0.01', 'wellington', dict(cumjump=5.0, thr=0.01)),
    ('cumjump 1.5, thr 0.01', 'wellington', dict(cumjump=1.5, thr=0.01)),
    ('cumjump 0.01, thr 0.01', 'wellington', dict(cumjump=0.01, thr=0.01)),   # jumps whose traces touch only (within tol: 0 km)
    ('cumjump 5, closest, thr 0.01', 'wellington', dict(cumjump=5.0, connection='closest', thr=0.01)),
    ('cumjump 5, all', 'wellington', dict(cumjump=5.0, connection='all')),
    ('cumjump 5, beststress, thr 0.01', 'wellington', dict(cumjump=5.0, connection='beststress', thr=0.01)),
    ('taper 0.8', 'wellington', dict(taper=0.8)),
    ('taper 0.8, thr 0.01', 'wellington', dict(taper=0.8, thr=0.01)),
    ('taper 0.5, mumax 0.8, thr 0.03', 'wellington', dict(taper=0.5, mumax=0.8, thr=0.03)),
    ('taper 0.8, closest, thr 0', 'wellington', dict(taper=0.8, connection='closest', thr=0.0)),
    # the shear-or-unclamping test (2026-12-08; thr its threshold too): thresholds, each connection rule
    ('shear-or-unclamping, thr 0', 'wellington', dict(rule='shear_or_unclamping', thr=0.0)),
    ('shear-or-unclamping', 'wellington', dict(rule='shear_or_unclamping')),
    ('shear-or-unclamping, thr 0.03', 'wellington', dict(rule='shear_or_unclamping', thr=0.03)),
    ('shear-or-unclamping, thr 0.05, closest', 'wellington', dict(rule='shear_or_unclamping', thr=0.05, connection='closest')),
    ('shear-or-unclamping, thr 0.05, beststress', 'wellington', dict(rule='shear_or_unclamping', thr=0.05, connection='beststress')),
    ('shear-or-unclamping, all', 'wellington', dict(rule='shear_or_unclamping', connection='all')),   # (thr 0 + all + minper 1 runs out of memory)
    ('closest, thr 0, minper 1', 'wellington', dict(connection='closest', thr=0.0, minper=1)),
    # LANDING_RECEIVER 'minimum' (2026-12-08): the landing fault's first minper subsections pooled as the receiver; scores
    # per direction. minper 1 is 'subsection' itself; each connection rule, both stress tests, both jump limits
    ('minimum', 'wellington', dict(landing='minimum')),
    ('minimum, thr 0.01', 'wellington', dict(landing='minimum', thr=0.01)),
    ('minimum, minper 3, thr 0.01', 'wellington', dict(landing='minimum', minper=3, thr=0.01)),
    ('minimum, minper 1', 'wellington', dict(landing='minimum', minper=1)),
    ('minimum, closest, thr 0.01', 'wellington', dict(landing='minimum', connection='closest', thr=0.01)),
    ('minimum, all', 'wellington', dict(landing='minimum', connection='all')),
    ('minimum, beststress, thr 0.01', 'wellington', dict(landing='minimum', connection='beststress', thr=0.01)),
    ('minimum, cumjump 5, thr 0.01', 'wellington', dict(landing='minimum', cumjump=5.0, thr=0.01)),
    ('minimum, taper 0.8, thr 0', 'wellington', dict(landing='minimum', taper=0.8, thr=0.0)),
    ('minimum, shear-or-unclamping, thr 0.03', 'wellington', dict(landing='minimum', rule='shear_or_unclamping', thr=0.03)),
    ('minimum, shear-or-unclamping, thr 0.05, beststress', 'wellington', dict(landing='minimum', rule='shear_or_unclamping', thr=0.05, connection='beststress')),
    # the conserved probability (2026-12-15, Build's args 28-31; 'bestpair'): each rupture's P within 1e-9 (Java's and
    # Python's sin, cos, exp, log10 and pow may differ in the last bit)
    ('conserved', 'wellington', dict(prob='conserved')),
    ('conserved, thr 0.01', 'wellington', dict(prob='conserved', thr=0.01)),
    ('conserved, minper 1, thr 0.01', 'wellington', dict(prob='conserved', minper=1, thr=0.01)),
    ('conserved, cumjump 5, kagan 90, thr 0.01', 'wellington', dict(prob='conserved', cumjump=5.0, kagan=90.0, thr=0.01)),
    ('conserved, minimum, taper 0.8, thr 0', 'wellington', dict(prob='conserved', landing='minimum', taper=0.8, thr=0.0)),
    ('lower NI conserved (dist 21, cumjump 21, taper 0.8, kagan 90, thr 0.01)', 'lowerNI', dict(prob='conserved', dist=21.0, cumjump=21.0, taper=0.8, kagan=90.0, thr=0.01)),
    ('kaikoura conserved (dist 21, cumjump 21, taper 0.8, kagan 90, thr 0)', 'kaikoura', dict(prob='conserved', dist=21.0, cumjump=21.0, taper=0.8, kagan=90.0, thr=0)),
    # (selectall, the notebook's: plan entries beyond the budget, which the options must leave out; Kaikoura: the one
    # landing fault found with both directions passing at a step, which must count as one option)
    ('conserved, selectall, cumjump 5, thr 0.01', 'wellington', dict(prob='conserved', selectall=1, cumjump=5.0, thr=0.01)),
    ('kaikoura conserved, selectall (dist 21, cumjump 10, taper 0.8, kagan 90, thr 0)', 'kaikoura', dict(prob='conserved', selectall=1, dist=21.0, cumjump=10.0, taper=0.8, kagan=90.0, thr=0)),
    # parameter nodes (2026-12-15): each rupture's P (the nodes' weighted mean) within 1e-9, and its best path's P at each
    # node (_pnodes.bin, float32 log10) within 1e-6 relative
    ('conserved, 4 nodes', 'wellington', dict(prob='conserved', pnodes=1)),
    ('conserved, 4 nodes, selectall, cumjump 5, thr 0.01', 'wellington', dict(prob='conserved', pnodes=1, selectall=1, cumjump=5.0, thr=0.01)),
    ('lower NI conserved, 4 nodes (dist 21, cumjump 21, kagan 90, thr 0)', 'lowerNI', dict(prob='conserved', pnodes=1, dist=21.0, cumjump=21.0, kagan=90.0, thr=0)),
    ('kaikoura conserved, 4 nodes, selectall (dist 21, cumjump 10, kagan 90, thr 0)', 'kaikoura', dict(prob='conserved', pnodes=1, selectall=1, dist=21.0, cumjump=10.0, kagan=90.0, thr=0)),
    # the empirical probability (2026-12-16; 'bestpair'): each rupture's P within 1e-9 (one value per length scale) or 1e-6
    # (the posterior: Build tabulates ln f), and the exposures written for it (_pexp.bin) giving that P (and, with one
    # value each, the reference's own within 1e-9). Kaikoura: oblique rakes, strike-slip and dip-slip faults together
    ('empirical', 'wellington', dict(prob='empirical')),
    ('empirical, posterior', 'wellington', dict(prob='empirical', post=1)),
    ('empirical, minper 1, thr 0.01', 'wellington', dict(prob='empirical', minper=1, thr=0.01)),
    ('empirical, selectall, cumjump 5, kagan 90, thr 0.01', 'wellington', dict(prob='empirical', selectall=1, cumjump=5.0, kagan=90.0, thr=0.01)),
    ('empirical, minimum, taper 0.8, thr 0', 'wellington', dict(prob='empirical', landing='minimum', taper=0.8, thr=0.0)),
    ('lower NI empirical, posterior (dist 21, cumjump 21, kagan 90, thr 0)', 'lowerNI', dict(prob='empirical', post=1, dist=21.0, cumjump=21.0, kagan=90.0, thr=0)),
    ('kaikoura empirical, selectall (dist 21, cumjump 10, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', selectall=1, dist=21.0, cumjump=10.0, kagan=90.0, thr=0)),
    ('kaikoura empirical, posterior, selectall (dist 100, cumjump 50, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', post=1, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0)),
    # dip-slip bends as a mixture (2026-12-18 late): charged with weight dsb, passing (w A) with 1 - dsb
    ('empirical, dip-slip bends 0.3 charged', 'wellington', dict(prob='empirical', dsb=0.3)),
    ('empirical, dip-slip bends passing (0 charged), selectall, cumjump 5, kagan 90', 'wellington', dict(prob='empirical', dsb=0.0, selectall=1, cumjump=5.0, kagan=90.0, thr=0.01)),
    ('lower NI empirical, posterior, dip-slip bends 50/50 (dist 21, cumjump 21, kagan 90, thr 0)', 'lowerNI', dict(prob='empirical', post=1, dsb=0.5, dist=21.0, cumjump=21.0, kagan=90.0, thr=0)),
    ('kaikoura empirical, posterior, dip-slip bends 50/50, selectall (dist 100, cumjump 50, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', post=1, dsb=0.5, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0)),
    # pruning at a P floor (2026-12-21, Build's -Dpfloor): against the reference pruned alike, and (prune_exact) against the
    # same Build without it. Floors that cut a quarter to two thirds of each region's ruptures
    ('empirical, pruned at 0.01', 'wellington', dict(prob='empirical', pfloor=0.01)),
    ('empirical, pruned at 0.3, minper 1, thr 0.01', 'wellington', dict(prob='empirical', pfloor=0.3, minper=1, thr=0.01)),
    ('empirical, posterior, pruned at 0.05, selectall, cumjump 5, kagan 90', 'wellington', dict(prob='empirical', post=1, pfloor=0.05, selectall=1, cumjump=5.0, kagan=90.0, thr=0.01)),
    ('empirical, dip-slip bends 0.3 charged, pruned at 0.01, edge midpoints', 'wellington', dict(prob='empirical', dsb=0.3, pfloor=0.01, jpts='edge_midpoints')),
    ('lower NI empirical, posterior, pruned at 1e-3 (dist 21, cumjump 21, kagan 90, thr 0)', 'lowerNI', dict(prob='empirical', post=1, pfloor=1e-3, dist=21.0, cumjump=21.0, kagan=90.0, thr=0)),
    ('kaikoura empirical, posterior, pruned at 1e-4, selectall (dist 100, cumjump 50, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', post=1, pfloor=1e-4, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0)),
    ('kaikoura empirical, posterior, dip-slip bends 50/50, pruned at 1e-3, selectall (dist 100, cumjump 50, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', post=1, dsb=0.5, pfloor=1e-3, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0)),
    # bends within the mapping error not charged (2026-12-21, Build's -Dbendtol=mapping): alone, with the posterior, pruned
    # (the free turns change which paths fall below the floor), with dip-slip bends as a mixture, and on the 100 km Kaikoura reach
    ('empirical, bends within the mapping error free', 'wellington', dict(prob='empirical', bendtol='mapping')),
    ('empirical, posterior, bends within the mapping error free, pruned at 0.05, minper 1, thr 0.01', 'wellington', dict(prob='empirical', post=1, bendtol='mapping', pfloor=0.05, minper=1, thr=0.01)),
    ('empirical, bends within the mapping error free, dip-slip bends 0.3 charged, edge midpoints', 'wellington', dict(prob='empirical', bendtol='mapping', dsb=0.3, jpts='edge_midpoints')),
    ('lower NI empirical, posterior, bends within the mapping error free, pruned at 1e-3 (dist 21, cumjump 21, kagan 90, thr 0)', 'lowerNI', dict(prob='empirical', post=1, bendtol='mapping', pfloor=1e-3, dist=21.0, cumjump=21.0, kagan=90.0, thr=0)),
    ('kaikoura empirical, posterior, bends within the mapping error free, pruned at 1e-4, selectall (dist 100, cumjump 50, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', post=1, bendtol='mapping', pfloor=1e-4, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0)),
    # the dip-slip cap (2026-12-21; this rule 2026-12-22, Build's -Ddscap): caps well inside the candidates' reach, so that
    # many candidates are left out, oblique ones farther out than rake-90 ones; with the posterior, pruning (prune_exact
    # too), free bends, dip-slip bends as a mixture (X_BEND_SS compared), edge midpoints, and the 15 km of the notebook on
    # the 100 km Kaikoura reach
    ('empirical, dip-slip cap 5', 'wellington', dict(prob='empirical', dscap=5.0)),
    # the strike-slip share cos^2(rake) (2026-12-22, Build's -Dwshare=cos2: the rule before the component share), with
    # and without the cap
    ('empirical, posterior, strike-slip share cos^2', 'wellington', dict(prob='empirical', post=1, wshare='cos2')),
    ('kaikoura empirical, posterior, strike-slip share cos^2, dip-slip cap 15, selectall (dist 100, cumjump 50, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', post=1, wshare='cos2', dscap=15.0, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0)),
    ('empirical, posterior, dip-slip cap 3, pruned at 0.01, bends within the mapping error free, minper 1, thr 0.01', 'wellington', dict(prob='empirical', post=1, dscap=3.0, pfloor=0.01, bendtol='mapping', minper=1, thr=0.01)),
    ('empirical, dip-slip cap 5, dip-slip bends 0.3 charged, edge midpoints, selectall, cumjump 8, kagan 90', 'wellington', dict(prob='empirical', dscap=5.0, dsb=0.3, jpts='edge_midpoints', selectall=1, cumjump=8.0, kagan=90.0, thr=0.01)),
    # (2026-12-22) caps at which near.csv's quick estimate, more than sqrt 2 km long, would decide wrongly: Wharekauhau
    # (rake 90) to Aotea - Evans Bay, near.csv 24.41 km, exact 22.72 km, the traces 28.4 km apart; and the other way (w
    # 0.27): (1 - w) exact 16.66 km, (1 - w)(near.csv's - sqrt 2) 16.86 km
    ('empirical, dip-slip cap 22.85, dist 30, cumjump 30, thr 0.01', 'wellington', dict(prob='empirical', dscap=22.85, dist=30.0, cumjump=30.0, thr=0.01)),
    ('empirical, dip-slip cap 16.75, dist 30, cumjump 30, thr 0.01', 'wellington', dict(prob='empirical', dscap=16.75, dist=30.0, cumjump=30.0, thr=0.01)),
    ('lower NI empirical, posterior, dip-slip cap 8 (dist 21, cumjump 21, kagan 90, thr 0)', 'lowerNI', dict(prob='empirical', post=1, dscap=8.0, dist=21.0, cumjump=21.0, kagan=90.0, thr=0)),
    ('kaikoura empirical, dip-slip cap 6, selectall (dist 21, cumjump 10, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', dscap=6.0, selectall=1, dist=21.0, cumjump=10.0, kagan=90.0, thr=0)),
    ('kaikoura empirical, posterior, dip-slip cap 15, bends within the mapping error free, pruned at 1e-4, selectall (dist 100, cumjump 50, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', post=1, dscap=15.0, bendtol='mapping', pfloor=1e-4, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0)),
    # least jumping (2026-12-22, Build's -Dleastjump=true): each probability; with the posterior, the dip-slip cap, free
    # bends and pruning; selectall and a small budget; minper 3 and a tighter turn limit (room, the routes' MINPER and
    # turns); without the global checks; on all three subsets, and the 15 km cap on the 100 km Kaikoura reach; (2026-12-22
    # eve) the West Coast, its trace systems dense (the George stepover, the Alpine section boundaries, Kelly, Hope, Maimai),
    # with the posterior: there, with one value per length scale, Java's and Python's turns of the nearly straight Alpine
    # subsections (acos near 1) lie up to 8.5e-7 deg apart, P 4.3e-8 relative, over that check's 1e-9
    ('least jumping', 'wellington', dict(leastjump=1)),
    ('conserved, least jumping', 'wellington', dict(prob='conserved', leastjump=1)),
    ('empirical, least jumping', 'wellington', dict(prob='empirical', leastjump=1)),
    ('empirical, posterior, least jumping, dip-slip cap 15, bends within the mapping error free, pruned at 0.01, minper 1, thr 0.01', 'wellington', dict(prob='empirical', post=1, leastjump=1, dscap=15.0, bendtol='mapping', pfloor=0.01, minper=1, thr=0.01)),
    ('empirical, least jumping, selectall, cumjump 8, kagan 90', 'wellington', dict(prob='empirical', leastjump=1, selectall=1, cumjump=8.0, kagan=90.0, thr=0.01)),
    ('empirical, least jumping, minper 3, turn 110, thr 0.01', 'wellington', dict(prob='empirical', leastjump=1, minper=3, turn=110.0, thr=0.01)),
    ('least jumping, no global checks', 'wellington', dict(leastjump=1, glob=0)),
    ('west coast empirical, posterior, least jumping, dip-slip cap 15, bends within the mapping error free (dist 21, cumjump 21, kagan 90, thr 0)', 'westcoast', dict(prob='empirical', post=1, leastjump=1, dscap=15.0, bendtol='mapping', dist=21.0, cumjump=21.0, kagan=90.0, thr=0)),
    ('west coast empirical, posterior, least jumping, minper 3 (dist 21, cumjump 21, kagan 90, thr 0)', 'westcoast', dict(prob='empirical', post=1, leastjump=1, minper=3, dist=21.0, cumjump=21.0, kagan=90.0, thr=0)),
    ('lower NI empirical, posterior, least jumping (dist 21, cumjump 21, kagan 90, thr 0)', 'lowerNI', dict(prob='empirical', post=1, leastjump=1, dist=21.0, cumjump=21.0, kagan=90.0, thr=0)),
    ('kaikoura empirical, least jumping, selectall (dist 21, cumjump 10, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', leastjump=1, selectall=1, dist=21.0, cumjump=10.0, kagan=90.0, thr=0)),
    ('kaikoura empirical, posterior, least jumping, dip-slip cap 15, bends within the mapping error free, pruned at 1e-4, selectall (dist 100, cumjump 50, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', post=1, leastjump=1, dscap=15.0, bendtol='mapping', pfloor=1e-4, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0)),
    # landing room and direct crossings (2026-12-22 late, Build's -Dlandroom, -Dljdirect; hardcoded with least jumping in
    # the notebook): room alone (minper 3: more landings without room); direct crossings without room and with it; as the
    # least-jumping cases above, on all four subsets
    ('room', 'wellington', dict(landroom=1)),
    ('empirical, room, minper 3, thr 0.01', 'wellington', dict(prob='empirical', landroom=1, minper=3, thr=0.01)),
    ('least jumping, direct crossings (no room)', 'wellington', dict(leastjump=1, ljdirect=1)),
    ('least jumping, room, direct crossings', 'wellington', dict(leastjump=1, landroom=1, ljdirect=1)),
    ('empirical, posterior, least jumping, room, direct crossings, dip-slip cap 15, bends within the mapping error free', 'wellington', dict(prob='empirical', post=1, leastjump=1, landroom=1, ljdirect=1, dscap=15.0, bendtol='mapping')),
    ('empirical, least jumping, room, direct crossings, minper 3, turn 110, thr 0.01', 'wellington', dict(prob='empirical', leastjump=1, landroom=1, ljdirect=1, minper=3, turn=110.0, thr=0.01)),
    ('conserved, least jumping, room, direct crossings', 'wellington', dict(prob='conserved', leastjump=1, landroom=1, ljdirect=1)),
    ('west coast empirical, posterior, least jumping, room, direct crossings, dip-slip cap 15, bends within the mapping error free (dist 21, cumjump 21, kagan 90, thr 0)', 'westcoast', dict(prob='empirical', post=1, leastjump=1, landroom=1, ljdirect=1, dscap=15.0, bendtol='mapping', dist=21.0, cumjump=21.0, kagan=90.0, thr=0)),
    ('lower NI empirical, posterior, least jumping, room, direct crossings (dist 21, cumjump 21, kagan 90, thr 0)', 'lowerNI', dict(prob='empirical', post=1, leastjump=1, landroom=1, ljdirect=1, dist=21.0, cumjump=21.0, kagan=90.0, thr=0)),
    ('kaikoura empirical, posterior, least jumping, room, direct crossings, dip-slip cap 15, bends within the mapping error free, pruned at 1e-4, selectall (dist 100, cumjump 50, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', post=1, leastjump=1, landroom=1, ljdirect=1, dscap=15.0, bendtol='mapping', pfloor=1e-4, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0)),
    # plus closest (2026-12-23): with least jumping, room and direct crossings; without least jumping
    ('empirical, closest, least jumping, room, direct crossings', 'wellington', dict(prob='empirical', plusclosest=1, leastjump=1, landroom=1, ljdirect=1)),
    ('empirical, closest, room', 'wellington', dict(prob='empirical', plusclosest=1, landroom=1)),
    ('empirical, posterior, closest, least jumping, room, direct crossings, minper 3, thr 0.01', 'wellington', dict(prob='empirical', post=1, plusclosest=1, leastjump=1, landroom=1, ljdirect=1, minper=3, thr=0.01)),
    ('west coast empirical, posterior, closest, least jumping, room, direct crossings, dip-slip cap 15, bends within the mapping error free (dist 21, cumjump 21, kagan 90, thr 0)', 'westcoast', dict(prob='empirical', post=1, plusclosest=1, leastjump=1, landroom=1, ljdirect=1, dscap=15.0, bendtol='mapping', dist=21.0, cumjump=21.0, kagan=90.0, thr=0)),
    ('lower NI empirical, posterior, closest, least jumping, room, direct crossings (dist 21, cumjump 21, kagan 90, thr 0)', 'lowerNI', dict(prob='empirical', post=1, plusclosest=1, leastjump=1, landroom=1, ljdirect=1, dist=21.0, cumjump=21.0, kagan=90.0, thr=0)),
    ('kaikoura empirical, posterior, closest, least jumping, room, direct crossings, dip-slip cap 15, pruned at 1e-4, selectall (dist 100, cumjump 50, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', post=1, plusclosest=1, leastjump=1, landroom=1, ljdirect=1, dscap=15.0, bendtol='mapping', pfloor=1e-4, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0)),
    # least jumping from each start (2026-12-27, Build's -Dfromstart; the benchmark's): alone; with the posterior, the
    # dip-slip cap, free bends, pruned (not written, still followed: prune_exact); selectall and a small budget; minper 3
    # and a tighter turn; no global checks; and at the benchmark's settings on four regions
    ('empirical, from each start, room', 'wellington', dict(prob='empirical', fromstart=1, landroom=1)),
    ('empirical, posterior, from each start, dip-slip cap 15, bends within the mapping error free, pruned at 0.01, minper 1, thr 0.01', 'wellington', dict(prob='empirical', post=1, fromstart=1, landroom=1, dscap=15.0, bendtol='mapping', pfloor=0.01, minper=1, thr=0.01)),
    ('empirical, from each start, selectall, cumjump 8, kagan 90', 'wellington', dict(prob='empirical', fromstart=1, landroom=1, selectall=1, cumjump=8.0, kagan=90.0, thr=0.01)),
    ('empirical, from each start, minper 3, turn 110, thr 0.01', 'wellington', dict(prob='empirical', fromstart=1, landroom=1, minper=3, turn=110.0, thr=0.01)),
    ('empirical, from each start, no global checks', 'wellington', dict(prob='empirical', fromstart=1, landroom=1, glob=0)),
    ('benchmark: from each start (posterior, dip-slip cap 15, free bends, pruned at 1e-8, selectall, dist 100, cumjump 100, kagan 90, thr 0)', 'wellington', dict(prob='empirical', post=1, fromstart=1, landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0)),
    ('west coast benchmark: from each start (posterior, dip-slip cap 15, free bends, pruned at 1e-8, selectall, dist 100, cumjump 100, kagan 90, thr 0)', 'westcoast', dict(prob='empirical', post=1, fromstart=1, landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0)),
    ('lower NI benchmark: from each start (posterior, dip-slip cap 15, free bends, pruned at 1e-8, selectall, dist 100, cumjump 100, kagan 90, thr 0)', 'lowerNI', dict(prob='empirical', post=1, fromstart=1, landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0)),
    ('kaikoura empirical, posterior, from each start, dip-slip cap 15, bends within the mapping error free, pruned at 1e-4, selectall (dist 100, cumjump 50, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', post=1, fromstart=1, landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-4, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0)),
    # (2026-12-28) least jumping from each start, trace or 3D (Build's -Dfsorder=trace_or_3d, the user's): D's nine cases again
    ('empirical, from each start, trace or 3D, room', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1)),
    ('empirical, posterior, from each start, trace or 3D, dip-slip cap 15, bends within the mapping error free, pruned at 0.01, minper 1, thr 0.01', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=0.01, minper=1, thr=0.01)),
    ('empirical, from each start, trace or 3D, selectall, cumjump 8, kagan 90', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, selectall=1, cumjump=8.0, kagan=90.0, thr=0.01)),
    ('empirical, from each start, trace or 3D, minper 3, turn 110, thr 0.01', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, minper=3, turn=110.0, thr=0.01)),
    ('empirical, from each start, trace or 3D, no global checks', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, glob=0)),
    ('benchmark settings: from each start, trace or 3D (posterior, dip-slip cap 15, free bends, pruned at 1e-8, selectall, dist 100, cumjump 100, kagan 90, thr 0)', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0)),
    ('west coast benchmark settings: from each start, trace or 3D (posterior, dip-slip cap 15, free bends, pruned at 1e-8, selectall, dist 100, cumjump 100, kagan 90, thr 0)', 'westcoast', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0)),
    ('lower NI benchmark settings: from each start, trace or 3D (posterior, dip-slip cap 15, free bends, pruned at 1e-8, selectall, dist 100, cumjump 100, kagan 90, thr 0)', 'lowerNI', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0)),
    ('kaikoura empirical, posterior, from each start, trace or 3D, dip-slip cap 15, bends within the mapping error free, pruned at 1e-4, selectall (dist 100, cumjump 50, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-4, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0)),
    # (2026-12-29) the jump budget and the candidates' reach on the traces or in 3D (Build's -Dbudgetby=trace_or_3d, the
    # user's): the reach binding (dist 15, no budget; dist 8), the budget binding (cumjump 8, 12; 30 on the west coast,
    # where Alpine dips), and the benchmark's settings on four regions
    ('empirical, from each start, trace or 3D, budget and reach trace or 3D, room', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, budgetby='trace_or_3d')),
    ('empirical, from each start, trace or 3D, budget and reach trace or 3D, dist 8, thr 0.01', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, dist=8.0, thr=0.01, budgetby='trace_or_3d')),
    ('empirical, from each start, trace or 3D, budget and reach trace or 3D, selectall, cumjump 8, kagan 90', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, selectall=1, cumjump=8.0, kagan=90.0, thr=0.01, budgetby='trace_or_3d')),
    ('empirical, from each start, trace or 3D, budget and reach trace or 3D, selectall, dist 15, cumjump 12, minper 1', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, selectall=1, cumjump=12.0, minper=1, thr=0.01, budgetby='trace_or_3d')),
    ('west coast empirical, posterior, from each start, trace or 3D, budget and reach trace or 3D, selectall, dist 30, cumjump 30, kagan 90, pruned at 1e-6', 'westcoast', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, selectall=1, dist=30.0, cumjump=30.0, kagan=90.0, thr=0, pfloor=1e-6, budgetby='trace_or_3d')),
    ('benchmark settings: from each start, trace or 3D, budget and reach trace or 3D (posterior, dip-slip cap 15, free bends, pruned at 1e-8, selectall, dist 100, cumjump 100, kagan 90, thr 0)', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d')),
    ('west coast benchmark settings: from each start, trace or 3D, budget and reach trace or 3D (posterior, dip-slip cap 15, free bends, pruned at 1e-8, selectall, dist 100, cumjump 100, kagan 90, thr 0)', 'westcoast', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d')),
    ('lower NI benchmark settings: from each start, trace or 3D, budget and reach trace or 3D (posterior, dip-slip cap 15, free bends, pruned at 1e-8, selectall, dist 100, cumjump 100, kagan 90, thr 0)', 'lowerNI', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d')),
    ('kaikoura empirical, posterior, from each start, trace or 3D, budget and reach trace or 3D, dip-slip cap 15, bends within the mapping error free, pruned at 1e-4, selectall (dist 100, cumjump 50, kagan 90, thr 0)', 'kaikoura', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-4, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0, budgetby='trace_or_3d')),
    # (2026-12-29) pooled minima (Build's -Dfspool, the user's): each least over both searches' routes. The trace-or-3D
    # cases again, and the benchmark's settings (budget and reach on the traces or in 3D) on four regions
    ('pooled minima: empirical, from each start, trace or 3D, room', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, fspool=1)),
    ('pooled minima: empirical, posterior, from each start, trace or 3D, dip-slip cap 15, bends within the mapping error free, pruned at 0.01, minper 1, thr 0.01', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=0.01, minper=1, thr=0.01, fspool=1)),
    ('pooled minima: empirical, from each start, trace or 3D, selectall, cumjump 8, kagan 90', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, selectall=1, cumjump=8.0, kagan=90.0, thr=0.01, fspool=1)),
    ('pooled minima: empirical, from each start, trace or 3D, minper 3, turn 110, thr 0.01', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, minper=3, turn=110.0, thr=0.01, fspool=1)),
    ('pooled minima: empirical, from each start, trace or 3D, budget and reach trace or 3D, dist 8, thr 0.01', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, dist=8.0, thr=0.01, budgetby='trace_or_3d', fspool=1)),
    ('pooled minima: benchmark settings (posterior, dip-slip cap 15, free bends, pruned at 1e-8, selectall, dist 100, cumjump 100, kagan 90, thr 0, budget and reach trace or 3D)', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1)),
    ('pooled minima: west coast benchmark settings', 'westcoast', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1)),
    ('pooled minima: lower NI benchmark settings', 'lowerNI', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1)),
    ('pooled minima: kaikoura benchmark settings, cumjump 50, pruned at 1e-4', 'kaikoura', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-4, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1)),
    # (2026-12-30) the most P (Build's -Dfspmax, the user's): the pooled cases again with it
    ('most P: empirical, from each start, trace or 3D, room', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, fspool=1, fspmax=1)),
    ('most P: empirical, posterior, from each start, trace or 3D, dip-slip cap 15, bends within the mapping error free, pruned at 0.01, minper 1, thr 0.01', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=0.01, minper=1, thr=0.01, fspool=1, fspmax=1)),
    ('most P: empirical, from each start, trace or 3D, selectall, cumjump 8, kagan 90', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, selectall=1, cumjump=8.0, kagan=90.0, thr=0.01, fspool=1, fspmax=1)),
    ('most P: empirical, from each start, trace or 3D, minper 3, turn 110, thr 0.01', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, minper=3, turn=110.0, thr=0.01, fspool=1, fspmax=1)),
    ('most P: empirical, from each start, trace or 3D, budget and reach trace or 3D, dist 8, thr 0.01', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, dist=8.0, thr=0.01, budgetby='trace_or_3d', fspool=1, fspmax=1)),
    ('most P: benchmark settings (posterior, dip-slip cap 15, free bends, pruned at 1e-8, selectall, dist 100, cumjump 100, kagan 90, thr 0, budget and reach trace or 3D)', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1, fspmax=1)),
    ('most P: west coast benchmark settings', 'westcoast', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1, fspmax=1)),
    ('most P: lower NI benchmark settings', 'lowerNI', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1, fspmax=1)),
    ('most P: kaikoura benchmark settings, cumjump 50, pruned at 1e-4', 'kaikoura', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-4, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1, fspmax=1)),
    # (2026-12-29) the survey's records (Build's -Dsurvey, survey.py): the ruptures they rebuild are the build's
    # (2026-12-30, the user's) the walk check (Build's -Dwalkcheck: each step along a fault section passes the turn and
    # Kagan checks and the stress test, model 1 or both models) and landings from a jump (-Djumpland: a crossing within the
    # tolerance on the traces or in 3D is a walk, never compared, without landing room; the start's walk sets the leasts
    # and the most P), alone and together, with and without the most P; 'model1' and both together at the benchmark's
    # settings on every region
    ('walk check model1: benchmark settings', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1, fspmax=1, walkcheck='model1')),
    ('walk check both: benchmark settings', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1, fspmax=1, walkcheck='both')),
    ('landings from a jump: benchmark settings', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1, fspmax=1, jumpland=1)),
    ('walk check model1, landings from a jump: benchmark settings', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1, fspmax=1, walkcheck='model1', jumpland=1)),
    ('walk check both, landings from a jump: benchmark settings', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1, fspmax=1, walkcheck='both', jumpland=1)),
    ('walk check model1, landings from a jump: benchmark settings without the most P', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1, walkcheck='model1', jumpland=1)),
    ('walk check model1, landings from a jump: empirical, from each start, trace or 3D, minper 3, turn 110, thr 0.01', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, minper=3, turn=110.0, thr=0.01, fspool=1, fspmax=1, walkcheck='model1', jumpland=1)),
    ('walk check both, landings from a jump: empirical, from each start, trace or 3D, selectall, cumjump 8, kagan 90, thr 0.01', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, selectall=1, cumjump=8.0, kagan=90.0, thr=0.01, fspool=1, fspmax=1, walkcheck='both', jumpland=1)),
    ('walk check both, landings from a jump: empirical, from each start, trace, thr 0.01', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace', landroom=1, thr=0.01, walkcheck='both', jumpland=1)),
    ('landings from a jump: empirical, from each start, trace or 3D, own minima, minper 1', 'wellington', dict(prob='empirical', fromstart=1, fsorder='trace_or_3d', landroom=1, minper=1, jumpland=1)),
    ('walk check model1, landings from a jump: west coast benchmark settings', 'westcoast', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1, fspmax=1, walkcheck='model1', jumpland=1)),
    ('walk check model1, landings from a jump: lower NI benchmark settings', 'lowerNI', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1, fspmax=1, walkcheck='model1', jumpland=1)),
    ('walk check model1, landings from a jump: lower NI benchmark settings without the most P', 'lowerNI', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1, walkcheck='model1', jumpland=1)),
    ('walk check model1, landings from a jump: kaikoura benchmark settings, cumjump 50, pruned at 1e-4', 'kaikoura', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-4, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1, fspmax=1, walkcheck='model1', jumpland=1)),
    # (2026-12-30, the user's) Pareto (Build's -Dfsorder=pareto): one search from each start, best-first by P, a landing
    # refused where one route followed before beats it (at least its P, no more trace or 3D jump, better on one); alone,
    # with the walk check and landings from a jump (the user's configuration, on every region), and the trace_or_3d cases'
    # variations
    ('Pareto: empirical, from each start, room', 'wellington', dict(prob='empirical', fromstart=1, fsorder='pareto', landroom=1)),
    ('Pareto: empirical, posterior, dip-slip cap 15, bends within the mapping error free, pruned at 0.01, minper 1, thr 0.01', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='pareto', landroom=1, dscap=15.0, bendtol='mapping', pfloor=0.01, minper=1, thr=0.01)),
    ('Pareto: empirical, selectall, cumjump 8, kagan 90, thr 0.01', 'wellington', dict(prob='empirical', fromstart=1, fsorder='pareto', landroom=1, selectall=1, cumjump=8.0, kagan=90.0, thr=0.01)),
    ('Pareto: empirical, minper 3, turn 110, thr 0.01', 'wellington', dict(prob='empirical', fromstart=1, fsorder='pareto', landroom=1, minper=3, turn=110.0, thr=0.01)),
    ('Pareto: empirical, budget and reach trace or 3D, dist 8, thr 0.01', 'wellington', dict(prob='empirical', fromstart=1, fsorder='pareto', landroom=1, dist=8.0, thr=0.01, budgetby='trace_or_3d')),
    ('Pareto: benchmark settings', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='pareto', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d')),
    ('Pareto, walk check model1: benchmark settings', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='pareto', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', walkcheck='model1')),
    ('Pareto, landings from a jump: benchmark settings', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='pareto', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', jumpland=1)),
    ('Pareto, walk check model1, landings from a jump: benchmark settings', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='pareto', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', walkcheck='model1', jumpland=1)),
    ('Pareto, walk check both, landings from a jump: benchmark settings', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='pareto', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', walkcheck='both', jumpland=1)),
    ('Pareto, walk check model1, landings from a jump: empirical, minper 3, turn 110, thr 0.01', 'wellington', dict(prob='empirical', fromstart=1, fsorder='pareto', landroom=1, minper=3, turn=110.0, thr=0.01, walkcheck='model1', jumpland=1)),
    ('Pareto, walk check model1, landings from a jump: west coast benchmark settings', 'westcoast', dict(prob='empirical', post=1, fromstart=1, fsorder='pareto', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', walkcheck='model1', jumpland=1)),
    ('Pareto, walk check model1, landings from a jump: lower NI benchmark settings', 'lowerNI', dict(prob='empirical', post=1, fromstart=1, fsorder='pareto', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-8, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', walkcheck='model1', jumpland=1)),
    ('Pareto, walk check model1, landings from a jump: kaikoura benchmark settings, cumjump 50, pruned at 1e-4', 'kaikoura', dict(prob='empirical', post=1, fromstart=1, fsorder='pareto', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-4, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0, budgetby='trace_or_3d', walkcheck='model1', jumpland=1)),
    # (2026-12-31) Raukumara (the 15 fault sections within 30 km of Raukumara 25, whose two 0.93 km subsections' 2 km patches
    # overlap each other's centres: the walk check's step between them is not stress-tested)
    ('walk check model1, landings from a jump: raukumara benchmark settings, pruned at 1e-4', 'raukumara', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-4, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', fspool=1, fspmax=1, walkcheck='model1', jumpland=1)),
    ('Pareto, walk check model1, landings from a jump: raukumara benchmark settings, pruned at 1e-4', 'raukumara', dict(prob='empirical', post=1, fromstart=1, fsorder='pareto', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-4, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', walkcheck='model1', jumpland=1)),
    ('Pareto, walk check both: raukumara benchmark settings, pruned at 1e-4', 'raukumara', dict(prob='empirical', post=1, fromstart=1, fsorder='pareto', landroom=1, dscap=15.0, bendtol='mapping', pfloor=1e-4, selectall=1, dist=100.0, cumjump=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', walkcheck='both')),
    ('Pareto, walk check model1, landings from a jump: raukumara, minper 1, thr 0.01', 'raukumara', dict(prob='empirical', fromstart=1, fsorder='pareto', landroom=1, minper=1, thr=0.01, walkcheck='model1', jumpland=1)),
    ('survey records: pooled minima, benchmark settings', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', selectall=1, dist=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', pfloor=1e-8, cumjump=100.0, fspool=1, survey=1)),
    ('survey records: most P, benchmark settings', 'wellington', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', selectall=1, dist=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', pfloor=1e-8, cumjump=100.0, fspool=1, fspmax=1, survey=1)),
    ('survey records: most P, lower NI benchmark settings', 'lowerNI', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', selectall=1, dist=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', pfloor=1e-8, cumjump=100.0, fspool=1, fspmax=1, survey=1)),
    ('survey records: own minima, west coast benchmark settings', 'westcoast', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', selectall=1, dist=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', pfloor=1e-8, cumjump=100.0, survey=1)),
    ('survey records: pooled minima, kaikoura, cumjump 50, pruned at 1e-4', 'kaikoura', dict(prob='empirical', post=1, fromstart=1, fsorder='trace_or_3d', landroom=1, dscap=15.0, bendtol='mapping', selectall=1, dist=100.0, kagan=90.0, thr=0, budgetby='trace_or_3d', pfloor=1e-4, cumjump=50.0, fspool=1, survey=1)),
    ('lower NI default', 'lowerNI', {}),
    ('lower NI thr 0.01', 'lowerNI', dict(thr=0.01)),
    ('lower NI kagan 90, thr 0.03', 'lowerNI', dict(kagan=90.0, thr=0.03)),
    ('lower NI closest', 'lowerNI', dict(connection='closest')),
    ('lower NI dist 21, cumjump 21, thr 0.01', 'lowerNI', dict(dist=21.0, cumjump=21.0, thr=0.01)),
    ('lower NI dist 21, cumjump 8, thr 0.01', 'lowerNI', dict(dist=21.0, cumjump=8.0, thr=0.01)),
    ('lower NI notebook (dist 21, cumjump 21, taper 0.8, kagan 90, thr 0.01)', 'lowerNI', dict(dist=21.0, cumjump=21.0, taper=0.8, kagan=90.0, thr=0.01)),
    ('lower NI shear-or-unclamping, thr 0.03 (dist 21, cumjump 21, kagan 90)', 'lowerNI', dict(dist=21.0, cumjump=21.0, kagan=90.0, rule='shear_or_unclamping', thr=0.03)),
    ('lower NI minimum (dist 21, cumjump 21, taper 0.8, kagan 90, thr 0.01)', 'lowerNI', dict(landing='minimum', dist=21.0, cumjump=21.0, taper=0.8, kagan=90.0, thr=0.01)),
    ('lower NI minimum, shear-or-unclamping, thr 0.03 (dist 21, cumjump 21, kagan 90)', 'lowerNI', dict(landing='minimum', dist=21.0, cumjump=21.0, kagan=90.0, rule='shear_or_unclamping', thr=0.03)),
    # Kaikoura (2026-12-08): Papatea -> Fidget and Leader: South -> Central are the 387k set's only landings with both
    # directions open and different receivers under 'minimum' (Papatea -> Fidget the one where the directions' outcomes differ)
    ('kaikoura notebook (dist 21, cumjump 21, taper 0.8, kagan 90, thr 0)', 'kaikoura', dict(dist=21.0, cumjump=21.0, taper=0.8, kagan=90.0, thr=0)),
    ('kaikoura minimum (dist 21, cumjump 21, taper 0.8, kagan 90, thr 0)', 'kaikoura', dict(landing='minimum', dist=21.0, cumjump=21.0, taper=0.8, kagan=90.0, thr=0)),
    ('kaikoura minimum, thr 0.01', 'kaikoura', dict(landing='minimum', dist=21.0, cumjump=21.0, taper=0.8, kagan=90.0, thr=0.01)),
    ('kaikoura minimum, beststress, thr 0.01', 'kaikoura', dict(landing='minimum', connection='beststress', dist=21.0, cumjump=21.0, taper=0.8, kagan=90.0, thr=0.01)),
    ('kaikoura minimum, shear-or-unclamping, thr 0.03', 'kaikoura', dict(landing='minimum', rule='shear_or_unclamping', dist=21.0, cumjump=21.0, taper=0.8, kagan=90.0, thr=0.03)),
    ('kaikoura minimum, shear-or-unclamping, thr 0', 'kaikoura', dict(landing='minimum', rule='shear_or_unclamping', dist=21.0, cumjump=21.0, taper=0.8, kagan=90.0, thr=0)),
    # cff_01 (2026-12-10): dCFF at the most favourable friction of the sweep, the same in both models
    ('cff_01, thr 0', 'wellington', dict(rule='cff_01', thr=0.0)),
    ('cff_01, thr 0.03', 'wellington', dict(rule='cff_01', thr=0.03)),
    ('cff_01, minper 1, thr 0', 'wellington', dict(rule='cff_01', minper=1, thr=0.0)),           # one-subsection faults: no model 2
    ('cff_01, closest, minper 1, thr 0', 'wellington', dict(rule='cff_01', connection='closest', minper=1, thr=0.0)),   # pass/fail only
    ('cff_01, mumax 0.8, thr 0.01', 'wellington', dict(rule='cff_01', mumax=0.8, thr=0.01)),
    ('cff_01, closest, thr 0', 'wellington', dict(rule='cff_01', connection='closest', thr=0.0)),
    ('cff_01, beststress, thr 0.01', 'wellington', dict(rule='cff_01', connection='beststress', thr=0.01)),
    ('cff_01, minimum, thr 0', 'wellington', dict(rule='cff_01', landing='minimum', thr=0.0)),
    ('lower NI cff_01 (dist 21, cumjump 21, kagan 90, thr 0)', 'lowerNI', dict(rule='cff_01', dist=21.0, cumjump=21.0, kagan=90.0, thr=0.0)),
    ('kaikoura cff_01, selectall (dist 100, cumjump 50, thr 0)', 'kaikoura', dict(rule='cff_01', selectall=1, dist=100.0, cumjump=50.0, taper=0.8, kagan=90.0, thr=0.0)),
    ('kaikoura cff_01, minimum (dist 21, cumjump 21, thr 0)', 'kaikoura', dict(rule='cff_01', landing='minimum', dist=21.0, cumjump=21.0, taper=0.8, kagan=90.0, thr=0.0)),
    ('kaikoura cff_01, selectall (dist 100, cumjump 50, thr 0.1)', 'kaikoura', dict(rule='cff_01', selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0.1)),
    # selectall (-Dselectall=true; 2026-12-10: a fixed rule of the notebook)
    ('selectall, cumjump 5, thr 0.01', 'wellington', dict(selectall=1, cumjump=5.0, thr=0.01)),
    ('selectall, cumjump 1.5, thr 0.01', 'wellington', dict(selectall=1, cumjump=1.5, thr=0.01)),
    ('selectall, cumjump 5, beststress, thr 0.01', 'wellington', dict(selectall=1, cumjump=5.0, connection='beststress', thr=0.01)),
    # larger radii (2026-12-18, the width rule's cases without it): the trace distances depart most from the 3D ones there
    ('dist 30, thr 0.01', 'wellington', dict(dist=30.0, thr=0.01)),
    ('dist 30, closest, thr 0.01', 'wellington', dict(dist=30.0, connection='closest', thr=0.01)),
    ('dist 30, beststress, thr 0.01', 'wellington', dict(dist=30.0, connection='beststress', thr=0.01)),
    ('dist 30, all, thr 0.03', 'wellington', dict(dist=30.0, connection='all', thr=0.03)),
    ('selectall, cumjump 12, dist 30, thr 0.01', 'wellington', dict(selectall=1, cumjump=12.0, dist=30.0, thr=0.01)),
    ('selectall, beststress, cumjump 30, dist 30, thr 0.01', 'wellington', dict(selectall=1, connection='beststress', cumjump=30.0, dist=30.0, thr=0.01)),
    ('cff_01, selectall, dist 50, kagan 90, thr 0.1', 'wellington', dict(rule='cff_01', selectall=1, dist=50.0, kagan=90.0, thr=0.1)),
    ('lower NI cff_01, selectall (cumjump 30, dist 50, kagan 90, thr 0)', 'lowerNI', dict(rule='cff_01', selectall=1, cumjump=30.0, dist=50.0, kagan=90.0, thr=0.0)),
    ('kaikoura closest (dist 50, cumjump 50, shear-or-unclamping, thr 0)', 'kaikoura', dict(connection='closest', dist=50.0, cumjump=50.0, taper=0.8, kagan=90.0, rule='shear_or_unclamping', thr=0.0)),
    ('kaikoura beststress (dist 50, cumjump 50, shear-or-unclamping, thr 0)', 'kaikoura', dict(connection='beststress', dist=50.0, cumjump=50.0, taper=0.8, kagan=90.0, rule='shear_or_unclamping', thr=0.0)),
    ('lower NI empirical, posterior, selectall (dist 50, cumjump 50, kagan 90, thr 0)', 'lowerNI', dict(prob='empirical', post=1, selectall=1, dist=50.0, cumjump=50.0, kagan=90.0, thr=0)),
    ('lower NI selectall (dist 21, cumjump 21, taper 0.8, kagan 90, thr 0.01)', 'lowerNI', dict(selectall=1, dist=21.0, cumjump=21.0, taper=0.8, kagan=90.0, thr=0.01)),
    # the running-length rule (2026-12-19): a jump no farther in 3D than the rupture's along-strike length so far
    ('running length, selectall, cumjump 30, thr 0.01', 'wellington', dict(runlen=1, selectall=1, cumjump=30.0, thr=0.01)),
    ('running length, cumjump 12, thr 0.01', 'wellington', dict(runlen=1, cumjump=12.0, thr=0.01)),
    ('running length, minper 1, selectall, cumjump 30, thr 0.01', 'wellington', dict(runlen=1, minper=1, selectall=1, cumjump=30.0, thr=0.01)),
    ('running length, beststress, selectall, cumjump 30, thr 0.01', 'wellington', dict(runlen=1, connection='beststress', selectall=1, cumjump=30.0, thr=0.01)),
    ('running length, closest, cumjump 30, thr 0.01', 'wellington', dict(runlen=1, connection='closest', cumjump=30.0, thr=0.01)),
    ('running length, all, cumjump 20', 'wellington', dict(runlen=1, connection='all', cumjump=20.0)),
    ('running length, empirical, selectall, cumjump 30, kagan 90, thr 0.01', 'wellington', dict(runlen=1, prob='empirical', selectall=1, cumjump=30.0, kagan=90.0, thr=0.01)),
    ('lower NI empirical, posterior, selectall, running length (cumjump 50, kagan 90, thr 0)', 'lowerNI', dict(runlen=1, prob='empirical', post=1, selectall=1, cumjump=50.0, kagan=90.0, thr=0)),
    ('kaikoura empirical, posterior, selectall, running length (cumjump 50, kagan 90, thr 0)', 'kaikoura', dict(runlen=1, prob='empirical', post=1, selectall=1, cumjump=50.0, kagan=90.0, thr=0)),
    ('running length (whole rupture), selectall, cumjump 30, thr 0.01', 'wellington', dict(runlen=2, selectall=1, cumjump=30.0, thr=0.01)),
    ('running length (whole rupture), closest, cumjump 30, thr 0.01', 'wellington', dict(runlen=2, connection='closest', cumjump=30.0, thr=0.01)),
    ('lower NI empirical, posterior, selectall, running length (whole rupture, cumjump 50, kagan 90, thr 0)', 'lowerNI', dict(runlen=2, prob='empirical', post=1, selectall=1, cumjump=50.0, kagan=90.0, thr=0)),
    ('lower NI selectall, cumjump 8 (dist 21, shear-or-unclamping, thr 0)', 'lowerNI', dict(selectall=1, dist=21.0, cumjump=8.0, taper=0.8, kagan=90.0, rule='shear_or_unclamping', thr=0.0)),
    ('kaikoura notebook 2026-12-10 (selectall, dist 100, cumjump 50, shear-or-unclamping, thr 0)', 'kaikoura', dict(selectall=1, dist=100.0, cumjump=50.0, taper=0.8, kagan=90.0, rule='shear_or_unclamping', thr=0.0)),
    # the stress test's slip (2026-12-21, -Dslip=area): each model's sources by the average slip of a rupture of their
    # area. At thr 0 the test's outcomes are the unit slip's, and only the ranking across departures can differ; each
    # connection rule and stress test, the taper, 'minimum', and the notebook's settings
    ('slip area', 'wellington', dict(slip='area')),
    ('slip area, thr 0', 'wellington', dict(slip='area', thr=0.0)),
    ('slip area, thr 0.001', 'wellington', dict(slip='area', thr=0.001)),
    ('slip area, taper 0.8, thr 0.001', 'wellington', dict(slip='area', taper=0.8, thr=0.001)),
    ('slip area, taper 0.8, thr 0.03', 'wellington', dict(slip='area', taper=0.8, thr=0.03)),
    ('slip area, beststress, thr 0.001', 'wellington', dict(slip='area', connection='beststress', thr=0.001)),
    ('slip area, closest, thr 0.03', 'wellington', dict(slip='area', connection='closest', thr=0.03)),
    ('slip area, all, thr 0.03', 'wellington', dict(slip='area', connection='all', thr=0.03)),
    ('slip area, shear-or-unclamping, thr 0.03', 'wellington', dict(slip='area', rule='shear_or_unclamping', thr=0.03)),
    ('slip area, cff_01, thr 0.03', 'wellington', dict(slip='area', rule='cff_01', thr=0.03)),
    ('slip area, minimum, thr 0.001', 'wellington', dict(slip='area', landing='minimum', thr=0.001)),
    ('slip area, empirical, posterior, selectall, cumjump 30, dist 30, kagan 90, taper 0.8, thr 0.001', 'wellington',
     dict(slip='area', prob='empirical', post=1, selectall=1, cumjump=30.0, dist=30.0, kagan=90.0, taper=0.8, thr=0.001)),
    ('slip area, edge midpoints, thr 0.001', 'wellington', dict(slip='area', jpts='edge_midpoints', thr=0.001)),
    ('lower NI slip area, empirical, posterior, selectall (dist 50, cumjump 50, kagan 90, thr 0.001)', 'lowerNI',
     dict(slip='area', prob='empirical', post=1, selectall=1, dist=50.0, cumjump=50.0, kagan=90.0, thr=0.001)),
    ('kaikoura slip area, empirical, posterior, selectall (dist 100, cumjump 50, kagan 90, taper 0.8, thr 0.001)', 'kaikoura',
     dict(slip='area', prob='empirical', post=1, selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, taper=0.8, thr=0.001)),
    ('kaikoura slip area, minimum (dist 21, cumjump 21, kagan 90, thr 0.01)', 'kaikoura',
     dict(slip='area', landing='minimum', dist=21.0, cumjump=21.0, kagan=90.0, thr=0.01)),
]


def areas_file(work, tmp):
    """The subsections' areas (section_areas.py, the conserved probability's) of the geometry cache's fault sections,
    written once into tmp."""
    f = os.path.join(tmp, 'section_areas.csv')
    if not os.path.exists(f):
        sys.path.insert(0, os.path.join(HERE, '..'))
        from section_areas import write_areas
        write_areas(json.load(open(os.path.join(work, 'cache.json')))['fault_sections'], f)
    return f


def nodes_file(tmp):
    """TEST_NODES as Build's nodes csv (node,M0_MPa,dsig_MPa,weight), written once into tmp."""
    f = os.path.join(tmp, 'prob_nodes.csv')
    if not os.path.exists(f):
        with open(f, 'w') as o:
            o.write('node,M0_MPa,dsig_MPa,weight\n')
            for k, (m, d, w) in enumerate(TEST_NODES):
                o.write(f'{k},{m!r},{d!r},{w!r}\n')
    return f


def posterior_file(tmp):
    """The empirical probability's posterior (scripts/calibration/empirical_posterior.py), written once into tmp."""
    f = os.path.join(tmp, 'prob_posterior.csv')
    if not os.path.exists(f):
        sys.path.insert(0, os.path.join(HERE, '..', 'calibration'))
        from empirical_posterior import write_posterior
        write_posterior(f)
    return f


def fs_exact_file(work):
    """(2026-12-28) The exact 3D distances of every near.csv pair of the geometry cache (-Dfsexact): since 2026-12-29 its
    own exact3_all.csv (caches.exact3_file)."""
    sys.path.insert(0, os.path.join(HERE, '..'))
    import caches
    return caches.exact3_file(work)   # (2026-12-29: the geometry cache's own)


def ds_exact_file(work, tmp, cap, wshare=None):
    """The exact 3D distances where near.csv's cannot decide the dip-slip cap (exact_dist3.py) of the geometry cache's
    pairs, written once per cap and strike-slip share into tmp."""
    wshare = wshare or 'component'
    f = os.path.join(tmp, f'ds_cap_exact_{cap!r}_{wshare}.csv')
    if not os.path.exists(f):
        sys.path.insert(0, os.path.join(HERE, '..'))
        from exact_dist3 import exact_dist3
        exact_dist3(json.load(open(os.path.join(work, 'cache.json')))['fault_sections'], work, float(cap), f, wshare)
    return f


def java_build(work, subset_file, cfg, classes, jar, threads=4, tmp=None, stiff_dir=None, timeout=None, mem='8g'):
    out = os.path.join(tmp, 'java.bin')
    args = ['java', f'-Xmx{mem}', '-Xss64m'] + (['-Dselectall=true'] if cfg['selectall'] else []) + [f'-Djumppoints={cfg["jpts"]}'] + ([f'-Dmaxpath={cfg["maxpath"]}'] if cfg['maxpath'] is not None else []) + (['-Dslip=area', f'-Dareas={areas_file(work, tmp)}'] if cfg['slip'] == 'area' else []) + ([f'-Dpfloor={cfg["pfloor"]!r}'] if cfg['pfloor'] else []) + ([f'-Dbendtol={cfg["bendtol"]}'] if cfg['bendtol'] else []) + ([f'-Dwshare={cfg["wshare"]}'] if cfg['wshare'] else []) + (['-Dleastjump=true'] if cfg['leastjump'] else []) + (['-Dlandroom=true'] if cfg['landroom'] else []) + (['-Dljdirect=true'] if cfg['ljdirect'] else []) + (['-Dplusclosest=true'] if cfg['plusclosest'] else []) + ((['-Dfromstart=true', f'-Dfsorder={cfg["fsorder"]}'] + ([f'-Dfsexact={fs_exact_file(work)}'] if cfg['fsorder'] in ('trace_or_3d', 'pareto') else []) + ([f'-Dbudgetby={cfg["budgetby"]}'] if cfg['budgetby'] != 'trace' else []) + (['-Dfspool=true'] if cfg['fspool'] else []) + (['-Dfspmax=true'] if cfg['fspmax'] else []) + ([f'-Dwalkcheck={cfg["walkcheck"]}'] if cfg['walkcheck'] != 'off' else []) + (['-Djumpland=true'] if cfg['jumpland'] else []) + ([f'-Dsurvey={os.path.join(tmp, "survey.bin.gz")}'] if cfg['survey'] else [])) if cfg['fromstart'] else []) + ([f'-Ddscap={float(cfg["dscap"])!r}', f'-Ddscapexact={ds_exact_file(work, tmp, float(cfg["dscap"]), cfg["wshare"])}'] if cfg['dscap'] else []) + ['-cp', f'{classes}:{jar}', 'Build', work, subset_file, '1000000000',
            str(threads), '30', out, f'{cfg["mumax"]}', {1: 'running_length', 2: 'running_length_total'}.get(cfg['runlen'], f'{cfg["dist"]}'), f'{cfg["thr"]}', f'{cfg["turn"]}',
            cfg['connection'], str(cfg['minper']), f'{cfg["kagan"]}', str(cfg['glob']), str(cfg['noindirect']),
            f'{cfg["tol"]}', stiff_dir or work, f'{cfg["cumjump"] or 0}', f'{cfg["taper"] or 0}', cfg['rule']]
    cons, emp = cfg['prob'] == 'conserved', cfg['prob'] == 'empirical'
    if cfg['landing'] != 'subsection' or cons or emp:
        args += ['distance', '0', '0', 'none', 'coulomb', cfg['landing']]   # (args 20-24: placeholders since 2026-12-14)
    if cons or emp:
        args += ['none', 'total']   # (args 26-27: placeholders since 2026-12-18, the width rule retired)
    if cons:   # the conserved probability (args 28-31), at the notebook's parameters (Reference's defaults)
        args += ['conserved', areas_file(work, tmp)] + ([nodes_file(tmp)] if cfg['pnodes'] else ['0.87', '8.75'])
    if emp:    # the empirical probability (args 28-32)
        args += ['empirical'] + ([posterior_file(tmp)] if cfg['post'] else [repr(x) for x in TEST_PLAM])
        if cfg['dsb'] is not None:   # the weight on dip-slip bends charged (2026-12-18 late)
            args += [repr(float(cfg['dsb']))]
    try:   # timeout (the mutation tests): a broken Build can loop forever inside a stress test, where its own deadline is not checked
        r = subprocess.run(args, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return None, f'Build did not finish within {timeout} s'
    if r.returncode:
        return None, r.stdout + r.stderr
    import re
    m = re.search(r'emitted (\d+), unique (\d+); jump tests (\d+), passed (\d+)', r.stdout)
    counts = dict(emitted=int(m.group(1)), unique=int(m.group(2)), tests=int(m.group(3)), passed=int(m.group(4)))
    m = re.search(r'pruned at P <= \S+: (\d+) paths cut', r.stdout)   # (2026-12-21) -Dpfloor's count, compared with the reference's
    if m:
        counts['pruned'] = int(m.group(1))
    m = re.search(r'of (\d+) candidate landings, (\d+) left out \((\d+) of them rake \+-90', r.stdout)   # (2026-12-22) -Ddscap's counts
    if m:
        counts['dscap_left'], counts['dscap_left90'] = int(m.group(2)), int(m.group(3))
    m = re.search(r'least jumping: (\d+) planned walks .*?; (\d+) jump landings left out .*?; (\d+) planned jumps dropped .*?; (\d+) route crossings checked .*?, (\d+) of them refused', r.stdout)   # (2026-12-22) -Dleastjump's counts, compared with the reference's
    if m:
        counts['lj_walks'], counts['lj_covered'], counts['lj_dropped'], counts['lj_route_checked'], counts['lj_route_refused'] = (int(x) for x in m.groups())
    m = re.search(r'plus closest: (\d+) closest crossings planned', r.stdout)   # (2026-12-23) -Dplusclosest's count
    if m:
        counts['closest_added'] = int(m.group(1))
    m = re.search(r'least jumping from each start: (\d+) arrivals taken from the queues, (\d+) of them dropped', r.stdout)   # (2026-12-27) -Dfromstart's counts
    if m:
        counts['fs_arrivals'], counts['fs_dropped'] = int(m.group(1)), int(m.group(2))
    m = re.search(r"least jumping from each start \(trace_or_3d\): the least trace jump's search (\d+) arrivals, (\d+) dropped; the least 3D jump's search (\d+) arrivals, (\d+) dropped; the writing search (\d+) arrivals, (\d+) dropped \((\d+) of them where (?:neither|no) search reached the landing\), (\d+) kept by the trace jump, (\d+) by the 3D jump alone", r.stdout)   # (2026-12-28) trace_or_3d's counts
    if m:
        for k, v in zip(FS3_COUNTS, m.groups()):
            counts[k] = int(v)
    m = re.search(r"pooled minima \(-Dfspool\): the least trace jump lowered by the 3D (?:or P )?search's routes at (\d+) subsections, the least 3D jump by the trace (?:or P )?search's at (\d+) \(over every start\); leasts that no route the writing search follows attains: (\d+) on the traces, (\d+) in 3D", r.stdout)   # (2026-12-29) -Dfspool's counts
    if m:
        for k, v in zip(POOL_COUNTS, m.groups()):
            counts[k] = int(v)
    m = re.search(r"the most P \(-Dfspmax\): the P search (\d+) arrivals, (\d+) dropped; its most P raised by the trace or 3D search's routes at (\d+) subsections, and its routes lowered the least trace jump below both other searches' at (\d+) subsections and the least 3D jump at (\d+) \(over every start\); the writing search kept (\d+) arrivals by P alone; most P that no route the writing search follows attains: (\d+)", r.stdout)   # (2026-12-30) -Dfspmax's counts
    if m:
        for k, v in zip(PMAX_COUNTS, m.groups()):
            counts[k] = int(v)
    m = re.search(r'walk check: (\d+) steps checked, (\d+) stopped by the turn or Kagan checks, (\d+) without receivers, (\d+) by the stress test; (\d+) not stress-tested', r.stdout)   # (2026-12-30) -Dwalkcheck's counts
    if m:
        for k, v in zip(WC_COUNTS, m.groups()):
            counts[k] = int(v)
    m = re.search(r'least jumping from each start \(pareto\): (\d+) arrivals taken from the queues, (\d+) of them refused', r.stdout)   # (2026-12-30) Pareto's counts
    if m:
        counts['pa_arr'], counts['pa_drop'] = int(m.group(1)), int(m.group(2))
    m = re.search(r'landings from a jump: (\d+) walks across junctions followed', r.stdout)   # (2026-12-30) -Djumpland's count
    if m:
        counts['jl_walks'] = int(m.group(1))
    m = re.search(r'direct crossings: (\d+) counted', r.stdout)   # (2026-12-22 late) -Dljdirect's count, compared with the reference's
    if m:
        counts['lj_direct'] = int(m.group(1))
    m = re.search(r'running length: (\d+) landing subsections left out', r.stdout)   # (2026-12-19) Build's own count, not compared: shows the rule binds
    if m:
        counts['runlen_out'] = int(m.group(1))
    rp = os.path.join(tmp, 'java_relp.bin')                     # the relative Coulomb P per rupture ('bestpair', 2026-12-14)
    counts['relp'] = None
    if os.path.exists(rp):
        import numpy as np
        counts['relp'] = np.fromfile(rp, dtype='>f8').astype(float)
        os.remove(rp)
    pn = os.path.join(tmp, 'java_pnodes.bin')                   # the conserved P at each parameter node (2026-12-15)
    counts['pnodes'] = None
    if os.path.exists(pn):
        import numpy as np
        counts['pnodes'] = np.fromfile(pn, dtype='>f4').astype(np.float32).reshape(-1, len(TEST_NODES))
        os.remove(pn)
    px = os.path.join(tmp, 'java_pexp.bin')                     # the empirical P's exposures (2026-12-16)
    counts['pexp'] = None
    if os.path.exists(px):
        import numpy as np
        counts['pexp'] = np.fromfile(px, dtype='>f8').astype(float).reshape(-1, 5)   # (X_BEND_SS the fifth since 2026-12-18 late)
        os.remove(px)
    return (read_ruptures(out), counts), r.stdout


def compare(java, ref):
    (jr, jc) = java
    a = {tuple(sorted(x)) for x in jr}
    b = {tuple(sorted(x)) for x in ref.out}
    rc = dict(ref.counts)
    rc['unique'] = len(ref.out)
    problems = []
    if len(jr) != len(a):
        problems.append(f'Build wrote {len(jr) - len(a)} duplicate ruptures')
    if a != b:
        problems.append(f'ruptures differ: {len(a - b)} only in Build, {len(b - a)} only in the reference')
    for k in ('emitted', 'unique', 'tests', 'passed') + (('pruned',) if 'pruned' in rc or 'pruned' in jc else ()) \
            + (('dscap_left', 'dscap_left90') if 'dscap_left' in rc or 'dscap_left' in jc else ()) \
            + (('lj_walks', 'lj_covered', 'lj_dropped', 'lj_route_checked', 'lj_route_refused') if 'lj_walks' in rc or 'lj_walks' in jc else ()) \
            + (('lj_direct',) if 'lj_direct' in rc or 'lj_direct' in jc else ()) \
            + (('closest_added',) if 'closest_added' in rc or 'closest_added' in jc else ()) \
            + (('fs_arrivals', 'fs_dropped') if 'fs_arrivals' in rc or 'fs_arrivals' in jc else ()) \
            + (FS3_COUNTS if 'fs_arr_t' in rc or 'fs_arr_t' in jc else ()) \
            + (POOL_COUNTS if 'fs_pool_t' in rc or 'fs_pool_t' in jc else ()) \
            + (PMAX_COUNTS if 'pm_arr' in rc or 'pm_arr' in jc else ()) \
            + (WC_COUNTS if 'wc_steps' in rc or 'wc_steps' in jc else ()) \
            + (('jl_walks',) if 'jl_walks' in rc or 'jl_walks' in jc else ()) \
            + (PA_COUNTS if 'pa_arr' in rc or 'pa_arr' in jc else ()):
        if jc.get(k) != rc.get(k):
            problems.append(f'{k}: Build {jc[k]}, reference {rc[k]}')
    # the relative Coulomb P ('bestpair', 2026-12-14): each rupture's, to the bit (the same sums, medians and products).
    # The conserved P (2026-12-15): within 1e-9 relative, and 0 exactly where the reference's is 0
    pm = getattr(ref, 'pmax', None)
    if ref.connection == 'bestpair' and a == b:
        cons, emp = getattr(ref, 'pcons', False), getattr(ref, 'pemp', False)
        lab = 'conserved P' if cons else ('empirical P' if emp else 'relative P')
        tol = (1e-9 if ref.plam is not None else 1e-6) if emp else 1e-9
        jp = jc.get('relp')
        if jp is None or len(jp) != len(jr):
            problems.append(f'{lab}: Build wrote none, or not one per rupture')
        else:
            def differ(x, y):
                if not (cons or emp):
                    return x != y
                return (x == 0) != (y == 0) or abs(x - y) > tol * max(abs(x), abs(y))
            bad = [(float(x), pm[tuple(sorted(r))]) for r, x in zip(jr, jp) if differ(x, pm[tuple(sorted(r))])]
            if bad:
                rel = max(abs(x - y) / max(abs(y), 1e-300) for x, y in bad)
                problems.append(f'{lab}: {len(bad)} of {len(jr)} ruptures differ (largest relative difference {rel:.1e}; e.g. Build {bad[0][0]!r}, reference {bad[0][1]!r})')
        # parameter nodes: the best path's log10 P at each node, float32, within 1e-6 relative (-inf where P is 0)
        if cons and len(getattr(ref, 'pw', ())) > 1:
            jn = jc.get('pnodes')
            if jn is None or len(jn) != len(jr):
                problems.append('conserved P at the nodes: Build wrote none, or not one row per rupture')
            else:
                import numpy as np
                nbad = 0
                for r, row in zip(jr, jn):
                    w = np.array(ref.pbest[tuple(sorted(r))][1], np.float32); fin = ~np.isinf(w)
                    if not (np.array_equal(np.isinf(row), ~fin) and np.all(np.abs(row[fin] - w[fin]) <= 1e-6 * np.maximum(1, np.abs(w[fin])))):
                        nbad += 1
                if nbad:
                    problems.append(f'conserved P at the nodes: {nbad} of {len(jr)} ruptures differ')
        # the empirical P's exposures: Build's give the rupture's P (by the reference's own f); with one value per length
        # scale, they are the reference's best path's, within 1e-9 (a path of equal P but other exposures is another path)
        if emp:
            jx = jc.get('pexp')
            if jx is None or len(jx) != len(jr):
                problems.append('empirical exposures: Build wrote none, or not one row per rupture')
            else:
                nbad = nbad2 = 0
                for r, row in zip(jr, jx):
                    key = tuple(sorted(r)); pr = pm[key]
                    if differ(ref.p_exp(tuple(float(v) for v in row)), pr):
                        nbad += 1
                    # X_BEND_SS (the fifth) only where it enters P (dip-slip bends' weight below 1): at 1, paths of one P
                    # may differ in it alone (a rupture walked either way over a junction), and the last bit of X_BEND, which
                    # Java and Python may round apart, then picks the path (found 2026-12-18 late)
                    ix = [0, 1, 2, 3] + ([4] if ref.ebc < 1 else [])
                    if ref.plam is not None and any(abs(row[q] - ref.pbest[key][1][q]) > 1e-9 * max(1.0, abs(ref.pbest[key][1][q])) for q in ix):
                        nbad2 += 1
                if nbad:
                    problems.append(f'empirical exposures: {nbad} of {len(jr)} ruptures\' exposures do not give their P')
                if nbad2:
                    problems.append(f'empirical exposures: {nbad2} of {len(jr)} ruptures\' differ from the reference\'s best path\'s')
    # the stored path (2026-12-09): each set is stored by a path with its smallest total jump, as the reference walks them
    # (the unused order-of-travel lines here before checked nothing)
    best = getattr(ref, 'best', None)
    if best is not None and a == b:
        wrong = sum(1 for x in jr if tuple(int(v) for v in x) not in best[tuple(sorted(x))][1])
        if wrong:
            problems.append(f'stored path: {wrong} ruptures not stored by a smallest-total-jump path')
    return problems, rc


def reference(work, name, sub, ch, tmp, stiff_cache, stiff_dir=None):
    """The reference builder's result for one case (stiff_cache: per region, filled here)."""
    cfg = dict(DEFAULT, **ch)
    sf = os.path.join(SUBSETS, f'subset_{sub}.txt')
    if sub not in stiff_cache:
        stiff_cache[sub] = Work(work, sf, stiff_dir).stiffness()
    return Reference(
        work, sf, cfg['dist'], cfg['thr'], cfg['turn'], cfg['connection'], cfg['minper'], cfg['kagan'],
        bool(cfg['glob']), bool(cfg['noindirect']), cfg['tol'], cfg['mumax'], stiff=stiff_cache[sub],
        cumjump=cfg['cumjump'], taper=cfg['taper'], rule=cfg['rule'], landing=cfg['landing'], selectall=cfg['selectall'],
        prob=cfg['prob'],
        areas=areas_file(work, tmp) if cfg['prob'] == 'conserved' or cfg['slip'] == 'area' else None,
        pnodes=nodes_file(tmp) if cfg['pnodes'] else None,
        posterior=posterior_file(tmp) if cfg['prob'] == 'empirical' and cfg['post'] else None,
        plam=TEST_PLAM if cfg['prob'] == 'empirical' and not cfg['post'] else None,
        ds_bend_charged=1.0 if cfg['dsb'] is None else cfg['dsb'], runlen=int(cfg['runlen']),
        jump_points=cfg['jpts'], maxpath=cfg['maxpath'], slip=cfg['slip'], pfloor=cfg['pfloor'], bend_tol=cfg['bendtol'],
        ds_cap=cfg['dscap'], ds_exact=ds_exact_file(work, tmp, float(cfg['dscap']), cfg['wshare']) if cfg['dscap'] else None,
        w_share=cfg['wshare'] or 'component', leastjump=bool(cfg['leastjump']),
        land_room=bool(cfg['landroom']), ljdirect=bool(cfg['ljdirect']), plus_closest=bool(cfg['plusclosest']),
        from_start=cfg['fsorder'] if cfg['fromstart'] else False,
        fs_exact=fs_exact_file(work) if cfg['fromstart'] and cfg['fsorder'] in ('trace_or_3d', 'pareto') else None,
        budget_by=cfg['budgetby'], fs_pool=bool(cfg['fspool']), fs_pmax=bool(cfg['fspmax']),
        walk_check=cfg['walkcheck'], jump_land=bool(cfg['jumpland'])).run()


def prune_exact(pruned, full, floor):
    """(2026-12-21) Build with -Dpfloor against the same Build without it: the ruptures must be exactly those with P above
    the floor, each with the same P and exposures (to the bit). Returns the problems and the number of ruptures whose
    stored path differs (allowed: a set's least-jump path may be one cut at the floor, another of its paths then stored)."""
    import numpy as np
    (pr, pc), (fr, fc) = pruned, full
    problems = []
    if pc.get('relp') is None or fc.get('relp') is None:
        return ['pruning: no P written'], 0
    kp = {tuple(sorted(r)): k for k, r in enumerate(pr)}
    kf = {tuple(sorted(r)): k for k, r in enumerate(fr)}
    want = {k for k, i in kf.items() if fc['relp'][i] > floor}
    if set(kp) != want:
        problems.append(f'pruning: {len(set(kp) - want)} ruptures only with it, {len(want - set(kp))} above the floor only without')
    both = [k for k in kp if k in kf]
    dp = sum(1 for k in both if pc['relp'][kp[k]] != fc['relp'][kf[k]])
    if dp:
        problems.append(f'pruning: {dp} of {len(both)} ruptures\' P differ from the unpruned build\'s')
    if pc.get('pexp') is not None and fc.get('pexp') is not None:
        dx = sum(1 for k in both if not np.array_equal(pc['pexp'][kp[k]], fc['pexp'][kf[k]]))
        if dx:
            problems.append(f'pruning: {dx} of {len(both)} ruptures\' exposures differ from the unpruned build\'s')
    moved = sum(1 for k in both if tuple(pr[kp[k]]) != tuple(fr[kf[k]]))
    if not len(want):
        problems.append('pruning: no rupture above the floor (the case tests nothing)')
    elif len(want) == len(fr):
        problems.append('pruning: nothing at or below the floor (the case tests nothing)')
    return problems, moved


def survey_check(tmp, ruptures, jout, parent):
    """(2026-12-29) Build's -Dsurvey records (survey.py) against the build itself: the ruptures they rebuild are its set
    (each stored path's ends and length, the emitted and unique counts), each arrival kept meets a criterion and each
    refused neither (under the most P, its P against the most P there too), its log's counts."""
    import survey
    path = os.path.join(tmp, 'survey.bin.gz')
    if not os.path.isfile(path):
        return ['survey: no records']
    R = survey.read_records(path)
    rb = survey.rebuild(R, parent)
    fails, _ = survey.validate(R, rb, parent, survey.log_counts(jout), {'java.bin': survey.bin_of(ruptures, rb['z'])},
                               lambda *_: None, equal=('java.bin',))
    os.remove(path)
    return ['survey: ' + f for f in fails]


def run_cases(work, classes, jar, cases, log=print, stiff_cache=None, stiff_dir=None, ref_cache=None, stop_on_fail=False,
              threads=4, timeout=None):
    """Build against the reference on each case. ref_cache (case name -> reference result): computed references are kept
    there and reused (the mutation tests: one reference per case for every mutant). stop_on_fail: stop at the first
    failing case."""
    stiff_cache = {} if stiff_cache is None else stiff_cache
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        for name, sub, ch in cases:
            cfg = dict(DEFAULT, **ch)
            sf = os.path.join(SUBSETS, f'subset_{sub}.txt')
            if sub not in stiff_cache:
                stiff_cache[sub] = Work(work, sf, stiff_dir).stiffness()
            t0 = time.time()
            java, jout = java_build(work, sf, cfg, classes, jar, threads=threads, tmp=tmp, stiff_dir=stiff_dir, timeout=timeout)
            t1 = time.time()
            # no reference when Build failed: a case that runs Build out of memory would take the reference hours
            if java is None:
                ref = None
            elif ref_cache is not None and name in ref_cache:
                ref = ref_cache[name]
            else:
                ref = reference(work, name, sub, ch, tmp, stiff_cache, stiff_dir)
                if ref_cache is not None:
                    ref_cache[name] = ref
            t2 = time.time()
            if java is None:
                problems, rc = ['Build failed: ' + jout.strip().splitlines()[-1] if jout.strip() else 'Build failed'], {}
            else:
                problems, rc = compare(java, ref)
            if java is not None and cfg['survey']:   # (2026-12-29) -Dsurvey's records against this build
                problems += survey_check(tmp, java[0], jout, Work(work, sf, stiff_dir).parent)
            pnote = ''
            if java is not None and cfg['pfloor']:   # (2026-12-21) and against the same Build without the floor
                full, fout = java_build(work, sf, dict(cfg, pfloor=None), classes, jar, threads=threads, tmp=tmp, stiff_dir=stiff_dir, timeout=timeout)
                if full is None:
                    problems.append('Build without the floor failed')
                else:
                    pp, moved = prune_exact(java, full, cfg['pfloor'])
                    problems += pp
                    pnote = (f'  [pruned at {cfg["pfloor"]:g}: {len(java[0]):,} of {len(full[0]):,} kept, {java[1].get("pruned", 0):,} paths cut; '
                             f'{moved} stored by another path]')
            ok = not problems
            results.append(dict(case=name, subset=sub, config=cfg, ok=ok, problems=problems, reference=rc,
                                java={k: v for k, v in java[1].items() if k not in ('relp', 'pnodes', 'pexp')} if java else None, java_s=round(t1 - t0, 1), ref_s=round(t2 - t1, 1)))
            log(f'  {"PASS" if ok else "FAIL"}  {name:32s} {sub:10s} unique {rc.get("unique", "-"):>6}  '
                f'tests {rc.get("tests", "-"):>7}  ({t1 - t0:.0f} s / {t2 - t1:.0f} s)'
                + (f'  [running length: {java[1]["runlen_out"]:,} left out]' if java and 'runlen_out' in java[1] else '')
                + (f'  [dip-slip cap: {java[1]["dscap_left"]:,} candidates left out, {java[1]["dscap_left90"]:,} of them rake 90]' if java and 'dscap_left' in java[1] else '') + pnote
                + ('' if ok else '  ' + '; '.join(problems)))
            if stop_on_fail and not ok:
                break
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('work', help='the geometry cache folder')
    ap.add_argument('--stiff', default=None, help='the stiffness cache folder (default: work)')
    ap.add_argument('--classes', default=os.path.join(HERE, '..', 'classes'))
    ap.add_argument('--jar', default=JAR)
    ap.add_argument('--quick', action='store_true')
    ap.add_argument('--cases', default=None)
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    cases = CASES
    if a.quick:
        cases = [c for c in cases if c[1] == 'wellington']
    if a.cases:
        want = set(x.strip() for x in a.cases.split(';'))
        cases = [c for c in cases if c[0] in want]
    print(f'differential tests: {len(cases)} cases, Build from {a.classes}')
    res = run_cases(a.work, a.classes, a.jar, cases, stiff_dir=a.stiff)
    nf = sum(not r['ok'] for r in res)
    print(f'{len(res) - nf} of {len(res)} cases agree' + ('' if not nf else f'; {nf} FAILED'))
    if a.out:
        json.dump(res, open(a.out, 'w'), indent=1)
    sys.exit(1 if nf else 0)


if __name__ == '__main__':
    main()
