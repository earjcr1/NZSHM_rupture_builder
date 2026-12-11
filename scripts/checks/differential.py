"""Differential tests (2026-12-07): Build.java against the reference builder (reference_build.py), on small regions, over
a matrix of settings: each knob and fixed rule moved from the default in turn. Each case passes when both builders give
the same ruptures (as sets of subsections) and the same counters (emitted, jump tests, passed).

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

DEFAULT = dict(dist=15.0, thr=0.1, turn=135.0, connection='bestpair', minper=2, kagan=180.0, glob=1, noindirect=1,
               tol=0.15, mumax=1.0, cumjump=None, taper=None, rule='cff', jump_limit='distance', pmin=None, sdrop=3.0,
               pscore='coulomb', landing='subsection', selectall=0, widths=0, width_mode='total')
# (name, subset, changes from DEFAULT)
CASES = [
    ('default', 'wellington', {}),
    ('thr 0.01', 'wellington', dict(thr=0.01)),
    ('thr 0.03', 'wellington', dict(thr=0.03)),
    ('kagan 90', 'wellington', dict(kagan=90.0)),
    ('kagan 60, thr 0.01', 'wellington', dict(kagan=60.0, thr=0.01)),
    ('turn 90', 'wellington', dict(turn=90.0)),
    ('turn 60, thr 0.01', 'wellington', dict(turn=60.0, thr=0.01)),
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
    ('cumjump 0.01, thr 0.01', 'wellington', dict(cumjump=0.01, thr=0.01)),   # junction jumps only (they count 0; a third of Wellington's are 0.02-0.11 km in OpenSHA's distance)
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
    # JUMP_LIMIT 'stress' (2026-12-08): the product of P = min(1, slip so far x score / sdrop) >= pmin, in place of the total
    # distance; each connection rule, both stress tests and both P scores
    ('stress pmin 0.01', 'wellington', dict(jump_limit='stress', pmin=0.01)),
    ('stress pmin 0.1, thr 0.01', 'wellington', dict(jump_limit='stress', pmin=0.1, thr=0.01)),
    ('stress pmin 0.001, sdrop 1, thr 0.01', 'wellington', dict(jump_limit='stress', pmin=0.001, sdrop=1.0, thr=0.01)),
    ('stress pmin 0.3, sdrop 0.05, thr 0.01 (P often capped at 1)', 'wellington', dict(jump_limit='stress', pmin=0.3, sdrop=0.05, thr=0.01)),
    ('stress pmin 0.01, closest, thr 0.01', 'wellington', dict(jump_limit='stress', pmin=0.01, connection='closest', thr=0.01)),
    ('stress pmin 0.01, beststress, thr 0.01', 'wellington', dict(jump_limit='stress', pmin=0.01, connection='beststress', thr=0.01)),
    ('stress pmin 0.01, all', 'wellington', dict(jump_limit='stress', pmin=0.01, connection='all')),
    ('stress pmin 0.01, taper 0.8, thr 0', 'wellington', dict(jump_limit='stress', pmin=0.01, taper=0.8, thr=0.0)),
    ('stress pmin 0.01, shear-or-unclamping, thr 0.03, P coulomb', 'wellington', dict(jump_limit='stress', pmin=0.01, rule='shear_or_unclamping', thr=0.03, taper=0.8)),
    ('stress pmin 0.01, shear-or-unclamping, thr 0.03, P stress_test', 'wellington', dict(jump_limit='stress', pmin=0.01, rule='shear_or_unclamping', thr=0.03, pscore='stress_test')),
    ('stress pmin 0.01, shear-or-unclamping, beststress, thr 0.05, P coulomb', 'wellington', dict(jump_limit='stress', pmin=0.01, rule='shear_or_unclamping', connection='beststress', thr=0.05)),
    ('stress pmin 0.01, shear-or-unclamping, all, thr 0.05, P coulomb', 'wellington', dict(jump_limit='stress', pmin=0.01, rule='shear_or_unclamping', connection='all', thr=0.05)),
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
    ('minimum, stress pmin 0.01, thr 0.01', 'wellington', dict(landing='minimum', jump_limit='stress', pmin=0.01, thr=0.01)),
    ('minimum, stress pmin 0.01, beststress, thr 0.01', 'wellington', dict(landing='minimum', jump_limit='stress', pmin=0.01, connection='beststress', thr=0.01)),
    ('minimum, stress pmin 0.01, all', 'wellington', dict(landing='minimum', jump_limit='stress', pmin=0.01, connection='all')),
    ('minimum, stress pmin 0.01, shear-or-unclamping, thr 0.03, P coulomb', 'wellington', dict(landing='minimum', jump_limit='stress', pmin=0.01, rule='shear_or_unclamping', thr=0.03, taper=0.8)),
    ('lower NI default', 'lowerNI', {}),
    ('lower NI thr 0.01', 'lowerNI', dict(thr=0.01)),
    ('lower NI kagan 90, thr 0.03', 'lowerNI', dict(kagan=90.0, thr=0.03)),
    ('lower NI closest', 'lowerNI', dict(connection='closest')),
    ('lower NI dist 21, cumjump 21, thr 0.01', 'lowerNI', dict(dist=21.0, cumjump=21.0, thr=0.01)),
    ('lower NI dist 21, cumjump 8, thr 0.01', 'lowerNI', dict(dist=21.0, cumjump=8.0, thr=0.01)),
    ('lower NI notebook (dist 21, cumjump 21, taper 0.8, kagan 90, thr 0.01)', 'lowerNI', dict(dist=21.0, cumjump=21.0, taper=0.8, kagan=90.0, thr=0.01)),
    ('lower NI shear-or-unclamping, thr 0.03 (dist 21, cumjump 21, kagan 90)', 'lowerNI', dict(dist=21.0, cumjump=21.0, kagan=90.0, rule='shear_or_unclamping', thr=0.03)),
    ('lower NI stress pmin 0.001 (dist 21, taper 0.8, kagan 90, thr 0.01)', 'lowerNI', dict(dist=21.0, jump_limit='stress', pmin=0.001, taper=0.8, kagan=90.0, thr=0.01)),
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
    ('kaikoura minimum, stress pmin 0.01, thr 0.01', 'kaikoura', dict(landing='minimum', jump_limit='stress', pmin=0.01, dist=21.0, taper=0.8, kagan=90.0, thr=0.01)),
    # cff_01 (2026-12-10): dCFF at the most favourable friction of the sweep, the same in both models
    ('cff_01, thr 0', 'wellington', dict(rule='cff_01', thr=0.0)),
    ('cff_01, thr 0.03', 'wellington', dict(rule='cff_01', thr=0.03)),
    ('cff_01, minper 1, thr 0', 'wellington', dict(rule='cff_01', minper=1, thr=0.0)),           # one-subsection faults: no model 2
    ('cff_01, closest, minper 1, thr 0', 'wellington', dict(rule='cff_01', connection='closest', minper=1, thr=0.0)),   # pass/fail only
    ('cff_01, mumax 0.8, thr 0.01', 'wellington', dict(rule='cff_01', mumax=0.8, thr=0.01)),
    ('cff_01, closest, thr 0', 'wellington', dict(rule='cff_01', connection='closest', thr=0.0)),
    ('cff_01, beststress, thr 0.01', 'wellington', dict(rule='cff_01', connection='beststress', thr=0.01)),
    ('cff_01, minimum, thr 0', 'wellington', dict(rule='cff_01', landing='minimum', thr=0.0)),
    ('cff_01, stress pmin 0.01, P stress_test, thr 0.01', 'wellington', dict(rule='cff_01', jump_limit='stress', pmin=0.01, pscore='stress_test', thr=0.01)),
    ('lower NI cff_01 (dist 21, cumjump 21, kagan 90, thr 0)', 'lowerNI', dict(rule='cff_01', dist=21.0, cumjump=21.0, kagan=90.0, thr=0.0)),
    ('kaikoura cff_01, selectall (dist 100, cumjump 50, thr 0)', 'kaikoura', dict(rule='cff_01', selectall=1, dist=100.0, cumjump=50.0, taper=0.8, kagan=90.0, thr=0.0)),
    ('kaikoura cff_01, minimum (dist 21, cumjump 21, thr 0)', 'kaikoura', dict(rule='cff_01', landing='minimum', dist=21.0, cumjump=21.0, taper=0.8, kagan=90.0, thr=0.0)),
    # cff_01_C (2026-12-11): cff_01 with each model's sources slipping by its average slip (M = log10 A + 4.2); at thr 0 the
    # same passes as cff_01, but bestpair and beststress rank by the scaled score
    ('cff_01_C, thr 0', 'wellington', dict(rule='cff_01_C', thr=0.0)),
    ('cff_01_C, thr 0.1', 'wellington', dict(rule='cff_01_C', thr=0.1)),
    ('cff_01_C, thr 0.3, closest', 'wellington', dict(rule='cff_01_C', connection='closest', thr=0.3)),
    ('cff_01_C, beststress, thr 0.05', 'wellington', dict(rule='cff_01_C', connection='beststress', thr=0.05)),
    ('cff_01_C, minimum, thr 0.1', 'wellington', dict(rule='cff_01_C', landing='minimum', thr=0.1)),
    ('cff_01_C, minper 1, thr 0.1', 'wellington', dict(rule='cff_01_C', minper=1, thr=0.1)),
    ('kaikoura cff_01_C, selectall (dist 100, cumjump 50, thr 0.1)', 'kaikoura', dict(rule='cff_01_C', selectall=1, dist=100.0, cumjump=50.0, kagan=90.0, thr=0.1)),
    # selectall (-Dselectall=true; 2026-12-10: a fixed rule of the notebook)
    ('selectall, cumjump 5, thr 0.01', 'wellington', dict(selectall=1, cumjump=5.0, thr=0.01)),
    ('selectall, cumjump 1.5, thr 0.01', 'wellington', dict(selectall=1, cumjump=1.5, thr=0.01)),
    ('selectall, cumjump 5, beststress, thr 0.01', 'wellington', dict(selectall=1, cumjump=5.0, connection='beststress', thr=0.01)),
    # the width rule (2026-12-11): a jump may not take the total jump past the departure subsection's down-dip width
    ('widths, dist 30, thr 0.01', 'wellington', dict(widths=1, dist=30.0, thr=0.01)),
    ('widths, dist 30, closest, thr 0.01', 'wellington', dict(widths=1, dist=30.0, connection='closest', thr=0.01)),
    ('widths, dist 30, beststress, thr 0.01', 'wellington', dict(widths=1, dist=30.0, connection='beststress', thr=0.01)),
    ('widths, dist 30, all, thr 0.03', 'wellington', dict(widths=1, dist=30.0, connection='all', thr=0.03)),
    ('widths, selectall, dist 30, thr 0.01', 'wellington', dict(widths=1, selectall=1, dist=30.0, thr=0.01)),
    ('widths, selectall, dist 30, beststress, thr 0.01', 'wellington', dict(widths=1, selectall=1, dist=30.0, connection='beststress', thr=0.01)),
    ('widths, selectall, cumjump 12, dist 30, thr 0.01', 'wellington', dict(widths=1, selectall=1, cumjump=12.0, dist=30.0, thr=0.01)),
    ('widths, cff_01, selectall, dist 50, kagan 90, thr 0', 'wellington', dict(widths=1, rule='cff_01', selectall=1, dist=50.0, kagan=90.0, thr=0.0)),
    ('widths, cff_01_C, selectall, dist 50, kagan 90, thr 0.1', 'wellington', dict(widths=1, rule='cff_01_C', selectall=1, dist=50.0, kagan=90.0, thr=0.1)),
    ('lower NI widths, cff_01, selectall (dist 50, kagan 90, thr 0)', 'lowerNI', dict(widths=1, rule='cff_01', selectall=1, dist=50.0, kagan=90.0, thr=0.0)),
    ('kaikoura widths, closest (dist 50, cumjump 50, shear-or-unclamping, thr 0)', 'kaikoura', dict(widths=1, connection='closest', dist=50.0, cumjump=50.0, taper=0.8, kagan=90.0, rule='shear_or_unclamping', thr=0.0)),
    ('kaikoura widths, beststress (dist 50, cumjump 50, shear-or-unclamping, thr 0)', 'kaikoura', dict(widths=1, connection='beststress', dist=50.0, cumjump=50.0, taper=0.8, kagan=90.0, rule='shear_or_unclamping', thr=0.0)),
    # the width rule 'single' (2026-12-11): each jump no longer than the departure subsection's width; the total by cumjump
    ('widths single, cumjump 30, dist 30, thr 0.01', 'wellington', dict(widths=1, width_mode='single', cumjump=30.0, dist=30.0, thr=0.01)),
    ('widths single, closest, cumjump 30, dist 30, thr 0.01', 'wellington', dict(widths=1, width_mode='single', connection='closest', cumjump=30.0, dist=30.0, thr=0.01)),
    ('widths single, beststress, cumjump 30, dist 30, thr 0.01', 'wellington', dict(widths=1, width_mode='single', connection='beststress', cumjump=30.0, dist=30.0, thr=0.01)),
    ('widths single, selectall, cumjump 30, dist 30, thr 0.01', 'wellington', dict(widths=1, width_mode='single', selectall=1, cumjump=30.0, dist=30.0, thr=0.01)),
    ('widths single, selectall, beststress, cumjump 30, dist 30, thr 0.01', 'wellington', dict(widths=1, width_mode='single', selectall=1, connection='beststress', cumjump=30.0, dist=30.0, thr=0.01)),
    ('lower NI widths single, cff_01, selectall (cumjump 30, dist 50, kagan 90, thr 0)', 'lowerNI', dict(widths=1, width_mode='single', rule='cff_01', selectall=1, cumjump=30.0, dist=50.0, kagan=90.0, thr=0.0)),
    ('kaikoura notebook 2026-12-11 (cff_01, selectall, widths, dist 100, kagan 90, thr 0)', 'kaikoura', dict(widths=1, rule='cff_01', selectall=1, dist=100.0, kagan=90.0, thr=0.0)),
    ('lower NI selectall (dist 21, cumjump 21, taper 0.8, kagan 90, thr 0.01)', 'lowerNI', dict(selectall=1, dist=21.0, cumjump=21.0, taper=0.8, kagan=90.0, thr=0.01)),
    ('lower NI selectall, cumjump 8 (dist 21, shear-or-unclamping, thr 0)', 'lowerNI', dict(selectall=1, dist=21.0, cumjump=8.0, taper=0.8, kagan=90.0, rule='shear_or_unclamping', thr=0.0)),
    ('kaikoura notebook 2026-12-10 (selectall, dist 100, cumjump 50, shear-or-unclamping, thr 0)', 'kaikoura', dict(selectall=1, dist=100.0, cumjump=50.0, taper=0.8, kagan=90.0, rule='shear_or_unclamping', thr=0.0)),
]


def areas_file(work, tmp):
    """The section areas (section_areas.py) of the geometry cache's fault sections, written once into tmp."""
    f = os.path.join(tmp, 'section_areas.csv')
    if not os.path.exists(f):
        sys.path.insert(0, os.path.join(HERE, '..'))
        from section_areas import write_areas
        write_areas(json.load(open(os.path.join(work, 'cache.json')))['fault_sections'], f)
    return f


def widths_file(work, tmp):
    """The subsections' down-dip widths (section_areas.py) of the geometry cache's fault sections, written once into tmp."""
    f = os.path.join(tmp, 'section_widths.csv')
    if not os.path.exists(f):
        sys.path.insert(0, os.path.join(HERE, '..'))
        from section_areas import write_widths
        write_widths(json.load(open(os.path.join(work, 'cache.json')))['fault_sections'], f)
    return f


def java_build(work, subset_file, cfg, classes, jar, threads=4, tmp=None, stiff_dir=None, timeout=None):
    out = os.path.join(tmp, 'java.bin')
    args = ['java', '-Xmx8g', '-Xss64m'] + (['-Dselectall=true'] if cfg['selectall'] else []) + ['-cp', f'{classes}:{jar}', 'Build', work, subset_file, '1000000000',
            str(threads), '30', out, f'{cfg["mumax"]}', f'{cfg["dist"]}', f'{cfg["thr"]}', f'{cfg["turn"]}',
            cfg['connection'], str(cfg['minper']), f'{cfg["kagan"]}', str(cfg['glob']), str(cfg['noindirect']),
            f'{cfg["tol"]}', stiff_dir or work, f'{cfg["cumjump"] or 0}', f'{cfg["taper"] or 0}', cfg['rule']]
    if cfg['jump_limit'] == 'stress':
        args += ['stress', f'{cfg["pmin"]}', f'{cfg["sdrop"]}', areas_file(work, tmp), cfg['pscore']]
    c01c = cfg['rule'] == 'cff_01_C'   # (its section areas: arg 23, also under 'distance')
    if cfg['landing'] != 'subsection' or c01c or cfg['widths']:
        if cfg['jump_limit'] != 'stress':
            args += ['distance', '0', '0', areas_file(work, tmp) if c01c else 'none', 'coulomb']   # (placeholders under 'distance')
        args += [cfg['landing']]
    if cfg['widths']:
        args += [widths_file(work, tmp), cfg['width_mode']]
    try:   # timeout (the mutation tests): a broken Build can loop forever inside a stress test, where its own deadline is not checked
        r = subprocess.run(args, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return None, f'Build did not finish within {timeout} s'
    if r.returncode:
        return None, r.stdout + r.stderr
    import re
    m = re.search(r'emitted (\d+), unique (\d+); jump tests (\d+), passed (\d+)', r.stdout)
    counts = dict(emitted=int(m.group(1)), unique=int(m.group(2)), tests=int(m.group(3)), passed=int(m.group(4)))
    mw = re.search(r'width rule \(total\): (\d+) of \d+ ruptures removed', r.stdout)   # (unique: before the removal)
    counts['width_removed'] = int(mw.group(1)) if mw else 0
    return (read_ruptures(out), counts), r.stdout


def compare(java, ref):
    (jr, jc) = java
    a = {tuple(sorted(x)) for x in jr}
    b = {tuple(sorted(x)) for x in ref.out}
    rc = dict(ref.counts, width_removed=ref.counts.get('width_removed', 0))
    rc['unique'] = len(ref.out) + rc['width_removed']   # (Build's unique: before the width rule's removal)
    problems = []
    if len(jr) != len(a):
        problems.append(f'Build wrote {len(jr) - len(a)} duplicate ruptures')
    if a != b:
        problems.append(f'ruptures differ: {len(a - b)} only in Build, {len(b - a)} only in the reference')
    for k in ('emitted', 'unique', 'tests', 'passed', 'width_removed'):
        if jc[k] != rc[k]:
            problems.append(f'{k}: Build {jc[k]}, reference {rc[k]}')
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
        cumjump=cfg['cumjump'], taper=cfg['taper'], rule=cfg['rule'], jump_limit=cfg['jump_limit'], pmin=cfg['pmin'],
        sdrop=cfg['sdrop'], areas=areas_file(work, tmp) if cfg['jump_limit'] == 'stress' or cfg['rule'] == 'cff_01_C' else None,
        pscore=cfg['pscore'], landing=cfg['landing'], selectall=cfg['selectall'],
        widths=widths_file(work, tmp) if cfg['widths'] else None, width_mode=cfg['width_mode']).run()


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
            ok = not problems
            results.append(dict(case=name, subset=sub, config=cfg, ok=ok, problems=problems, reference=rc,
                                java=java[1] if java else None, java_s=round(t1 - t0, 1), ref_s=round(t2 - t1, 1)))
            log(f'  {"PASS" if ok else "FAIL"}  {name:32s} {sub:10s} unique {rc.get("unique", "-"):>6}  '
                f'tests {rc.get("tests", "-"):>7}  ({t1 - t0:.0f} s / {t2 - t1:.0f} s)' + ('' if ok else '  ' + '; '.join(problems)))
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
