"""The checkup (2026-12-07): a built run's health check, the notebook's last step. Read-only, from the run's own outputs
and the work directory's caches; it re-derives every rule independently of Build.java (common.py, reference_build.py)
and checks the run's ruptures against them.

    python checkup.py RUN_DIR [--sample N] [--fs-starts N] [--seed 0] [--threads N]

The sample of part 3 (2026-12-14): 1,000 multi-fault ruptures (all if fewer) unless an earlier checkup in the same
WORK_DIR, with nothing flagged, checked 1,000 with the same code and the same rule settings: then 300. The code is a
fingerprint of the files that make or re-derive the rules (CODE_FILES, comments aside, as the caches' code labels; Geom
and Stiff through the cache folders' labels); the rule settings are settings.json's knobs and fixed rules, the subset
and the caches. Each checkup writes checkup.json (the fingerprint, the settings, the sample, its flags) for the next one
to read. --sample N sets it outright. Part 6 recomputes the relative P of RELP_FULL ruptures with the full sample,
RELP_QUICK with the small one (--relp-sample N sets it).

Writes RUN_DIR/checkup_report.txt (flags first) and prints it. Parts:
1. The run: settings.json against the build log's own statement of its rules (its pruning at BUILD_PRUNE_P too, 2026-12-21); the build complete (every start done,
   not stopped by MAX_MINUTES or MAX_RUPTURES); ruptures.bin's count against the log's unique count. After the build's
   P floor (build_floor.json, scripts/floor_build.py, 2026-12-20): its count of ruptures built against the log's, the
   count kept against ruptures_all.bin's, and in part 6 every P above the floor and their sum as recorded.
2. Shape, every rupture (vectorised): runs along each fault contiguous and one-way, no fault twice, at least
   MIN_PER_FAULT subsections on each fault (all of a smaller one), at least 2 subsections, only faults in the subset,
   no duplicates (order-free 128-bit keys).
3. The rules at every switch, on SAMPLE multi-fault ruptures (all if fewer): the landing a candidate (within DIST_KM,
   Kagan, jump path, pivot and turn tests or a junction; the closest pair under 'closest'); the checks against the whole
   rupture so far (direction, Kagan, no indirect paths, no detour); the Coulomb test (both models above DCFF_MIN_MPA); under
   'bestpair', the switch the best-scoring pair for its next fault, planned on entering the departing fault. Under least
   jumping from each start (FROM_START, Build's -Dfromstart; 2026-12-27): no plan and no detour rule, but room on each
   landing; then the whole rupture, as written, among the ruptures the reference's own search from its start keeps
   (ReferenceBuild.fs_routes), and every rupture that search keeps with P above the floor in the set. That search is
   most of the checkup's time (about 15 CPU-seconds a start, three passes under 'trace_or_3d', four with the most P): --fs-starts N
   (2026-12-29; the notebook's checkup: 50) runs it for the sampled ruptures of N of the sample's start subsections
   only, the rest of the sample checked against every other rule; without it (the_works), every start of the sample.
   And prefix closure: Build records a rupture at every step once its last fault has MIN_PER_FAULT subsections, so
   every such prefix of a rupture must be in the set too. After the P floor, a prefix need not be: the path written is
   the one with the least total jump, but P is the highest over a set's paths, so a prefix of the path written can be
   below the floor while its rupture is above it (found 2026-12-20). Such a prefix is looked for in build_full/ (if
   kept), where it must be, with P at or below the floor; without build_full/ it is counted, not flagged. (2026-12-31:
   under the empirical P the path written is the most probable, so each such prefix has at least its rupture's P and is
   above the floor; and Build now prunes at the floor itself, which sets nothing aside.)
4. Margins: the Coulomb scores' distance above the threshold (in MPa); the odds that Build's 64-bit dedupe hash dropped a rupture
   (a collision); the size of the set.
5. The exported rupture set, rupture_set/ (2026-12-08; what the Gibbs sampler reads): the files an NZSHM22 rupture set
   has; indices.csv the same ruptures as ruptures.bin, in order of travel; the build's fault sections; average slips as
   the Gibbs workflow checks them. The same for rupture_set_jaccard/ against ruptures_jaccard.bin, the Jaccard
   thinning's set, when the run has them (2026-12-16).
6. The thinning (scripts/thinning.py, then scripts/sampling.py: thinning.npz and sampling.npz, 2026-12-16; until then
   thinning.py alone, both steps in thinning.npz, method 'sample'; runs with ruptures_all.bin and thinning.npz): parts
   1-3 then check the build's own
   set, ruptures_all.bin, and part 2 the thinned ruptures.bin too; here: the relative Coulomb P (2026-12-14), which Build
   writes as ruptures_all_relp.bin: the jump-to-length filter (thinning.npz max_jump_ratio: total jump at most that times
   the on-fault length; 0 or absent: none; off on 2026-12-18 afternoon only) recomputed; then the Jaccard thinning by P (2026-12-15, check_jaccard): the
   candidates kept or pruned once each; the decision order by P, then R cell; stand-ins kept, decided earlier, above the
   J edge (magnitudes within 0.1); no two kept ruptures neighbours, on samples; with sampling.npz (or thinning.npz's
   method 'sample', 2026-12-16, check_sample) that for the Jaccard thinning's kept set (thinning.npz kept; greedy_kept
   under 'sample'), ruptures_jaccard.bin its rows when the run has it, then the sampling: each one's
   chance 1 - (1 - P)^K recomputed, its uniform draw recomputed from its subsections and the seed at a sample, the kept
   set (draw below chance), the weights 1 / chance, and the kept count and the draws against their distributions;
   ruptures.bin the kept rows of ruptures_all.bin; the P of 50 sampled ruptures (20 with the small sample) recomputed, to
   the bit (the conserved P within 1e-9; with parameter nodes, each node's log10 P in _pnodes.bin within 1e-6; the
   empirical P (2026-12-16) within 1e-6, its exposures in _pexp.bin giving that P (five from 2026-12-18 late, with
   X_BEND_SS for the mixture of dip-slip bends, PROB_EMPIRICAL's DS_BEND_CHARGED), at those and 20,000 more; its jumps
   on the fault traces from 2026-12-18, by the 3D distance before, and a gap charged lamGap whatever the mechanism
   from 2026-12-19, only its strike-slip share before, as the build's line says), by the
   reference builder's walk kept within each rupture's subsections (ReferenceBuild.pmax_of: the best P over every path
   that builds it); the total jumps thinning.py computed (scalars_all.npz) against the reference's at part 3's sample; M
   against log10(area) + 4.2 and the on-fault length against the subsection lengths on 20,000 ruptures. A run thinned by
   a retired thinning (Jaccard by total jump, 2026-12-10 to 12-11; jump distance, 12-11 to 12-14; relative_p.py, 12-14;
   the count cut, 12-14 to 12-16, commit f42d480) is flagged: check it with the code of its own commit.
   The thinning by cost (scripts/cost_cut.py, thinning.npz method 'greedy_cost', 2026-12-18; check_greedy_cost), in place
   of the Jaccard thinning and the sampling: of the ruptures passing the filter (none on 2026-12-18 afternoon), those
   with P > x kept or left out once each, in the order (P, then total jump's cell, then the hash of the subsections, recomputed); every left-out one's stand-in kept,
   before it, its J recomputed and P (1 - J) <= x; for 200 kept ones (half with P >= 100 x), the largest J to any rupture
   kept before them recomputed by brute force: P (1 - J) > x.
   The one-shot cost cut (cost_cut.py at commit d6ab777, thinning.npz method 'cost_cut', 2026-12-18; check_cost_cut) in place of the Jaccard
   thinning and the sampling: the ruptures passing the filter with P > x are kept or cut for a near-copy, once each;
   for 200 kept and 200 cut ones, the largest J to any other rupture passing the filter recomputed by brute force (a
   plain pass over every rupture), below t = 1 - x / P for the kept, at or above it for the cut; and for 200 cut ones
   whether a kept rupture reaches t, against thinning.npz's orphan.
Selectall (2026-12-10) and the width rule (2026-12-11): the reference builds with them as settings.json records them. A run with the length rule (2026-12-08
to 2026-12-11, retired) is refused: check it with the code of its own commit. So is a run with JUMP_LIMIT 'stress' or
STRESS_TEST 'cff_01_C' (both removed 2026-12-14), and a 'bestpair' or 'beststress' run ranked before 2026-12-14 (by
min(model 1, model 2) of its own test's score, not model 1's pooled dCFF median: its build.log has no 'ranking:' line).
"""
import argparse
import json
import math
import multiprocessing as mp
import os
import re
import random
import sys
import time
from collections import Counter

import numpy as np
import numba as nb

from common import build_counts, read_csv_rows, run_settings
from reference_build import Reference

FULL_SAMPLE, QUICK_SAMPLE = 1000, 300   # part 3's sample: new code or settings, and a repeat of a fully checked pair
RELP_FULL, RELP_QUICK = 50, 20           # part 6's relative-P sample, with them (a re-walk per rupture: ~10 s each at 70 km)
SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
CODE_FILES = ('java/Build.java', 'checks/reference_build.py', 'checks/common.py', 'checks/checkup.py', 'thinning.py',
              'sampling.py', 'cost_cut.py', 'section_areas.py')   # relative to scripts/
BIG_SET = 5_000_000           # flag: more ruptures than this
BIG_FAULTS = 20               # flag: ruptures with more faults than this


_G = {}      # what the worker processes read (forked: the reference, the build), set before the pool starts
_FS = {}     # least jumping from each start: per worker, (start, direction) -> the reference's search's ruptures


def _switch_job(q):
    """Part 3 for one sampled rupture: check_switches, and the total jump after each switch checked."""
    info = {}
    v, k, sc = check_switches(_G['ref'], rupture(_G['buf'], _G['off'], q), _G['ref'].thr, _G.setdefault('plans', {}), info,
                              fs_only=_G.get('fs_only'))
    return v, k, sc, info.get('cum', []), info.get('fs', {})


def _pmax_job(x):
    """Part 6 for one sampled rupture: its P by the reference's walk kept within its subsections, and (conserved, with
    parameter nodes) that path's float32 log10 P at each node, or (empirical) its exposures."""
    p = _G['ref'].pmax_of(rupture(_G['buf'], _G['off'], x))
    return p, (_G['ref'].last_pexp if getattr(_G['ref'], 'pemp', False) else _G['ref'].last_pnodes)


def code_fingerprint():
    """A hash of CODE_FILES' code (comments, docstrings and blank lines aside: caches.code_text), and each file's."""
    sys.path.insert(0, SCRIPTS)
    from caches import code_text, sha
    parts = {f: sha(code_text(os.path.join(SCRIPTS, f)))[:12] for f in CODE_FILES}
    return sha(json.dumps(parts, sort_keys=True))[:12], parts


def settings_key(raw):
    """The rule settings of a run's settings.json: its knobs, fixed rules (less the thinning's description), the subset
    (its name and contents) and the caches (whose labels carry the fault sections and Geom's and Stiff's code)."""
    sub = raw['run_settings'].get('SUBSET')
    if sub:
        sys.path.insert(0, SCRIPTS)
        from caches import file_sha
        sub = [os.path.basename(sub), file_sha(sub)[:12] if os.path.isfile(sub) else None]
    # the thinning's knobs are not rules of the build (MAX_JUMP_TO_LENGTH a fixed rule since 2026-12-19, JUMP_TO_LENGTH_PENALTY a
    # knob since; SAMPLE_RUNS a fixed rule since 2026-12-21); DCFF_MIN_MPA
    # (a knob until 2026-12-16, then a fixed rule) is compared wherever it is recorded
    fixed = {k: v for k, v in raw['fixed_rules'].items() if k not in ('THINNING', 'DCFF_MIN_MPA', 'MAX_JUMP_TO_LENGTH', 'DIST_KM',
                                                                     'SAMPLE_RUNS')}
    knobs = {k: v for k, v in raw['knobs'].items() if k not in ('THINNING', 'SAMPLE_RUNS', 'COST_CUT', 'MAX_DROP_COST',
                                                                'MAX_JUMP_TO_LENGTH', 'JUMP_TO_LENGTH_PENALTY')}
    if 'DCFF_MIN_MPA' in raw['fixed_rules']:
        knobs['DCFF_MIN_MPA'] = raw['fixed_rules']['DCFF_MIN_MPA']
    # DIST_KM: a fixed rule from 2026-12-14 to 12-19, a knob since; compared wherever it is recorded
    knobs['DIST_KM'] = raw['knobs'].get('DIST_KM', raw['fixed_rules'].get('DIST_KM'))
    knobs['BUILD_PRUNE_P'] = raw['run_settings'].get('BUILD_PRUNE_P')   # (2026-12-21) Build's pruning changes what it builds
    # (2026-12-21) the length scales' prior: flat in ln lambda before LENGTH_SCALE_PRIOR
    knobs['LENGTH_SCALE_PRIOR'] = raw['knobs'].get('LENGTH_SCALE_PRIOR') or ('log_uniform' if raw['knobs'].get('PROBABILITY') == 'empirical' else None)
    knobs['BEND_TOL'] = raw['knobs'].get('BEND_TOL')   # (2026-12-21) every turn charged before BEND_TOL
    knobs['DS_MAX_3D_KM'] = raw['knobs'].get('DS_MAX_3D_KM')   # (2026-12-21) no dip-slip cap before DS_MAX_3D_KM
    knobs['CAP_STRIKE_SLIP'] = bool(raw['knobs'].get('CAP_STRIKE_SLIP'))   # (2027-01-02) the cap on the dip-slip part before CAP_STRIKE_SLIP
    return dict(knobs=knobs, fixed_rules=fixed, subset=sub, caches=raw.get('caches'))


def choose_sample(run, code, skey):
    """Part 3's sample size, and why: QUICK_SAMPLE if an earlier run in the same folder has a checkup.json with this code
    and these settings, a full sample checked and nothing flagged; else FULL_SAMPLE."""
    here = os.path.normpath(os.path.abspath(run)); top = os.path.dirname(here)   # (2026-12-29: a bare relative RUN_DIR)
    want = json.dumps(skey, sort_keys=True)
    for d in sorted(os.listdir(top)):
        f = os.path.join(top, d, 'checkup.json')
        if os.path.join(top, d) == here or not os.path.isfile(f):
            continue
        try:
            c = json.load(open(f))
        except (OSError, ValueError):
            continue
        if c.get('code') == code and json.dumps(c.get('settings'), sort_keys=True) == want and c.get('full') and not c.get('flags'):
            return QUICK_SAMPLE, f'{QUICK_SAMPLE:,}: this code ({code}) and these settings passed a full checkup on {d}'
    return FULL_SAMPLE, f'{FULL_SAMPLE:,}: no earlier full checkup with nothing flagged has this code ({code}) and these settings'


def pmap(fn, items, threads):
    """fn over items, in order, on this many processes (forked, so they share _G; 1: here)."""
    items = list(items)
    if threads <= 1 or len(items) < 2:
        return [fn(x) for x in items]
    with mp.get_context('fork').Pool(min(threads, len(items))) as pool:
        return pool.map(fn, items, chunksize=max(1, len(items) // (8 * threads)))


def read_raw(path):
    """A .bin's values (native int16): per rupture its length, then its subsections in order of travel."""
    buf = np.fromfile(path, dtype=np.int16)
    buf.byteswap(inplace=True)
    return buf


@nb.njit(cache=True)
def offsets(buf):
    """Where each rupture's length value sits in buf."""
    n = 0
    k = 0
    while k < len(buf):
        n += 1
        k += 1 + buf[k]
    off = np.empty(n, np.int64)
    k = 0
    for i in range(n):
        off[i] = k
        k += 1 + buf[k]
    return off


def read_flat(path):
    """ruptures.bin as one flat array of subsections, each rupture's start offset and length."""
    raw = read_raw(path)
    off = offsets(raw)
    lens = raw[off].astype(np.int64)
    keep = np.ones(len(raw), bool)
    keep[off] = False
    return raw[keep].astype(np.int32), off - np.arange(len(off)), lens


@nb.njit(cache=True)
def find_keys(buf, c1, c2, q1s, q2s, row0, found):
    """(2026-12-20) A chunk of a .bin's values (native int16, from a rupture's start): each rupture whose order-free key
    (the sums of c1, c2 over its subsections) is (q1s[k], q2s[k]) has its row written to found[k]. Returns where the
    last whole rupture ends and the next row."""
    i = 0
    row = row0
    n = len(buf)
    while i < n and i + 1 + buf[i] <= n:
        m = buf[i]
        a = np.uint64(0)
        b = np.uint64(0)
        for q in range(1, m + 1):
            a += c1[buf[i + q]]
            b += c2[buf[i + q]]
        for k in range(len(q1s)):
            if a == q1s[k] and b == q2s[k]:
                found[k] = row
        i += m + 1
        row += 1
    return i, row


def rows_in_full_build(path, c1, c2, q1s, q2s, chunk=1 << 26):
    """(2026-12-20) The row of each key (q1s[k], q2s[k]) in a .bin too large to read whole (build_full/), -1 if absent."""
    found = np.full(len(q1s), -1, np.int64)
    row, carry = 0, np.empty(0, np.int16)
    with open(path, 'rb') as f:
        while True:
            c = np.fromfile(f, dtype='>i2', count=chunk)
            buf = np.concatenate([carry, c.astype(np.int16)])
            end, row = find_keys(buf, c1, c2, q1s, q2s, row, found)
            carry = buf[end:].copy()
            if len(c) == 0:
                break
    return found


def rupture(buf, off, i):
    """Rupture i of a .bin's values, as a tuple of subsections in order of travel."""
    k = int(off[i])
    return tuple(int(x) for x in buf[k + 1:k + 1 + int(buf[k])])


SHAPE = ('a run along a fault not contiguous', 'a run along a fault reversing direction',
         'a fault with fewer than MIN_PER_FAULT subsections', 'a fault visited twice', 'fewer than 2 subsections',
         'a fault outside the subset', 'non-consecutive faults whose own subsections touch')   # (the last: 2026-12-22)


@nb.njit(cache=True)
def shape_pass(buf, off, parent, nxt, prv, psize, ins, minper, c1, c2, tptr, tnb):
    """Every rupture's shape, one pass (no per-subsection arrays: 20 million ruptures fit): per rupture a bit per
    violation in SHAPE's order, its number of runs (faults), and its order-free 128-bit key (the wrapping sums of two
    random 64-bit codes per subsection). (2026-12-22) tptr, tnb: the subsections touching each subsection on other
    fault sections (touch_csr), for the self-touching check (the touching rule deprecated under least jumping)."""
    n = len(off)
    bad = np.zeros(n, np.int8)
    nruns = np.zeros(n, np.int32)
    k1 = np.zeros(n, np.uint64)
    k2 = np.zeros(n, np.uint64)
    seen = np.full(int(parent.max()) + 1, -1, np.int64)     # the last rupture that visited each fault
    stamp = np.full(len(tptr) - 1, -1, np.int64)             # the last rupture that visited each subsection,
    runat = np.zeros(len(tptr) - 1, np.int64)                # and its run (fault) there
    for r in range(n):
        k0 = off[r]
        m = buf[k0]
        b = 0
        if m < 2:
            b |= 16
        a1 = np.uint64(0)
        a2 = np.uint64(0)
        prev = -1
        first = -1
        runlen = 0
        dprev = -1
        runs = 0
        for q in range(m):
            s = np.int64(buf[k0 + 1 + q])
            if not ins[s]:
                b |= 32
            a1 += c1[s]
            a2 += c2[s]
            if q == 0 or parent[s] != parent[prev]:
                if q > 0 and runlen < min(minper, psize[first]):
                    b |= 4
                runs += 1
                if seen[parent[s]] == r:
                    b |= 8
                seen[parent[s]] = r
                first = s
                runlen = 1
                dprev = -1
            else:
                fwd = nxt[prev] == s
                bwd = prv[prev] == s
                if not fwd and not bwd:
                    b |= 1
                d = 0 if fwd else 1
                if dprev >= 0 and d != dprev:
                    b |= 2
                dprev = d
                runlen += 1
            for u in range(tptr[s], tptr[s + 1]):              # a subsection of this rupture two or more faults back touching s
                t = tnb[u]
                if stamp[t] == r and runat[t] <= runs - 3:
                    b |= 64
            stamp[s] = r
            runat[s] = runs - 1
            prev = s
        if m > 0 and runlen < min(minper, psize[first]):
            b |= 4
        bad[r] = b
        nruns[r] = runs
        k1[r] = a1
        k2[r] = a2
    return bad, nruns, k1, k2


@nb.njit(cache=True)
def rows_equal(a, off_a, b, off_b, rows):
    """Rupture k of b is rupture rows[k] of a, for every k; returns the number that differ."""
    nd = 0
    for k in range(len(off_b)):
        x = off_a[rows[k]]
        y = off_b[k]
        m = b[y]
        if a[x] != m:
            nd += 1
            continue
        for q in range(1, m + 1):
            if a[x + q] != b[y + q]:
                nd += 1
                break
    return nd


def touch_csr(W, tol):
    """(2026-12-22) The subsection pairs on different fault sections whose surfaces come within tol (contacts.csv, as the
    touching rule reads it), per subsection as CSR arrays (tptr, tnb): what the self-touching check looks up."""
    nbs = [[] for _ in range(W.n)]
    for t in read_csv_rows(os.path.join(W.work, 'contacts.csv'))[1]:
        i, j = int(t[0]), int(t[1])
        if float(t[2]) <= tol and W.parent[i] != W.parent[j]:
            nbs[i].append(j)
            nbs[j].append(i)
    tptr = np.zeros(W.n + 1, np.int64)
    tptr[1:] = np.cumsum([len(x) for x in nbs])
    return tptr, np.array([y for x in nbs for y in x], np.int64)


def shape_report(name, buf, off, W, minper, c1, c2, say, flags, tc):
    """Part 2 for one .bin: the violations, faults per rupture, duplicates; returns (runs per rupture, sorted keys).
    tc: touch_csr's arrays."""
    bad, nruns, k1, k2 = shape_pass(buf, off, W.parent.astype(np.int64), W.next.astype(np.int64), W.prev.astype(np.int64),
                                    W.psize.astype(np.int64), W.ins.astype(np.bool_), minper, c1, c2, tc[0], tc[1])
    viol = {SHAPE[i]: int(((bad >> i) & 1).sum()) for i in range(len(SHAPE))}
    order = np.lexsort((k2, k1))
    ks = np.stack([k1[order], k2[order]], 1)
    viol['duplicate rupture'] = int(np.all(ks[1:] == ks[:-1], axis=1).sum())
    viol = {k: v for k, v in viol.items() if v}
    nf = dict(zip(*[x.tolist() for x in np.unique(nruns, return_counts=True)]))
    say(f'  {name}: {len(off):,} ruptures; faults per rupture: ' + ', '.join(f'{k}: {v:,}' for k, v in sorted(nf.items())))
    if viol:
        flags.append(f'shape ({name}): ' + '; '.join(f'{v:,} ruptures with {k}' for k, v in viol.items()))
    say(f'  violations: {viol if viol else "none"}')
    # (2026-12-31) coverage: a subsection of the subset in no rupture has no slip rate the inversion can fit (the walk
    # check's stress test once kept Raukumara 25 out of every rupture)
    is_len = np.zeros(len(buf), bool)
    is_len[off] = True
    cnt = np.bincount(np.asarray(buf)[~is_len].astype(np.int64), minlength=W.n)[:W.n]
    unc = np.where(W.ins & (cnt == 0))[0]
    say(f'  subsections of the subset in no rupture: {len(unc):,}' + (f' ({", ".join(map(str, unc[:20].tolist()))}{"..." if len(unc) > 20 else ""})' if len(unc) else ''))
    if len(unc):
        flags.append(f'coverage ({name}): {len(unc):,} subsections of the subset in no rupture ({", ".join(map(str, unc[:20].tolist()))}{"..." if len(unc) > 20 else ""})')
    return nruns, nf, ks


def runs_of(r, par):
    out = [[r[0]]]
    for a, b in zip(r[:-1], r[1:]):
        if par[a] == par[b]:
            out[-1].append(b)
        else:
            out.append([b])
    return out


def run_direction(x, W):
    """Direction of travel along a run (0 forward, 1 backward); None for a one-subsection run."""
    return (0 if x[1] == W.next[x[0]] else 1) if len(x) >= 2 else None


def check_switches(ref, r, thr, plans=None, info=None, fs_only=None):
    """Check every fault switch of rupture r (subsections in order of travel) against the rules.
    Returns (violation or None, switch index, [Coulomb scores at the switches checked]). info (a dict): 'cum', the total
    jump after each switch checked (metres). fs_only (a set of start subsections, or None: all): under least jumping from
    each start, the search from the start checked only for ruptures starting there (--fs-starts)."""
    W, par = ref.W, ref.W.parent
    fs = getattr(ref, 'from_start', False)
    rs = runs_of(r, par)
    # a one-subsection run's direction is the one its switch was validated under (tried both ways)
    rdir = [run_direction(x, W) for x in rs]
    scores, pos = [], 0
    cum = 0                              # cum: the jump distance so far, metres
    cum3 = 0                             # (2026-12-29) its 3D total (budget_by 'trace_or_3d': within the budget if cum is not)
    hist = []                            # the faults left so far: (departure subsection, cum before it, its plan's crossings)
    for k in range(1, len(rs)):
        dep_run, land_run = rs[k - 1], rs[k]
        pos += len(dep_run)
        prefix = list(r[:pos])
        s, j = prefix[-1], land_run[0]
        ds = [rdir[k - 1]] if rdir[k - 1] is not None else [0, 1]
        es = [rdir[k]] if rdir[k] is not None else [0, 1]

        def dirs_for(dsel):
            out = []
            for q, x in enumerate(rs[:k]):
                out += [rdir[q] if rdir[q] is not None else dsel] * len(x)
            return out
        okc = [(d, e) for d in ds for e in es if (j, e) in ref.cand.get((s, d), [])]
        if not okc:
            return 'landing not a candidate (distance, Kagan, jump path, pivot, turn, connection rule)', k, scores
        # (2026-12-30) jump-only landings: a crossing within the tolerance on the traces is a walk (no room needed; its
        # stress test the walk check's, where there is one); 2027-01-01, the user's: not one within it in 3D only
        jl = getattr(ref, 'jump_land', False)

        def is_walk(d, e):
            return jl and ref.jump_m(s, d, j, e) == 0
        if fs:   # least jumping from each start (2026-12-27): every crossing needs room on its landing (a jump's)
            okc = [(d, e) for d, e in okc if is_walk(d, e) or ref.lj_room(j, e)]
            if not okc:
                return 'least jumping from each start: no room on the landing', k, scores
        if getattr(ref, 'runlen', False) and not ref.reach_ok(prefix, ref.jumpm[(s, j)]):   # (2026-12-19; the 3D distance)
            return ('running length: a jump farther in 3D than the rupture\'s along-strike length '
                    + ('since its last jump' if ref.runlen == 1 else 'so far')), k, scores
        okw = [(d, e) for d, e in okc if ref.whole_ok(prefix, dirs_for(d), j, e)]
        if not okw:
            return 'fails a check against the whole rupture so far (direction, Kagan, no indirect paths)', k, scores
        okw = [(d, e) for d, e in okw if ref.detour_ok(hist, cum, j, ref.entry_m(s, d, j, e))]
        if not okw:
            return 'no detour: a fault left earlier had a planned crossing to this fault shorter than the jumps taken', k, scores
        # the stress test per landing direction (under LANDING_RECEIVER 'minimum' the receivers depend on it): the
        # directions left are those that pass
        sce = {}
        wc = getattr(ref, 'walk_check', 'off')
        for e in sorted({e for _, e in okw}):
            if wc != 'off' and any(is_walk(d, e) for d, ee in okw if ee == e):   # (2026-12-30) a walk across a junction: the walk check's test
                ok = ref.walk_stress(ref.run_of(j, e), prefix)
                v = ref.score(ref.run_of(j, e), prefix) if ref.rule == 'cff' else ref.pair_score(ref.run_of(j, e), prefix)
                sce[e] = (v if v is not None and v != -math.inf and v >= thr else thr) if ok else None
                continue
            v = ref.pair_score(ref.run_of(j, e), prefix)     # min(model 1, model 2) (pass/fail), or the cff_01 score
            sce[e] = None if v is None or v == -math.inf else v
        known = [v for v in sce.values() if v is not None]
        scores.append(max(known) if known else None)
        okw = [(d, e) for d, e in okw if sce[e] is not None and sce[e] >= thr]
        if not okw:
            return 'Coulomb score not above the threshold', k, scores
        if ref.connection == 'bestpair' and not fs:
            entry = pos - len(dep_run)
            pref0 = list(r[:entry + 1])
            vis = {par[x] for x in pref0}
            hit = False
            pls = {}
            for d in sorted({d for d, _ in okw}):
                key = (tuple(pref0), d, cum, tuple((a, c0) for a, c0, _ in hist))
                pl = plans.get(key) if plans is not None else None
                if pl is None:
                    pl = ref.plan(pref0, dirs_for(d)[:entry + 1], vis, pref0[-1], d, cum, tuple(hist))
                    if plans is not None:
                        plans[key] = pl
                pls[d] = pl
                es_d = {e for dd, e in okw if dd == d}
                hit |= any(x[0] == j and x[1] in es_d for x in pl.get(s, []))
            if not hit:
                return 'bestpair: not the best-scoring pair for its next fault', k, scores
        if rdir[k - 1] is None:
            rdir[k - 1] = okw[0][0]
        if rdir[k] is None:
            rdir[k] = next(e for d, e in okw if d == rdir[k - 1])
        dmj = ref.jump_m(s, rdir[k - 1], j, rdir[k])   # toward the total: on the traces (2026-12-18), or 3D, 0 at a junction
        hist.append((s, cum, ref.plan_dm(pls[rdir[k - 1]]) if ref.connection == 'bestpair' and not fs else {}))
        cum += dmj
        if getattr(ref, 'budget3d', False):
            cum3 += ref.jump3_m(s, j)
        if info is not None:
            info.setdefault('cum', []).append(cum)
        if ref.capm is not None and cum > ref.capm and not (getattr(ref, 'budget3d', False) and cum3 <= ref.capm):
            return 'total jump distance over the limit' + (' on the traces and in 3D' if getattr(ref, 'budget3d', False) else ''), k, scores
        if ref.width_m is not None and ref.width_single and dmj > ref.width_m[s]:   # the width rule 'single': s, the departure subsection
            return 'width rule (single): a jump longer than the departure subsection\'s down-dip width', k, scores
    if ref.width_m is not None and not ref.width_single and cum > ref.meanwidth_m(r):   # 'total': the complete rupture
        return 'width rule (total): total jump past the rupture\'s mean down-dip width', len(rs) - 1, scores
    if fs and getattr(ref, 'walk_check', 'off') != 'off':   # (2026-12-30) every step along a fault section passes the walk check
        pos = 0
        for k, x in enumerate(rs):
            d = rdir[k]
            for i in range(1, len(x)):
                dirs = [rdir[q] for q, y in enumerate(rs[:k]) for _ in y] + [d] * i
                saved = dict(ref.counts)
                ok = ref.walk_step_ok(list(r[:pos + i]), dirs, x[i], d)
                ref.counts = saved
                if not ok:
                    return 'walk check: a step along a fault section fails the turn or Kagan checks or the stress test', k, scores
            pos += len(x)
    if fs and (fs_only is None or int(r[0]) in fs_only):   # (2026-12-27) the rupture as written among those the reference's search from its start keeps
        starts = [(int(r[0]), d0) for d0 in ([rdir[0]] if rdir[0] is not None else [0, 1])]
        found = False
        for st0 in starts:
            got = _FS.get(st0)
            if got is None:
                got = _FS[st0] = ref.fs_routes(*st0)
                if info is not None:   # the main process checks each start's ruptures are in the set (once per worker)
                    info.setdefault('fs', {})[st0] = [(tuple(sorted(p)), v[0]) for p, v in got.items()]
            found |= tuple(int(x) for x in r) in got
        if not found:
            return 'least jumping from each start: not among the ruptures the search from its start keeps', len(rs) - 1, scores
    return None, None, scores


EXPORT_FILES = ('README', 'modules.json', 'ruptures/modules.json', 'ruptures/indices.csv', 'ruptures/properties.csv',
                'ruptures/average_slips.csv', 'ruptures/fault_sections.geojson', 'ruptures/named_faults.json',
                'ruptures/logic_tree_branch.json')


def check_export(run, st, flat, lens, say, flags, name='rupture_set', bin_name='ruptures.bin'):
    """5. The exported rupture set, rupture_set/ (what the Gibbs sampler reads): an NZSHM22 rupture set's files; indices.csv
    the same ruptures as ruptures.bin, in order and in order of travel; the fault sections the build's own; average slips
    as the Gibbs workflow checks them (cru_common.rupture_slips: 10^(1.5 M + 9.05) / (3e10 A), to 1e-9). The same for
    the Jaccard thinning's set (name rupture_set_jaccard, bin_name ruptures_jaccard.bin; 2026-12-16)."""
    rs = os.path.join(run, name)
    if name == 'rupture_set':
        say('5. THE EXPORTED RUPTURE SET (rupture_set/, for the Gibbs sampler)')
    if not os.path.isdir(rs):
        say(f'  {name}/: none: a run from before 2026-12-08, or the notebook\'s export step not run')
        return
    miss = [f for f in EXPORT_FILES if not os.path.isfile(os.path.join(rs, f))]
    if miss:
        flags.append(f'{name}/ lacks {", ".join(miss)}')
    r = os.path.join(rs, 'ruptures')
    bad = []
    if os.path.isfile(os.path.join(r, 'indices.csv')):
        with open(os.path.join(r, 'indices.csv')) as f:
            f.readline()
            rows = [l.split(',') for l in f.read().splitlines()]
        rl = np.array([len(x) - 2 for x in rows], np.int64)
        same = (len(rows) == len(lens) and np.array_equal(rl, lens)
                and all(int(x[0]) == i and int(x[1]) == len(x) - 2 for i, x in enumerate(rows))
                and np.array_equal(np.array([int(v) for x in rows for v in x[2:]], np.int32), flat))
        if not same:
            bad.append(f'indices.csv is not {bin_name} ({len(rows):,} rows, {len(lens):,} ruptures)')
    fs = st.get('fault_sections')
    if fs and os.path.isfile(fs) and os.path.isfile(os.path.join(r, 'fault_sections.geojson')):
        import filecmp
        if not filecmp.cmp(fs, os.path.join(r, 'fault_sections.geojson'), shallow=False):
            bad.append('fault_sections.geojson is not the build\'s FAULT_SECTIONS (REFERENCE_RUPSET on other sections?)')
    if all(os.path.isfile(os.path.join(r, f)) for f in ('properties.csv', 'average_slips.csv')):
        P = np.loadtxt(os.path.join(r, 'properties.csv'), delimiter=',', skiprows=1, ndmin=2)
        D = np.loadtxt(os.path.join(r, 'average_slips.csv'), delimiter=',', skiprows=1, ndmin=2)
        if not (len(P) == len(D) == len(lens) and np.array_equal(P[:, 0], np.arange(len(P)))
                and np.array_equal(D[:, 0], np.arange(len(D)))):
            bad.append('properties.csv or average_slips.csv: not one row per rupture, indexed 0, 1, 2, ...')
        else:
            err = float(np.max(np.abs(10.0 ** (1.5 * P[:, 1] + 9.05) / (3e10 * P[:, 3]) / D[:, 1] - 1)))
            say(f'  average slips against 10^(1.5 M + 9.05) / (3e10 A): largest relative difference {err:.1e}')
            if err > 1e-9:
                bad.append(f'average slips are not NZSHM22\'s scaling (largest relative difference {err:.1e}): '
                           'the Gibbs sampler refuses MOMENT_CONSTANT other than 9.05 on them')
    flags += [f'{name}/: {b}' for b in bad]
    say(f'  {rs}: ' + (f'the files an NZSHM22 rupture set has; indices.csv = {bin_name}; the build\'s fault sections'
                       if not miss and not bad else 'see the flags'))


def prob_args(st):
    """Reference's arguments for the run's probability (run_settings: PROBABILITY and PROB_CONSERVED, 2026-12-15;
    PROB_EMPIRICAL, 2026-12-16: the posterior the notebook wrote in the run folder, which Build read)."""
    if st['prob'] == 'empirical':
        return dict(prob='empirical', posterior=st['posterior'], ds_bend_charged=st.get('ds_bend_charged', 1.0))
    if st['prob'] != 'conserved':
        return dict(prob='relative')
    pp = st['prob_params']
    if 'PHI' in pp or 'MU' in pp:
        sys.exit('a conserved-P run with PHI and MU (2026-12-15, before the P-axis margin): check it with the code of its own '
                 'commit')
    if 'NODES' in pp:   # parameter nodes (2026-12-15): the csv the notebook wrote in the run folder, which Build read
        return dict(prob='conserved', areas=st['areas'], pnodes=st['pnodes'])
    return dict(prob='conserved', areas=st['areas'], pm0=float(pp['M0_MPA']), pdsig=float(pp['DSIG_MPA']))


def nodes_match(st):
    """With parameter nodes: does the run folder's prob_nodes.csv hold settings.json's NODES (M0, dsig, weight), in order?"""
    want = [tuple(float(v) for v in x) for x in st['prob_params']['NODES']]
    try:
        rows = read_csv_rows(st['pnodes'])[1]
    except OSError:
        return False
    return [int(t[0]) for t in rows] == list(range(len(want))) and [tuple(float(v) for v in t[1:4]) for t in rows] == want


def p_differs(x, w, tol):
    """Build's P against the reference's: to the bit for the relative P (tol None); the conserved P within 1e-9 (Java's
    and Python's sin, cos, exp, log10 and pow may differ in the last bit), the empirical within 1e-6 (Build tabulates ln f),
    and 0 exactly where the reference's is 0."""
    if w is None:
        return True
    if tol is None:
        return x != w
    return (x == 0) != (w == 0) or abs(x - w) > tol * max(abs(x), abs(w))


@nb.njit(cache=True)
def _mean_per_rupture(buf, off, v):
    """Each rupture's mean of v over its subsections (a .bin's values)."""
    out = np.empty(len(off))
    for i in range(len(off)):
        k = off[i]; m = buf[k]; acc = 0.0
        for q in range(m):
            acc += v[buf[k + 1 + q]]
        out[i] = acc / m
    return out


def check_jump_to_length(run, t, n, P, R, Lt, buf, off, say, bad):
    """The jump-to-length penalty h(x) (2026-12-19; thinning.npz jl_fit, the fit cost_cut.py read): the fit refitted from
    Biasi & Wesnousky's ruptures (calibration/bw2016_events.csv: per class, ln x of those with a jump, its mean and
    root-mean-square deviation) and compared; h recomputed here for every rupture (x = R_m / 1000 / length_km from
    scalars_all.npz; the strike-slip share, the mean cos^2(rake) over the subsections, from the fault sections; the
    Student t's survival function, doubled and capped at 1, blended in logs); the count with h < 1 - 1e-9 and the sum of P h
    against thinning.npz n_h and P_sum, Build's P summed against P_sum_build. Returns h (None if the thinning has none)."""
    jl = str(t['jl_fit']) if 'jl_fit' in t.files else ''
    if not jl:
        say('  no jump-to-length penalty')
        return None
    from scipy import stats
    import csv as _csv
    fit = json.loads(jl)
    cal = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'calibration', 'bw2016_events.csv')
    lx = {'SS': [], 'DS': []}
    with open(cal) as f:
        for r in _csv.DictReader(l for l in f if not l.startswith('#')):
            g = sum(float(v) for v in r['gaps_km'].split(';') if v); st_ = sum(float(v) for v in r['steps_km'].split(';') if v)
            if g + st_ > 0:
                lx['SS' if r['mech'] == 'S' else 'DS'].append(math.log((g + st_) / (float(r['length_km']) - g)))
    for c in ('SS', 'DS'):
        v = np.array(lx[c]); mu = v.mean(); sg = math.sqrt(((v - mu) ** 2).mean())
        if len(v) != int(fit[c]['n']) or abs(mu - fit[c]['mu']) > 1e-9 or abs(sg - fit[c]['sigma']) > 1e-9:
            bad.append(f'jump-to-length penalty: the {c} fit refitted (n {len(v)}, mu {mu:.9f}, sigma {sg:.9f}) is not '
                       f'thinning.npz jl_fit\'s (n {fit[c]["n"]}, mu {fit[c]["mu"]:.9f}, sigma {fit[c]["sigma"]:.9f})')
    st = run_settings(run)
    rake = np.array([f['properties']['Rake'] for f in json.load(open(st['fault_sections']))['features']], float)
    # the strike-slip share (2026-12-22, settings.json's STRIKE_SLIP_SHARE): 'component' |cos| / (|cos| + |sin|), 'cos2' before
    cr, sr = np.abs(np.cos(rake * math.pi / 180.0)), np.abs(np.sin(rake * math.pi / 180.0))
    w = _mean_per_rupture(buf, off, cr ** 2 if st['w_share'] == 'cos2' else cr / (cr + sr))
    x = R.astype(np.float64) / 1000.0 / Lt
    lh = np.zeros(n); j = x > 0
    for c, wc in (('SS', w[j]), ('DS', 1.0 - w[j])):
        q = fit[c]
        sf = stats.t.sf((np.log(x[j]) - q['mu']) / (q['sigma'] * math.sqrt(1.0 + 1.0 / q['n'])), q['n'] - 1)
        lh[j] += wc * np.log(np.minimum(1.0, 2.0 * sf))
    h = np.exp(lh)
    nh = int((h < 1 - 1e-9).sum()); ps = math.fsum((P * h).tolist()); pb = math.fsum(P.tolist())
    say(f'  jump-to-length penalty h(x), recomputed for {n:,} ruptures: h < 1 - 1e-9 for {nh:,} (thinning.npz {int(t["n_h"]):,}), '
        f'below 0.01 for {int((h < 0.01).sum()):,}; the sum of P h {ps:,.4f} (thinning.npz {float(t["P_sum"]):,.4f}), '
        f'of Build\'s P {pb:,.4f}; median ratios {math.exp(fit["SS"]["mu"]):.4f} (strike-slip), {math.exp(fit["DS"]["mu"]):.4f} (dip-slip)')
    if nh != int(t['n_h']) or abs(ps - float(t['P_sum'])) > 1e-9 * max(ps, 1) or abs(pb - float(t['P_sum_build'])) > 1e-9 * max(pb, 1):
        bad.append(f'jump-to-length penalty: recomputed {nh:,} with h < 1 - 1e-9, the sum of P h {ps:,.6f}, of P {pb:,.6f}; '
                   f'thinning.npz {int(t["n_h"]):,}, {float(t["P_sum"]):,.6f}, {float(t["P_sum_build"]):,.6f}')
    return h


def check_relp(run, t, kept, n, buf, off, ref, say, bad, seed, n_relp, threads=1, R=None, Lt=None, jac=None, samp=None):
    """The thinning by P: the jump-to-length filter (thinning.npz max_jump_ratio, 0 or absent: none; total jump R_m
    at most that times length_km, from scalars_all.npz) recomputed; then the thinning by cost (method 'greedy_cost',
    check_greedy_cost), the one-shot cost cut ('cost_cut', check_cost_cut) or the Jaccard thinning over the ruptures that pass
    (check_jaccard), from Build's P (ruptures_all_relp.bin), and with a sampling (samp: sampling.npz, or thinning.npz
    under 'sample'; jac the Jaccard thinning's kept rows) the sampling (check_sample); then the P of n_relp sampled ruptures recomputed by the
    reference builder's walk kept within each rupture's subsections (ReferenceBuild.pmax_of): to the bit for the relative
    P, within 1e-9 for the conserved P (p_differs)."""
    f = os.path.join(run, 'ruptures_all_relp.bin')
    if not os.path.exists(f):
        bad.append('ruptures_all_relp.bin (Build\'s relative P) not found')
        return
    P = np.fromfile(f, dtype='>f8').astype(np.float64)
    if len(P) != n:
        bad.append(f'ruptures_all_relp.bin has {len(P):,} ruptures for {n:,}')
        return
    fl = os.path.join(run, 'build_floor.json')
    if os.path.exists(fl):   # (2026-12-20) the build's P floor: every P above it, the sum as recorded, the floor below every cutoff
        floor = json.load(open(fl))
        low = int((P <= floor['p_floor']).sum())
        if low:
            bad.append(f'{low:,} ruptures with P at or below the floor {floor["p_floor"]:g} (build_floor.json)')
        if abs(math.fsum(P.tolist()) - floor['P_sum_kept']) > 1e-9 * floor['P_sum_kept']:
            bad.append(f'the sum of P {math.fsum(P.tolist()):.6f}, build_floor.json {floor["P_sum_kept"]:.6f}')
        if 'cut' in t.files and float(t['cut']) < floor['p_floor']:
            bad.append(f'the thinning\'s cutoff {float(t["cut"]):g} is below the P floor {floor["p_floor"]:g}: not exact')
        say(f'  the P floor {floor["p_floor"]:g}: every P above it; the sum {floor["P_sum_kept"]:,.2f} of the build\'s {floor["P_sum_built"]:,.2f}')
    ratio = float(t['max_jump_ratio']) if 'max_jump_ratio' in t.files else 0.0
    ok = R <= ratio * Lt * 1000.0 if ratio else np.ones(n, bool)
    if ratio:
        say(f'  total jump at most {ratio:g} x on-fault length: {int((~ok).sum()):,} of {n:,} ruptures left out')
        if 'n_over_ratio' in t.files and int(t['n_over_ratio']) != int((~ok).sum()):
            bad.append(f'{int((~ok).sum()):,} ruptures over the jump-to-length ratio recomputed; thinning.npz '
                       f'{int(t["n_over_ratio"]):,}')
    h = check_jump_to_length(run, t, n, P, R, Lt, buf, off, say, bad) if str(t['method']) == 'greedy_cost' else None
    Pt = P * h if h is not None else P   # the P the thinning took (with h, P h); Build's P (P) below
    if str(t['method']) == 'greedy_cost':
        if ratio and 'P_over_ratio' in t.files and abs(math.fsum(Pt[~ok].tolist()) - float(t['P_over_ratio'])) > 1e-9 * max(float(t['P_over_ratio']), 1):
            bad.append(f'the sum of P over the jump-to-length ratio recomputed {math.fsum(Pt[~ok].tolist()):,.6f}; thinning.npz '
                       f'{float(t["P_over_ratio"]):,.6f}')
        check_greedy_cost(run, t, kept, n, Pt, R, buf, off, say, bad, seed, ok=ok)
    elif str(t['method']) == 'cost_cut':
        check_cost_cut(run, t, kept, n, P, ok, buf, off, say, bad, seed)
    elif samp is not None:
        check_jaccard(run, t, jac, n, P, ok, R, buf, off, say, bad, seed)
        check_sample(samp, kept, jac, P, R, buf, off, say, bad, seed)
    else:
        check_jaccard(run, t, kept, n, P, ok, R, buf, off, say, bad, seed)
    K = len(getattr(ref, 'pw', ())) if getattr(ref, 'pcons', False) else 0
    PN = None
    if K > 1:   # parameter nodes (2026-12-15): each rupture's best path's log10 P at each node
        fn = os.path.join(run, 'ruptures_all_pnodes.bin')
        if not os.path.exists(fn) or os.path.getsize(fn) != 4 * K * n:
            bad.append(f'ruptures_all_pnodes.bin missing, or not {K} floats per rupture')
        else:
            PN = np.fromfile(fn, dtype='>f4').reshape(n, K)
            sums = (10.0 ** PN.astype(np.float64)).sum(0)
            mean = (10.0 ** PN.astype(np.float64)) @ np.array(ref.pw)
            err = float(np.max(np.abs(mean - P) / np.maximum(P, 1e-300)))
            say(f'  conserved P at {K} parameter nodes: sums {", ".join(f"{x:,.1f}" for x in sums)}; the nodes\' weighted '
                f'mean from the float32 values against Build\'s P: largest relative difference {err:.1e}')
            if err > 1e-5:
                bad.append(f'the nodes\' weighted mean (ruptures_all_pnodes.bin) is not Build\'s P: largest relative difference {err:.1e}')
    if ref is None or ref.connection != 'bestpair':
        return
    cons, emp = getattr(ref, 'pcons', False), getattr(ref, 'pemp', False)
    tol = 1e-9 if cons else ((1e-9 if ref.plam is not None else 1e-6) if emp else None)
    X = None
    if emp:   # the empirical P's exposures (2026-12-16): each rupture's best path's X_SS km, X_DS km, X_BEND deg, X_GAP km
        # (X_GAP since 2026-12-17; before, three doubles, gaps charged as steps: the run's posterior has no lam_gap_km)
        # (X_BEND_SS fifth since 2026-12-18 late: ref.nx, from the build's log)
        fx, ne = os.path.join(run, 'ruptures_all_pexp.bin'), getattr(ref, 'nx', len(ref.epar))
        if not os.path.exists(fx) or os.path.getsize(fx) != 8 * ne * n:
            bad.append(f'ruptures_all_pexp.bin missing, or not {ne} doubles per rupture')
        else:
            X = np.fromfile(fx, dtype='>f8').reshape(n, ne).astype(np.float64)
            sx = np.sort(np.random.default_rng(seed + 11).choice(n, min(20000, n), replace=False))
            nx = sum(p_differs(ref.p_exp(tuple(X[x])), float(P[x]), tol) for x in sx)
            say(f'  empirical exposures: the largest X_SS {X[:, 0].max():.2f} km, X_DS {X[:, 1].max():.2f} km, X_BEND '
                f'{X[:, 2].max():.1f} deg' + (f', X_GAP {X[:, 3].max():.2f} km' if ne >= 4 else ' (no X_GAP: gaps as steps)')
                + (f', X_BEND_SS {X[:, 4].max():.1f} deg' if ne >= 5 else '') + (f', X_CAP {X[:, 5].max():.2f}' if ne == 6 else '')
                + f'; Build\'s P from them (the reference\'s f) at {len(sx):,} sampled ruptures: {nx} differ')
            if nx or (X < 0).any():
                bad.append(f'empirical exposures: {nx} of {len(sx):,} sampled do not give Build\'s P' + ('; some negative' if (X < 0).any() else ''))
    rng = np.random.default_rng(seed + 7)
    smp = np.sort(rng.choice(n, min(n_relp, n), replace=False))
    _G.update(ref=ref, buf=buf, off=off)
    lab = 'conserved P' if cons else ('empirical P' if emp else 'relative P')
    res = pmap(_pmax_job, smp, threads)
    mis = [(int(x), float(P[x]), w) for x, (w, _) in zip(smp, res) if p_differs(float(P[x]), w, tol)]
    say(f'  {lab} against the reference builder\'s walk within each of {len(smp):,} sampled ruptures: '
        f'{len(mis)} differ' + (f'; e.g. {mis[:3]}' if mis else ''))
    if mis:
        bad.append(f'{len(mis)} {lab} values differ from the reference\'s ({len(smp):,} ruptures sampled)')
    if emp and X is not None:   # the reference's best path's exposures give Build's P (another path of equal P may be stored)
        xm = sum(1 for x, (w, xe) in zip(smp, res) if xe is None or p_differs(ref.p_exp(tuple(X[x])), ref.p_exp(xe), tol))
        say(f'  empirical exposures against the reference\'s best path\'s at the same {len(smp):,} ruptures: {xm} give another P')
        if xm:
            bad.append(f'{xm} ruptures\' exposures give another P than the reference\'s best path\'s ({len(smp):,} sampled)')
    if PN is not None:
        nmis = 0
        for x, (_, wn) in zip(smp, res):
            w = np.array(wn if wn is not None else [np.nan] * K, np.float32); row = PN[x]
            fin = np.isfinite(w)
            if not (np.array_equal(np.isinf(row), np.isinf(w)) and np.all(np.abs(row[fin] - w[fin]) <= 1e-6 * np.maximum(1, np.abs(w[fin])))):
                nmis += 1
        say(f'  conserved P at each node (log10, float32) against the reference\'s at the same {len(smp):,} ruptures: {nmis} differ')
        if nmis:
            bad.append(f'{nmis} ruptures\' P at the parameter nodes differ from the reference\'s ({len(smp):,} sampled)')


M64 = (1 << 64) - 1


def _mix64(x):
    x = ((x ^ (x >> 30)) * 0xbf58476d1ce4e5b9) & M64
    x = ((x ^ (x >> 27)) * 0x94d049bb133111eb) & M64
    return x ^ (x >> 31)


def sample_draw(subs, seed):
    """thinning.py's uniform draw for a rupture (its subsections, any order) and seed, in plain Python integers: the
    FNV-1a hash of the sorted subsections (x ^= x >> 29 at each step), mixed with the seed by splitmix64's finaliser,
    its top 53 bits."""
    h = 1469598103934665603
    for x in sorted(set(subs)):
        h = ((h ^ (x + 1)) * 1099511628211) & M64
        h ^= h >> 29
    return (_mix64(h ^ _mix64((seed + 0x9e3779b97f4a7c15) & M64)) >> 11) / 2.0 ** 53


def check_sample(t, kept, g, P, R, buf, off, say, bad, seed, n_draw=20000):
    """The sampling (sampling.py; 2026-12-16, until then thinning.py --runs): of the Jaccard thinning's kept set g, each row kept again
    when its uniform draw u is below its chance pi = 1 - (1 - P)^K (P capped at 1). pi recomputed (numpy); u recomputed
    from the subsections and the seed (plain Python) at n_draw sampled rows; the kept set g[u < pi], the weights
    1 / pi, the expected count; the kept count within 5 sd of its expected value, and the draws uniform (Kolmogorov-Smirnov
    at 0.1%)."""
    K, sd = int(t['runs']), int(t['seed'])
    pi_t, u_t = t['pi'].astype(float), t['u'].astype(float)
    if len(pi_t) != len(g) or len(u_t) != len(g) or np.any(np.diff(g) <= 0):
        bad.append('sampling: pi or u is not one per row the Jaccard thinning kept, or those are not ascending')
        return
    with np.errstate(divide='ignore'):
        pi = -np.expm1(K * np.log1p(-np.minimum(P[g], 1.0)))
    perr = float(np.max(np.abs(pi - pi_t) / np.maximum(pi, 1e-300))) if len(g) else 0.0
    rng = np.random.default_rng(seed + 13)
    smp = rng.choice(len(g), min(n_draw, len(g)), replace=False) if len(g) else []
    umis = sum(sample_draw([int(x) for x in rupture(buf, off, g[i])], sd) != u_t[i] for i in smp)
    want = g[u_t < pi_t]
    w = t['weight'].astype(float)
    same = np.array_equal(want, kept)
    werr = float(np.max(np.abs(w * pi_t[np.searchsorted(g, kept)] - 1))) if same and len(w) == len(kept) and len(kept) else 0.0
    ex, var = float(pi.sum()), float((pi * (1 - pi)).sum())
    z = (len(kept) - ex) / math.sqrt(var) if var > 0 else 0.0
    us = np.sort(u_t); m = len(us)
    D = float(max((np.arange(1, m + 1) / m - us).max(), (us - np.arange(m) / m).max())) if m else 0.0
    Dc = 1.949 / math.sqrt(m) if m else 1.0
    say(f'  sampling ({K} runs, seed {sd}): {len(g):,} kept by the Jaccard thinning, chance 1 - (1 - P)^{K} recomputed '
        f'(largest relative difference {perr:.1e}); draws recomputed from the subsections at {len(smp):,} rows: {umis} differ; '
        f'kept {len(kept):,}, expected {ex:,.1f} (sd {math.sqrt(var):.1f}, z {z:+.2f}); draws against uniform: '
        f'Kolmogorov-Smirnov D {D:.5f} (0.1% critical {Dc:.5f})')
    if perr > 1e-12:
        bad.append(f'sampling: the chance 1 - (1 - P)^K recomputed differs by {perr:.1e} (relative)')
    if umis:
        bad.append(f'sampling: {umis} of {len(smp):,} draws recomputed from the subsections and seed differ')
    if not same:
        bad.append(f'sampling: the kept set is not the Jaccard thinning\'s kept rows with draw below chance: '
                   f'{len(np.setdiff1d(want, kept)):,} missing, {len(np.setdiff1d(kept, want)):,} extra')
    elif len(w) != len(kept) or werr > 1e-12:
        bad.append('sampling: the weights are not 1 / chance of the kept rows')
    if abs(float(t['expected']) - ex) > 1e-9 * max(1.0, ex):
        bad.append(f'sampling: expected count recomputed {ex:,.3f}, recorded {float(t["expected"]):,.3f}')
    if abs(z) > 5:
        bad.append(f'sampling: kept {len(kept):,} is {z:+.1f} sd from the expected {ex:,.1f}')
    if D > Dc:
        bad.append(f'sampling: the draws are not uniform (Kolmogorov-Smirnov D {D:.5f} above {Dc:.5f})')


J_EDGE = 10 ** -0.1      # thinning.py's Jaccard edge: area-weighted J above it (magnitudes within 0.1)


def check_jaccard(run, t, kept, n, P, ok, R, buf, off, say, bad, seed, n_pruned=20000, n_kept=200):
    """The Jaccard thinning by P (thinning.py, 2026-12-15): the candidates (passing the jump-to-length
    filter; P > 0 unless zero_p 'last') are kept or pruned, each once; the decision order is P highest first, then the
    R cell (sqrt(2) x MAPPING_TOL_KM) lowest first (the tie order inside a group, by centrality, is not rechecked); each
    pruned rupture's stand-in was decided before it and kept; on samples, J to the stand-in recomputed from the
    subsection areas (above the edge, so magnitudes within 0.1) and no two kept ruptures neighbours (brute force over
    the kept set)."""
    pr, si = (t[k].astype(np.int64) for k in ('pruned', 'stand_in'))
    J = t['J'].astype(float)
    pos = t['order'].astype(np.int64)
    cell = int(t['cell_m'])
    zero = str(t['zero_p'])
    cand = ok & (P > 0) if zero == 'exclude' else ok
    ci = np.flatnonzero(cand)
    say(f'  Jaccard thinning by P: {len(ci):,} candidates (P = 0 {"left out" if zero == "exclude" else "taken last"}), '
        f'kept {len(kept):,}, pruned {len(pr):,}; R cells of {cell} m; edge {J_EDGE:.4f}')
    if not np.array_equal(np.sort(np.concatenate([kept, pr])), ci):
        bad.append('kept and pruned are not the candidates, once each')
        return
    if not (np.array_equal(np.sort(pos[ci]), np.arange(len(ci))) and (pos[~cand] == -1).all()):
        bad.append('the decision order is not a permutation of the candidates')
        return
    seq = np.empty(len(ci), np.int64); seq[pos[ci]] = ci
    Ps, Rs = P[seq], R[seq] // cell
    badord = int(np.sum((Ps[1:] > Ps[:-1]) | ((Ps[1:] == Ps[:-1]) & (Rs[1:] < Rs[:-1]))))
    if badord:
        bad.append(f'{badord:,} steps of the decision order go up in P, or down in the R cell at equal P')
    alive = np.zeros(n, bool); alive[kept] = True
    if not alive[si].all() or np.any(pos[si] >= pos[pr]):
        bad.append(f'{int((~alive[si]).sum()):,} stand-ins not kept, {int((pos[si] >= pos[pr]).sum()):,} decided after the rupture they stand in for')
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
    from section_areas import section_areas
    area = np.array(section_areas(run_settings(run)['fault_sections']))
    rng = np.random.default_rng(seed + 11)
    jerr = dmax = 0.0
    low = 0
    smp = rng.choice(len(pr), min(n_pruned, len(pr)), replace=False) if len(pr) else []
    for i in smp:
        x, y = set(rupture(buf, off, pr[i])), set(rupture(buf, off, si[i]))
        ax, ay, sh = (float(area[sorted(v)].sum()) for v in (x, y, x & y))
        Jx = sh / (ax + ay - sh)
        jerr = max(jerr, abs(Jx - J[i]))
        low += not Jx > J_EDGE * (1 - 1e-9)
        dmax = max(dmax, abs(math.log10(ax) - math.log10(ay)))
    say(f'  {len(smp):,} pruned ruptures: J to the stand-in recomputed, largest difference {jerr:.1e}; {low} at or below '
        f'{J_EDGE:.4f}; largest magnitude difference {dmax:.3f}')
    if jerr > 1e-6 or low or dmax >= 0.1 + 1e-9:
        bad.append(f'stand-ins: J recomputed differs by {jerr:.1e}, {low} at or below the edge, magnitudes {dmax:.3f} apart')
    # no two kept ruptures neighbours: brute force over the kept set for a sample of kept ruptures
    subs = [np.array(sorted(set(rupture(buf, off, k))), np.int64) for k in kept]
    lens = np.array([len(v) for v in subs]); flat = np.concatenate(subs); rid = np.repeat(np.arange(len(kept)), lens)
    o = np.argsort(flat, kind='stable'); ptr = np.searchsorted(flat[o], np.arange(len(area) + 1))
    Ak = np.bincount(rid, weights=area[flat], minlength=len(kept))
    jmax, nbad = 0.0, 0
    for k in rng.choice(len(kept), min(n_kept, len(kept)), replace=False):
        ent = np.concatenate([o[ptr[x]:ptr[x + 1]] for x in subs[k]])
        cnd, inv = np.unique(rid[ent], return_inverse=True)
        I = np.bincount(inv, weights=area[flat[ent]])
        Jk = I / (Ak[k] + Ak[cnd] - I); Jk[cnd == k] = 0
        jmax = max(jmax, float(Jk.max()) if len(Jk) else 0.0)
        nbad += int(np.sum(Jk > J_EDGE * (1 + 1e-9)))
    say(f'  {min(n_kept, len(kept)):,} kept ruptures against every kept rupture: the most similar other kept rupture J {jmax:.4f}; '
        f'{nbad} neighbours')
    if nbad:
        bad.append(f'{nbad} pairs of kept ruptures are neighbours (J above {J_EDGE:.4f})')


@nb.njit(parallel=True, cache=True)
def _nn_brute(buf, off, ok, area, tptr, tg, tid, tA, rank, trank, use_rank, nth):
    """For K target ruptures (rows tid, areas tA; tptr and tg: per subsection, the targets holding it), each one's
    largest area-weighted J to any other rupture of buf with ok (with use_rank, only those with rank below the target's
    trank): a plain pass over every rupture, no area window and no prefix filter (cost_cut.py's search uses both)."""
    K = len(tid)
    best = np.zeros((nth, K))
    n = len(off)
    for th in nb.prange(nth):
        I = np.zeros(K)
        stamp = np.full(K, -1, np.int64)
        touched = np.empty(K, np.int64)
        for r in range(th, n, nth):
            if not ok[r]:
                continue
            k0 = off[r]
            Ar = 0.0
            nt = 0
            for k in range(k0 + 1, k0 + 1 + buf[k0]):
                s = buf[k]
                a = area[s]
                Ar += a
                for p in range(tptr[s], tptr[s + 1]):
                    g = tg[p]
                    if stamp[g] != r:
                        stamp[g] = r
                        I[g] = 0.0
                        touched[nt] = g
                        nt += 1
                    I[g] += a
            for i in range(nt):
                g = touched[i]
                if r != tid[g] and (not use_rank or rank[r] < trank[g]):
                    J = I[g] / (tA[g] + Ar - I[g])
                    if J > best[th, g]:
                        best[th, g] = J
    out = np.zeros(K)
    for th in range(nth):
        for g in range(K):
            out[g] = max(out[g], best[th, g])
    return out


def nn_brute(buf, off, ok, area, rows, rank=None):
    """_nn_brute for the ruptures rows: their largest J to any other rupture with ok (with rank, only those ranked
    before them)."""
    subs = [np.array(sorted(set(rupture(buf, off, x))), np.int64) for x in rows]
    flat = np.concatenate(subs)
    tgt = np.repeat(np.arange(len(rows)), [len(v) for v in subs])
    o = np.argsort(flat, kind='stable')
    tptr = np.searchsorted(flat[o], np.arange(len(area) + 1))
    tA = np.array([float(area[v].sum()) for v in subs])
    rows = np.asarray(rows, np.int64)
    rk = np.zeros(1, np.int64) if rank is None else np.asarray(rank, np.int64)
    tr = np.zeros(len(rows), np.int64) if rank is None else rk[rows]
    return _nn_brute(buf, off, ok, area, tptr, tgt[o], rows, tA, rk, tr, rank is not None, nb.get_num_threads())


@nb.njit(cache=True)
def _set_hash(buf, off, rows):
    """Each rupture's hash of its subsections, sorted ascending: cost_cut.py's last key of the order (thinning.py's
    hashes, 64-bit FNV-1a with a shift, halved to a signed 64-bit integer), from the .bin's values."""
    h = np.empty(len(rows), np.int64)
    for q in range(len(rows)):
        k0 = off[rows[q]]
        v = np.sort(buf[k0 + 1:k0 + 1 + buf[k0]].astype(np.int64))
        x = np.uint64(1469598103934665603)
        for s in v:
            x = (x ^ np.uint64(s + 1)) * np.uint64(1099511628211)
            x ^= x >> np.uint64(29)
        h[q] = np.int64(x >> np.uint64(1))
    return h


@nb.njit(parallel=True, cache=True)
def _pair_J(buf, off, area, a, b, nsub, nth):
    """The area-weighted J of rupture a[q] and rupture b[q], from the .bin's values."""
    out = np.empty(len(a))
    for th in nb.prange(nth):
        mark = np.zeros(nsub, np.bool_)
        for q in range(th, len(a), nth):
            ka = off[a[q]]; kb = off[b[q]]
            Aa = 0.0
            for k in range(ka + 1, ka + 1 + buf[ka]):
                mark[buf[k]] = True; Aa += area[buf[k]]
            Ab = 0.0; I = 0.0
            for k in range(kb + 1, kb + 1 + buf[kb]):
                Ab += area[buf[k]]
                if mark[buf[k]]:
                    I += area[buf[k]]
            for k in range(ka + 1, ka + 1 + buf[ka]):
                mark[buf[k]] = False
            out[q] = I / (Aa + Ab - I)
    return out


def check_greedy_cost(run, t, kept, n, P, R, buf, off, say, bad, seed, n_kept=200, tie=1e-12, ok=None):
    """The thinning by cost (cost_cut.py, 2026-12-18): of the ruptures passing the jump-to-length filter (ok, recomputed
    by check_relp; None: all), those with P > x in the order (P highest first, then total jump's cell, then the hash of
    the subsections, each recomputed); each kept or left out once (P <= x left out, their count against n_low); P kept against P_kept; every left-out one's stand-in kept and before it in the order, its J
    recomputed and P (1 - J) <= x; for 200 kept ones (half with P >= 100 x, the edge 0.99 or more), the largest J to any
    rupture kept before them recomputed by brute force (a plain pass over every rupture): P (1 - J) > x. Within tie of
    the edge 1 - x / P, J is left unjudged (the areas summed in another order)."""
    x = float(t['cut'])
    if ok is None:
        ok = np.ones(n, bool)
    cand = ok & (P > x)
    low = int((ok & ~(P > x)).sum())
    pr, si = t['pruned'].astype(np.int64), t['stand_in'].astype(np.int64)
    J, pos = t['J'].astype(np.float64), t['order'].astype(np.int64)
    say(f'  thinning by cost, x = {x:g}: {n:,} ruptures, {int(ok.sum()):,} passing the filter, {low:,} of them with P <= {x:g} '
        f'(left out); of the {int(cand.sum()):,} with P > {x:g}, kept {len(kept):,}, left out for a rupture kept before them {len(pr):,}')
    if int(t['n_low']) != low:
        bad.append(f'thinning by cost: {low:,} ruptures with P <= x recomputed, thinning.npz n_low {int(t["n_low"]):,}')
    if (len(si) != len(pr) or len(J) != len(pr) or len(pos) != n
            or not np.array_equal(np.sort(np.concatenate([kept, pr])), np.flatnonzero(cand))):
        bad.append('thinning by cost: kept and pruned are not the ruptures passing the filter with P > x, once each (or stand_in, J, order the wrong length)')
        return
    pk = math.fsum(P[kept].tolist())
    if abs(pk - float(t['P_kept'])) > 1e-9 * max(pk, 1):
        bad.append(f'thinning by cost: P kept recomputed {pk:,.6f}, thinning.npz {float(t["P_kept"]):,.6f}')
    # the order
    st = run_settings(run)
    cell = int(round(math.sqrt(2) * float(st['tol']) * 1000))
    c = np.flatnonzero(cand)
    seq = c[np.argsort(pos[c])]
    perm = np.array_equal(np.sort(pos[c]), np.arange(len(c))) and bool(np.all(pos[~cand] == -1))
    a, b, h = -P[seq], R[seq] // cell, _set_hash(buf, off, seq)
    up = (a[:-1] < a[1:]) | ((a[:-1] == a[1:]) & ((b[:-1] < b[1:]) | ((b[:-1] == b[1:]) & (h[:-1] <= h[1:]))))
    say(f'  the order: P, then total jump in cells of {cell} m, then the hash of the subsections: '
        + ('a ranking of the candidates (passing the filter, P > x)' if perm else 'NOT a ranking of the candidates (passing the filter, P > x)')
        + f'; {int((~up).sum())} consecutive pairs out of order')
    if not perm or (~up).any() or int(t['cell_m']) != cell:
        bad.append(f'thinning by cost: the order is not P, then total jump in {cell} m cells, then the hash '
                   f'({int((~up).sum())} pairs out of order; cell_m {int(t["cell_m"])})')
    # the stand-ins
    kf = np.zeros(n, bool); kf[kept] = True
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
    from section_areas import section_areas
    area = np.array(section_areas(st['fault_sections']))
    t0 = time.time()
    Jx = _pair_J(buf, off, area, pr, si, len(area), nb.get_num_threads())
    nk = int((~kf[si]).sum()); nb4 = int((pos[si] >= pos[pr]).sum())
    dj = float(np.abs(Jx - J).max()) if len(J) else 0.0
    over = int(np.sum(Jx < (1.0 - x / P[pr]) - tie))
    say(f'  {len(pr):,} left out: stand-in not kept {nk}, not before them {nb4}; J recomputed, largest difference {dj:.1e}; '
        f'P (1 - J) above x {over}; {time.time() - t0:.0f} s')
    if nk or nb4 or dj > 1e-9 or over:
        bad.append(f'thinning by cost: of {len(pr):,} left out, {nk} stand-ins not kept, {nb4} not before them, J off by '
                   f'{dj:.1e}, {over} with P (1 - J) above x')
    # kept ones against every rupture kept before them, by brute force
    rng = np.random.default_rng(seed + 17)
    hi_ = kept[P[kept] >= 100 * x]
    s1 = rng.choice(hi_, min(n_kept // 2, len(hi_)), replace=False)
    s2 = rng.choice(np.setdiff1d(kept, s1), min(n_kept - len(s1), len(kept) - len(s1)), replace=False)
    smp = np.sort(np.concatenate([s1, s2]).astype(np.int64))
    if len(smp):
        t0 = time.time()
        jb = nn_brute(buf, off, kf, area, smp, rank=pos)
        d = jb - (1.0 - x / P[smp])
        w = int(np.sum(d > -tie)); ties = int(np.sum(np.abs(d) <= tie))
        say(f'  {len(smp):,} kept ({len(s1)} with P >= {100 * x:g}): the largest J to a rupture kept before them recomputed by '
            f'brute force: {w} within their edge ({ties} within {tie:g} of it); their cost to it median '
            f'{np.median(P[smp] * (1 - jb)):.3g}, least {np.min(P[smp] * (1 - jb)):.3g}; {time.time() - t0:.0f} s')
        if w - ties:
            bad.append(f'thinning by cost: {w - ties} sampled kept ruptures are within the edge of a rupture kept before them')


def check_cost_cut(run, t, kept, n, P, ok, buf, off, say, bad, seed, n_kept=200, n_near=200, n_orphan=200, tie=1e-12):
    """The one-shot cost cut (cost_cut.py at commit d6ab777, 2026-12-18; the README's benchmark there): of the ruptures passing the jump-to-length filter, those with P <= x cut;
    those with P > x kept or cut for a near-copy (thinning.npz near), once each; for samples, the largest J to any
    other rupture passing the filter (J_nn) recomputed by brute force (nn_brute): below t = 1 - x / P for the kept, at
    or above it for the cut; and for cut ones, the largest J to a kept rupture against thinning.npz's orphan (no kept
    rupture reaches t). Within tie of t, J is left unjudged (the areas summed in another order)."""
    x = float(t['cut'])
    near, orphan = t['near'].astype(np.int64), t['orphan'].astype(bool)
    cand = ok & (P > x)
    low = int((ok & ~(P > x)).sum())
    say(f'  cost cut, P x (1 - J_nn) > {x:g}: {int(ok.sum()):,} ruptures pass the filter, {low:,} of them with P <= {x:g} (cut); '
        f'of the {int(cand.sum()):,} with P > {x:g}, kept {len(kept):,}, cut for a near-copy {len(near):,}, '
        f'{int(orphan.sum()):,} of those with no kept rupture within J >= t')
    if 'n_low' in t.files and int(t['n_low']) != low:
        bad.append(f'cost cut: {low:,} ruptures with P <= x recomputed, thinning.npz n_low {int(t["n_low"]):,}')
    if len(orphan) != len(near) or not np.array_equal(np.sort(np.concatenate([kept, near])), np.flatnonzero(cand)):
        bad.append('cost cut: kept and near are not the ruptures passing the filter with P > x, once each (or orphan is not one per near)')
        return
    pk = math.fsum(P[kept].tolist())
    if abs(pk - float(t['P_kept'])) > 1e-9 * max(pk, 1):
        bad.append(f'cost cut: P kept recomputed {pk:,.6f}, thinning.npz {float(t["P_kept"]):,.6f}')
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
    from section_areas import section_areas
    area = np.array(section_areas(run_settings(run)['fault_sections']))
    rng = np.random.default_rng(seed + 13)
    t0 = time.time()
    sk = np.sort(rng.choice(kept, min(n_kept, len(kept)), replace=False))
    sn = np.sort(rng.choice(near, min(n_near, len(near)), replace=False))
    rows = np.concatenate([sk, sn])
    J = nn_brute(buf, off, ok, area, rows)
    d = J - (1.0 - x / P[rows])
    wk = int(np.sum(d[:len(sk)] > tie)); wn = int(np.sum(d[len(sk):] < -tie)); ties = int(np.sum(np.abs(d) <= tie))
    say(f'  {len(sk):,} kept and {len(sn):,} cut ruptures: J_nn recomputed by brute force over the {int(ok.sum()):,} passing the '
        f'filter: {wk} kept with J_nn >= t, {wn} cut with J_nn < t, {ties} within {tie:g} of t; the kept\'s J_nn median '
        f'{np.median(J[:len(sk)]) if len(sk) else 0:.4f}; {time.time() - t0:.0f} s')
    if wk or wn:
        bad.append(f'cost cut: {wk} sampled kept ruptures have a near-copy within J >= t, {wn} sampled cut ones none')
    # orphans: cut ones with no kept rupture within J >= t (half the sample from them, if there are enough)
    io, ino = np.flatnonzero(orphan), np.flatnonzero(~orphan)
    ho = min(len(io), n_orphan // 2)
    sel = np.concatenate([rng.choice(io, ho, replace=False), rng.choice(ino, min(len(ino), n_orphan - ho), replace=False)]).astype(np.int64)
    if len(sel):
        okk = np.zeros(n, bool); okk[kept] = True
        Jk = nn_brute(buf, off, okk, area, near[sel])
        dk = Jk - (1.0 - x / P[near[sel]])
        wo = int(np.sum(orphan[sel] & (dk > tie))) + int(np.sum(~orphan[sel] & (dk < -tie)))   # orphan: J to the kept < t
        say(f'  {len(sel):,} cut ruptures ({int(orphan[sel].sum())} recorded with no kept near-copy): the largest J to a kept rupture '
            f'recomputed: {wo} disagree with thinning.npz orphan')
        if wo:
            bad.append(f'cost cut: {wo} of {len(sel):,} sampled cut ruptures\' orphan flag is wrong')


def check_thinning(run, st, buf, off, tbuf, toff, cums, say, flags, seed, n_mag=20000, ref=None, n_relp=200, threads=1):
    """6. The thinning: the thinning by cost (check_greedy_cost; or the one-shot cost cut, check_cost_cut); or the
    jump-to-length filter, then the Jaccard thinning (check_jaccard) by Build's P, and with a
    sampling (sampling.npz; or thinning.npz's method 'sample', before 2026-12-16's split) the sampling (check_sample),
    plain numpy; ruptures.bin the final set's rows, ruptures_jaccard.bin the Jaccard thinning's; P against the
    reference's at a sample; thinning.py's total jumps against the reference's; M against log10(area) + 4.2 and the
    on-fault length against the subsection lengths on a sample."""
    say('6. THE THINNING (thinning.npz: scripts/cost_cut.py; or with sampling.npz, scripts/thinning.py and sampling.py)')
    t = np.load(os.path.join(run, 'thinning.npz'))
    sf = os.path.join(run, 'sampling.npz')
    sc = np.load(os.path.join(run, 'scalars_all.npz'))
    n = len(off)
    bad = []
    method = str(t['method']) if 'method' in t.files else ('count' if 'N' in t.files else None)   # (count runs of 12-14 to 12-15 have no method)
    samp = jac = None
    if method == 'sample':                    # 2026-12-16, before the split: both steps in thinning.npz
        samp, jac = t, t['greedy_kept'].astype(np.int64)
    elif method == 'jaccard' and os.path.exists(sf):
        samp, jac = np.load(sf), t['kept'].astype(np.int64)
    kept = (samp if samp is not None else t)['kept'].astype(np.int64)     # the final set: ruptures.bin's rows
    if samp is not None:
        say(f'  the Jaccard thinning kept {len(jac):,}, the sampling {len(kept):,}' + ('' if samp is not t else ' (both in thinning.npz)'))
    elif method == 'jaccard':
        say(f'  the Jaccard thinning kept {len(kept):,}; no sampling')
    elif method == 'greedy_cost':
        say(f'  the thinning by cost (cost_cut.py, x = {float(t["cut"]):g}) kept {len(kept):,}')
    elif method == 'cost_cut':
        say(f'  the one-shot cost cut (cost_cut.py of 2026-12-18 at commit d6ab777, P x (1 - J_nn) > {float(t["cut"]):g}) kept {len(kept):,}')
    if 'source' not in t.files or str(t['source']) != 'build' or method not in ('jaccard', 'sample', 'cost_cut', 'greedy_cost'):
        flags.append('thinning: thinning.npz is from a retired thinning (Jaccard by total jump, 2026-12-10 to 12-11; jump distance, '
                     '12-11 to 12-14; relative_p.py, 12-14; the count cut, 12-14 to 12-16, commit f42d480): check it with the '
                     'code of its own commit')
        return
    if np.any(np.diff(kept) <= 0) or (len(kept) and (kept[0] < 0 or kept[-1] >= n)):
        bad.append('kept is not ascending rows of ruptures_all.bin, each once')
    if len(toff) != len(kept):
        bad.append(f'ruptures.bin has {len(toff):,} ruptures, the thinning keeps {len(kept):,}')
    else:
        nd = rows_equal(buf, off, tbuf, toff, kept)
        if nd:
            bad.append(f'{nd:,} rows of ruptures.bin are not the kept rows of ruptures_all.bin')
    jf = os.path.join(run, 'ruptures_jaccard.bin')
    if os.path.exists(jf):                    # the Jaccard thinning's set (2026-12-16)
        jrows = jac if jac is not None else kept
        jbuf = read_raw(jf); joff = offsets(jbuf)
        if len(joff) != len(jrows):
            bad.append(f'ruptures_jaccard.bin has {len(joff):,} ruptures, the Jaccard thinning keeps {len(jrows):,}')
        else:
            nd = rows_equal(buf, off, jbuf, joff, jrows)
            say(f'  ruptures_jaccard.bin: {len(joff):,} ruptures, ' + ('the Jaccard thinning\'s kept rows' if not nd else f'{nd:,} rows differ'))
            if nd:
                bad.append(f'{nd:,} rows of ruptures_jaccard.bin are not the Jaccard thinning\'s kept rows of ruptures_all.bin')
        del jbuf
    elif samp is not None and samp is not t:     # a sampling.npz: thinning.py wrote ruptures_jaccard.bin (2026-12-16)
        bad.append('ruptures_jaccard.bin missing (thinning.py writes it since 2026-12-16)')
    R = sc['R_m'].astype(np.int64)
    Msc = sc['M']
    Lt = sc['length_km']
    if len(R) != n or len(Lt) != n:
        bad.append(f'scalars_all.npz has {len(R):,} rows for {n:,} ruptures')
    else:
        check_relp(run, t, kept, n, buf, off, ref, say, bad, seed, n_relp, threads, R, Lt, jac=jac, samp=samp)
    # thinning.py's total jumps against the reference's (part 3's sample)
    if len(R) == n and cums:
        q = np.array(sorted(cums))
        mis = int(np.sum(R[q] != np.array([cums[x] for x in q])))
        say(f'  total jumps: thinning.py against the reference at {len(q):,} sampled ruptures: {mis} differ')
        if mis:
            bad.append(f'{mis} of {len(q):,} sampled ruptures: thinning.py\'s total jump is not the reference\'s')
    # M against the subsection areas (section_areas.py) on a sample
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
    from section_areas import section_areas
    area = np.array(section_areas(st['fault_sections']))
    slen = np.array(section_areas(st['fault_sections'], lengths=True))
    rng = np.random.default_rng(seed)
    merr = lerr = 0.0
    smp = rng.choice(n, min(n_mag, n), replace=False) if len(Msc) == n and len(Lt) == n else []
    for x in smp:
        ss = sorted(set(rupture(buf, off, x)))
        merr = max(merr, abs(math.log10(float(area[ss].sum())) + 4.2 - Msc[x]))
        lerr = max(lerr, abs(float(slen[ss].sum()) - Lt[x]) / max(Lt[x], 1e-9))
    say(f'  {len(smp):,} ruptures: M against log10(area) + 4.2, largest difference {merr:.1e}; on-fault length against '
        f'the subsection lengths, largest relative difference {lerr:.1e}')
    if merr > 1e-9:
        bad.append(f'M off by {merr:.1e}')
    if lerr > 1e-9:
        bad.append(f'on-fault length (scalars_all.npz length_km) off by {lerr:.1e} (relative)')
    flags += [f'thinning: {b}' for b in bad]
    if not bad:
        say('  the thinning: consistent')


def run_reference(st, log):
    """The reference builder at a run's settings (run_settings), as its build applied them (its log, build.log's text):
    part 1's, and the survey's (survey.py, 2026-12-29). Returns it and the running-length rule the log states."""
    # (2026-12-19) the running-length rule as the build applied it, from its log: 1 the length since the last jump (from that
    # evening), 2 the whole length so far (that afternoon, when settings.json's 'RUNNING_LENGTH' meant it), 0 off
    rl_log = (1 if 'travelled since its last jump' in log else
              2 if "running length: a jump's 3D distance (near.csv) <= the rupture's along-strike length so far" in log else 0)
    ref = Reference(st['work'], st['subset'], st['dist'], st['thr'], st['turn'], st['connection'], st['minper'],
                    st['kagan'], st['glob'], st['noindirect'], st['tol'], st['mumax'], stiff_dir=st['stiff'],
                    cumjump=st['cumjump'], taper=st['taper'], rule=st['rule'], landing=st['landing'],
                    selectall=st['selectall'], widths=st['widths'], width_mode=st['width_mode'],
                    **dict(prob_args(st), **({'areas': st['areas']} if st['slip'] == 'area' else {})), slip=st['slip'],
                    jumps_on_traces='jump distances on the fault traces (trace_dist.csv' in log,
                    gaps_any_mechanism='- w g d/lamGap' not in log,   # (2026-12-19) gaps charged lamGap whatever the mechanism
                    runlen=rl_log, jump_points=st['jump_points'], maxpath=st['maxpath'], bend_tol=st.get('bend_tol'),
                    ds_cap=st.get('ds_cap'), ds_exact=st.get('ds_exact'), w_share=st['w_share'], ds_cap_all=bool(st.get('ds_cap_all')),
                    leastjump=bool(st.get('leastjump')), land_room=bool(st.get('land_room')), ljdirect=bool(st.get('ljdirect')),
                    plus_closest=bool(st.get('plus_closest')), from_start=st.get('from_start') or False,
                    fs_exact=st.get('fs_exact'), budget_by=st.get('budget_by', 'trace'), fs_pool=bool(st.get('fs_pool')),
                    fs_pmax=bool(st.get('fs_pmax')), walk_check=st.get('walk_check', 'off'), jump_land=bool(st.get('jump_land')))
    if getattr(ref, 'pemp', False):   # the exposures per rupture: five from 2026-12-18 late (X_BEND_SS), as the build's log says
        ref.nx = (6 if 'X_CAP += -ln w' in log else 5) if 'X_BEND_SS' in log else len(ref.epar)   # (X_CAP a sixth under the dip-slip cap's first rule, 2026-12-22 morning: flagged)
    return ref, rl_log


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run')
    ap.add_argument('--sample', type=int, default=None, help=f'part 3\'s sample (default: {FULL_SAMPLE:,}, or '
                    f'{QUICK_SAMPLE:,} where this code and these settings have passed a full checkup)')
    ap.add_argument('--relp-sample', type=int, default=None, help=f'part 6\'s relative-P sample (default: {RELP_FULL}, '
                    f'or {RELP_QUICK} with part 3\'s small sample)')
    ap.add_argument('--fs-starts', type=int, default=None, help='under least jumping from each start: the search from '
                    'the start checked for the sampled ruptures of this many of the sample\'s start subsections, chosen '
                    'by the seed (default: every one; the notebook: 50)')
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--threads', type=int, default=os.cpu_count() or 1,
                    help='processes for the sampled ruptures of parts 3 and 6 (default: every core)')
    a = ap.parse_args()
    t0 = time.time()
    st = run_settings(a.run)
    if st['length_rule']:
        sys.exit(f'{a.run}: built with the length rule ({st["length_rule"]}), retired 2026-12-11; check it with the code '
                 'of its commit (settings.json records it)')
    log0 = open(os.path.join(a.run, 'build.log')).read()
    if st['jump_limit'] == 'stress' or 'jump limit: product' in log0:
        sys.exit(f'{a.run}: built with JUMP_LIMIT stress, removed 2026-12-14; check it with the code of its commit (settings.json records it)')
    if st['rule'] == 'cff_01_C' or 'stress test: cff_01_C:' in log0:
        sys.exit(f'{a.run}: built with STRESS_TEST cff_01_C, removed 2026-12-14; check it with the code of its commit (settings.json records it)')
    if st['connection'] in ('bestpair', 'beststress') and 'ranking: model 1' not in log0:
        sys.exit(f'{a.run}: a {st["connection"]} run ranked before 2026-12-14 (by min(model 1, model 2) of its own test\'s score); '
                 'check it with the code of its commit (settings.json records it), or rebuild it')
    flags, lines = [], []
    say = lines.append
    code, code_parts = code_fingerprint()
    skey = settings_key(st['raw'])
    if a.sample is None:
        a.sample, why = choose_sample(a.run, code, skey)
    else:
        why = f'{a.sample:,}: set by --sample'
    if a.relp_sample is None:
        a.relp_sample = RELP_FULL if a.sample >= FULL_SAMPLE else RELP_QUICK

    # ---- 1. the run ----
    cnt = build_counts(os.path.join(a.run, 'build.log'))
    log = open(os.path.join(a.run, 'build.log')).read()
    say('1. THE RUN')
    say('  settings: ' + ', '.join(f'{k} {st[k]}' for k in ('connection', 'dist', 'cumjump', 'budget_by', 'thr',
                                                            'turn', 'kagan', 'minper', 'tol', 'mumax', 'taper', 'glob',
                                                            'noindirect', 'rule', 'landing', 'jump_points', 'maxpath', 'slip'))

        + (f'; subset {os.path.basename(st["subset"])}' if st['subset'] else ''))
    expect = [f'connection: {st["connection"]};', f'at least {st["minper"]} subsections per fault',
              f'Kagan angle at a switch <= {float(st["kagan"])}', f'mapping tolerance {st["tol"]} km',
              f'friction sweep 0..{st["mumax"]}']
    if st['cumjump']:
        expect.append(f'total jump distance <= {float(st["cumjump"])} km')
    if st['noindirect'] and st['connection'] == 'bestpair' and not st.get('leastjump') and not st.get('from_start'):
        expect.append('no detour: no landing on a fault that an earlier fault\'s plan crossed to directly in less jump distance')
    # least jumping (2026-12-22, LEAST_JUMPING, Build's -Dleastjump): the build log states it
    if st.get('leastjump'):
        expect.append('least jumping (-Dleastjump=true, part of no indirect paths)')
        expect.append('no indirect paths (least jumping; the touching rule off, deprecated)')   # (2026-12-22 late)
    elif 'least jumping (-Dleastjump=true' in log:
        flags.append('the build used least jumping (-Dleastjump=true), which settings.json does not record (LEAST_JUMPING)')
    # least jumping from each start (2026-12-27, FROM_START, Build's -Dfromstart with -Dfsorder): the build log states it
    if st.get('from_start'):
        expect += ['least jumping from each start (-Dfromstart=true)',
                   '(-Dfsorder=trace_or_3d:' if st['from_start'] == 'trace_or_3d' else 'least jumping from each start (pareto): one search' if st['from_start'] == 'pareto' else f'(-Dfsorder={st["from_start"]})',
                   'no indirect paths (least jumping from each start; the touching rule and the detour rule off)',
                   'landing room: every crossing needs room on its landing']
        if st['from_start'] not in ('trace', 'trace_or_3d', 'pareto'):
            flags.append(f'FROM_START {st["from_start"]!r}: the reference has only \'trace\', \'trace_or_3d\' and \'pareto\' (the parked orders: dev/trace_sys/proto_d)')
        if st['from_start'] in ('trace_or_3d', 'pareto'):   # (2026-12-28) its exact 3D distances, from the run's caches
            if not st.get('fs_exact') or not os.path.isfile(st['fs_exact']):
                flags.append(f'FROM_START trace_or_3d: the exact 3D distances (settings.json\'s caches exact3) not found: {st.get("fs_exact")}')
            else:
                expect.append('exact 3D distances (-Dfsexact):')
    elif 'least jumping from each start (-Dfromstart=true)' in log:
        flags.append('the build used least jumping from each start (-Dfromstart=true), which settings.json does not record (FROM_START)')
    # (2026-12-30) the walk check and jump-only landings (WALK_CHECK, JUMP_ONLY_LANDINGS; Build's -Dwalkcheck, -Djumpland)
    if st.get('walk_check', 'off') != 'off':
        expect += [f'walk check (-Dwalkcheck={st["walk_check"]})', 'walk check: ']
    elif '(-Dwalkcheck=' in log:
        flags.append('the build checked walk steps (-Dwalkcheck), which settings.json does not record (WALK_CHECK)')
    if st.get('jump_land'):
        expect += ['landings from a jump (-Djumpland)', 'landings from a jump: ']
    elif '(-Djumpland)' in log:
        flags.append('the build compared landings from a jump only (-Djumpland), which settings.json does not record (JUMP_ONLY_LANDINGS)')
    # (2026-12-29) the jump budget and reach on the traces or in 3D (JUMP_BUDGET_BY, Build's -Dbudgetby): the build log states it
    if st.get('budget_by') == 'trace_or_3d':
        expect += ['both on the traces or in 3D (-Dbudgetby=trace_or_3d', 'on the traces or in 3D (-Dbudgetby=trace_or_3d):']
    elif '-Dbudgetby=trace_or_3d' in log:
        flags.append('the build used the budget and reach on the traces or in 3D (-Dbudgetby=trace_or_3d), which settings.json does not record (JUMP_BUDGET_BY)')
    # (2026-12-29) pooled minima (LEAST_JUMPING_MINIMA 'pooled', Build's -Dfspool): the build log states it
    if st.get('fs_pool'):
        expect += ['(-Dfspool: pooled minima;', 'pooled minima (-Dfspool): the least trace jump lowered']
    elif '(-Dfspool' in log:
        flags.append('the build pooled the least-jumping minima (-Dfspool=true), which settings.json does not record (LEAST_JUMPING_MINIMA)')
    # (2026-12-30) the most P (LEAST_JUMPING_MAX_P, Build's -Dfspmax): the build log states it
    if st.get('fs_pmax'):
        expect += ['the most P (-Dfspmax): a landing also kept', 'the most P (-Dfspmax): the P search']
    elif '(-Dfspmax' in log:
        flags.append('the build kept landings by the most P (-Dfspmax=true), which settings.json does not record (LEAST_JUMPING_MAX_P)')
    # landing room and direct crossings (2026-12-22 late, LANDING_ROOM, DIRECT_CROSSINGS; Build's -Dlandroom, -Dljdirect)
    for key, flag, line in (('land_room', 'LANDING_ROOM', 'landing room (-Dlandroom=true)'),
                            ('ljdirect', 'DIRECT_CROSSINGS', 'direct crossings (-Dljdirect=true)'),
                            ('plus_closest', 'PLUS_CLOSEST', 'plus closest (-Dplusclosest=true)')):
        if st.get(key) and not (st.get('from_start') and key == 'land_room'):   # (from each start: room on every crossing, its own line)
            expect.append(line)
        elif line in log:
            flags.append(f'the build used {line}, which settings.json does not record ({flag})')
    if st['taper']:
        expect.append(f'weighted median: full weight up to {float(st["taper"])},')
    if st['rule'] == 'shear_or_unclamping':
        expect.append(f'stress test: median shear change or median unclamping > {float(st["thr"])} MPa')
    elif st['rule'] == 'cff_01':
        expect.append(f'stress test: cff_01: at some friction 0..{float(st["mumax"])} (step 0.01), the same in both models, '
                      f'the median dCFF over the landing subsection\'s patches > {float(st["thr"])} MPa')
    elif 'stress test:' in log:   # builds before 2026-12-08 do not state the test (always the pooled dCFF)
        expect.append(f'stress test: pooled median dCFF > {float(st["thr"])} MPa')
    # the stress test's slip (2026-12-21): the build log states it under 'area' (1 m otherwise, as before)
    if st['slip'] == 'area':
        expect.append('stress slip: each model\'s sources slip by the average slip of a rupture of their area, D = ')
        expect.append('sqrt(A km2) m (M = log10 A + 4.2, mu 3e10 Pa; areas ')
        expect.append('model 1 the rupture so far, model 2 without its last subsection; the stress test\'s threshold and the ranking in MPa of that slip')
        if not os.path.isfile(st['areas']):
            flags.append('the stress test\'s slip: the run folder has no section_areas.csv')
    elif 'stress slip:' in log:
        flags.append('the build scaled the stress test\'s slip by the rupture\'s area (STRESS_SLIP area), which settings.json does not record')
    # bends within the mapping error (2026-12-21, BEND_TOL 'mapping', Build's -Dbendtol): the build log states it
    if st.get('bend_tol') == 'mapping':
        expect.append('bends within the mapping tolerance (-Dbendtol=mapping): a turn A between subsections s and j not charged when A <= atan(TOL/L_s) + atan(TOL/L_j)')
    elif 'bends within the mapping tolerance (-Dbendtol=mapping)' in log:
        flags.append('the build left turns within the mapping error uncharged (-Dbendtol=mapping), which settings.json does not record (BEND_TOL)')
    # the dip-slip cap (2026-12-21, DS_MAX_3D_KM, Build's -Ddscap; this rule 2026-12-22): the build log states it at that
    # distance; a run under the first rule (2026-12-22 morning: beyond the cap a jump passed as strike-slip at w times its
    # q) flagged, the reference no longer having it
    if st.get('ds_cap') and st.get('ds_cap_all'):   # (2027-01-02, the user's test, CAP_STRIKE_SLIP) the cap on every jump, whatever the mechanism
        expect.append(f'dip-slip cap (-Ddscap={float(st["ds_cap"])!r}) on every jump (-Ddscapall): the closest 3D approach of its two subsections (steps and gaps alike), whatever the departing subsection\'s mechanism, at most {float(st["ds_cap"])!r} km')
    elif st.get('ds_cap'):
        expect.append(f'dip-slip cap (-Ddscap={float(st["ds_cap"])!r}): a jump\'s dip-slip part, (1 - w) times the closest 3D approach of its two subsections (steps and gaps alike), at most {float(st["ds_cap"])!r} km')
        if 'cannot happen: q is its strike-slip q' in log:
            flags.append('the build used the dip-slip cap\'s first rule (2026-12-22 morning: beyond the cap a jump passed as strike-slip, q times w, X_CAP), which this checkup no longer re-derives')
        if not os.path.isfile(st['ds_exact']):
            flags.append('the dip-slip cap: the run folder has no ds_cap_exact_dist3.csv')
        mc = re.search(r'of (\d+) candidate landings, (\d+) left out \((\d+) of them rake \+-90', log)
        if mc:
            say(f'  the dip-slip cap at {float(st["ds_cap"]):g} km on {"the whole 3D distance, every mechanism" if st.get("ds_cap_all") else "(1 - w) times the 3D distance"}: of {int(mc.group(1)):,} candidate landings, '
                f'{int(mc.group(2)):,} left out ({int(mc.group(3)):,} of them rake 90)')
    elif 'dip-slip cap (-Ddscap=' in log:
        flags.append('the build capped dip-slip jumps (-Ddscap), which settings.json does not record (DS_MAX_3D_KM)')
    if st['landing'] == 'minimum':
        expect.append(f'landing receivers: the first {st["minper"]} subsections of the landing fault')
    elif 'landing receivers:' in log:
        flags.append('the build pooled the landing fault\'s first subsections (LANDING_RECEIVER minimum), which settings.json does not record')
    if st['rule'] != 'shear_or_unclamping' and 'stress test: median shear' in log:
        flags.append('the build used the shear-or-unclamping test, which settings.json does not record')
    if st['rule'] != 'cff_01' and 'stress test: cff_01:' in log:
        flags.append('the build used the cff_01 test, which settings.json does not record')
    # the jump tests' points (2026-12-20): the build log states them (builds before then do not: the edge midpoints)
    if st['jump_points'] == 'upper_edge_ends':
        expect.append(f'jump tests on the upper edges (the fault traces, map view; 2026-12-20): the jump vector from the departing '
                      f'subsection\'s leading upper-edge end to the landing subsection\'s trailing one (either end, with its continuation '
                      f'direction) within {float(st["maxpath"])} deg of the pre-jump direction and within 90 deg of the post-jump direction')
        expect.append(f'the post-jump direction within {float(st["turn"])} deg of the pre-jump direction; the directions along the upper edges')
    elif 'jump tests on the upper edges' in log:
        flags.append('the build tested the jumps on the upper edges (JUMP_POINTS upper_edge_ends), which settings.json does not record')
    elif 'jump tests at mid-depth' in log:
        expect.append(f'jump tests at mid-depth: the jump path from the departing subsection\'s leading-edge midpoint to the '
                      f'landing\'s trailing one within {float(st["maxpath"])} deg of the pre-jump direction')
    if st['selectall']:
        expect.append('selectall: bestpair and beststress choose each fault\'s landing among all candidates')
    elif 'selectall:' in log:
        flags.append('the build used selectall, which settings.json does not record')
    if st['widths']:
        if st['width_mode'] not in ('total', 'single'):
            sys.exit(f'{a.run}: built with the first width rule ({st["width_mode"]}, 2026-12-11, retired the same day); check it with the '
                     'code of its commit')
        expect.append("width rule (single): a jump may be no longer than the departure subsection's down-dip width" if st['width_mode'] == 'single'
                      else "width rule (total): a rupture is removed when its total jump distance exceeds its length-weighted mean down-dip width")
        if not os.path.isfile(st['widths']):
            flags.append('the width rule: the run folder has no section_widths.csv')
    elif 'width rule' in log:
        flags.append('the build used the width rule, which settings.json does not record')
    if st['prob'] == 'conserved':   # the conserved probability (2026-12-15): Build's line, its parameters as Java prints them
        pa = prob_args(st)
        if 'pnodes' in pa:   # parameter nodes (2026-12-15)
            K = len(st['prob_params']['NODES'])
            expect.append(f'probability: conserved: each option\'s q = 1 - exp(-score x slip / (M0 + dsig x margin)), at {K} '
                          f'parameter nodes (prob_nodes.csv), a path\'s P the nodes\' weighted mean, margin 1 + 2 (P.n)(P.u) (P '
                          f'the departing subsection\'s P axis; n, u the receiver\'s normal and slip vector)')
            if not nodes_match(st):
                flags.append('the conserved probability: the run folder\'s prob_nodes.csv is not settings.json\'s NODES')
        else:
            expect.append(f'probability: conserved: each option\'s q = 1 - exp(-score x slip / (M0 + dsig x margin)), M0 {pa["pm0"]} '
                          f'MPa, dsig {pa["pdsig"]} MPa, margin 1 + 2 (P.n)(P.u) (P the departing subsection\'s P axis; n, u the '
                          f'receiver\'s normal and slip vector)')
        if not os.path.isfile(st['areas']):
            flags.append('the conserved probability: the run folder has no section_areas.csv')
    elif 'probability: conserved' in log:
        flags.append('the build used the conserved probability, which settings.json does not record')
    if st['prob'] == 'empirical':   # the empirical probability (2026-12-16): Build's line, with the posterior's file
        gaps = os.path.isfile(st['posterior']) and any(l.startswith('lam_gap_km,') for l in open(st['posterior']))
        old_gaps = '- w g d/lamGap' in log   # before 2026-12-19: a dip-slip jump charged lamDS whole, gap or step
        expect.append(('probability: empirical: each step\'s q = exp(-w (1 - g) d/lamSS - w g d/lamGap - (1 - w) d/lamDS - A/lamBend), '
                       if old_gaps else 'probability: empirical: each step\'s q = exp(-w (1 - g) d/lamSS - g d/lamGap - (1 - w) (1 - g) d/lamDS - '
                       'A/lamBend), ') + ('w = cos^2(rake) of the departing subsection' if st['w_share'] == 'cos2' else
                                          'w = |cos(rake)| / (|cos(rake)| + |sin(rake)|) of the departing subsection') if gaps else   # before 2026-12-17: gaps charged as steps, bends w A
                      'probability: empirical: each step\'s q = exp(-w d/lamSS - (1 - w) d/lamDS - w A/lamBend), w = cos^2(rake) '
                      'of the departing subsection')
        expect.append('its mean over the length scales\' posterior (prob_posterior.csv:')
        if st.get('ds_bend_charged', 1.0) < 1:   # dip-slip bends as a mixture (2026-12-18 late)
            c = st['ds_bend_charged']
            expect.append(f'dip-slip bends charged with weight {c!r} and passing with weight {1 - c!r}')
        elif 'dip-slip bends charged with weight' in log:
            flags.append('the build mixed charged and passing dip-slip bends, which settings.json does not record')
        if not os.path.isfile(st['posterior']):
            flags.append('the empirical probability: the run folder has no prob_posterior.csv')
    elif 'probability: empirical' in log:
        flags.append('the build used the empirical probability, which settings.json does not record')
    if 'length rule:' in log:
        flags.append('the build used the length rule (retired 2026-12-11), which settings.json does not record')
    # (2026-12-21) Build's pruning at a P floor (-Dpfloor, the notebook's BUILD_PRUNE_P): stated in the log at that value
    m = re.search(r'pruning: a path is (?:neither written nor extended|not written) once its P is at or below (\S+) ', log)   # (not written, still followed: from each start)
    if st.get('pfloor'):
        if m is None or float(m.group(1)) != float(st['pfloor']):
            flags.append(f'BUILD_PRUNE_P {st["pfloor"]!r}: the build log does not state pruning at it')
        mc = re.search(r'pruned at P <= \S+: (\d+) paths cut', log)
        if mc:
            say(f'  pruned at P <= {st["pfloor"]:g}: {int(mc.group(1)):,} paths cut, ' + ('not written (still followed: least jumping from each start)' if st.get('from_start') and 'neither written nor extended by the writing search' not in log and st.get('from_start') != 'pareto' else 'neither written nor extended'))
    elif m is not None:
        flags.append('the build pruned at a P floor, which settings.json does not record')
    miss = [e for e in expect if e not in log]
    if not st['taper'] and 'weighted median' in log:
        flags.append('the build used a friction taper that settings.json does not record')
    if miss:
        flags.append(f'build log does not state these settings: {miss}')
    if cnt is None:
        flags.append('build log has no final count line (the build did not finish)')
        cnt = {}
    elif cnt['starts'] < cnt['starts_total']:
        flags.append(f'build stopped early: {cnt["starts"]} of {cnt["starts_total"]} starts (MAX_MINUTES or MAX_RUPTURES)')
    say(f'  build: {cnt.get("unique", 0):,} ruptures ({cnt.get("emitted", 0):,} emitted), {cnt.get("tests", 0):,} jump tests, '
        f'{cnt.get("passed", 0):,} passed, {cnt.get("seconds", 0)} s')
    thinned = os.path.isfile(os.path.join(a.run, 'thinning.npz'))     # the build's set is then ruptures_all.bin
    built_bin = os.path.join(a.run, 'ruptures_all.bin' if thinned else 'ruptures.bin')
    buf = read_raw(built_bin)
    off = offsets(buf)
    n = len(off)
    fl = os.path.join(a.run, 'build_floor.json')
    floor = json.load(open(fl)) if os.path.exists(fl) else None
    if floor:   # (2026-12-20) the build's P floor: ruptures_all.bin holds those with Build's P above it
        say(f'  the P floor {floor["p_floor"]:g} (build_floor.json): {floor["n_kept"]:,} of the {floor["n_built"]:,} ruptures built '
            f'kept for the thinning')
        if cnt and floor['n_built'] != cnt['unique'] - cnt.get('width_removed', 0):
            flags.append(f'build_floor.json counts {floor["n_built"]:,} ruptures built, the log {cnt["unique"]:,}')
        if n != floor['n_kept']:
            flags.append(f'{os.path.basename(built_bin)} has {n:,} ruptures, build_floor.json says {floor["n_kept"]:,} kept')
    elif cnt and n != cnt['unique'] - cnt.get('width_removed', 0):
        flags.append(f'{os.path.basename(built_bin)} has {n:,} ruptures, the log says {cnt["unique"]:,} less {cnt.get("width_removed", 0):,} removed by the width rule')
    if cnt.get('width_removed') is not None:
        say(f'  the width rule (total) removed {cnt["width_removed"]:,} of {cnt["unique"]:,} ruptures')

    ref, rl_log = run_reference(st, log)
    if bool(st['runlen']) != bool(rl_log) or (st['runlen'] == 2 and rl_log != 2):
        flags.append(f'the running-length rule: settings.json says {st["runlen"]} (0 off, 1 since the last jump, 2 the whole length), the build log {rl_log}')
    say('  single jumps: ' + ({1: 'in 3D, within the length the rupture has travelled since its last jump (DIST_KM RUNNING_LENGTH); ',
                               2: 'in 3D, within the rupture\'s whole length so far (DIST_KM RUNNING_LENGTH_TOTAL, or RUNNING_LENGTH '
                                  'before the evening of 2026-12-19); '}.get(rl_log, '')
                              + f'the candidates within {st["dist"]:g} km on the traces'))
    # (2026-12-18) the jumps on the fault traces; before, by the 3D distance (the build's line says which)
    say('  jump distances: ' + ('on the fault traces (trace_dist.csv): the candidates, the total and the empirical P; the gap share '
                                'from the trace ends' if ref.on_traces else
                                'by the 3D distance, 0 at a junction; the gap share at mid-depth (a run from before 2026-12-18)'))
    # the caches read here against those the build read: its own counts of what it loaded
    say(f'  caches: {os.path.basename(st["work"])}, {os.path.basename(st["stiff"])}' if st['caches_known'] else
        '  caches: not recorded (a run from before labeled caches): checked against WORK_DIR as it is now')
    # (2026-12-22) the build counts its candidate landings before the dip-slip cap leaves out those over it, the reference
    # after: those added back here, and the cap's own counts compared below
    cap_n = getattr(ref, 'counts', {}).get('dscap_left', 0) if st.get('ds_cap') else 0
    seen_c = dict(touching=len(ref.touch) // 2, junction=len(ref.W.junctions(st['tol'])) // 2,
                  landings=sum(len(v) for v in ref.cand.values()) + cap_n)
    mcap = re.search(r'of (\d+) candidate landings, (\d+) left out \((\d+) of them rake \+-90', log)
    if st.get('ds_cap') and mcap:
        bc = (int(mcap.group(2)), int(mcap.group(3)))
        rc = (ref.counts.get('dscap_left'), ref.counts.get('dscap_left90'))
        if bc != rc:
            flags.append(f'the dip-slip cap: the build left out {bc[0]} candidate landings ({bc[1]} rake 90), the reference {rc[0]} ({rc[1]})')
        say(f'  the dip-slip cap: candidates left out (of them rake 90), the build {bc}, the reference {rc}')
    m1 = re.search(r'(\d+) touching fault-section pairs; (\d+) junction edge pairs', log)
    m2 = re.search(r'connections kept: (\d+) of', log)
    if m1 and m2:
        built = dict(touching=int(m1.group(1)), junction=int(m1.group(2)), landings=int(m2.group(1)))
        if built != seen_c:
            flags.append(f'the caches differ from those the build read (build: {built}; caches now: {seen_c}): '
                         'rule checks below use the caches now, and may flag ruptures that were legal then')
        say(f'  geometry the build read: {built}; the caches now: {seen_c}')

    tp = {'1. the run': time.time() - t0}   # (2026-12-29) each part's time, in the last line
    tq = time.time()
    # ---- 2. shape (every rupture, one pass) ----
    W = ref.W
    par = W.parent
    rng0 = np.random.default_rng(12345)
    c1 = rng0.integers(0, 2 ** 63, W.n, dtype=np.uint64) * np.uint64(2) + np.uint64(1)
    c2 = rng0.integers(0, 2 ** 63, W.n, dtype=np.uint64) * np.uint64(2) + np.uint64(1)
    say('2. SHAPE (every rupture)')
    tc = touch_csr(W, st['tol'])
    runs_per, nf, ks = shape_report(os.path.basename(built_bin), buf, off, W, st['minper'], c1, c2, say, flags, tc)
    if thinned:
        tbuf = read_raw(os.path.join(a.run, 'ruptures.bin'))
        toff = offsets(tbuf)
        _, nf, _ = shape_report('ruptures.bin (thinned)', tbuf, toff, W, st['minper'], c1, c2, say, flags, tc)

    tp['2. shape'] = time.time() - tq
    tq = time.time()
    # ---- 3. the rules at every switch, and prefix closure ----
    rng = random.Random(a.seed)
    multi = np.nonzero(runs_per > 1)[0].tolist()
    cums = {}                                  # sampled rupture -> its total jump (m), for part 6
    pick = multi if len(multi) <= a.sample else sorted(rng.sample(multi, a.sample))
    viol, examples, scores, plans, nj = Counter(), {}, [], {}, 0
    sk1, sk2 = ks[:, 0], ks[:, 1]

    def in_set(sub):
        with np.errstate(over='ignore'):
            q1, q2 = c1[sub].sum(dtype=np.uint64), c2[sub].sum(dtype=np.uint64)
        i = np.searchsorted(sk1, q1)
        while i < len(sk1) and sk1[i] == q1:
            if sk2[i] == q2:
                return True
            i += 1
        return False
    missing_prefix = width_prefix = 0
    floor_prefix = {}                          # (2026-12-20) after the P floor: a prefix not in the floored set, by its key
    fs_all = sorted({int(buf[off[q] + 1]) for q in pick}) if st.get('from_start') else []   # the sample's start subsections
    fs_only = None
    if st.get('from_start') and a.fs_starts is not None and a.fs_starts < len(fs_all):   # (2026-12-29) --fs-starts N
        fs_only = set(random.Random(a.seed).sample(fs_all, max(0, a.fs_starts)))
    _G.update(ref=ref, buf=buf, off=off, fs_only=fs_only)
    fs_seen, fs_missing, fs_floor = set(), 0, (floor['p_floor'] if floor else (st.get('pfloor') or 0.0))
    for q, (v, k, sc, cj, fsr) in zip(pick, pmap(_switch_job, pick, a.threads)):
        r = rupture(buf, off, q)
        for st0, keys in fsr.items():   # (2026-12-27) least jumping from each start: what the search keeps is in the set
            if st0 in fs_seen:
                continue
            fs_seen.add(st0)
            for key, pv in keys:
                if pv > fs_floor * (1 + 1e-6) and not in_set(np.array(key)):   # (the posterior's P agree to ~1e-7 relative)
                    fs_missing += 1
                    examples.setdefault('least jumping from each start: a rupture the search from its start keeps is not in the set', (st0, key, pv))
        if v is None:
            cums[q] = cj[-1] if cj else 0
        nj += len(runs_of(r, par)) - 1
        scores += sc
        if v:
            viol[v] += 1
            examples.setdefault(v, (r, k))
        # prefix closure: every prefix whose last fault has min(MINPER, its size) subsections, length >= 2 (the width rule
        # 'total': only a prefix whose total jump along this path is within its own mean width must be there: one past it
        # may still pass by a path with a smaller total jump, or not, so it is not looked for)
        rs = runs_of(r, par)
        pos = 0
        wtotal = ref.width_m is not None and not ref.width_single
        for t, x in enumerate(rs):
            if wtotal and t > len(cj):
                break                                   # (the total along the path is known only as far as the switches were checked)
            need = min(st['minper'], int(W.psize[x[0]]))
            for m in range(need, len(x) + 1):
                L = pos + m
                if not 2 <= L < len(r):
                    continue
                if wtotal and (cj[t - 1] if t else 0) > ref.meanwidth_m(r[:L]):
                    width_prefix += 1
                    continue
                if not in_set(np.array(r[:L])):
                    if floor:
                        sub = np.array(r[:L])
                        with np.errstate(over='ignore'):
                            floor_prefix.setdefault((int(c1[sub].sum(dtype=np.uint64)), int(c2[sub].sum(dtype=np.uint64))), (r, L))
                        continue
                    missing_prefix += 1
                    examples.setdefault('prefix missing', (r, L))
            pos += len(x)
    floor_say = None
    if floor_prefix:   # (2026-12-20) each looked for in the full build (if kept): there, with P at or below the floor
        full = floor.get('full_build')
        if full and os.path.exists(os.path.join(full, 'ruptures_all.bin')):
            t1 = time.time()
            keys = list(floor_prefix)
            rows = rows_in_full_build(os.path.join(full, 'ruptures_all.bin'), c1, c2,
                                      np.array([k[0] for k in keys], np.uint64), np.array([k[1] for k in keys], np.uint64))
            Pf = np.memmap(os.path.join(full, 'ruptures_all_relp.bin'), dtype='>f8', mode='r')
            below = 0
            for k, rw in zip(keys, rows):
                if rw < 0:
                    missing_prefix += 1
                    examples.setdefault('prefix missing', floor_prefix[k])
                elif Pf[rw] > floor['p_floor']:
                    viol['a prefix above the P floor not in the floored set'] += 1
                    examples.setdefault('a prefix above the P floor not in the floored set', floor_prefix[k] + (float(Pf[rw]),))
                else:
                    below += 1
            floor_say = (f'  prefixes not in the floored set: {len(keys):,}, {below:,} of them in the full build with P at or below the '
                         f'floor {floor["p_floor"]:g} (the path written the one with the least total jump, as before 2026-12-31; its P, the set\'s, '
                         f'the highest over its paths); looked for in build_full/ in {time.time() - t1:.0f} s')
        else:
            floor_say = (f'  prefixes not in the floored set: {len(floor_prefix):,}, not looked for (the full build not kept): '
                         f'below the P floor {floor["p_floor"]:g}, or missing')
    if missing_prefix:
        viol['a prefix that Build should have recorded is not in the set'] = missing_prefix
    if fs_missing:
        viol['least jumping from each start: a rupture the search from its start keeps is not in the set'] = fs_missing
    say(f'3. THE RULES AT EVERY SWITCH, AND PREFIX CLOSURE ({len(pick):,} of {len(multi):,} multi-fault ruptures of '
        f'{os.path.basename(built_bin)}, {nj:,} switches)')
    if width_prefix:
        say(f'  prefixes past their own mean width along this path (the width rule, total; not looked for): {width_prefix:,}')
    if floor_say:
        say(floor_say)
    say(f'  sample: {why}')
    if st.get('from_start'):
        fs_n = sum(1 for q in pick if fs_only is None or int(buf[off[q] + 1]) in fs_only)
        say(f'  least jumping from each start: the reference\'s search from {len(fs_seen):,} starts (start x direction) of '
            + (f'{len(fs_only):,} of the sample\'s {len(fs_all):,} start subsections (--fs-starts {a.fs_starts}), its {fs_n:,} '
               f'sampled ruptures' if fs_only is not None else f'the sample\'s {len(fs_all):,} start subsections') +
            f'; each sampled rupture among those its start\'s search keeps, and every one it keeps with P above {fs_floor:g} in the set')
    say(f'  violations: {dict(viol) if viol else "none"}')
    if viol:
        flags.append('rules: ' + '; '.join(f'{v:,} x {k}' for k, v in viol.items()))
        for k2_, ex in examples.items():
            say(f'    e.g. ({k2_}): {ex}')

    tp['3. the switches'] = time.time() - tq
    tq = time.time()
    # ---- 4. margins ----
    say('4. MARGINS')
    s = np.array([x for x in scores if x is not None])
    if len(s):
        thr = ref.thr
        say(f'  {dict(cff="Coulomb", shear_or_unclamping="shear-or-unclamping").get(ref.rule, "cff_01")} scores at the switches (min of the two models): min {s.min():.4f}, 10% {np.percentile(s, 10):.4f}, '
            f'median {np.median(s):.4f} MPa')
        # absolute margins (a relative one means nothing at a threshold of 0): the share of passing switches whose score
        # a small change in the stresses (sources left out beyond SOURCE_RADIUS_KM) could flip
        say('  within this much above the threshold: ' + ', '.join(f'{e:g} MPa {np.mean(s - thr < e):.2%}'
                                                                     for e in (1e-4, 1e-3, 1e-2)))
    pc = n * (n - 1) / 2 / 2.0 ** 64          # pairs of distinct ruptures x the chance one pair shares a 64-bit key
    say(f'  Build\'s 64-bit dedupe hash: expected collisions (each would drop a rupture silently) {pc:.1e}')
    if pc > 1e-3:
        flags.append(f'dedupe hash collision odds {pc:.1e}: a rupture may have been dropped (128-bit keys would fix it)')
    big = sum(v for k, v in nf.items() if k > BIG_FAULTS)          # of the set used (the thinned one, after thinning)
    n_used = sum(nf.values())
    if n_used > BIG_SET or big:
        flags.append(f'large set: {n_used:,} ruptures, {big:,} with more than {BIG_FAULTS} faults')

    tp['4. margins'] = time.time() - tq
    tq = time.time()
    if thinned:
        check_thinning(a.run, st, buf, off, tbuf, toff, cums, say, flags, a.seed, ref=ref, n_relp=a.relp_sample, threads=a.threads)
        tp['6. the thinning'] = time.time() - tq
        tq = time.time()
        del buf
    flat, starts, lens = read_flat(os.path.join(a.run, 'ruptures.bin'))
    check_export(a.run, st, flat, lens, say, flags)
    if os.path.isfile(os.path.join(a.run, 'ruptures_jaccard.bin')) and os.path.isdir(os.path.join(a.run, 'rupture_set_jaccard')):
        flat, starts, lens = read_flat(os.path.join(a.run, 'ruptures_jaccard.bin'))
        check_export(a.run, st, flat, lens, say, flags, 'rupture_set_jaccard', 'ruptures_jaccard.bin')
    tp['5. the export'] = time.time() - tq
    say(f'  checkup took {time.time() - t0:.0f} s: ' + ', '.join(f'{k} {v:.0f} s' for k, v in tp.items()))

    head =[f'CHECKUP of {os.path.basename(os.path.normpath(a.run))}: ' + (f'{len(flags)} flags' if flags else 'nothing flagged')]
    head += [f'  FLAG: {f}' for f in flags] + ['']
    text = '\n'.join(head + lines) + '\n'
    open(os.path.join(a.run, 'checkup_report.txt'), 'w').write(text)
    json.dump(dict(code=code, code_files=code_parts, settings=skey, sample=a.sample, relp_sample=a.relp_sample, checked=len(pick), multi_fault=len(multi),
                   fs_starts=(len(fs_only) if fs_only is not None else len(fs_all)) if st.get('from_start') else None,
                   full=len(pick) >= min(FULL_SAMPLE, len(multi)), flags=flags, date=time.strftime('%Y-%m-%d %H:%M:%S %Z')),
              open(os.path.join(a.run, 'checkup.json'), 'w'), indent=1)
    print(text)
    sys.exit(1 if flags else 0)


if __name__ == '__main__':
    main()
