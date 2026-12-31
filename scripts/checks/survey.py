"""The survey (2026-12-29, the user's): a ranked look at odd decisions in a run built with least jumping from each start by
'trace_or_3d', for a person to judge. The checkup and the differential ask whether Build followed the rules; the survey
asks where the rules themselves give results that look odd (the Wairau 2 case, 2026-12-29, was found only by comparing
the 100 and 150 km runs). It reads Build's record of its writing search's decisions (-Dsurvey: survey_records.bin.gz in
the run folder, which the notebook asks for; version 2 since 2026-12-30, with each arrival's P as a double and the most P
at its landing under the most P, -Dfspmax; version 1 still read). It cannot say what is wrong: it ranks candidates and
draws them.

    python survey.py RUN_DIR [--top 20] [--maps 6] [--sample 2] [--reasons 10] [--seed 0] [--threads N]

First the records against the run: the ruptures they rebuild (each the chain of arrivals back to its start, each fault
section walked from its landing to the next departure) are the build's: the log's emitted and unique counts, every
rupture of ruptures_all.bin and of ruptures.bin among them with its ends and length; each arrival kept meets a criterion
(its trace total at most the least trace total at its landing, or its 3D total at most the least 3D total, or under the
most P its P at least the most P there, relative tolerance 1e-12), each one refused meets none; the kept count the log's.
Any failure exits 1: the records cannot be trusted.
Then four questions, each answered by a ranked list (survey_report.txt, survey.json, maps in survey_*.png):
A. Beaten: an arrival kept although another arrival kept from the same start at the same landing has both less trace
   jumping and less 3D jumping (under the most P, and more P: an arrival kept for its P is not beaten by routes with
   less jumping). One arrival beats it on every count (since 2026-12-30; before, each count could be met by a different
   one, and under the most P, with many routes kept at a landing, that counted most of them). The leasts come from the
   least searches, whose drops depend on the path, so a least can miss a route
   the writing search finds. Ranked by the summed P of the kept ruptures built through the arrival, then by its own P.
B. Refused within the mapping error: an arrival refused by less than TOL (150 m) over a least, on its better criterion;
   and, apart, arrivals refused where no search reached the landing (no least to meet, nor under the most P a most P).
   Ranked by the arrival's P at its landing. (Under the most P, an arrival refused for P alone is not recorded: its
   bar, the most P there, has no margin like the mapping error's.)
C. Detours: a kept rupture whose total jumping, on the traces and in 3D, is well above that of another rupture built
   between the same two end subsections (the excess: the smaller of the two differences). Ranked by the excess. (Under
   the most P a detour may be kept for its P.)
D. One way: a kept rupture built from one end only. Most are (the stress test and least jumping are directional, and
   Build keeps each set of subsections once): the share, and for the most probable ones the reason the reference gives
   for not building the reverse (checkup.check_switches on the reversed rupture: the first rule it breaks; none: built,
   then cut at the P floor or written with a different path).
survey_accepted.json (beside this script, by hand): cases a person has looked at and accepted, by check and key; marked,
and not counted as new.
"""
import argparse, gzip, json, os, random, re, sys, time
from collections import Counter, defaultdict
import numba
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MAGIC = 0x53525631
# the records: version 1 (2026-12-29) with P a float; version 2 (2026-12-30) with P a double and the most P at the landing
# (-1: not reached, or not under the most P). Both are read into REC (version 1's most P -1)
_HEAD = [('id', '>i4'), ('par', '>i4'), ('dep', '>i2'), ('L', '>i2'), ('e', 'i1'), ('t', '>i4'), ('x', '>i4'), ('lT', '>i4'), ('lX', '>i4')]
REC1 = np.dtype(_HEAD + [('p', '>f4')])
REC = np.dtype(_HEAD + [('p', '>f8'), ('pm', '>f8')])
EMI = np.dtype([('rec', '>i4'), ('clen', '>i2')])
assert REC1.itemsize == 33 and REC.itemsize == 45 and EMI.itemsize == 6
PM_TOL = 1e-12   # Build's: kept by P where P >= the most P x (1 - PM_TOL)
M64 = (1 << 64) - 1
INF = float('inf')


def read_records(path):
    """Build's -Dsurvey file: the header's subsection count and near margin (metres), and per start block (start,
    direction, records, ruptures written) its records and ruptures written, concatenated (rec_b, emi_b: their block)."""
    raw = gzip.open(path).read()
    magic, ver, n, near = np.frombuffer(raw, '>i4', 4, 0).tolist()
    if magic != MAGIC or ver not in (1, 2):
        raise ValueError(f'{path}: not a survey file of version 1 or 2 (magic {magic:#x}, version {ver})')
    RT = REC1 if ver == 1 else REC
    o, blocks, recs, emis = 16, [], [], []
    while o < len(raw):
        s0 = int.from_bytes(raw[o:o + 2], 'big', signed=True)
        d0 = raw[o + 2]
        nr = int.from_bytes(raw[o + 3:o + 7], 'big')
        ne = int.from_bytes(raw[o + 7:o + 11], 'big')
        o += 11
        recs.append(np.frombuffer(raw, RT, nr, o)); o += nr * RT.itemsize
        emis.append(np.frombuffer(raw, EMI, ne, o)); o += ne * EMI.itemsize
        blocks.append((s0, d0, nr, ne))
    if o != len(raw):
        raise ValueError(f'{path}: {len(raw) - o} bytes left over')
    blocks = np.array(blocks, dtype=np.int64).reshape(-1, 4)
    rec = np.concatenate(recs) if recs else np.zeros(0, RT)
    if ver == 1:   # (P a float, no most P)
        r2 = np.zeros(len(rec), REC)
        for k in REC1.names:
            r2[k] = rec[k]
        r2['pm'] = -1.0
        rec = r2
    return dict(n=n, near=near, blocks=blocks, version=ver,
                rec=rec, emi=np.concatenate(emis) if emis else np.zeros(0, EMI),
                rec_b=np.repeat(np.arange(len(blocks)), blocks[:, 2]), emi_b=np.repeat(np.arange(len(blocks)), blocks[:, 3]))


def zkeys(n, seed=20261229):
    """Two random 64-bit keys per subsection: a set's key, the sums (mod 2^64) of its subsections' (order-free)."""
    rng = np.random.default_rng(seed)
    return tuple(rng.integers(0, np.iinfo(np.uint64).max, n, dtype=np.uint64, endpoint=True) for _ in range(2))


def prefix(z):
    out, c = [0], 0
    for v in z.tolist():
        c = (c + v) & M64
        out.append(c)
    return out


def rebuild(R, parent):
    """Each record's path and each rupture written, from the records: per record its parent's row (-1: the start's
    walk), the key and length of its path through its departure (its landing not included); per rupture written its
    128-bit set key, ends, length, totals (its last arrival's) and the row of the arrival walked (-1: the start's walk).
    Ids (subsections) run along each fault section, so a walk is a range of them (direction 0: up). Problems counted."""
    n = R['n']
    z1, z2 = zkeys(n)
    C1, C2 = prefix(z1), prefix(z2)
    par = [int(x) for x in parent]
    rec, emi = R['rec'], R['emi']
    rid, rpar, rdep = rec['id'].tolist(), rec['par'].tolist(), rec['dep'].tolist()
    rL, re_, rt, rx = rec['L'].tolist(), rec['e'].tolist(), rec['t'].tolist(), rec['x'].tolist()
    nR, nE = len(rid), len(emi)
    prow, bn = [-2] * nR, [0] * nR
    eid, ecl = emi['rec'].tolist(), emi['clen'].tolist()
    ek, ef, el, en, et, ex, erow = [0] * nE, [0] * nE, [0] * nE, [0] * nE, [0] * nE, [0] * nE, [-2] * nE
    bad = Counter()
    ro = eo = 0
    for s0, d0, nr, ne in R['blocks'].tolist():
        rows, land, base, tot = {0: -1}, {0: (s0, d0)}, {0: (0, 0, 0)}, {0: (0, 0)}
        for g in range(ro, ro + nr):
            p_ = rpar[g]
            if p_ not in land:
                bad['a record names an arrival not kept before it'] += 1
                continue
            Lp, ep = land[p_]
            dep = rdep[g]
            c = dep - Lp + 1 if ep == 0 else Lp - dep + 1
            if c < 1 or par[dep] != par[Lp]:
                bad['a departure not ahead of its arrival on the same section'] += 1
                continue
            lo, hi = (Lp, dep) if ep == 0 else (dep, Lp)
            B = base[p_]
            k1, k2, m = (B[0] + C1[hi + 1] - C1[lo]) & M64, (B[1] + C2[hi + 1] - C2[lo]) & M64, B[2] + c
            prow[g], bn[g] = rows[p_], m
            i = rid[g]
            if i > 0:
                if i != len(rows):
                    bad['kept ids not 1, 2, 3, ... in order'] += 1
                if par[rL[g]] == par[dep]:
                    bad['a landing on the section it departs'] += 1
                rows[i], land[i], base[i], tot[i] = g, (rL[g], re_[g]), (k1, k2, m), (rt[g], rx[g])
            elif i != -1:
                bad['a record id neither positive nor -1'] += 1
        for h in range(eo, eo + ne):
            i = eid[h]
            if i not in land:
                bad['a rupture names an arrival not kept'] += 1
                continue
            L, e = land[i]
            c = ecl[h]
            lo, hi = (L, L + c - 1) if e == 0 else (L - c + 1, L)
            if c < 1 or lo < 0 or hi >= n or par[lo] != par[hi]:
                bad['a rupture walked off its section'] += 1
                continue
            B = base[i]
            ek[h] = (((B[0] + C1[hi + 1] - C1[lo]) & M64) << 64) | ((B[1] + C2[hi + 1] - C2[lo]) & M64)
            ef[h], el[h], en[h] = s0, (hi if e == 0 else lo), B[2] + c
            et[h], ex[h] = tot[i]
            erow[h] = rows[i]
        ro += nr
        eo += ne
    return dict(prow=np.array(prow), bn=np.array(bn), ek=ek, ef=np.array(ef), el=np.array(el), en=np.array(en),
                et=np.array(et, dtype=np.int64), ex=np.array(ex, dtype=np.int64), erow=np.array(erow), bad=bad, z=(z1, z2))


def read_bin(path, z):
    """A Build .bin: per rupture its 128-bit set key (rebuild's), first and last subsection (as stored) and length."""
    raw = np.fromfile(path, '>i2').astype(np.int64)
    rl = raw.tolist()
    offs, o = [], 0
    while o < len(rl):
        offs.append(o)
        o += 1 + rl[o]
    offs = np.array(offs, dtype=np.int64)
    lens = raw[offs]
    head = np.zeros(len(raw), bool)
    head[offs] = True
    mem = raw[~head]
    st = np.r_[0, np.cumsum(lens)[:-1]]
    with np.errstate(over='ignore'):
        k1 = np.add.reduceat(z[0][mem], st)
        k2 = np.add.reduceat(z[1][mem], st)
    keys = [(a << 64) | b for a, b in zip(k1.tolist(), k2.tolist())]
    return dict(keys=keys, first=mem[st], last=mem[st + lens - 1], lens=lens, mem=mem, st=st)


def walk(a, e, b):
    """The subsections from a to b along their section, direction e (0: ids up)."""
    return list(range(a, b + 1)) if e == 0 else list(range(a, b - 1, -1))


class Paths:
    """Paths of records and of ruptures written, for the report and the maps."""
    def __init__(self, R, rb):
        self.R, self.rb = R, rb
        self.rec = R['rec']

    def of_record(self, g):
        """The path from the start through record g's landing."""
        chain, r = [], g
        while r >= 0:
            chain.append(r)
            r = int(self.rb['prow'][r])
        chain.reverse()
        s0, d0 = (int(v) for v in self.R['blocks'][self.R['rec_b'][g], :2])
        path, cl, ce = [], s0, d0
        for r in chain:
            path += walk(cl, ce, int(self.rec['dep'][r]))
            cl, ce = int(self.rec['L'][r]), int(self.rec['e'][r])
        return path + [cl]

    def of_emit(self, h):
        g = int(self.rb['erow'][h])
        c = int(self.R['emi']['clen'][h])
        if g < 0:
            s0, d0 = (int(v) for v in self.R['blocks'][self.R['emi_b'][h], :2])
            return walk(s0, d0, s0 + (c - 1 if d0 == 0 else 1 - c))
        p = self.of_record(g)
        L, e = int(self.rec['L'][g]), int(self.rec['e'][g])
        return p + walk(L, e, L + (c - 1 if e == 0 else 1 - c))[1:]


def bin_of(ruptures, z):
    """read_bin's dict for a list of ruptures (tuples of subsections in order of travel)."""
    lens = np.array([len(r) for r in ruptures], dtype=np.int64)
    mem = np.array([s for r in ruptures for s in r], dtype=np.int64)
    st = np.r_[0, np.cumsum(lens)[:-1]].astype(np.int64)
    with np.errstate(over='ignore'):
        k1 = np.add.reduceat(z[0][mem], st) if len(st) else np.zeros(0, np.uint64)
        k2 = np.add.reduceat(z[1][mem], st) if len(st) else np.zeros(0, np.uint64)
    return dict(keys=[(a << 64) | b for a, b in zip(k1.tolist(), k2.tolist())], first=mem[st] if len(st) else mem,
                last=mem[st + lens - 1] if len(st) else mem, lens=lens, mem=mem, st=st)


def validate(R, rb, parent, cnt, sets, say, equal=()):
    """The records against the build: rebuild's problems; the log's counts (log_counts: the survey line, emitted, unique,
    arrivals kept); each arrival kept meeting a criterion and each refused neither; every rupture of each .bin in sets
    (name -> read_bin or bin_of) among those written, with its stored ends and length (the names in equal: all of them).
    Returns the failures and, per (set key, first, last), the rupture written with the least trace jumping."""
    fails = []
    rec, emi = R['rec'], R['emi']
    kept_m = rec['id'] > 0
    if R['n'] != len(parent):
        fails.append(f'the records\' {R["n"]} subsections, the fault model\'s {len(parent)}')
    for k, v in rb['bad'].items():
        fails.append(f'{v:,} x {k}')
    if 'sv_kept' in cnt:
        for k, v in (('sv_starts', len(R['blocks'])), ('sv_kept', int(kept_m.sum())), ('sv_near', int((~kept_m).sum())), ('sv_emits', len(emi))):
            if cnt[k] != v:
                fails.append(f'the log\'s survey line says {cnt[k]:,} for {k}, the records {v:,}')
        if cnt['sv_near_m'] != R['near']:
            fails.append(f'the log\'s survey line says {cnt["sv_near_m"]} m, the records {R["near"]} m')
    else:
        fails.append('the build\'s log has no survey line (-Dsurvey)')
    if 'emitted' in cnt and cnt['emitted'] != len(emi):
        fails.append(f'the log emitted {cnt["emitted"]:,} ruptures, the records {len(emi):,}')
    ukeys = set(rb['ek'])
    if 'unique' in cnt and cnt['unique'] != len(ukeys):
        fails.append(f'the log has {cnt["unique"]:,} unique ruptures, the records {len(ukeys):,}')
    kept_log = cnt['kept_t'] + cnt['kept_x'] + cnt.get('kept_p', 0) if 'kept_t' in cnt else None   # (kept_p: the most P's, by P alone)
    if kept_log is not None and kept_log != int(kept_m.sum()):
        fails.append(f'the log kept {kept_log:,} arrivals, the records {int(kept_m.sum()):,}')
    t, x = rec['t'].astype(np.int64), rec['x'].astype(np.int64)
    lT, lX = rec['lT'].astype(np.int64), rec['lX'].astype(np.int64)
    pm = rec['pm'].astype(float)
    byT, byX = (lT >= 0) & (t <= lT), (lX >= 0) & (x <= lX)
    byP = (pm >= 0) & (rec['p'].astype(float) >= pm * (1 - PM_TOL))   # (the most P, 2026-12-30)
    if np.any(kept_m & ~byT & ~byX & ~byP):
        fails.append(f'{int((kept_m & ~byT & ~byX & ~byP).sum()):,} arrivals kept meeting no criterion')
    if np.any(~kept_m & (byT | byX | byP)):
        fails.append(f'{int((~kept_m & (byT | byX | byP)).sum()):,} arrivals refused meeting a criterion')
    if np.any(~kept_m & (lT < 0) & (lX < 0) & (pm >= 0)):
        fails.append(f'{int((~kept_m & (lT < 0) & (lX < 0) & (pm >= 0)).sum()):,} refused arrivals recorded as unreached where the P search reached the landing')
    nr = ~kept_m & ((lT >= 0) | (lX >= 0))
    over = np.minimum(np.where(lT >= 0, t - lT, 1 << 40), np.where(lX >= 0, x - lX, 1 << 40))
    if np.any(nr & (over >= R['near'])):
        fails.append(f'{int((nr & (over >= R["near"])).sum()):,} refused arrivals recorded beyond the near margin')
    by_sel, et = {}, rb['et']
    for h, q in enumerate(zip(rb['ek'], rb['ef'].tolist(), rb['el'].tolist())):
        if q[0] and (q not in by_sel or et[h] < et[by_sel[q]]):
            by_sel[q] = h
    for name, B in sets.items():
        miss = sum(1 for k in B['keys'] if k not in ukeys)
        noend = sum(1 for q in zip(B['keys'], B['first'].tolist(), B['last'].tolist()) if q not in by_sel)
        badlen = sum(1 for k, f, l, m in zip(B['keys'], B['first'].tolist(), B['last'].tolist(), B['lens'].tolist())
                     if (k, f, l) in by_sel and rb['en'][by_sel[(k, f, l)]] != m)
        say(f'  {name}: {len(B["keys"]):,} ruptures; not among those written {miss}, not with their ends {noend}, '
            f'another length {badlen}')
        if miss or noend or badlen:
            fails.append(f'{name}: {miss:,} ruptures not written, {noend:,} not with their ends, {badlen:,} another length')
        if name in equal and len(set(B['keys'])) != len(ukeys):
            fails.append(f'{name}: {len(set(B["keys"])):,} ruptures, {len(ukeys):,} written')
    return fails, by_sel


@numba.njit(cache=True)
def _beaten_by(st, en, t, x, p, xr, use_p, out):
    """Per group [st[k], en[k]) of arrivals sorted by t: out[i] = the arrival (in that order) with the most P among those
    of its group with less t and less x (and, under use_p, more P than i's), -1 if none. A sweep in t, ties in t queried
    before any is inserted; a Fenwick tree of the most P over x's ranks in the group (xr, 0-based, ties equal)."""
    fv = np.empty(len(t))
    fi = np.empty(len(t), np.int64)
    for k in range(len(st)):
        a, b = st[k], en[k]
        m = b - a
        for j in range(m):
            fv[a + j] = -np.inf
            fi[a + j] = -1
        i = a
        while i < b:
            j = i
            while j < b and t[j] == t[i]:
                j += 1
            for q in range(i, j):
                r = xr[q]
                best = -np.inf
                bi = -1
                while r > 0:
                    if fi[a + r - 1] >= 0 and fv[a + r - 1] > best:
                        best = fv[a + r - 1]
                        bi = fi[a + r - 1]
                    r -= r & (-r)
                out[q] = bi if bi >= 0 and (not use_p or best > p[q]) else -1
            for q in range(i, j):
                r = xr[q] + 1
                while r <= m:
                    if fi[a + r - 1] < 0 or p[q] > fv[a + r - 1]:
                        fv[a + r - 1] = p[q]
                        fi[a + r - 1] = q
                    r += r & (-r)
            i = j


def beaten_by(g, t, x, p, use_p):
    """Per element, an element of its group g with less t and less x (under use_p, also more p: the one with the most p
    among those with less t and x), or -1."""
    n = len(t)
    out = np.full(n, -1, np.int64)
    if n == 0:
        return out
    ox = np.lexsort((x, g))   # x's dense rank within its group
    gs, xs = g[ox], x[ox]
    newg = np.r_[True, gs[1:] != gs[:-1]]
    dense = np.cumsum(newg | np.r_[True, xs[1:] != xs[:-1]]) - 1
    xr = np.empty(n, np.int64)
    xr[ox] = dense - np.maximum.accumulate(np.where(newg, dense, 0))
    order = np.lexsort((t, g))
    go = g[order]
    st = np.flatnonzero(np.r_[True, go[1:] != go[:-1]])
    en = np.r_[st[1:], n]
    o = np.full(n, -1, np.int64)
    _beaten_by(st.astype(np.int64), en.astype(np.int64), t[order].astype(np.int64), x[order].astype(np.int64),
               p[order].astype(float), xr[order], bool(use_p), o)
    out[order] = np.where(o >= 0, order[np.maximum(o, 0)], -1)
    return out


def excl_min(g, v):
    """Per element, the least v over the other elements of its group g (inf if none)."""
    if len(v) == 0:
        return np.zeros(0)
    order = np.lexsort((v, g))
    gs, vs = g[order], v[order].astype(float)
    idx = np.arange(len(v))
    new = np.r_[True, gs[1:] != gs[:-1]]
    st = np.maximum.accumulate(np.where(new, idx, 0))
    same_next = np.r_[gs[1:] == gs[:-1], False]
    second = np.where(same_next, np.r_[vs[1:], INF], INF)
    out = np.empty(len(v))
    out[order] = np.where(idx == st, second, vs[st])
    return out


def log_counts(log):
    out = {}
    m = re.search(r'emitted (\d+), unique (\d+)', log)
    if m:
        out['emitted'], out['unique'] = int(m.group(1)), int(m.group(2))
    m = re.search(r'the writing search (\d+) arrivals, (\d+) dropped \((\d+) of them where (?:neither|no) search reached the landing\), (\d+) kept by the trace jump, (\d+) by the 3D jump alone', log)
    if m:
        out['arrivals'], out['dropped'], out['unreached'], out['kept_t'], out['kept_x'] = (int(x) for x in m.groups())
    m = re.search(r'the most P \(-Dfspmax\): .*?; the writing search kept (\d+) arrivals by P alone', log)   # (2026-12-30)
    if m:
        out['kept_p'] = int(m.group(1))
    m = re.search(r'survey records \(-Dsurvey, [^)]*\): (\d+) starts, (\d+) arrivals kept, (\d+) refused within (\d+) m of a least or where (?:neither|no) search reached the landing, (\d+) ruptures written', log)
    if m:
        out['sv_starts'], out['sv_kept'], out['sv_near'], out['sv_near_m'], out['sv_emits'] = (int(x) for x in m.groups())
    return out


def names(run):
    f = json.load(open(os.path.join(run, 'rupture_set', 'ruptures', 'fault_sections.geojson')))['features']
    f = sorted(f, key=lambda q: q['properties']['FaultID'])
    assert [q['properties']['FaultID'] for q in f] == list(range(len(f)))
    full = [q['properties']['FaultName'] for q in f]
    short = [f"{q['properties']['ParentName']} {q['properties']['SubSectIndex']}" for q in f]
    parent = np.array([q['properties']['ParentID'] for q in f])
    traces = [np.array(q['geometry']['coordinates'])[:, :2] for q in f]
    return full, short, parent, traces


def km(m):
    return f'{m / 1000:.2f}' if m is not None and m >= 0 else '-'


# ---- the maps ----
COL_SUBJECT, COL_OTHER, COL_BACK = '#D55E00', '#000000', '#BBBBBB'


def draw(ax, traces, short, routes, title):
    """routes: [(path, colour, label)]: each path's subsections drawn along their traces, its jumps as thin lines from
    trace end to trace end; the start a circle, the last subsection a triangle."""
    pts = np.concatenate([traces[s] for p, c, l in routes for s in p])
    x0, y0 = pts.min(0)
    x1, y1 = pts.max(0)
    pad = max(x1 - x0, y1 - y0) * 0.12 + 0.02
    x0, x1, y0, y1 = x0 - pad, x1 + pad, y0 - pad, y1 + pad
    for t in traces:
        if t[:, 0].max() >= x0 and t[:, 0].min() <= x1 and t[:, 1].max() >= y0 and t[:, 1].min() <= y1:
            ax.plot(t[:, 0], t[:, 1], color=COL_BACK, lw=0.8, zorder=1)
    for k, (p, c, lab) in enumerate(routes):
        lw = 2.6 if k == 0 else 1.6
        for s in p:
            ax.plot(traces[s][:, 0], traces[s][:, 1], color=c, lw=lw, solid_capstyle='round', zorder=3 + (k == 0))
        for a, b in zip(p[:-1], p[1:]):
            if abs(a - b) != 1:   # a jump: the closest pair of trace ends
                ea, eb = traces[a][[0, -1]], traces[b][[0, -1]]
                d = ((ea[:, None, :] - eb[None, :, :]) ** 2).sum(-1)
                i, j = np.unravel_index(np.argmin(d), d.shape)
                ax.plot([ea[i, 0], eb[j, 0]], [ea[i, 1], eb[j, 1]], color=c, lw=0.9, ls=(0, (2, 1.5)), zorder=2)
        ax.plot(*traces[p[0]].mean(0), 'o', ms=7, mfc='white', mec=c, mew=1.6, zorder=5)
        ax.plot(*traces[p[-1]].mean(0), '^', ms=7, mfc=c, mec='white', mew=0.8, zorder=5)
        ax.plot([], [], color=c, lw=lw, label=lab)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect(1 / np.cos(np.radians((y0 + y1) / 2)))
    ax.tick_params(labelsize=6)
    ax.set_title(title, fontsize=7, loc='left')
    ax.legend(fontsize=6, loc='best', frameon=True, framealpha=0.85)


def figure(path, cases, traces, short, ncol=3):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    if not cases:
        return False
    nr = (len(cases) + ncol - 1) // ncol
    fig, axs = plt.subplots(nr, ncol, figsize=(4.2 * ncol, 4.0 * nr), squeeze=False)
    for ax in axs.flat:
        ax.set_visible(False)
    for ax, (routes, title) in zip(axs.flat, cases):
        ax.set_visible(True)
        draw(ax, traces, short, routes, title)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return True


# ---- D's reasons: the reference on the reversed ruptures (forked workers share it) ----
_G = {}


def _reason(r):
    import checkup
    v, k, _ = checkup.check_switches(_G['ref'], r, _G['ref'].thr, {}, {})
    return v, k


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run')
    ap.add_argument('--top', type=int, default=20, help='cases listed per check (default 20)')
    ap.add_argument('--maps', type=int, default=6, help='of them drawn per check (default 6)')
    ap.add_argument('--sample', type=int, default=2, help='random cases per check drawn besides (default 2)')
    ap.add_argument('--reasons', type=int, default=10, help='D: the reference\'s reason for this many one-way ruptures (default 10; 0: none)')
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--threads', type=int, default=os.cpu_count() or 1)
    ap.add_argument('--accepted', default=os.path.join(HERE, 'survey_accepted.json'))
    a = ap.parse_args()
    t0 = time.time()
    run = os.path.normpath(os.path.abspath(a.run))
    rp = os.path.join(run, 'survey_records.bin.gz')
    if not os.path.isfile(rp):
        print(f'SURVEY of {os.path.basename(run)}: not run: no survey_records.bin.gz (a run from before 2026-12-29, or not '
              'least jumping from each start by trace_or_3d with junction crossings compared as landings: none since '
              '2026-12-31, when the Pareto rule and landings from a jump only became the notebook\'s)')
        return 0
    lines, fails = [], []
    say = lines.append
    log = open(os.path.join(run, 'build.log')).read()
    cnt = log_counts(log)
    full, short, parent, traces = names(run)
    R = read_records(rp)
    near = R['near']
    rb = rebuild(R, parent)
    rec, emi = R['rec'], R['emi']
    kept_m = rec['id'] > 0
    # ---- 0. the records against the run ----
    say('0. THE RECORDS AGAINST THE RUN')
    maxp = bool((rec['pm'] >= 0).any())   # (2026-12-30) built with the most P (-Dfspmax)
    say(f'  {len(R["blocks"]):,} starts (start x direction), {int(kept_m.sum()):,} arrivals kept, {int((~kept_m).sum()):,} '
        f'refused within {near} m of a least or where no search reached the landing; {len(emi):,} ruptures written'
        + (f' (records version {R["version"]}; the most P: {int((kept_m & (rec["t"] > rec["lT"]) & (rec["x"] > rec["lX"])).sum()):,} '
           f'of the arrivals kept met neither least)' if maxp else f' (records version {R["version"]})'))
    sets = {name: read_bin(os.path.join(run, name), rb['z']) for name in ('ruptures_all.bin', 'ruptures.bin')}
    fails, by_sel = validate(R, rb, parent, cnt, sets, say)
    say('  consistent' if not fails else '  INCONSISTENT: ' + '; '.join(fails))
    if fails:
        text = f'SURVEY of {os.path.basename(run)}: the records are inconsistent with the run\n\n' + '\n'.join(lines) + '\n'
        open(os.path.join(run, 'survey_report.txt'), 'w').write(text)
        print(text)
        return 1

    t, x = rec['t'].astype(np.int64), rec['x'].astype(np.int64)
    lT, lX = rec['lT'].astype(np.int64), rec['lX'].astype(np.int64)
    # P of the run's ruptures (Build's, ruptures_all_relp.bin, aligned with ruptures_all.bin) and the kept set
    Pall = np.fromfile(os.path.join(run, 'ruptures_all_relp.bin'), '>f8').astype(float)
    Ball, Bk = sets['ruptures_all.bin'], sets['ruptures.bin']
    if len(Pall) != len(Ball['keys']):
        print(f'ruptures_all_relp.bin has {len(Pall):,} values for {len(Ball["keys"]):,} ruptures')
        return 1
    Pkey = dict(zip(Ball['keys'], Pall.tolist()))
    kept_keys = set(Bk['keys'])
    Pk = np.array([Pkey[k] for k in Bk['keys']])
    accepted = json.load(open(a.accepted)) if os.path.isfile(a.accepted) else {}
    acc = {c: {tuple(v) for v in accepted.get(c, [])} for c in 'ABCD'}
    paths = Paths(R, rb)
    blk = R['rec_b']
    s0b, d0b = R['blocks'][:, 0], R['blocks'][:, 1]

    # impact: the summed P of the kept ruptures written through each kept arrival (every path that writes a kept set)
    imp = np.zeros(len(rec))
    for h, k in enumerate(rb['ek']):
        if k in kept_keys and rb['erow'][h] >= 0:
            imp[rb['erow'][h]] += Pkey[k]
    prow = rb['prow']
    for g in range(len(rec) - 1, -1, -1):
        if prow[g] >= 0:
            imp[prow[g]] += imp[g]

    out = dict(run=os.path.basename(run), near_m=near, counts={}, cases={})
    figs, sample_cases = [], []
    rng = random.Random(a.seed)

    def name_dir(s, d):
        return f'{short[s]} ({"up" if d == 0 else "down"})'

    # ---- A. beaten ----
    K = np.nonzero(kept_m)[0]
    gk = blk[K].astype(np.int64) * (R['n'] + 1) + rec['L'][K].astype(np.int64)
    # (2026-12-30) one other kept there with less of both totals, and under the most P more P (the most P of those)
    bb = beaten_by(gk, t[K], x[K], rec['p'][K].astype(float), maxp)
    beat = bb >= 0
    below = ((lT[K] >= 0) & (t[K] < lT[K])) | ((lX[K] >= 0) & (x[K] < lX[K]))
    A = K[beat]
    keyA = [(int(s0b[blk[g]]), int(d0b[blk[g]]), int(rec['L'][g]), int(t[g]), int(x[g])) for g in A]
    newA = [g for g, kk in zip(A, keyA) if kk not in acc['A']]
    say('A. BEATEN: an arrival kept although another kept from the same start at the same landing has less jumping both '
        'on the traces and in 3D' + (', and more P' if maxp else ''))
    pfA = json.load(open(os.path.join(run, 'build_floor.json')))['p_floor'] if os.path.isfile(os.path.join(run, 'build_floor.json')) else 0.0
    hiA = rec['p'][A].astype(float) > pfA   # (2026-12-30) under the most P, most beaten arrivals are routes below the floor
    hiK = rec['p'][K].astype(float) > pfA
    say(f'  {len(A):,} of {len(K):,} arrivals kept ({len(newA):,} not accepted), {int(hiA.sum()):,} of the {int(hiK.sum()):,} '
        f'with P above the floor {pfA:g}; P of the kept ruptures through them '
        f'{imp[A].sum():.4g} (of {Pk.sum():.4g} kept). Arrivals kept with less jumping than the least search found there: '
        f'{int(below.sum()):,}, {int((below & hiK).sum()):,} of them with P above the floor (the searches\' drops depend on the path)')
    ordA = A[np.lexsort((-rec['p'][A].astype(float), -imp[A]))]   # by the kept P through it, then its own P
    rows = []
    for g in ordA[:a.top]:
        b = blk[g]
        o = K[bb[np.searchsorted(K, g)]]   # the arrival that beats it
        rows.append(dict(start=name_dir(int(s0b[b]), int(d0b[b])), landing=short[int(rec['L'][g])], t_km=t[g] / 1e3, x_km=x[g] / 1e3,
                         other_t_km=t[o] / 1e3, other_x_km=x[o] / 1e3, other_p=float(rec['p'][o]), least_t_km=lT[g] / 1e3 if lT[g] >= 0 else None,
                         least_x_km=lX[g] / 1e3 if lX[g] >= 0 else None, p=float(rec['p'][g]), impact=float(imp[g]),
                         accepted=keyA[list(A).index(g)] in acc['A'], key=keyA[list(A).index(g)]))
        say(f'  {rows[-1]["start"]} -> {rows[-1]["landing"]}: {km(t[g])} / {km(x[g])} km (trace / 3D); beaten by one kept there '
            f'with {t[o] / 1e3:.2f} / {x[o] / 1e3:.2f}' + (f', P {rec["p"][o]:.3g}' if maxp else '') + f'; leasts {km(lT[g])} / {km(lX[g])}; P {rec["p"][g]:.3g}, through it '
            f'{imp[g]:.3g}' + ('  [accepted]' if rows[-1]['accepted'] else ''))
    out['cases']['A'] = rows
    out['counts']['A'] = dict(n=int(len(A)), new=len(newA), kept=int(len(K)), below_least=int(below.sum()),
                              above_floor=int(hiA.sum()), kept_above_floor=int(hiK.sum()), below_least_above_floor=int((below & hiK).sum()))

    def kept_at(g):
        """The other arrivals kept from g's start at g's landing: their paths."""
        b, L = blk[g], rec['L'][g]
        lo, hi = np.searchsorted(blk, b), np.searchsorted(blk, b, 'right')
        return [q for q in range(lo, hi) if q != g and rec['id'][q] > 0 and rec['L'][q] == L]

    def case_A(g):
        o = int(K[bb[np.searchsorted(K, g)]])   # the arrival that beats it
        routes = [(paths.of_record(int(g)), COL_SUBJECT, f'kept: {km(t[g])} / {km(x[g])} km' + (f', P {rec["p"][g]:.2g}' if maxp else ''))]
        routes.append((paths.of_record(o), COL_OTHER, f'also kept, beating it: {km(t[o])} / {km(x[o])} km' + (f', P {rec["p"][o]:.2g}' if maxp else '')))
        return routes, f'A. from {short[int(s0b[blk[g]])]} to {short[int(rec["L"][g])]}\n(trace / 3D jumping)'
    figs.append(('A', [case_A(g) for g in ordA[:a.maps]]))
    sample_cases += [case_A(g) for g in rng.sample(list(ordA[a.maps:]), min(a.sample, max(0, len(ordA) - a.maps)))]

    # ---- B. refused within the mapping error, and where no search reached the landing ----
    Rf = np.nonzero(~kept_m)[0]
    mT = np.where(lT[Rf] >= 0, t[Rf] - lT[Rf], np.iinfo(np.int64).max)
    mX = np.where(lX[Rf] >= 0, x[Rf] - lX[Rf], np.iinfo(np.int64).max)
    mg = np.minimum(mT, mX)
    unr = (lT[Rf] < 0) & (lX[Rf] < 0)   # (under the most P, such records also have no most P: validate)
    Bn, Bu = Rf[~unr], Rf[unr]
    mgn = mg[~unr]
    pf = json.load(open(os.path.join(run, 'build_floor.json')))['p_floor'] if os.path.isfile(os.path.join(run, 'build_floor.json')) else 0.0
    for tag, S, what in (('B', Bn, f'refused within {near} m of a least (its margin: the smaller of its excesses over the '
                                    f'two leasts)'),
                         ('B2', Bu, 'refused where no search reached the landing')):
        keyS = [(int(s0b[blk[g]]), int(d0b[blk[g]]), int(rec['L'][g]), int(t[g]), int(x[g])) for g in S]
        new = sum(1 for kk in keyS if kk not in acc['B'])
        pS = rec['p'][S].astype(float)
        say(f'{tag}. {what.upper()}' if tag == 'B' else f'{tag}. {what.upper()}')
        say(f'  {len(S):,} arrivals ({new:,} not accepted), {int((pS > pf).sum()):,} of them with P above the floor {pf:g}')
        ordS = S[np.argsort(-pS, kind='stable')]
        rows = []
        for g in ordS[:a.top]:
            kk = (int(s0b[blk[g]]), int(d0b[blk[g]]), int(rec['L'][g]), int(t[g]), int(x[g]))
            rows.append(dict(start=name_dir(kk[0], kk[1]), landing=short[kk[2]], t_km=t[g] / 1e3, x_km=x[g] / 1e3,
                             least_t_km=lT[g] / 1e3 if lT[g] >= 0 else None, least_x_km=lX[g] / 1e3 if lX[g] >= 0 else None,
                             p=float(rec['p'][g]), accepted=kk in acc['B'], key=kk))
            say(f'  {rows[-1]["start"]} -> {rows[-1]["landing"]}: {km(t[g])} / {km(x[g])} km; leasts {km(lT[g])} / '
                f'{km(lX[g])}; P {rec["p"][g]:.3g}' + ('  [accepted]' if kk in acc['B'] else ''))
        out['cases'][tag] = rows
        out['counts'][tag] = dict(n=int(len(S)), new=new, above_floor=int((pS > pf).sum()))
        if tag == 'B' and len(S):
            say(f'  margins: ' + ', '.join(f'< {q} m {int((mgn < q).sum()):,}' for q in (1, 10, 50, near)))

        def case_B(g, tag=tag):
            routes = [(paths.of_record(int(g)), COL_SUBJECT, f'refused: {km(t[g])} / {km(x[g])} km')]
            oth = kept_at(g)
            if oth:
                best = min(oth, key=lambda q: (t[q], x[q]))
                routes.append((paths.of_record(int(best)), COL_OTHER, f'kept there: {km(t[best])} / {km(x[best])} km'))
            return routes, (f'{tag}. from {short[int(s0b[blk[g]])]} to {short[int(rec["L"][g])]}\nleasts {km(lT[g])} / '
                            f'{km(lX[g])} km (trace / 3D)')
        figs.append((tag, [case_B(g) for g in ordS[:a.maps]]))
        sample_cases += [case_B(g) for g in rng.sample(list(ordS[a.maps:]), min(a.sample, max(0, len(ordS) - a.maps)))]

    # ---- C. detours: kept ruptures against every rupture written between the same two ends ----
    ef, el = rb['ef'], rb['el']
    pair = np.minimum(ef, el).astype(np.int64) * (R['n'] + 1) + np.maximum(ef, el)
    up, inv = np.unique(pair, return_inverse=True)
    et, ex = rb['et'], rb['ex']
    Jt, Jx = np.full(len(up), np.iinfo(np.int64).max), np.full(len(up), np.iinfo(np.int64).max)
    np.minimum.at(Jt, inv, et)
    np.minimum.at(Jx, inv, ex)
    at_t, at_x = np.full(len(up), -1), np.full(len(up), -1)   # a rupture attaining each least (for the maps)
    for v, at in ((et, at_t), (ex, at_x)):
        o = np.lexsort((v, inv))
        first = np.r_[True, inv[o][1:] != inv[o][:-1]]
        at[inv[o][first]] = o[first]
    hk = np.array([by_sel[(k, f, l)] for k, f, l in zip(Bk['keys'], Bk['first'].tolist(), Bk['last'].tolist())])
    ik = inv[hk]
    exc = np.minimum(et[hk] - Jt[ik], ex[hk] - Jx[ik])
    keyC = [(int(f), int(l), int(m), int(et[h]), int(ex[h])) for f, l, m, h in zip(Bk['first'], Bk['last'], Bk['lens'], hk)]
    say('C. DETOURS: kept ruptures with more jumping, on the traces and in 3D, than another rupture written between the same two end subsections')
    say('  kept ruptures by their excess (the smaller of the two): ' + ', '.join(
        f'> {q:g} km {int((exc > q * 1000).sum()):,} (P {Pk[exc > q * 1000].sum():.3g})' for q in (near / 1000, 1, 5, 10, 25, 50)))
    ordC = np.lexsort((-Pk, -exc))
    ordC = ordC[exc[ordC] > near]
    newC = sum(1 for i in ordC if keyC[i] not in acc['C'])
    say(f'  over {near} m: {len(ordC):,} ({newC:,} not accepted)')
    rows = []
    for i in ordC[:a.top]:
        h = hk[i]
        rows.append(dict(ends=f'{short[int(Bk["first"][i])]} - {short[int(Bk["last"][i])]}', t_km=et[h] / 1e3, x_km=ex[h] / 1e3,
                         least_t_km=Jt[ik[i]] / 1e3, least_x_km=Jx[ik[i]] / 1e3, excess_km=exc[i] / 1e3, p=float(Pk[i]),
                         subsections=int(Bk['lens'][i]), accepted=keyC[i] in acc['C'], key=keyC[i]))
        say(f'  {rows[-1]["ends"]} ({rows[-1]["subsections"]} subsections): {km(et[h])} / {km(ex[h])} km; the least between '
            f'these ends {km(Jt[ik[i]])} / {km(Jx[ik[i]])}; excess {exc[i] / 1e3:.2f} km; P {Pk[i]:.3g}'
            + ('  [accepted]' if keyC[i] in acc['C'] else ''))
    out['cases']['C'] = rows
    out['counts']['C'] = dict(n=int(len(ordC)), new=newC)

    def case_C(i):
        h = hk[i]
        routes = [(paths.of_emit(int(h)), COL_SUBJECT, f'kept: {km(et[h])} / {km(ex[h])} km')]
        ht = at_t[ik[i]]
        routes.append((paths.of_emit(int(ht)), COL_OTHER, f'written: {km(et[ht])} / {km(ex[ht])} km'))
        hx = at_x[ik[i]]
        if hx != ht:
            routes.append((paths.of_emit(int(hx)), '#0072B2', f'written: {km(et[hx])} / {km(ex[hx])} km'))
        return routes, f'C. {short[int(Bk["first"][i])]} to {short[int(Bk["last"][i])]}\n(trace / 3D jumping)'
    figs.append(('C', [case_C(i) for i in ordC[:a.maps]]))
    sample_cases += [case_C(i) for i in rng.sample(list(ordC[a.maps:]), min(a.sample, max(0, len(ordC) - a.maps)))]

    # ---- D. one way ----
    starts = defaultdict(set)
    for h, k in enumerate(rb['ek']):
        if k in kept_keys:
            starts[k].add(int(ef[h]))
    one = np.array([len(starts[k]) == 1 for k in Bk['keys']])
    pm = parent[Bk['mem']]
    pc = np.r_[0, (pm[1:] != pm[:-1]).astype(np.int64)]
    pc[Bk['st']] = 0
    multi = np.add.reduceat(pc, Bk['st']) > 0      # more than one fault section
    say('D. ONE WAY: kept multi-fault ruptures built from one end only')
    say(f'  {int((one & multi).sum()):,} of {int(multi.sum()):,} kept multi-fault ruptures (P {Pk[one & multi].sum():.4g} '
        f'of {Pk[multi].sum():.4g})')
    ordD = np.nonzero(one & multi)[0]
    ordD = ordD[np.argsort(-Pk[ordD], kind='stable')]
    keyD = {int(i): (int(Bk['first'][i]), int(Bk['last'][i]), int(Bk['lens'][i])) for i in ordD[:max(a.top, a.reasons)]}
    reasons = {}
    if a.reasons > 0 and len(ordD):
        sys.path.insert(0, HERE)
        import checkup
        st = checkup.run_settings(run)
        ref, _ = checkup.run_reference(st, log)
        _G['ref'] = ref
        pick = [int(i) for i in ordD[:a.reasons]]
        revs = []
        for i in pick:
            r = Bk['mem'][Bk['st'][i]:Bk['st'][i] + Bk['lens'][i]].tolist()
            revs.append(tuple(int(v) for v in reversed(r)))
        checkup._G.update(_G)
        got = checkup.pmap(_reason, revs, a.threads)
        reasons = {i: v for i, v in zip(pick, got)}
    rows = []
    for i in ordD[:a.top]:
        i = int(i)
        v = reasons.get(i)
        why = (('none: the reference\'s search from that end keeps it (cut at the P floor, or a discrepancy with Build: look)'
                if v[0] is None else f'{v[0]} (switch {v[1]})') if v else 'not asked')
        rows.append(dict(ends=f'{short[keyD[i][0]]} - {short[keyD[i][1]]}', subsections=keyD[i][2], p=float(Pk[i]), reverse=why,
                         accepted=keyD[i] in acc['D'], key=keyD[i]))
        say(f'  {rows[-1]["ends"]} ({keyD[i][2]} subsections), P {Pk[i]:.3g}: the reverse: {why}'
            + ('  [accepted]' if keyD[i] in acc['D'] else ''))
    out['cases']['D'] = rows
    out['counts']['D'] = dict(n=int((one & multi).sum()), multi=int(multi.sum()),
                              reasons=dict(Counter(('none' if v[0] is None else v[0]) for v in reasons.values())))
    if reasons:
        say('  the reverse\'s reasons: ' + ', '.join(f'{k} {v}' for k, v in out['counts']['D']['reasons'].items()))

    # ---- the maps ----
    made = []
    for tag, cases in figs:
        f = os.path.join(run, f'survey_{tag}.png')
        if figure(f, cases, traces, short):
            made.append(os.path.basename(f))
    if figure(os.path.join(run, 'survey_sample.png'), sample_cases, traces, short):
        made.append('survey_sample.png')
    say(f'maps: {", ".join(made) if made else "none"}; survey took {time.time() - t0:.0f} s')
    new = {k: v.get('new', 0) for k, v in out['counts'].items() if k != 'D'}
    head = (f'SURVEY of {os.path.basename(run)}: records consistent; to look at (not accepted): ' +
            ', '.join(f'{k} {v:,}' for k, v in new.items()) + f'; D one way {out["counts"]["D"]["n"]:,}')
    text = head + '\n\n' + '\n'.join(lines) + '\n'
    open(os.path.join(run, 'survey_report.txt'), 'w').write(text)
    json.dump(out, open(os.path.join(run, 'survey.json'), 'w'), indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    print(text)
    return 0


if __name__ == '__main__':
    sys.exit(main())
