"""Thinning (2026-12-10): a Build rupture set cut down to one rupture per family of near-duplicates, lowest total jump first.

Each rupture's total jump distance R (km; the sum of its jumps' near.csv distances, a junction jump 0, as Build counts it)
and magnitude M = log10(area) + 4.2 (subsection areas as section_areas.py computes them: trace length x down-dip width x
(1 - aseismic)). Two ruptures are neighbours when their area-weighted Jaccard similarity
    J = (area of the subsections they share) / (area of the subsections either has)
is above 10^-0.1 = 0.794: then their magnitudes differ by less than 0.1 (one NZSHM22 magnitude bin), exactly, since
A_small / A_large >= J.

The thinning: ruptures go through in cells of R, lowest first, each cell sqrt(2) x MAPPING_TOL_KM wide (0.212 km: two
mapping errors of 0.15 km, as a radial distance, make R uncertain by about that much, so R within a cell is a tie);
within a cell the most central first (its number of neighbours in the same cell, then its summed J to them, then a
hash of its subsections). A rupture is kept unless a rupture already kept is its neighbour; it is then pruned, and
its stand-in is the most similar kept neighbour that blocked it (lowest id among equals), which has an equal or lower
R cell. A family is a kept rupture and the ruptures pruned to it. Results depend only on the ruptures in cells up to a
rupture's own, so a larger total jump cap leaves the kept set below the smaller cap's last cell unchanged.

The search is exact (no rupture pair above the edge is missed): subsections ranked rarest first; each rupture indexed
by the shortest prefix of that order whose remaining area is below 0.794 x its own (a neighbour must share one of its
prefix subsections); the size filter 0.794 <= A_y / A_x <= 1 / 0.794; a bound at the first shared prefix subsection;
then the exact weighted overlap, stopped early once it cannot reach the edge. Checked against brute force on samples,
and the same kept set as the method's first (slower) version on the 41 km and 50 km sets (2026-12-10). Speed-ups the same
night (each rupture's same-cell neighbour lists by a counting sort; within a cell, the shorter probe prefix that only
larger partners allow; the index builds in parallel) gave the same kept set, stand-ins and J on the 50 km set's ruptures
up to 42 km (7.25 million), 40% faster, and on the whole 50 km set the same thinning.npz and ruptures.bin, to the byte.

    python thinning.py RUN_DIR GEOM_DIR FAULT_SECTIONS [--tol MAPPING_TOL_KM] [--threads N]
reads RUN_DIR/ruptures_all.bin (the build) and writes in RUN_DIR:
    ruptures.bin        the kept ruptures, in the build's order, in the same format
    thinning.npz        kept (the kept ruptures' indices in ruptures_all.bin, ascending; row k of ruptures.bin is
                        kept[k]), pruned, stand_in (index in ruptures_all.bin) and J (to its stand-in) per pruned
                        rupture; cell_m (the R cell width, metres), j_edge
    scalars_all.npz     per rupture of ruptures_all.bin: R_m (total jump, metres, integer), M, length_km (on-fault
                        trace length), n_faults
    thinning.log        the summary
Memory: about 9 GB for 20 million ruptures (the 50 km set); about 18 minutes on 7 threads (29 before 2026-12-10's speed-ups).
"""
import argparse, math, os, sys, time
import numpy as np
import numba as nb
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_areas import section_areas

MAG_BIN = 0.1                    # one NZSHM22 magnitude bin: neighbours are within it, exactly
J_EDGE = 10 ** -MAG_BIN          # 0.794: J above this
SLACK = 1e-9                     # the filters run a hair looser than the edge (lossless); the exact test decides


# ---- reading ----
@nb.njit(cache=True)
def parse(buf):
    """so (CSR offsets) and S (each rupture's subsections, sorted) from a .bin's values (native int16)."""
    n = 0; k = 0
    while k < len(buf):
        n += 1; k += 1 + buf[k]
    so = np.empty(n + 1, np.int64); k = 0
    for i in range(n):
        so[i] = k - i; k += 1 + buf[k]
    so[n] = len(buf) - n
    S = np.empty(len(buf) - n, np.int16)
    for i in range(n):
        a = so[i]; L = so[i + 1] - a; b0 = a + i + 1
        for t in range(L): S[a + t] = buf[b0 + t]
        S[a:a + L].sort()
    return so, S


def read_bin(path):
    buf = np.fromfile(path, dtype=np.int16); buf.byteswap(inplace=True)   # big-endian on disk
    return buf


@nb.njit(cache=True)
def hashes(so, S):
    h = np.empty(len(so) - 1, np.int64)
    for i in range(len(so) - 1):
        x = np.uint64(1469598103934665603)
        for k in range(so[i], so[i + 1]):
            x = (x ^ np.uint64(S[k] + 1)) * np.uint64(1099511628211)
            x ^= x >> np.uint64(29)
        h[i] = np.int64(x >> np.uint64(1))
    return h


# ---- per rupture: R, M, length, faults ----
@nb.njit(cache=True)
def per_rupture(buf, so, parent, near_keys, near_m, junc_keys, n, L, A):
    """From each rupture's subsections in order of travel (rupture r at buf[so[r] + r], its length, then its subsections)."""
    N = len(so) - 1
    R = np.zeros(N, np.int64); M = np.zeros(N); Lt = np.zeros(N); nf = np.zeros(N, np.int32); amb = 0; missing = 0
    for r in range(N):
        k0 = so[r] + r; m = buf[k0]; p = buf[k0 + 1:k0 + 1 + m].astype(np.int64)
        a = 0.0; l = 0.0
        for q in range(m):
            a += A[p[q]]; l += L[p[q]]
        M[r] = math.log10(a) + 4.2; Lt[r] = l
        starts = [0]
        for q in range(1, m):
            if parent[p[q]] != parent[p[q - 1]]:
                starts.append(q)
        nf[r] = len(starts)
        tot = 0
        for t in range(len(starts) - 1):
            a0 = starts[t]; a1 = starts[t + 1]          # run t is p[a0:a1]; the next starts at a1
            s = p[a1 - 1]; j = p[a1]
            nxt_end = starts[t + 2] if t + 2 < len(starts) else m
            d = -1                                     # direction of travel on each side (-1: a one-subsection run, either)
            if a1 - a0 >= 2:
                d = 0 if p[a1 - 1] == p[a1 - 2] + 1 else 1
            e = -1
            if nxt_end - a1 >= 2:
                e = 0 if p[a1 + 1] == p[a1] + 1 else 1
            if d < 0 or e < 0:
                amb += 1
            isj = False                                # a junction: the departing end edge and landing start edge within tol
            for dd in range(2):
                if d >= 0 and dd != d:
                    continue
                for ee in range(2):
                    if e >= 0 and ee != e:
                        continue
                    key = ((s * n + j) * 4) + (1 if dd == 0 else 0) * 2 + (0 if ee == 0 else 1)
                    i = np.searchsorted(junc_keys, key)
                    if i < len(junc_keys) and junc_keys[i] == key:
                        isj = True
            if not isj:
                key = s * n + j
                i = np.searchsorted(near_keys, key)
                if i < len(near_keys) and near_keys[i] == key:
                    tot += near_m[i]
                else:
                    missing += 1
        R[r] = tot
    return R, M, Lt, nf, amb, missing


def scalars(buf, so, geom_dir, fs, tol):
    g2 = pd.read_csv(os.path.join(geom_dir, 'geom2.csv'))
    parent = g2.iloc[:, 1].values.astype(np.int64); n = len(parent)
    near = pd.read_csv(os.path.join(geom_dir, 'near.csv'))
    i, j = near.i.values.astype(np.int64), near.j.values.astype(np.int64)
    dm = np.round(near.dist_km.values * 1000).astype(np.int64)      # metres, as Build counts them
    keys = np.concatenate([i * n + j, j * n + i]); vals = np.concatenate([dm, dm])
    o = np.argsort(keys); keys, vals = keys[o], vals[o]
    eg = pd.read_csv(os.path.join(geom_dir, 'edge_gaps.csv')); eg = eg[eg.gap_km <= tol]
    a, ea, b, eb = (eg[c].values.astype(np.int64) for c in ('i', 'ei', 'j', 'ej'))
    jk = np.unique(np.concatenate([(a * n + b) * 4 + ea * 2 + eb, (b * n + a) * 4 + eb * 2 + ea]))
    L = np.array(section_areas(fs, lengths=True)); A = np.array(section_areas(fs))
    R, M, Lt, nf, amb, missing = per_rupture(buf, so, parent, keys, vals, jk, n, L, A)
    if missing:
        raise RuntimeError(f'{missing} jumps between subsections not in near.csv')
    return R, M, Lt, nf, A


# ---- the search ----
@nb.njit(cache=True)
def prefix_info(x, so, S, rank, wtok, tauf, Ax, buf, suf):
    """x's subsections as rank tokens, rarest first, into buf; suf[k] = area after position k; returns the prefix length."""
    L = so[x + 1] - so[x]
    for k in range(L): buf[k] = rank[S[so[x] + k]]
    buf[:L].sort()
    s = 0.0
    for k in range(L - 1, -1, -1):
        suf[k] = s; s += wtok[buf[k]]
    lim = tauf * Ax
    for k in range(L):
        if suf[k] < lim: return k + 1
    return L


@nb.njit(cache=True)
def rupture_weights(so, S, w):
    """Each rupture's total area, summed directly (a global running sum loses precision over ~1e9 entries)."""
    n = len(so) - 1; Aw = np.empty(n)
    for x in range(n):
        s = 0.0
        for k in range(so[x], so[x + 1]): s += w[S[k]]
        Aw[x] = s
    return Aw


@nb.njit(cache=True)
def sub_freq(S, nsub):
    f = np.zeros(nsub, np.int64)
    for k in range(len(S)): f[S[k]] += 1
    return f


@nb.njit(cache=True)
def winter(S, w, a0, a1, b0, b1, need, Ax, Ay):
    """Shared area of two sorted subsection lists, or -1 once it cannot reach need (remaining areas tracked as it goes)."""
    I = 0.0; rx = Ax; ry = Ay
    while a0 < a1 and b0 < b1:
        if I + min(rx, ry) < need: return -1.0
        s = S[a0]; t = S[b0]
        if s == t: v = w[s]; I += v; rx -= v; ry -= v; a0 += 1; b0 += 1
        elif s < t: rx -= w[s]; a0 += 1
        else: ry -= w[t]; b0 += 1
    return I if I >= need else -1.0


@nb.njit(cache=True)
def above_edge(J):
    """J above 10^-MAG_BIN, as the magnitude difference it bounds: 1 + log10(J) / MAG_BIN > 0."""
    return 1.0 + np.log10(J) / 0.1 > 0


@nb.njit(parallel=True, cache=True)
def build_entries(mem, so, S, rank, wtok, tauf, Aw, nth):
    """Prefix entries of the rupture ids in mem: token, rupture, its area, area after the token. (2026-12-10: two
    parallel passes, the prefix lengths then the entries at their offsets; the same arrays as the serial version.)"""
    Lmax = 0
    for i in range(len(mem)): Lmax = max(Lmax, so[mem[i] + 1] - so[mem[i]])
    m = len(mem)
    BUF = np.empty((nth, Lmax), np.int64); SUF = np.empty((nth, Lmax)); P = np.empty(m, np.int64)
    for th in nb.prange(nth):
        for i in range(th, m, nth): P[i] = prefix_info(mem[i], so, S, rank, wtok, tauf, Aw[mem[i]], BUF[th], SUF[th])
    off = np.zeros(m + 1, np.int64)
    for i in range(m): off[i + 1] = off[i] + P[i]
    tot = off[m]
    tk = np.empty(tot, np.int64); ey = np.empty(tot, np.int64); eA = np.empty(tot); es = np.empty(tot)
    for th in nb.prange(nth):
        buf = BUF[th]; suf = SUF[th]
        for i in range(th, m, nth):
            x = mem[i]; p = prefix_info(x, so, S, rank, wtok, tauf, Aw[x], buf, suf); e = off[i]
            for k in range(p): tk[e + k] = buf[k]; ey[e + k] = x; eA[e + k] = Aw[x]; es[e + k] = suf[k]
    return tk, ey, eA, es


@nb.njit(parallel=True, cache=True)
def sort_entries(tk, ey, eA, es, nsub):
    """The entries in (token, area, id) order (total: a rupture holds a token once), as np.lexsort((ey, eA, tk)) gives:
    a counting sort by token, then each token's block by (area, id) in parallel. Returns st and the sorted arrays."""
    N = len(tk); cnt = np.zeros(nsub, np.int64)
    for i in range(N): cnt[tk[i]] += 1
    st = np.zeros(nsub + 1, np.int64)
    for t in range(nsub): st[t + 1] = st[t] + cnt[t]
    pos = st[:-1].copy(); o = np.empty(N, np.int64)
    for i in range(N): o[pos[tk[i]]] = i; pos[tk[i]] += 1
    for t in nb.prange(nsub):
        a = st[t]; b = st[t + 1]
        if b - a > 1:
            blk = o[a:b].copy()
            k1 = np.argsort(ey[blk], kind='mergesort'); blk = blk[k1]          # by id, then stably by area
            k2 = np.argsort(eA[blk], kind='mergesort'); o[a:b] = blk[k2]
    return st, tk[o], ey[o], eA[o], es[o]


def make_segment(tk, ey, eA, es, nsub):
    """An index segment: entries sorted by (token, area, id), st[token] its first entry."""
    return sort_entries(tk, ey, eA, es, nsub)


@nb.njit(cache=True)
def probe(x, so, S, w, rank, wtok, tauf, Aw, st, ey, eA, es, ordered, cc, tch, buf, suf, outj, outJ, o0, cap):
    """x against one index segment. ordered: only partners after x in (area, id) order (each pair once within a cell).
    Neighbours go to outj/outJ from o0 (up to cap; returns -1 on overflow) unless cap < 0 (count only).
    Returns (count, best partner, best J, candidates checked)."""
    # the probe prefix: a partner y shares area I >= tauf / (1 + tauf) (Ax + Ay) with x, so I >= tauf Ax (any y above the
    # size filter), and with ordered (Ay >= Ax) I >= 2 tauf / (1 + tauf) Ax: x's prefix can stop once less than that is
    # left (the prefix filter needs both prefixes' remaining areas below I; y's index prefix leaves < tauf Ay <= I).
    # (2026-12-10: the shorter ordered prefix probes about half the subsections; the same pairs, so the same result.)
    Ax = Aw[x]; p = prefix_info(x, so, S, rank, wtok, 2 * tauf / (1 + tauf) if ordered else tauf, Ax, buf, suf)
    lo = tauf * Ax; hi = Ax / tauf; nt = 0
    if ordered: lo = Ax
    for k in range(p):
        tok = buf[k]; e0 = st[tok]; e1 = st[tok + 1]; a = e0; b = e1
        while a < b:
            mid = (a + b) // 2
            if eA[mid] < lo: a = mid + 1
            else: b = mid
        for e in range(a, e1):
            Ay = eA[e]
            if Ay > hi: break
            y = ey[e]
            if y == x: continue
            if ordered and Ay == Ax and y < x: continue
            if cc[y] != 0: continue
            need = tauf * (Ax + Ay) / (1.0 + tauf)
            if wtok[tok] + min(suf[k], es[e]) < need * (1.0 - 1e-9): cc[y] = -1
            else: cc[y] = 1
            tch[nt] = y; nt += 1
    cnt = 0; by = -1; bJ = -1.0; ok = True
    for i in range(nt):
        y = tch[i]; good = cc[y] == 1; cc[y] = 0
        if not good or not ok: continue
        Ay = Aw[y]; need = tauf * (Ax + Ay) / (1.0 + tauf)
        I = winter(S, w, so[x], so[x + 1], so[y], so[y + 1], need * (1.0 - 1e-9), Ax, Ay)
        if I < 0: continue
        J = I / (Ax + Ay - I)
        if above_edge(J):
            if cap >= 0:
                if cnt >= cap: ok = False; continue
                outj[o0 + cnt] = y; outJ[o0 + cnt] = J
            cnt += 1
            if J > bJ or (J == bJ and y < by): bJ = J; by = y
    if not ok: return -1, by, bJ, nt
    return cnt, by, bJ, nt


@nb.njit(parallel=True, cache=True)
def cell_pairs(mem, so, S, w, rank, wtok, tauf, Aw, st, ey, eA, es, CC, TCH, BUF, SUF, nchunk, cap, outj, outJ, used, ncand):
    """Each member against the cell's own index, partners after it in (area, id) order; chunk c writes from c * cap."""
    nth = CC.shape[0]
    for th in nb.prange(nth):
        for c in range(th, nchunk, nth):
            o = c * cap; u = 0; nc = 0
            for i in range(c, len(mem), nchunk):
                cnt, b, j, nt = probe(mem[i], so, S, w, rank, wtok, tauf, Aw, st, ey, eA, es, True, CC[th], TCH[th], BUF[th], SUF[th], outj, outJ, o + u, cap - u)
                nc += nt
                if cnt < 0: u = -1; break
                for k in range(cnt): outj[o + u + k] = outj[o + u + k] * len(so) + mem[i]   # (partner, member) as one id
                u += cnt
            used[c] = u; ncand[c] = nc


@nb.njit(parallel=True, cache=True)
def kept_probe(mem, so, S, w, rank, wtok, tauf, Aw, st, ey, eA, es, CC, TCH, BUF, SUF, by, bJ, ncand):
    """Each member's most similar neighbour among the kept ruptures of one index segment."""
    nth = CC.shape[0]; dj = np.empty(0, np.int64); dJ = np.empty(0)
    for th in nb.prange(nth):
        for i in range(th, len(mem), nth):
            cnt, b, j, nt = probe(mem[i], so, S, w, rank, wtok, tauf, Aw, st, ey, eA, es, False, CC[th], TCH[th], BUF[th], SUF[th], dj, dJ, 0, -1)
            ncand[i] += nt
            if b >= 0 and (j > bJ[i] or (j == bJ[i] and b < by[i])): bJ[i] = j; by[i] = b


@nb.njit(cache=True)
def cell_csr(outj, outJ, used, cap, nso, loc, m):
    """The cell's pairs (chunk c's from c * cap, used[c] of them; each (partner, member) as partner * nso + member) as
    each member's neighbour list: what the stable argsort of [loc[member], loc[partner]] over [partner, member] gives
    (a counting sort, in the same order), the neighbour counts, and the summed J x 1e6 (rounded per pair, half to even
    as np.round; exact integer sums). (2026-12-10: was numpy concatenate + argsort, single-threaded, a third of the time.)"""
    nchunk = len(used); P = 0
    for c in range(nchunk): P += used[c]
    cnt = np.zeros(m, np.int64); tj = np.zeros(m, np.int64)
    for c in range(nchunk):
        for k in range(c * cap, c * cap + used[c]):
            y = outj[k] // nso; x = outj[k] % nso; r = np.int64(np.rint(outJ[k] * 1e6))
            a = loc[x]; b = loc[y]; cnt[a] += 1; cnt[b] += 1; tj[a] += r; tj[b] += r
    off = np.zeros(m + 1, np.int64)
    for i in range(m): off[i + 1] = off[i] + cnt[i]
    pos = off[:-1].copy(); nbr = np.empty(2 * P, np.int64); nbJ = np.empty(2 * P)
    for half in range(2):                                  # first every pair as (member -> partner), then (partner -> member)
        for c in range(nchunk):
            for k in range(c * cap, c * cap + used[c]):
                y = outj[k] // nso; x = outj[k] % nso
                if half == 0:
                    a = loc[x]; nbr[pos[a]] = y
                else:
                    a = loc[y]; nbr[pos[a]] = x
                nbJ[pos[a]] = outJ[k]; pos[a] += 1
    return P, cnt, tj, off, nbr, nbJ


@nb.njit(cache=True)
def resolve(ordi, mem, off, nb_, nbJ, pby, pbJ, alive, rep, repJ):
    """One cell, most central first: kept unless a kept rupture (earlier cell, or earlier in this one) is a neighbour."""
    for jj in range(len(ordi)):
        i = ordi[jj]; g = mem[i]; b = pby[i]; bj = pbJ[i]
        for e in range(off[i], off[i + 1]):
            y = nb_[e]
            if alive[y] and (nbJ[e] > bj or (nbJ[e] == bj and y < b)): bj = nbJ[e]; b = y
        if b < 0: alive[g] = True
        else: rep[g] = b; repJ[g] = bj


def thin(so, S, Rm, area, cell_m, log=print):
    """Kept flags, stand-in and its J per rupture (-1 where kept)."""
    n = len(so) - 1; nsub = int(S.max()) + 1
    tauf = J_EDGE * (1 - SLACK)
    w = area; Aw = rupture_weights(so, S, w)
    freq = sub_freq(S, nsub); rank = np.empty(nsub, np.int64); rank[np.argsort(freq, kind='stable')] = np.arange(nsub)
    wtok = np.empty(nsub); wtok[rank] = w[:nsub]
    rq = Rm // cell_m; hp = hashes(so, S)
    nth = nb.get_num_threads(); Lmax = int(np.diff(so).max())
    CC = np.zeros((nth, n), np.int8); TCH = np.empty((nth, n), np.int32); BUF = np.empty((nth, Lmax), np.int64); SUF = np.empty((nth, Lmax))
    alive = np.zeros(n, np.bool_); rep = -np.ones(n, np.int64); repJ = -np.ones(n)
    segs = []
    cells = np.argsort(rq, kind='stable'); groups = np.split(cells, np.flatnonzero(np.diff(rq[cells])) + 1)
    log(f'{n:,} ruptures in {len(groups)} cells of {cell_m} m; J edge {J_EDGE:.4f} (area-weighted); {nth} threads')
    t1 = time.time(); per = 8.0; nchunk = 64 * nth; loc = np.full(n, -1, np.int64)
    for gi, mem in enumerate(groups):
        mem = mem.astype(np.int64); m = len(mem)
        # 1. pairs within the cell, each found once
        st, tk, ey, eA, es = make_segment(*build_entries(mem, so, S, rank, wtok, tauf, Aw, nth), nsub)
        while True:
            cap = int(per * (m / nchunk) * 2) + 4096
            outj = np.empty(cap * nchunk, np.int64); outJ = np.empty(cap * nchunk); used = np.zeros(nchunk, np.int64); ncand = np.zeros(nchunk, np.int64)
            cell_pairs(mem, so, S, w, rank, wtok, tauf, Aw, st, ey, eA, es, CC, TCH, BUF, SUF, nchunk, cap, outj, outJ, used, ncand)
            if (used >= 0).all(): break
            per *= 4                                             # a chunk overflowed: more room, redo the cell
        loc[mem] = np.arange(m)
        npairs, cnt, tj, off, nbr, nbJ = cell_csr(outj, outJ, used, cap, len(so), loc, m)
        per = max(8.0, 3.0 * npairs / max(m, 1))
        ordi = np.lexsort((hp[mem], -tj, -cnt))                  # most central first: neighbours, summed J, hash
        # 2. against the ruptures kept in earlier cells
        pby = -np.ones(m, np.int64); pbJ = -np.ones(m); kc = np.zeros(m, np.int64)
        for sg in segs: kept_probe(mem, so, S, w, rank, wtok, tauf, Aw, sg[0], sg[2], sg[3], sg[4], CC, TCH, BUF, SUF, pby, pbJ, kc)
        resolve(ordi, mem, off, nbr, nbJ, pby, pbJ, alive, rep, repJ)
        kept = mem[alive[mem]]
        if len(kept):
            segs.append(make_segment(*build_entries(kept, so, S, rank, wtok, tauf, Aw, nth), nsub))
            while len(segs) >= 2 and len(segs[-1][1]) * 2 >= len(segs[-2][1]):     # merge similar-sized segments
                b2 = segs.pop(); a2 = segs.pop(); segs.append(make_segment(*(np.concatenate([a2[i], b2[i]]) for i in (1, 2, 3, 4)), nsub))
        loc[mem] = -1
        if gi % 40 == 0 or gi == len(groups) - 1:
            log(f'  cell {gi + 1}/{len(groups)} (R {rq[mem[0]] * cell_m / 1000:.1f} km): {m:,} ruptures, {len(kept):,} kept; '
                f'total kept {alive.sum():,}; {time.time() - t1:.0f} s')
    pr = np.flatnonzero(~alive)
    assert (rep[pr] >= 0).all() and alive[rep[pr]].all() and (rq[rep[pr]] <= rq[pr]).all()
    return alive, rep, repJ


@nb.njit(cache=True)
def gather(buf, so, q):
    """The .bin values of ruptures q, in order."""
    tot = 0
    for x in q: tot += 1 + so[x + 1] - so[x]
    out = np.empty(tot, np.int16); k = 0
    for x in q:
        a = so[x] + x; L = 1 + so[x + 1] - so[x]
        out[k:k + L] = buf[a:a + L]; k += L
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('run'); ap.add_argument('geom'); ap.add_argument('fault_sections')
    ap.add_argument('--tol', type=float, default=0.15, help='MAPPING_TOL_KM: junctions, and the R cell width sqrt(2) x tol')
    a = ap.parse_args()
    lines = []
    def log(s):
        print(s, flush=True); lines.append(s)
    t0 = time.time()
    cell_m = int(round(math.sqrt(2) * a.tol * 1000))
    buf = read_bin(os.path.join(a.run, 'ruptures_all.bin')); so, S = parse(buf)
    R, M, Lt, nf, area = scalars(buf, so, a.geom, a.fault_sections, a.tol); del buf
    np.savez(os.path.join(a.run, 'scalars_all.npz'), R_m=R.astype(np.int32), M=M, length_km=Lt, n_faults=nf.astype(np.int16))
    Aw = rupture_weights(so, S, area)
    assert np.abs(np.log10(Aw) + 4.2 - M).max() < 1e-9, 'subsection areas do not reproduce M'
    log(f'R and M for {len(R):,} ruptures in {time.time() - t0:.0f} s')
    alive, rep, repJ = thin(so, S, R, area, cell_m, log)
    q = np.flatnonzero(alive); pr = np.flatnonzero(~alive); del S
    np.savez(os.path.join(a.run, 'thinning.npz'), kept=q.astype(np.int32), pruned=pr.astype(np.int32),
             stand_in=rep[pr].astype(np.int32), J=repJ[pr].astype(np.float32), cell_m=cell_m, j_edge=J_EDGE)
    buf = read_bin(os.path.join(a.run, 'ruptures_all.bin'))
    out = gather(buf, so, q); out.byteswap(inplace=True); out.tofile(os.path.join(a.run, 'ruptures.bin'))
    fam = np.bincount(rep[pr], minlength=len(alive))[q] + 1
    bins = np.floor(M * 10 + 1e-9) / 10
    log(f'kept {len(q):,} of {len(alive):,} ruptures ({len(q) / len(alive):.2%}) in {time.time() - t0:.0f} s; '
        f'stand-in J median {np.median(repJ[pr]):.3f}, min {repJ[pr].min():.3f}; family size median {np.median(fam):.0f}, '
        f'mean {fam.mean():.1f}, max {fam.max():,}')
    log('ruptures per magnitude: ' + ', '.join(f'M{lo:.0f}-{lo + 1:.0f} {((bins >= lo) & (bins < lo + 1))[q].sum():,} of '
                                               f'{((bins >= lo) & (bins < lo + 1)).sum():,}' for lo in range(5, 9)))
    open(os.path.join(a.run, 'thinning.log'), 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
