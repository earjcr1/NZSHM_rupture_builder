"""Thinning (2026-12-16): a Build rupture set cut down by its probabilities: one rupture per family of near-copies, the most
probable first; then, with --runs K, those families sampled by their probability (without --runs, every family kept).

Each rupture's P is the probability Build computes in its walk and writes beside ruptures_all.bin as
ruptures_all_relp.bin, one big-endian double per rupture (a rupture's P the highest over the paths that build it). The
notebook's PROBABILITY says which: 'relative' (2026-12-14), the relative Coulomb probability (at every step where a
switch is allowed, the option taken's model 1 score over the best option's); 'conserved' (2026-12-15, on trial), each
option's own chance from its score, the slip so far and its prestress margin, the options sharing their combined chance
and stopping taking the rest (Build.java's CONSERVED PROBABILITY; with parameter nodes, the nodes' weighted mean);
'empirical' (2026-12-16), each step's passing probability from curves fitted to Biasi & Wesnousky's (and Rodriguez
Padilla et al.'s) steps and bends, averaged over their length scales' posterior (Build.java's EMPIRICAL PROBABILITY). The
thinning is the same for all three.

1. The jump-to-length filter (2026-12-14; --max-jump-ratio X, the notebook's MAX_JUMP_TO_LENGTH, 1 by default): a
   rupture whose total jump R is more than X times its on-fault length L (R_m > X * length_km * 1000) is left out.
2. The Jaccard thinning by P (2026-12-15, the user's choice): two ruptures are neighbours when their area-weighted
   Jaccard similarity J = (area of the subsections they share) / (area of the subsections either has) is above
   10^-0.1 = 0.794, so their magnitudes (M = log10(area) + 4.2) differ by less than 0.1, exactly (A_small / A_large >= J).
   The candidates (those passing the filter, with P > 0) are decided in order: P highest first;
   at equal P, total jump R lowest first, in cells sqrt(2) x MAPPING_TOL_KM wide (0.212 km: two mapping errors of
   0.15 km make R uncertain by about that much); at equal P and R cell, the most central first (its neighbours in that
   tie group, then its summed J to them, then a hash of its subsections). A rupture is kept unless one decided before it
   and kept is its neighbour; it is then pruned, and its stand-in is the most similar kept neighbour (lowest id among
   equals). A family is a kept rupture and the ruptures pruned to it.
   The neighbour search is the exact one of the first Jaccard thinning (2026-12-10 to 12-11, which went by lowest R
   first), run on blocks of whole tie groups; the result does not depend on the block size. Checked against brute force
   (every pair, plain greedy) on the Wellington ruptures of the 70 km build: the same kept set, stand-ins and J, with 1,
   33 and 45 blocks and both settings of the retired --zero-p (P = 0 left out, or taken last).
3. The sampling (--runs K; 2026-12-16, the user's choice; the notebook's SAMPLE_RUNS): after 2, each kept rupture, and with it its
   family, is kept again with chance pi = 1 - (1 - P)^K, P its own (the most probable of its family; capped at 1, since
   the parameter nodes' weighted mean can exceed 1 by a rounding unit): the chance that a rupture like it occurs at least
   once in K independent runs of the probability model. Its uniform draw u comes from a hash of its subsection set and
   --seed, so row order and the rest of the build play no part, and a rupture has the same draw in any build that has
   it; kept where u < pi. A family with P above a few / K is nearly always kept, a less probable one about K x P of the
   time: the kept set thins the improbable families in proportion to P instead of keeping every one (2) or none (the
   count cut). The family's P is its most probable member's, not the sum of its members': near-copies overlap (often
   one is a prefix of another), so the chance that one of them happens is the largest P, as Build's P of a rupture is
   the largest over the paths that build it; a sum would grow with the number of near-copies, a combinatorial count.
   Each kept rupture's Horvitz-Thompson weight 1 / pi (thinning.npz weight) makes a sum over the kept set, weighted,
   an unbiased estimate of the same sum over the families of 2.
The ruptures_all.bin keeps every rupture. Retired, their runs checked with the code of their own commit: the count cut
(the N = round(sum of P) most probable; 2026-12-14 to 12-16, last in commit f42d480; under the conserved P it kept
9,052 at 70 km, 2 above M8, too severe), the jump-distance thinning (P = exp(-R / 3 km), 12-11 to 12-14) and
relative_p.py (12-14). Retired options (2026-12-16): --method (--runs K samples; without it, 2 alone) and --zero-p (P = 0
is always left out: under the sampling its chance is 0). A build made before Build computed P (2026-12-14) has no
ruptures_all_relp.bin: rebuild it.

    python thinning.py RUN_DIR GEOM_DIR FAULT_SECTIONS [--runs K] [--seed S] [--tol MAPPING_TOL_KM]
                       [--max-jump-ratio X] [--block N]
reads RUN_DIR/ruptures_all.bin (the build) and ruptures_all_relp.bin, and writes in RUN_DIR:
    ruptures.bin        the kept ruptures, in the build's order, in the same format
    thinning.npz        kept (the kept ruptures' indices in ruptures_all.bin, ascending; row k of ruptures.bin is
                        kept[k]); method ('jaccard': 2 alone; 'sample': 2 and 3); source ('build'), P_sum (over the ruptures passing the filter), max_jump_ratio
                        (0: none), n_over_ratio; the Jaccard thinning (both methods): pruned, stand_in and J (to the
                        stand-in) per pruned candidate, order (when each candidate was decided; -1 for the rest),
                        cell_m, j_edge, zero_p ('exclude'); 'sample': greedy_kept (the Jaccard thinning's kept rows, ascending;
                        kept is a subset, and a pruned rupture's stand-in is one of these), pi and u (each greedy_kept
                        row's chance and uniform draw), weight (1 / pi per kept row), runs (K), seed, expected (sum of pi)
    (the count cut's, retired 2026-12-16: N, P_cut, log10_P_cut)
    scalars_all.npz     per rupture of ruptures_all.bin: R_m (total jump, metres, integer), M, length_km (on-fault
                        trace length), n_faults
    thinning.log        the summary
Memory: about 9 GB for 20 million ruptures.
"""
import argparse, math, os, sys, time
import numpy as np
import numba as nb
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_areas import section_areas


# ---- reading ----
def read_bin(path):
    buf = np.fromfile(path, dtype=np.int16); buf.byteswap(inplace=True)   # big-endian on disk
    return buf


@nb.njit(cache=True)
def offsets(buf):
    """so (n + 1): rupture r is at buf[so[r] + r] (its length, then its subsections in order of travel)."""
    n = 0; k = 0
    while k < len(buf):
        n += 1; k += 1 + buf[k]
    so = np.empty(n + 1, np.int64); k = 0
    for i in range(n):
        so[i] = k - i; k += 1 + buf[k]
    so[n] = len(buf) - n
    return so


@nb.njit(cache=True)
def parse(buf):
    """so and S (each rupture's subsections, sorted), for scripts that want the subsection sets."""
    so = offsets(buf); n = len(so) - 1
    S = np.empty(len(buf) - n, np.int16)
    for i in range(n):
        a = so[i]; L = so[i + 1] - a; b0 = a + i + 1
        for t in range(L): S[a + t] = buf[b0 + t]
        S[a:a + L].sort()
    return so, S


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


def gather(buf, so, q):
    """The .bin values of ruptures q, in order."""
    tot = 0
    for x in q: tot += 1 + so[x + 1] - so[x]
    out = np.empty(tot, np.int16); k = 0
    for x in q:
        a = so[x] + x; L = 1 + so[x + 1] - so[x]
        out[k:k + L] = buf[a:a + L]; k += L
    return out


def prob_name(run):
    """Which probability Build computed (settings.json's PROBABILITY knob; 'relative' before 2026-12-15)."""
    import json
    try:
        k = json.load(open(os.path.join(run, 'settings.json')))['knobs']
    except (OSError, KeyError, ValueError):
        return 'relative'
    return k.get('PROBABILITY') or 'relative'


def read_relp(run):
    """Each rupture's P (linear), as Build wrote it (ruptures_all_relp.bin): relative, conserved or empirical (prob_name)."""
    f = os.path.join(run, 'ruptures_all_relp.bin')
    if not os.path.exists(f):
        raise SystemExit(f'{f} not found: Build writes it for CONNECTION bestpair since 2026-12-14; rebuild the run '
                         '(another CONNECTION has no relative P, and no thinning)')
    return np.fromfile(f, dtype='>f8').astype(np.float64), 'build'


def ratio_ok(R_m, length_km, ratio):
    """The ruptures that pass the jump-to-length filter: total jump (metres) at most ratio x on-fault length; all if no ratio."""
    if not ratio:
        return np.ones(len(R_m), bool)
    return R_m <= ratio * length_km * 1000.0


# ---- the Jaccard thinning (2026-12-15: ordered by P; 2026-12-10 to 12-11, by total jump) ----
MAG_BIN = 0.1                    # one NZSHM22 magnitude bin: neighbours are within it, exactly
J_EDGE = 10 ** -MAG_BIN          # 0.794: J above this
SLACK = 1e-9                     # the filters run a hair looser than the edge (lossless); the exact test decides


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


# the exact neighbour search (unchanged from 2026-12-10)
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


@nb.njit(cache=True)
def group_centrality(gidm, off, nbr, nbJ, loc):
    """Each block member's neighbours within its own tie group: their count, and their summed J x 1e6 (rounded per pair,
    as cell_csr)."""
    m = len(off) - 1; cnt = np.zeros(m, np.int64); tj = np.zeros(m, np.int64)
    for a in range(m):
        for e in range(off[a], off[a + 1]):
            b = loc[nbr[e]]
            if gidm[b] == gidm[a]:
                cnt[a] += 1; tj[a] += np.int64(np.rint(nbJ[e] * 1e6))
    return cnt, tj


def thin_jaccard(so, S, P, Rm, area, cell_m, cand, block=250_000, log=print):
    """The candidates (cand) in order: P highest first; then total jump, lowest R cell first; then the most central in
    their tie group (equal P and R cell: neighbours in the group, summed J to them), then a hash of the subsections. A
    candidate is kept unless one decided before it and kept is its neighbour (area-weighted J above J_EDGE). Exact for any block:
    blocks are runs of whole tie groups, every neighbour pair within a block is found, and each member is probed against
    every rupture kept in earlier blocks. Returns kept flags, the stand-in and its J (-1 where kept or not a
    candidate), and the position at which each candidate was decided (-1: not a candidate)."""
    n = len(so) - 1; nsub = int(S.max()) + 1
    tauf = J_EDGE * (1 - SLACK)
    w = area; Aw = rupture_weights(so, S, w)
    freq = sub_freq(S, nsub); rank = np.empty(nsub, np.int64); rank[np.argsort(freq, kind='stable')] = np.arange(nsub)
    wtok = np.empty(nsub); wtok[rank] = w[:nsub]
    rq = Rm // cell_m; hp = hashes(so, S)
    idx = np.flatnonzero(cand)
    order = idx[np.lexsort((rq[idx], -P[idx]))]
    Po, Ro = P[order], rq[order]
    newg = np.ones(len(order), bool); newg[1:] = (Po[1:] != Po[:-1]) | (Ro[1:] != Ro[:-1])
    gid = np.full(n, -1, np.int64); gid[order] = np.cumsum(newg) - 1
    pos = np.full(n, -1, np.int64)
    cuts = [0]
    for g0 in np.flatnonzero(newg)[1:]:
        if g0 - cuts[-1] >= block: cuts.append(int(g0))
    cuts.append(len(order))
    nth = nb.get_num_threads(); Lmax = int(np.diff(so).max())
    CC = np.zeros((nth, n), np.int8); TCH = np.empty((nth, n), np.int32); BUF = np.empty((nth, Lmax), np.int64); SUF = np.empty((nth, Lmax))
    alive = np.zeros(n, np.bool_); rep = -np.ones(n, np.int64); repJ = -np.ones(n)
    segs = []
    log(f'{len(order):,} candidates in {int(newg.sum()):,} tie groups (equal P and R cell of {cell_m} m), '
        f'{len(cuts) - 1} blocks; J edge {J_EDGE:.4f} (area-weighted); {nth} threads')
    t1 = time.time(); per = 8.0; nchunk = 64 * nth; loc = np.full(n, -1, np.int64)
    for bi in range(len(cuts) - 1):
        mem = order[cuts[bi]:cuts[bi + 1]].astype(np.int64); m = len(mem)
        # 1. neighbour pairs within the block, each found once
        st, tk, ey, eA, es = make_segment(*build_entries(mem, so, S, rank, wtok, tauf, Aw, nth), nsub)
        while True:
            cap = int(per * (m / nchunk) * 2) + 4096
            outj = np.empty(cap * nchunk, np.int64); outJ = np.empty(cap * nchunk); used = np.zeros(nchunk, np.int64); ncand = np.zeros(nchunk, np.int64)
            cell_pairs(mem, so, S, w, rank, wtok, tauf, Aw, st, ey, eA, es, CC, TCH, BUF, SUF, nchunk, cap, outj, outJ, used, ncand)
            if (used >= 0).all(): break
            per *= 4                                             # a chunk overflowed: more room, redo the block
        loc[mem] = np.arange(m)
        npairs, cnt, tj, off, nbr, nbJ = cell_csr(outj, outJ, used, cap, len(so), loc, m)
        per = max(8.0, 3.0 * npairs / max(m, 1))
        gcnt, gtj = group_centrality(gid[mem], off, nbr, nbJ, loc)
        ordi = np.lexsort((hp[mem], -gtj, -gcnt, gid[mem]))     # tie groups in order; in each, the most central first
        pos[mem[ordi]] = cuts[bi] + np.arange(m)               # the order the ruptures are decided in
        # 2. against the ruptures kept in earlier blocks
        pby = -np.ones(m, np.int64); pbJ = -np.ones(m); kc = np.zeros(m, np.int64)
        for sg in segs: kept_probe(mem, so, S, w, rank, wtok, tauf, Aw, sg[0], sg[2], sg[3], sg[4], CC, TCH, BUF, SUF, pby, pbJ, kc)
        resolve(ordi, mem, off, nbr, nbJ, pby, pbJ, alive, rep, repJ)
        kept = mem[alive[mem]]
        if len(kept):
            segs.append(make_segment(*build_entries(kept, so, S, rank, wtok, tauf, Aw, nth), nsub))
            while len(segs) >= 2 and len(segs[-1][1]) * 2 >= len(segs[-2][1]):     # merge similar-sized segments
                b2 = segs.pop(); a2 = segs.pop(); segs.append(make_segment(*(np.concatenate([a2[i], b2[i]]) for i in (1, 2, 3, 4)), nsub))
        loc[mem] = -1
        if bi % 10 == 0 or bi == len(cuts) - 2:
            log(f'  block {bi + 1}/{len(cuts) - 1} (P {P[mem[0]]:.3g} to {P[mem[-1]]:.3g}): {m:,} ruptures, {len(kept):,} kept; '
                f'total kept {alive.sum():,}; {time.time() - t1:.0f} s')
    pr = np.flatnonzero(cand & ~alive)
    assert (rep[pr] >= 0).all() and alive[rep[pr]].all() and (pos[rep[pr]] < pos[pr]).all()
    return alive, rep, repJ, pos


def jaccard_fields(a, buf, so, P, R, M, ok, area, src, log):
    """The Jaccard thinning of main(): thinning.npz's fields, and S (each rupture's subsections, sorted)."""
    cell_m = int(round(math.sqrt(2) * a.tol * 1000))
    so2, S = parse(buf)
    assert np.array_equal(so2, so)
    Aw = rupture_weights(so, S, area)
    assert np.abs(np.log10(Aw) + 4.2 - M).max() < 1e-9, 'subsection areas do not reproduce M'
    cand = ok & (P > 0)
    log(f'Jaccard thinning by {dict(relative="the relative Coulomb", conserved="the conserved", empirical="the empirical").get(prob_name(a.run), prob_name(a.run))} P ({src}): '
        f'candidates {int(cand.sum()):,} (P = 0: {int((ok & (P == 0)).sum()):,} left out)')
    alive, rep, repJ, pos = thin_jaccard(so, S, P, R, area, cell_m, cand, a.block, log)
    q = np.flatnonzero(alive); pr = np.flatnonzero(cand & ~alive)
    fam = np.bincount(rep[pr], minlength=len(alive))[q] + 1
    log(f'kept {len(q):,} of {int(cand.sum()):,} candidates; stand-in J median {np.median(repJ[pr]) if len(pr) else 1:.3f}, '
        f'min {repJ[pr].min() if len(pr) else 1:.3f}; family size median {np.median(fam):.0f}, mean {fam.mean():.1f}, max {fam.max():,}; '
        f'kept P: median {np.median(P[q]):.3g}, min {P[q].min():.3g}; with P = 0 {int((P[q] == 0).sum()):,}; '
        f'with R = 0 {int((R[q] == 0).sum()):,} of {int((R == 0).sum()):,}')
    return dict(kept=q.astype(np.int32), pruned=pr.astype(np.int32), stand_in=rep[pr].astype(np.int32),
                J=repJ[pr].astype(np.float32), order=pos.astype(np.int32), source=src, cell_m=cell_m, j_edge=J_EDGE,
                zero_p='exclude', P_sum=math.fsum(P[ok].tolist()), max_jump_ratio=a.max_jump_ratio,
                n_over_ratio=int((~ok).sum())), S


def jaccard_main(a, buf, so, P, R, M, ok, area, src, log):
    """The Jaccard thinning alone (no --runs): writes thinning.npz, returns the kept rows (ascending)."""
    f, _ = jaccard_fields(a, buf, so, P, R, M, ok, area, src, log)
    np.savez(os.path.join(a.run, 'thinning.npz'), method='jaccard', **f)
    return f['kept'].astype(np.int64)


# ---- the sampling (2026-12-16): the Jaccard families sampled by P, as K runs of the probability model ----
MIX1, MIX2 = np.uint64(0xbf58476d1ce4e5b9), np.uint64(0x94d049bb133111eb)
GOLDEN = np.uint64(0x9e3779b97f4a7c15)


@nb.njit(cache=True)
def mix64(x):
    """splitmix64's finaliser: a bijection of 64-bit words that spreads every input bit over the output."""
    x = (x ^ (x >> np.uint64(30))) * MIX1
    x = (x ^ (x >> np.uint64(27))) * MIX2
    return x ^ (x >> np.uint64(31))


@nb.njit(cache=True)
def draws(so, S, rows, seed):
    """Each row's uniform draw in [0, 1): the top 53 bits of mix64(h ^ mix64(seed + GOLDEN)), h the hash of its sorted
    subsections that hashes() takes before its last shift (FNV-1a, with x ^= x >> 29 at each step). It depends only on
    the rupture's subsections and the seed."""
    out = np.empty(len(rows)); s = mix64(np.uint64(seed) + GOLDEN)
    for i in range(len(rows)):
        x = rows[i]; h = np.uint64(1469598103934665603)
        for k in range(so[x], so[x + 1]):
            h = (h ^ np.uint64(S[k] + 1)) * np.uint64(1099511628211)
            h ^= h >> np.uint64(29)
        out[i] = np.float64(mix64(h ^ s) >> np.uint64(11)) * (1.0 / 9007199254740992.0)
    return out


def run_chance(P, K):
    """1 - (1 - P)^K, P capped at 1: the chance of occurring at least once in K independent runs."""
    with np.errstate(divide='ignore'):
        return -np.expm1(K * np.log1p(-np.minimum(P, 1.0)))


def jump_brackets(R, rows, of=None):
    """Rows per 10 km of total jump (R in metres; 0 on its own), as text; with of, 'x of y'."""
    top = int(math.ceil(max(R.max(), 1) / 10000.0)) * 10
    out = []
    for lo in [None] + list(range(0, top, 10)):
        sel = (lambda r: r == 0) if lo is None else (lambda r, lo=lo: (r > lo * 1000) & (r <= (lo + 10) * 1000))
        n = int(sel(R[rows]).sum())
        out.append(f'{"0" if lo is None else f"{lo}-{lo + 10}"}: {n:,}' + (f' of {int(sel(R[of]).sum()):,}' if of is not None else ''))
    return ', '.join(out)


def sample_main(a, buf, so, P, R, M, ok, area, src, log):
    """--runs K: the Jaccard thinning, then each kept rupture (its family with it) kept again with chance
    1 - (1 - P)^K; writes thinning.npz, returns the kept rows (ascending)."""
    f, S = jaccard_fields(a, buf, so, P, R, M, ok, area, src, log)
    g = f.pop('kept').astype(np.int64)
    pi = run_chance(P[g], a.runs)
    u = draws(so, S, g, a.seed)
    take = u < pi
    q = g[take]
    fam = np.bincount(np.searchsorted(g, f['stand_in']), minlength=len(g)) + 1        # family sizes, in g's order
    sd = math.sqrt(float((pi * (1 - pi)).sum()))
    ht = float((P[q] / pi[take]).sum())
    np.savez(os.path.join(a.run, 'thinning.npz'), method='sample', kept=q.astype(np.int32), greedy_kept=g.astype(np.int32),
             pi=pi, u=u, weight=1.0 / pi[take], runs=a.runs, seed=a.seed, expected=float(pi.sum()), **f)
    log(f'sampling the {len(g):,} kept ruptures (each with its family) as {a.runs} runs of the probability model: each kept '
        f'again with chance 1 - (1 - P)^{a.runs} (P capped at 1), by a uniform draw from a hash of its subsections (seed {a.seed}): '
        f'expected {pi.sum():,.0f} (sd {sd:.0f}), kept {len(q):,}; chance above 0.99 for {int((pi > 0.99).sum()):,}, '
        f'below 0.01 for {int((pi < 0.01).sum()):,}; kept P median {np.median(P[q]):.3g}, min {P[q].min():.3g}; the kept '
        f'families hold {int(fam[take].sum()):,} of the {int(fam.sum()):,} candidates; Horvitz-Thompson estimate of the '
        f'families\' summed P from the kept set {ht:,.1f} (actual {float(P[g].sum()):,.1f})')
    log(f'kept per 10 km of total jump: {jump_brackets(R, q, g)} (of the Jaccard thinning\'s)')
    return q


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('run'); ap.add_argument('geom'); ap.add_argument('fault_sections')
    ap.add_argument('--runs', type=int, default=None,
                    help='K: after the Jaccard thinning, each family kept with chance 1 - (1 - P)^K, the chance that it occurs '
                         'at least once in K runs of the probability model (default: none, every family kept)')
    ap.add_argument('--seed', type=int, default=0, help='with --runs: the seed of the draws (default 0)')
    ap.add_argument('--tol', type=float, default=0.15, help='MAPPING_TOL_KM: junctions (a junction jump counts 0)')
    ap.add_argument('--max-jump-ratio', type=float, default=0.0,
                    help='leave out ruptures whose total jump exceeds this times their on-fault length (0: none)')
    ap.add_argument('--block', type=int, default=250_000, help='ruptures per block (speed and memory only)')
    a = ap.parse_args()
    if a.runs is not None and a.runs < 1:
        raise SystemExit(f'--runs {a.runs}: K must be at least 1 (leave it out to keep every family)')
    lines = []
    def log(s):
        print(s, flush=True); lines.append(s)
    t0 = time.time()
    buf = read_bin(os.path.join(a.run, 'ruptures_all.bin')); so = offsets(buf)
    R, M, Lt, nf, area = scalars(buf, so, a.geom, a.fault_sections, a.tol)
    np.savez(os.path.join(a.run, 'scalars_all.npz'), R_m=R.astype(np.int32), M=M, length_km=Lt, n_faults=nf.astype(np.int16))
    log(f'R and M for {len(R):,} ruptures in {time.time() - t0:.0f} s')
    n = len(R)
    P, src = read_relp(a.run)
    if len(P) != n:
        raise SystemExit(f'the relative P ({src}) has {len(P):,} ruptures, ruptures_all.bin {n:,}')
    ok = ratio_ok(R, Lt, a.max_jump_ratio)
    if a.max_jump_ratio:
        log(f'total jump at most {a.max_jump_ratio:g} x on-fault length: {int((~ok).sum()):,} of {n:,} ruptures left out '
            f'(sum of their P {math.fsum(P[~ok].tolist()):,.2f})')
    q = (sample_main if a.runs else jaccard_main)(a, buf, so, P, R, M, ok, area, src, log)
    out = gather(buf, so, q); out.byteswap(inplace=True); out.tofile(os.path.join(a.run, 'ruptures.bin'))
    log(f'kept {len(q):,} of {n:,} ruptures ({len(q) / n:.2%}) in {time.time() - t0:.0f} s')
    log(f'kept per 10 km of total jump: {jump_brackets(R, q, np.flatnonzero(ok))} (of the ruptures passing the filter)')
    bins = np.floor(M * 10 + 1e-9) / 10
    log('ruptures per magnitude: ' + ', '.join(f'M{lo:.0f}-{lo + 1:.0f} {((bins >= lo) & (bins < lo + 1))[q].sum():,} of '
                                               f'{((bins >= lo) & (bins < lo + 1)).sum():,}' for lo in range(5, 9)))
    open(os.path.join(a.run, 'thinning.log'), 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
