"""The thinning by cost (2026-12-18, the user's choice; the notebook's COST_CUT): a Build rupture set cut to the ruptures
whose probability no near-copy carries, P x (1 - J_nn) > x.

Each rupture's P is the probability Build computes in its walk (ruptures_all_relp.bin; the notebook's PROBABILITY). J is
the area-weighted Jaccard similarity of two ruptures (the area of the subsections they share over the area of those
either has), and a rupture's J_nn its largest J to any other rupture of the build that passes the jump-to-length filter,
kept or not. P (1 - J_nn) is what leaving the rupture out costs: the probability it holds, times how far it is from the
most similar rupture left to stand for it (the deletion cost of scenario reduction). The product does not depend on
the scale of P, and taking it on log scales ranks ruptures the same way.

1. The jump-to-length filter (--max-jump-ratio X, the notebook's MAX_JUMP_TO_LENGTH, 1 by default): a rupture whose
   total jump R is more than X times its on-fault length is left out, as a candidate and as a neighbour.
2. The cut (--cut x): a rupture that passes the filter is kept when P > x and no other rupture that passes it has
   J >= t = 1 - x / P. Each rupture is decided on its own P and the build's geometry: there is no order and no tie
   to break, and the kept set is the same whatever order the build wrote. A rupture is cut for having a near-copy
   whether or not that near-copy is kept, so a family of near-copies can lose every member; thinning.log says how
   much P that leaves without a kept rupture within J >= t.
The search is exact (an exact similarity join): any j with J(i, j) >= t has an area within [t A_i, A_i / t] and holds at
least one subsection of any set T of i's subsections with area(T) > (1 - t) A_i (otherwise j misses more than (1 - t) A_i
of i); so the candidates are the area window of the posting lists of such a T, i's subsections with the shortest windows
first, each checked exactly, and the query stops at the first j that reaches t. Checked against the exact nearest
neighbours of 6,400 sampled ruptures of the 70 km build (2026-12-17: the same membership at x = 1e-8 to 1e-5), and the
checkup recomputes J_nn by brute force for a sample.

    python cost_cut.py RUN_DIR GEOM_DIR FAULT_SECTIONS --cut X [--tol MAPPING_TOL_KM] [--max-jump-ratio X]
reads RUN_DIR/ruptures_all.bin (the build) and ruptures_all_relp.bin, and writes in RUN_DIR:
    ruptures.bin        the kept ruptures, in the build's order, in the same format (the final set)
    thinning.npz        kept (the kept ruptures' indices in ruptures_all.bin, ascending; row k of ruptures.bin is
                        kept[k]); method ('cost_cut'), cut (x), source ('build'), P_sum (over the ruptures passing the
                        filter), P_kept, max_jump_ratio (0: none), n_over_ratio, n_low (passing the filter, P <= x);
                        near (the rows with P > x cut for a near-copy, ascending) and orphan (per row of near: no kept
                        rupture has J >= t with it)
    scalars_all.npz     per rupture of ruptures_all.bin: R_m (total jump, metres, integer), M, length_km, n_faults
    thinning.log        the summary
Memory: 12.7 GB at its peak for the 30.5 million ruptures of the 75 km build (about 415 bytes per rupture); about 2 minutes
there on 7 threads.
"""
import argparse, json, math, os, sys, time
import numpy as np
import numba as nb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from thinning import read_bin, offsets, parse, scalars, gather, prob_name, read_relp, ratio_ok, rupture_weights, jump_brackets


@nb.njit(cache=True)
def postings(so, S, rows, nsub):
    """CSR by subsection of positions in rows (rows sorted by area, so each list is sorted by area)."""
    cnt = np.zeros(nsub + 1, np.int64)
    for r in range(len(rows)):
        x = rows[r]
        for k in range(so[x], so[x + 1]): cnt[S[k] + 1] += 1
    ptr = np.cumsum(cnt)
    idx = np.empty(ptr[-1], np.int32); fill = ptr[:-1].copy()
    for r in range(len(rows)):
        x = rows[r]
        for k in range(so[x], so[x + 1]):
            s = S[k]; idx[fill[s]] = r; fill[s] += 1
    return ptr, idx


@nb.njit(cache=True)
def lower(idx, a, b, Asort, v):
    while a < b:
        m = (a + b) // 2
        if Asort[idx[m]] < v: a = m + 1
        else: b = m
    return a


@nb.njit(cache=True)
def upper(idx, a, b, Asort, v):
    while a < b:
        m = (a + b) // 2
        if Asort[idx[m]] <= v: a = m + 1
        else: b = m
    return a


@nb.njit(parallel=True, cache=True)
def exists(tx, tA, tself, tt, so, S, A, Asort, rows, ptr, idx, nsub, nth):
    """For target ruptures tx (areas tA; tself their position in rows, -1 if not there) and thresholds tt: whether any
    other rupture of rows has J >= t (stopping at the first), and how many candidates were checked. Each target's
    subsections are taken by the length of their area windows, shortest first, each window scanned outward from the
    target's own area, until those taken hold more than (1 - t) of its area."""
    n = len(rows)
    hit = np.zeros(len(tx), np.bool_); ncand = np.zeros(len(tx), np.int64)
    for th in nb.prange(nth):
        mark = np.zeros(nsub, np.bool_); seen = np.zeros(n, np.int32)
        L = np.empty(4096, np.int64); lo = np.empty(4096, np.int64); hi = np.empty(4096, np.int64)
        mid = np.empty(4096, np.int64); ss = np.empty(4096, np.int64)
        for q in range(th, len(tx), nth):
            x = tx[q]; Ai = tA[q]; t = tt[q]; ri = tself[q]; stamp = q + 1
            m = so[x + 1] - so[x]
            for k in range(m):
                s = S[so[x] + k]; ss[k] = s; mark[s] = True
                a = lower(idx, ptr[s], ptr[s + 1], Asort, t * Ai); b = upper(idx, ptr[s], ptr[s + 1], Asort, Ai / t)
                lo[k] = a; hi[k] = b; L[k] = b - a; mid[k] = lower(idx, a, b, Asort, Ai)
            order = np.argsort(L[:m])
            need = (1.0 - t) * Ai; got = 0.0; nc = 0; found = False
            for oi in range(m):
                k = order[oi]
                dn = mid[k] - 1; up = mid[k]
                while (dn >= lo[k] or up < hi[k]) and not found:
                    for side in range(2):
                        if side == 0:
                            if up >= hi[k]: continue
                            p = up; up += 1
                        else:
                            if dn < lo[k]: continue
                            p = dn; dn -= 1
                        r = idx[p]
                        if r == ri or seen[r] == stamp:
                            continue
                        seen[r] = stamp; nc += 1
                        y = rows[r]; I = 0.0
                        for kk in range(so[y], so[y + 1]):
                            if mark[S[kk]]: I += A[S[kk]]
                        if I / (Ai + Asort[r] - I) >= t:
                            found = True
                            break
                if found:
                    break
                got += A[ss[k]]
                if got > need:
                    break
            for k in range(m): mark[ss[k]] = False
            hit[q] = found; ncand[q] = nc
    return hit, ncand


def query(tx, tt, tself, Aw, so, S, A, rows, nsub, nth, log, what, chunk=500_000):
    """exists() against the ruptures rows (any order), in chunks of targets by descending t (the slow ones first)."""
    o = np.argsort(Aw[rows], kind='stable'); rs = rows[o]; Asort = Aw[rs]
    ptr, idx = postings(so, S, rs, nsub)
    pos = None
    if tself is not None:                     # the targets are in rows: their positions in the area order
        rank = np.empty(len(rows), np.int64); rank[o] = np.arange(len(rows)); pos = rank[tself]
    hit = np.empty(len(tx), bool); t1 = time.time()
    oq = np.argsort(-tt, kind='stable')
    for c0 in range(0, len(oq), chunk):
        sl = oq[c0:c0 + chunk]
        h, nc = exists(tx[sl], Aw[tx[sl]], pos[sl] if pos is not None else np.full(len(sl), -1, np.int64), tt[sl],
                       so, S, A, Asort, rs, ptr, idx, nsub, nth)
        hit[sl] = h
        log(f'  {what}: {min(c0 + chunk, len(oq)):,} of {len(oq):,} queried (t down to {tt[sl].min():.4f}); candidates '
            f'checked median {int(np.median(nc))}, largest {nc.max():,}; {time.time() - t1:.0f} s')
    return hit


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('run'); ap.add_argument('geom'); ap.add_argument('fault_sections')
    ap.add_argument('--cut', type=float, required=True, help='keep ruptures with P x (1 - J_nn) above this (COST_CUT)')
    ap.add_argument('--tol', type=float, default=0.15, help='MAPPING_TOL_KM: junctions (a junction jump counts 0)')
    ap.add_argument('--max-jump-ratio', type=float, default=0.0,
                    help='leave out ruptures whose total jump exceeds this times their on-fault length (0: none)')
    a = ap.parse_args()
    if not a.cut > 0:
        raise SystemExit('--cut must be above 0')
    lines = []
    def log(s):
        print(s, flush=True); lines.append(s)
    t0 = time.time(); x = a.cut; nth = nb.get_num_threads()
    buf = read_bin(os.path.join(a.run, 'ruptures_all.bin')); so = offsets(buf)
    R, M, Lt, nf, A = scalars(buf, so, a.geom, a.fault_sections, a.tol)
    np.savez(os.path.join(a.run, 'scalars_all.npz'), R_m=R.astype(np.int32), M=M, length_km=Lt, n_faults=nf.astype(np.int16))
    log(f'R and M for {len(R):,} ruptures in {time.time() - t0:.0f} s')
    n = len(R)
    P, src = read_relp(a.run)
    if len(P) != n:
        raise SystemExit(f'the P ({src}) has {len(P):,} ruptures, ruptures_all.bin {n:,}')
    so2, S = parse(buf); assert np.array_equal(so2, so); del buf, so2       # the build is read again for ruptures.bin
    ok = ratio_ok(R, Lt, a.max_jump_ratio)
    if a.max_jump_ratio:
        log(f'total jump at most {a.max_jump_ratio:g} x on-fault length: {int((~ok).sum()):,} of {n:,} ruptures left out '
            f'(sum of their P {math.fsum(P[~ok].tolist()):,.2f})')
    nsub = len(json.load(open(a.fault_sections))['features'])
    Aw = rupture_weights(so, S, A)
    assert np.abs(np.log10(Aw) + 4.2 - M).max() < 1e-9, 'subsection areas do not reproduce M'
    g = np.flatnonzero(ok)
    rows = g[P[g] > x]
    log(f'cost cut by {dict(relative="the relative Coulomb", conserved="the conserved", empirical="the empirical").get(prob_name(a.run), prob_name(a.run))} '
        f'P ({src}): P x (1 - J_nn) > {x:g}; {len(g):,} ruptures pass the filter, {len(rows):,} with P > {x:g} '
        f'({len(g) - len(rows):,} with P <= {x:g} cut, sum of their P {math.fsum(P[g][P[g] <= x].tolist()):,.2f}); {nth} threads')
    hit = query(rows, 1.0 - x / P[rows], np.searchsorted(g, rows), Aw, so, S, A, g, nsub, nth, log, 'near-copies')
    kept, near = rows[~hit], rows[hit]
    # how much of the P cut for a near-copy has no kept rupture within J >= t
    orphan = ~query(near, 1.0 - x / P[near], None, Aw, so, S, A, kept, nsub, nth, log, 'kept near-copies') if len(near) and len(kept) \
        else np.ones(len(near), bool)
    Ps, Pk = math.fsum(P[g].tolist()), math.fsum(P[kept].tolist())
    log(f'kept {len(kept):,} of {len(g):,} ({len(kept) / len(g):.2%}); P kept {Pk:,.2f} of {Ps:,.2f} ({Pk / Ps:.2%}); cut for a '
        f'near-copy {len(near):,} (sum of their P {math.fsum(P[near].tolist()):,.2f}), of which {int(orphan.sum()):,} have no kept '
        f'rupture within J >= t (sum of their P {math.fsum(P[near[orphan]].tolist()):,.2f}, the largest {P[near[orphan]].max() if orphan.any() else 0:.3g})')
    np.savez(os.path.join(a.run, 'thinning.npz'), method='cost_cut', kept=kept.astype(np.int32), cut=x, source=src,
             P_sum=Ps, P_kept=Pk, max_jump_ratio=a.max_jump_ratio, n_over_ratio=int((~ok).sum()),
             n_low=int(len(g) - len(rows)), near=near.astype(np.int32), orphan=orphan)
    del S
    buf = read_bin(os.path.join(a.run, 'ruptures_all.bin'))
    out = gather(buf, so, kept); out.byteswap(inplace=True); out.tofile(os.path.join(a.run, 'ruptures.bin'))
    del buf, out
    log(f'kept per 10 km of total jump: {jump_brackets(R, kept, g)} (of the ruptures passing the filter)')
    bins = np.floor(M * 10 + 1e-9) / 10
    log('ruptures per magnitude: ' + ', '.join(f'M{lo:.0f}-{lo + 1:.0f} {((bins >= lo) & (bins < lo + 1))[kept].sum():,} of '
                                               f'{((bins >= lo) & (bins < lo + 1)).sum():,}' for lo in range(5, 9))
        + f'; M >= 8 {int((M[kept] >= 8).sum()):,}')
    log(f'done in {time.time() - t0:.0f} s')
    open(os.path.join(a.run, 'thinning.log'), 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
