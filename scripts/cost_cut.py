"""The thinning by cost (2026-12-18, the user's choice; the notebook's MAX_DROP_COST): a Build rupture set thinned greedily,
the most probable rupture first, each one left out when a rupture kept before it can stand for it at a cost of at most x.

Each rupture's P is the probability Build computes in its walk (ruptures_all_relp.bin; the notebook's PROBABILITY). J is
the area-weighted Jaccard similarity of two ruptures (the area of the subsections they share over the area of those
either has); 1 - J is a distance (the Marczewski-Steinhaus metric). Leaving a rupture out, with another to stand for it,
costs P (1 - J): the probability it holds, times how far the other is from it (the deletion cost of scenario reduction).

1. The jump-to-length filter (--max-jump-ratio X, 0 by default: none; the notebook's MAX_JUMP_TO_LENGTH, 1: 2026-12-14
   to 12-18 morning and from 12-18 evening to 12-19 evening; retired then, None: B&W's ruptures give a fixed ratio no support): a rupture whose total jump R is more than X times
   its on-fault length L (R_m > X * length_km * 1000) is left out before the thinning, as a candidate and as a stand-in.
   It stops a short rupture reaching a distant fault by one long jump. The build's set, ruptures_all.bin, keeps it.
1b. The jump-to-length penalty h(x) (--jump-to-length FIT_JSON; the notebook's JUMP_TO_LENGTH_PENALTY, from 2026-12-19,
   the user's choice, in place of the filter): each rupture's P times h(x), x = R / L its total jump over its on-fault
   length, h fitted to Biasi & Wesnousky's (2016) ruptures (calibration/jump_to_length.py, which writes FIT_JSON): 1 up
   to the median ratio, then falling (0.015 strike-slip, 0.11 dip-slip at x = 1), blended in logs by the rupture's mean
   strike-slip share (thinning.ss_share, settings.json's STRIKE_SLIP_SHARE: |cos| / (|cos| + |sin|) of the rake from
   2026-12-22, cos^2 before). From here on P means P h: the order, the floor and the costs. Build's P is unchanged.
2. The order: P, highest first; equal P by total jump R in cells of round(sqrt(2) MAPPING_TOL_KM) metres (212 m), the
   lowest first; then by a hash of the rupture's subsections. Nothing depends on the order the build wrote.
3. The thinning (--max-drop-cost x), of the ruptures that pass the filter: in that order, a rupture with P > x is kept
   unless a rupture kept before it has P (1 - J) <= x with it, that is J >= t = 1 - x / P: its edge, from the cost (0.8
   at P = 5x, 0.9 at 10x, 0.99 at 100x). A rupture with P <= x is left out: whatever stands for it, its cost is at most
   x. So x sets the edge and the floor together, and every rupture left out costs at most x. No kept rupture is within
   the edge of one kept after it.
A rupture's fate depends only on the ruptures before it in the order (as probable or more). The kept set holds every
rupture passing the filter with P (1 - J_nn) > x, J_nn its largest J to any other rupture passing it: the one-shot cost
cut (2026-12-18, the knob COST_CUT; commit d6ab777), which also left out ruptures whose near-copies it left out.

The search is exact (an exact similarity join): any j with J(i, j) >= t has an area within [t A_i, A_i / t] and holds at
least one subsection of any set T of i's subsections with area(T) > (1 - t) A_i (otherwise j misses more than (1 - t) A_i
of i); so the candidates are the area window of the posting lists of such a T, i's subsections with the shortest windows
first, each scanned outward from i's own area and checked exactly, stopping at the first j within the edge. In blocks of
--block candidates in the order: each block searched in parallel against the ruptures kept before it, then the rest of
the block decided one by one against the block's own kept ruptures. The checkup recomputes the stand-ins' J and, for a
sample of kept ruptures, the largest J to any rupture kept before them, by brute force.

    python cost_cut.py RUN_DIR GEOM_DIR FAULT_SECTIONS --max-drop-cost X [--max-jump-ratio X] [--jump-to-length FIT_JSON]
                       [--tol MAPPING_TOL_KM] [--block N]
reads RUN_DIR/ruptures_all.bin (the build) and ruptures_all_relp.bin, and writes in RUN_DIR:
    ruptures.bin        the kept ruptures, in the build's order, in the same format (the final set)
    thinning.npz        kept (the kept ruptures' indices in ruptures_all.bin, ascending; row k of ruptures.bin is
                        kept[k]); method ('greedy_cost'), cut (x), source ('build'), cell_m, P_sum (over the build;
                        with h, of P h), P_kept; jl_fit (FIT_JSON's text, '' without h), P_sum_build (Build's P summed)
                        and n_h (the ruptures with h < 1 - 1e-9); max_jump_ratio (0: none), n_over_ratio and P_over_ratio (the ruptures the filter left out,
                        and the sum of their P); n_low (passing the filter, P <= x); order (each rupture's place in the
                        order among those passing the filter with P > x, -1 for the rest); pruned (those left out,
                        ascending), stand_in (for each, the kept rupture before it found within its edge: the first found,
                        not necessarily the most similar) and J (to it)
    scalars_all.npz     per rupture of ruptures_all.bin: R_m (total jump, metres, integer), M, length_km, n_faults
    thinning.log        the summary
Memory: about 8 GB at its peak for the 30.5 million ruptures of the 75 km build; about a minute there on 7 threads, most
of it reading the build.
"""
import argparse, json, math, os, sys, time
import numpy as np
import numba as nb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from thinning import (ss_share, ss_share_form, read_bin, offsets, parse, scalars, jumps_on_traces, gather, prob_name, read_relp, ratio_ok, rupture_weights, hashes,
                      jump_brackets)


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


@nb.njit(cache=True)
def search(x, Ai, t, so, S, A, Asort, rows, ptr, idx, kflag, use_flag, mark, seen, stamp, L, lo, hi, mid, ss):
    """A rupture of rows (sorted by area; only those with kflag set, if use_flag) with J >= t to rupture x (area Ai):
    its position in rows and the J, or -1. x's subsections are taken by the length of their area windows, shortest first,
    each window scanned outward from Ai, until those taken hold more than (1 - t) Ai."""
    m = so[x + 1] - so[x]
    for k in range(m):
        s = S[so[x] + k]; ss[k] = s; mark[s] = True
        a = lower(idx, ptr[s], ptr[s + 1], Asort, t * Ai); b = upper(idx, ptr[s], ptr[s + 1], Asort, Ai / t)
        lo[k] = a; hi[k] = b; L[k] = b - a; mid[k] = lower(idx, a, b, Asort, Ai)
    order = np.argsort(L[:m])
    need = (1.0 - t) * Ai; got = 0.0; hit = -1; hJ = -1.0
    for oi in range(m):
        k = order[oi]
        dn = mid[k] - 1; up = mid[k]
        while (dn >= lo[k] or up < hi[k]) and hit < 0:
            for side in range(2):
                if side == 0:
                    if up >= hi[k]: continue
                    p = up; up += 1
                else:
                    if dn < lo[k]: continue
                    p = dn; dn -= 1
                r = idx[p]
                if seen[r] == stamp or (use_flag and not kflag[r]):
                    continue
                seen[r] = stamp
                y = rows[r]; I = 0.0
                for kk in range(so[y], so[y + 1]):
                    if mark[S[kk]]: I += A[S[kk]]
                J = I / (Ai + Asort[r] - I)
                if J >= t:
                    hit = r; hJ = J
                    break
        if hit >= 0:
            break
        got += A[ss[k]]
        if got > need:
            break
    for k in range(m): mark[ss[k]] = False
    return hit, hJ


@nb.njit(parallel=True, cache=True)
def probe(tx, tA, tt, so, S, A, Asort, rows, ptr, idx, nsub, mmax, nth):
    """Each target (rupture tx, area tA, edge tt) against every rupture of rows: a hit's position in rows and its J, or -1."""
    hr = np.full(len(tx), -1, np.int64); hJ = np.full(len(tx), -1.0)
    kflag = np.zeros(1, np.bool_)
    for th in nb.prange(nth):
        mark = np.zeros(nsub, np.bool_); seen = np.zeros(len(rows), np.int32)
        L = np.empty(mmax, np.int64); lo = np.empty(mmax, np.int64); hi = np.empty(mmax, np.int64)
        mid = np.empty(mmax, np.int64); ss = np.empty(mmax, np.int64)
        for q in range(th, len(tx), nth):
            r, J = search(tx[q], tA[q], tt[q], so, S, A, Asort, rows, ptr, idx, kflag, False, mark, seen, q + 1, L, lo, hi, mid, ss)
            hr[q] = r; hJ[q] = J
    return hr, hJ


@nb.njit(cache=True)
def resolve(sv, tA, tt, lrows, lpos, so, S, A, Asort, ptr, idx, nsub, mmax):
    """A block's ruptures left by probe (sv, in the order; lrows the same sorted by area, lpos each one's place there),
    one at a time, each against those of them kept before it."""
    n = len(sv); kflag = np.zeros(n, np.bool_)
    keep = np.zeros(n, np.bool_); rep = np.full(n, -1, np.int64); rJ = np.full(n, -1.0)
    mark = np.zeros(nsub, np.bool_); seen = np.zeros(n, np.int32)
    L = np.empty(mmax, np.int64); lo = np.empty(mmax, np.int64); hi = np.empty(mmax, np.int64)
    mid = np.empty(mmax, np.int64); ss = np.empty(mmax, np.int64)
    for i in range(n):
        r, J = search(sv[i], tA[i], tt[i], so, S, A, Asort, lrows, ptr, idx, kflag, True, mark, seen, i + 1, L, lo, hi, mid, ss)
        if r >= 0:
            rep[i] = lrows[r]; rJ[i] = J
        else:
            keep[i] = True; kflag[lpos[i]] = True
    return keep, rep, rJ


def thin(cand, x, P, Aw, so, S, A, nsub, nth, log, block=100_000):
    """The greedy over cand (in the order, all with P > x). Returns kept flags over cand, and each left-out rupture's
    stand-in (a row of the build) and J to it (-1 where kept)."""
    n = len(cand); t = 1.0 - x / P[cand]; tA = Aw[cand]
    assert (t > 0).all() and (t < 1).all()
    mmax = int(np.diff(so).max())
    keep = np.zeros(n, bool); rep = np.full(n, -1, np.int64); rJ = np.full(n, -1.0)
    krows = np.empty(0, np.int64); t0 = time.time()
    for b0 in range(0, n, block):
        b1 = min(b0 + block, n); mem = cand[b0:b1]
        if len(krows):                               # against the ruptures kept before the block
            kA = Aw[krows]; o = np.argsort(kA, kind='stable'); rows = krows[o]; Asort = kA[o]
            ptr, idx = postings(so, S, rows, nsub)
            hr, hJ = probe(mem, tA[b0:b1], t[b0:b1], so, S, A, Asort, rows, ptr, idx, nsub, mmax, nth)
            hit = hr >= 0
            rep[b0:b1][hit] = rows[hr[hit]]; rJ[b0:b1][hit] = hJ[hit]
        else:
            hit = np.zeros(b1 - b0, bool)
        si = np.flatnonzero(~hit)                    # the rest, in the order, against the block's own kept ruptures
        sv = mem[si]
        lo_ = np.argsort(Aw[sv], kind='stable'); lrows = sv[lo_]
        lpos = np.empty(len(sv), np.int64); lpos[lo_] = np.arange(len(sv))
        lptr, lidx = postings(so, S, lrows, nsub)
        k2, r2, j2 = resolve(sv, Aw[sv], t[b0:b1][si], lrows, lpos, so, S, A, Aw[lrows], lptr, lidx, nsub, mmax)
        keep[b0 + si[k2]] = True; rep[b0 + si[~k2]] = r2[~k2]; rJ[b0 + si[~k2]] = j2[~k2]
        krows = np.concatenate([krows, sv[k2]])
        log(f'  block {b0 // block + 1} of {-(-n // block)} (P {P[mem[0]]:.3g} to {P[mem[-1]]:.3g}, edge {t[b0]:.4f} to '
            f'{t[b1 - 1]:.4f}): {b1 - b0:,}; {int(hit.sum()):,} within the edge of a rupture kept before the block, '
            f'{int((~k2).sum()):,} of one kept in it; kept {int(k2.sum()):,}, {len(krows):,} in all; {time.time() - t0:.0f} s')
    return keep, rep, rJ


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('run'); ap.add_argument('geom'); ap.add_argument('fault_sections')
    ap.add_argument('--max-drop-cost', type=float, required=True,
                    help='x (MAX_DROP_COST): leave a rupture out when that costs at most x, P (1 - J) to a rupture kept before it, or P')
    ap.add_argument('--max-jump-ratio', type=float, default=0.0,
                    help='MAX_JUMP_TO_LENGTH: leave out, before the thinning, ruptures whose total jump exceeds this times '
                         'their on-fault length (0: none)')
    ap.add_argument('--jump-to-length', default='',
                    help='JUMP_TO_LENGTH_PENALTY: the fit of h(x) (calibration/jump_to_length.py); P times h before the '
                         'thinning (none without)')
    ap.add_argument('--tol', type=float, default=0.15,
                    help='MAPPING_TOL_KM: junctions (a junction jump counts 0), and the order\'s cells of total jump')
    ap.add_argument('--block', type=int, default=100_000, help='candidates per block (the result does not depend on it)')
    a = ap.parse_args()
    if not a.max_drop_cost > 0:
        raise SystemExit('--max-drop-cost must be above 0')
    if a.max_jump_ratio < 0:
        raise SystemExit('--max-jump-ratio must be 0 (none) or above')
    lines = []
    def log(s):
        print(s, flush=True); lines.append(s)
    t0 = time.time(); x = a.max_drop_cost; nth = nb.get_num_threads()
    buf = read_bin(os.path.join(a.run, 'ruptures_all.bin')); so = offsets(buf)
    R, M, Lt, nf, A = scalars(buf, so, a.geom, a.fault_sections, a.tol, jumps_on_traces(a.run))
    np.savez(os.path.join(a.run, 'scalars_all.npz'), R_m=R.astype(np.int32), M=M, length_km=Lt, n_faults=nf.astype(np.int16))
    log(f'R and M for {len(R):,} ruptures in {time.time() - t0:.0f} s')
    n = len(R)
    P, src = read_relp(a.run)
    if len(P) != n:
        raise SystemExit(f'the P ({src}) has {len(P):,} ruptures, ruptures_all.bin {n:,}')
    so2, S = parse(buf); assert np.array_equal(so2, so); del buf, so2       # the build is read again for ruptures.bin
    nsub = len(json.load(open(a.fault_sections))['features'])
    Aw = rupture_weights(so, S, A)
    assert np.abs(np.log10(Aw) + 4.2 - M).max() < 1e-9, 'subsection areas do not reproduce M'
    Pb = math.fsum(P.tolist())
    jl, nh = '', 0
    if a.jump_to_length:   # the jump-to-length penalty h(x) (2026-12-19): P h from here on
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calibration'))
        from jump_to_length import log_h
        jl = open(a.jump_to_length).read(); fit = json.loads(jl)
        rake = np.array([f['properties']['Rake'] for f in json.load(open(a.fault_sections))['features']], float)
        ss = np.add.reduceat(ss_share(rake, ss_share_form(a.run))[S], so[:-1]) / np.diff(so)   # strike-slip share per rupture (2026-12-22: the run's STRIKE_SLIP_SHARE)
        x_ = R.astype(np.int32) / 1000.0 / Lt          # as scalars_all.npz keeps them (R_m in whole metres)
        lh = log_h(x_, ss, fit); nh = int((lh < math.log1p(-1e-9)).sum())   # h < 1 - 1e-9: not rounding
        P0 = P; P = P * np.exp(lh)
        log(f'jump-to-length penalty h(x) ({a.jump_to_length}; strike-slip median ratio {math.exp(fit["SS"]["mu"]):.3f}, '
            f'dip-slip {math.exp(fit["DS"]["mu"]):.3f}): {nh:,} of {n:,} ruptures with h < 1 - 1e-9 (h below 0.1 for '
            f'{int((lh < math.log(0.1)).sum()):,}, below 0.01 for {int((lh < math.log(0.01)).sum()):,}); the sum of P '
            f'{Pb:,.2f}, of P h {math.fsum(P.tolist()):,.2f}; with P > {x:g}: {int((P0 > x).sum()):,}, with '
            f'P h > {x:g}: {int((P > x).sum()):,}. From here on P is P h')
        del ss, x_, lh, P0
    Ps = math.fsum(P.tolist())
    ok = ratio_ok(R, Lt, a.max_jump_ratio)               # the jump-to-length filter (all pass without a ratio)
    Pover = math.fsum(P[~ok].tolist())
    if a.max_jump_ratio:
        log(f'total jump at most {a.max_jump_ratio:g} x on-fault length: {int((~ok).sum()):,} of {n:,} ruptures left out '
            f'(sum of their P {Pover:,.2f} of {Ps:,.2f}; {int((P[~ok] > x).sum()):,} with P > {x:g}, the largest P '
            f'{P[~ok].max() if (~ok).any() else 0:.3g})')
    else:
        log('no jump-to-length filter')
    if not a.jump_to_length:
        log('no jump-to-length penalty')
    # the order: P highest first, then the total jump's cell (lowest first), then the hash of the subsections
    cell_m = int(round(math.sqrt(2) * a.tol * 1000))
    rq = R.astype(np.int64) // cell_m
    cand = np.flatnonzero(ok & (P > x))
    hp = hashes(so, S)[cand]
    o = np.lexsort((hp, rq[cand], -P[cand])); cand = cand[o]; hp = hp[o]
    pos = np.full(n, -1, np.int32); pos[cand] = np.arange(len(cand))
    same = (P[cand][1:] == P[cand][:-1]) & (rq[cand][1:] == rq[cand][:-1])
    low = ok & ~(P > x)
    Pok = math.fsum(P[ok].tolist())
    log(f'thinning by cost, {dict(relative="the relative Coulomb", conserved="the conserved", empirical="the empirical").get(prob_name(a.run), prob_name(a.run))} '
        f'P ({src}{", times h(x)" if jl else ""}), x = {x:g}: a rupture left out when a rupture kept before it has P (1 - J) <= x with it; of the '
        f'{int(ok.sum()):,} passing the filter, {len(cand):,} with P > {x:g} ({int(low.sum()):,} with P <= {x:g} left out, '
        f'sum of their P {math.fsum(P[low].tolist()):,.2f}); order: P, then total jump in cells of {cell_m} m '
        f'({int(same.sum()):,} share both with the rupture before them; the hash decides, '
        f'{int((hp[1:] == hp[:-1])[same].sum())} hashes alike), then the hash; {nth} threads')
    keep, rep, rJ = thin(cand, x, P, Aw, so, S, A, nsub, nth, log, a.block)
    kept = np.sort(cand[keep]); pr = cand[~keep]; o = np.argsort(pr); pr, si, J = pr[o], rep[~keep][o], rJ[~keep][o]
    Pk = math.fsum(P[kept].tolist()); cost = math.fsum((P[pr] * (1 - J)).tolist()); Plow = math.fsum(P[low].tolist())
    log(f'kept {len(kept):,} of {n:,} ({len(kept) / n:.2%}); P kept {Pk:,.2f} of {Ps:,.2f} ({Pk / Ps:.2%}; of the '
        f'{Pok:,.2f} passing the filter, {Pk / Pok:.2%}); the kept P from {P[kept].min():.3g}, median '
        f'{np.median(P[kept]):.3g}; {len(pr):,} with P > {x:g} left out for a rupture kept before them (sum of their P '
        f'{math.fsum(P[pr].tolist()):,.2f}; J to it median {np.median(J) if len(J) else 0:.3f}, least '
        f'{J.min() if len(J) else 0:.3f}); the cost of all the thinning left out, sum of P (1 - J) and of P <= x, '
        f'{cost + Plow:,.2f} ({(cost + Plow) / Pok:.3%} of the sum of P passing the filter; the Kantorovich distance '
        f'from the ruptures passing the filter is at most this)')
    np.savez(os.path.join(a.run, 'thinning.npz'), method='greedy_cost', kept=kept.astype(np.int32), cut=x, source=src,
             cell_m=cell_m, P_sum=Ps, P_kept=Pk, jl_fit=jl, P_sum_build=Pb, n_h=nh, max_jump_ratio=a.max_jump_ratio, n_over_ratio=int((~ok).sum()),
             P_over_ratio=Pover, n_low=int(low.sum()), order=pos, pruned=pr.astype(np.int32),
             stand_in=si.astype(np.int32), J=J)
    del S
    buf = read_bin(os.path.join(a.run, 'ruptures_all.bin'))
    out = gather(buf, so, kept); out.byteswap(inplace=True); out.tofile(os.path.join(a.run, 'ruptures.bin'))
    del buf, out
    Pc = P[cand]
    for lo, hi in [(0.5, 1.0), (1e-1, 0.5), (1e-2, 1e-1), (1e-3, 1e-2), (1e-4, 1e-3), (1e-5, 1e-4), (1e-6, 1e-5), (1e-7, 1e-6)]:
        lo = max(lo, x); m = (Pc > lo) & (Pc <= hi)
        if m.any():
            log(f'  P {lo:g} to {hi:g} (edge {1 - x / lo:.6f} to {1 - x / hi:.6f}): {int(m.sum()):,}, kept '
                f'{int((keep & m).sum()):,} ({(keep & m).sum() / m.sum():.1%})')
    log(f'kept per 10 km of total jump: {jump_brackets(R, kept, np.arange(n))} (of the build)')
    if a.max_jump_ratio:
        log(f'passing the filter per 10 km of total jump: {jump_brackets(R, np.flatnonzero(ok), np.arange(n))} (of the build)')
    bins = np.floor(M * 10 + 1e-9) / 10
    log('ruptures per magnitude: ' + ', '.join(f'M{lo:.0f}-{lo + 1:.0f} {((bins >= lo) & (bins < lo + 1))[kept].sum():,} of '
                                               f'{((bins >= lo) & (bins < lo + 1)).sum():,}' for lo in range(5, 9))
        + f'; M >= 8 {int((M[kept] >= 8).sum()):,}, the largest M {M[kept].max():.2f}')
    log(f'done in {time.time() - t0:.0f} s')
    open(os.path.join(a.run, 'thinning.log'), 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
