"""Thinning: a Build rupture set cut down to its most probable ruptures, as many as its summed probability.

With --weights RUN_DIR/relative_p.npz (2026-12-14, the notebook's thinning): each rupture's P is its relative Coulomb
probability (relative_p.py). With N = round(sum of P over the whole set), the ruptures sorted by P, highest first, the
first N are kept, and every rupture whose P equals the N-th's (P_cut) too: the kept set is every rupture with P >= P_cut,
and does not depend on the build's row order.

Without --weights (2026-12-11 to 12-14), the jump-distance weight:

Each rupture's total jump distance R (km; the sum of its jumps' near.csv distances, a junction jump 0, as Build counts it)
gives it a weight P = exp(-R / r0), r0 = 3 km (Milner et al., 2022). With N = round(sum of P over the whole set), the
ruptures sorted by P, highest first (R lowest first), the first N are kept; ruptures whose P equals the N-th's (the same R
to the metre) are kept too, so the kept set is every rupture with R <= R_cut, R_cut the N-th smallest R, and does not
depend on the build's row order. Single-fault ruptures (R = 0, P = 1) are always kept, since N is at least their number.
Ruptures of long total jump carry little weight: a larger budget adds to N only exp(-R/r0) per extra rupture, so the kept
set hardly changes with TOTAL_JUMP_KM once the budget is well past R_cut (on the NZSHM22 fault model R_cut is 3.6 km at
50 and 70 km budgets, 'single' width rule).

    python thinning.py RUN_DIR GEOM_DIR FAULT_SECTIONS [--tol MAPPING_TOL_KM] [--weights RUN_DIR/relative_p.npz | --r0 KM]
reads RUN_DIR/ruptures_all.bin (the build) and writes in RUN_DIR:
    ruptures.bin        the kept ruptures, in the build's order, in the same format
    thinning.npz        kept (the kept ruptures' indices in ruptures_all.bin, ascending; row k of ruptures.bin is
                        kept[k]); method ('relative_p' or 'distance'), P_sum, N; with --weights P_cut and
                        log10_P_cut; without, r0_km and R_cut_m (metres)
    scalars_all.npz     per rupture of ruptures_all.bin: R_m (total jump, metres, integer), M, length_km (on-fault
                        trace length), n_faults
    thinning.log        the summary
Memory: about the size of ruptures_all.bin plus 40 bytes per rupture (about 9 GB for the 61-million-rupture 75 km set).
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


def thin_weights(logP):
    """The kept rows (ascending), sum of P, N and log10 P_cut for log10 P per rupture (-inf for P = 0)."""
    P_sum = math.fsum((10.0 ** logP).tolist())
    N = int(round(P_sum))
    if N == 0:
        return np.zeros(0, np.int64), P_sum, 0, math.inf
    cut = float(-np.partition(-logP, N - 1)[N - 1])
    return np.flatnonzero(logP >= cut), P_sum, N, cut


def thin(R_m, r0_km):
    """The kept rows (ascending), sum of P, N and R_cut (metres) for total jumps R_m (metres)."""
    P = np.exp(-R_m / (r0_km * 1000.0))
    P_sum = float(P.sum()); del P
    N = int(round(P_sum))
    if N == 0:
        return np.zeros(0, np.int64), P_sum, 0, -1
    R_cut = int(np.partition(R_m, N - 1)[N - 1])
    return np.flatnonzero(R_m <= R_cut), P_sum, N, R_cut


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('run'); ap.add_argument('geom'); ap.add_argument('fault_sections')
    ap.add_argument('--tol', type=float, default=0.15, help='MAPPING_TOL_KM: junctions (a junction jump counts 0)')
    ap.add_argument('--weights', help='relative_p.npz (relative_p.py): thin by its relative Coulomb probability')
    ap.add_argument('--r0', type=float, default=3.0, help='without --weights: r0 (km) of the jump weight P = exp(-R / r0) (default 3, Milner et al., 2022)')
    a = ap.parse_args()
    lines = []
    def log(s):
        print(s, flush=True); lines.append(s)
    t0 = time.time()
    buf = read_bin(os.path.join(a.run, 'ruptures_all.bin')); so = offsets(buf)
    R, M, Lt, nf, area = scalars(buf, so, a.geom, a.fault_sections, a.tol)
    np.savez(os.path.join(a.run, 'scalars_all.npz'), R_m=R.astype(np.int32), M=M, length_km=Lt, n_faults=nf.astype(np.int16))
    log(f'R and M for {len(R):,} ruptures in {time.time() - t0:.0f} s')
    n = len(R)
    if a.weights:
        logP = np.load(a.weights)['logP']
        if len(logP) != n:
            raise SystemExit(f'{a.weights} has {len(logP):,} ruptures, ruptures_all.bin {n:,}')
        q, P_sum, N, cut = thin_weights(logP)
        np.savez(os.path.join(a.run, 'thinning.npz'), kept=q.astype(np.int32), method='relative_p', P_sum=P_sum, N=N,
                 log10_P_cut=cut, P_cut=10.0 ** cut)
        log(f'relative Coulomb P ({os.path.basename(a.weights)}): sum {P_sum:,.2f} over {n:,} ruptures, N = {N:,}; P_cut '
            f'(the N-th highest P) {10.0 ** cut:.4g}: {int((logP > cut).sum()):,} above it, {int((logP == cut).sum()):,} at it '
            f'(all kept); {int(np.isneginf(logP).sum()):,} with P = 0; kept with R = 0 {int((R[q] == 0).sum()):,} of '
            f'{int((R == 0).sum()):,}')
    else:
        q, P_sum, N, R_cut = thin(R, a.r0)
        np.savez(os.path.join(a.run, 'thinning.npz'), kept=q.astype(np.int32), method='distance', r0_km=a.r0, P_sum=P_sum,
                 N=N, R_cut_m=R_cut)
        log(f'P = exp(-R / {a.r0:g} km): sum {P_sum:,.2f} over {n:,} ruptures, N = {N:,}; R_cut (the N-th smallest R) '
            f'{R_cut / 1000:.3f} km: {int((R < R_cut).sum()):,} below it, {int((R == R_cut).sum()):,} at it (all kept); '
            f'{int((R == 0).sum()):,} with R = 0')
    out = gather(buf, so, q); out.byteswap(inplace=True); out.tofile(os.path.join(a.run, 'ruptures.bin'))
    log(f'kept {len(q):,} of {n:,} ruptures ({len(q) / n:.2%}) in {time.time() - t0:.0f} s')
    bins = np.floor(M * 10 + 1e-9) / 10
    log('ruptures per magnitude: ' + ', '.join(f'M{lo:.0f}-{lo + 1:.0f} {((bins >= lo) & (bins < lo + 1))[q].sum():,} of '
                                               f'{((bins >= lo) & (bins < lo + 1)).sum():,}' for lo in range(5, 9)))
    open(os.path.join(a.run, 'thinning.log'), 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
