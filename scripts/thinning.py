"""Thinning (2026-12-14): a Build rupture set cut down to its most probable ruptures, as many as its summed probability.

Each rupture's P is its relative Coulomb probability, which Build computes in its walk (Build.java: at every step where a
switch is allowed, the option taken's model 1 score over the best option's; a rupture's P the highest over the paths
that build it) and writes beside ruptures_all.bin as ruptures_all_relp.bin, one big-endian double per rupture. With
N = round(sum of P over the whole set), the ruptures sorted by P, highest first, the first N are kept, and every rupture
whose P equals the N-th's (P_cut) too: the kept set is every rupture with P >= P_cut, and does not depend on the build's
row order.
With --max-jump-ratio X (2026-12-14; the notebook's MAX_JUMP_TO_LENGTH, 1 by default), a rupture whose total jump R is
more than X times its on-fault length L (R_m > X * length_km * 1000) is left out first: N, P_cut and the kept set are
then over the ruptures that pass (the build's set, ruptures_all.bin, keeps them all). A build made before Build computed P (2026-12-14) has no ruptures_all_relp.bin: rebuild it. The jump-distance
thinning (P = exp(-R / 3 km), 2026-12-11 to 12-14) and relative_p.py (the same P computed after the build, 12-14) are
retired: check their runs with the code of their own commit.

    python thinning.py RUN_DIR GEOM_DIR FAULT_SECTIONS [--tol MAPPING_TOL_KM] [--max-jump-ratio X]
reads RUN_DIR/ruptures_all.bin (the build) and ruptures_all_relp.bin, and writes in RUN_DIR:
    ruptures.bin        the kept ruptures, in the build's order, in the same format
    thinning.npz        kept (the kept ruptures' indices in ruptures_all.bin, ascending; row k of ruptures.bin is
                        kept[k]); source ('build'), P_sum, N, P_cut, log10_P_cut; max_jump_ratio (0: none), n_over_ratio
    scalars_all.npz     per rupture of ruptures_all.bin: R_m (total jump, metres, integer), M, length_km (on-fault
                        trace length), n_faults
    thinning.log        the summary
Memory: about the size of ruptures_all.bin plus 48 bytes per rupture.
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


def read_relp(run):
    """Each rupture's relative Coulomb P (linear), as Build wrote it (ruptures_all_relp.bin)."""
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


def thin_weights(P, ok=None):
    """The kept rows (ascending), sum of P, N and P_cut for P per rupture, over the ruptures ok (all if None): every one
    of them with P >= the N-th highest."""
    if ok is None:
        ok = np.ones(len(P), bool)
    Po = P[ok]
    P_sum = math.fsum(Po.tolist())
    N = int(round(P_sum))
    if N == 0:
        return np.zeros(0, np.int64), P_sum, 0, math.inf
    cut = float(-np.partition(-Po, N - 1)[N - 1])
    return np.flatnonzero(ok & (P >= cut)), P_sum, N, cut


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('run'); ap.add_argument('geom'); ap.add_argument('fault_sections')
    ap.add_argument('--tol', type=float, default=0.15, help='MAPPING_TOL_KM: junctions (a junction jump counts 0)')
    ap.add_argument('--max-jump-ratio', type=float, default=0.0,
                    help='leave out ruptures whose total jump exceeds this times their on-fault length (0: none)')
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
    P, src = read_relp(a.run)
    if len(P) != n:
        raise SystemExit(f'the relative P ({src}) has {len(P):,} ruptures, ruptures_all.bin {n:,}')
    ok = ratio_ok(R, Lt, a.max_jump_ratio)
    if a.max_jump_ratio:
        log(f'total jump at most {a.max_jump_ratio:g} x on-fault length: {int((~ok).sum()):,} of {n:,} ruptures left out '
            f'(sum of their P {math.fsum(P[~ok].tolist()):,.2f})')
    q, P_sum, N, cut = thin_weights(P, ok)
    np.savez(os.path.join(a.run, 'thinning.npz'), kept=q.astype(np.int32), source=src, P_sum=P_sum, N=N, P_cut=cut,
             log10_P_cut=math.log10(cut) if cut > 0 else -math.inf, max_jump_ratio=a.max_jump_ratio, n_over_ratio=int((~ok).sum()))
    log(f'relative Coulomb P ({src}): sum {P_sum:,.2f} over {int(ok.sum()):,} ruptures, N = {N:,}; P_cut (the N-th highest P) '
        f'{cut:.4g}: {int((ok & (P > cut)).sum()):,} above it, {int((ok & (P == cut)).sum()):,} at it (all kept); '
        f'{int((P == 0).sum()):,} with P = 0; kept with R = 0 {int((R[q] == 0).sum()):,} of {int((R == 0).sum()):,}')
    out = gather(buf, so, q); out.byteswap(inplace=True); out.tofile(os.path.join(a.run, 'ruptures.bin'))
    log(f'kept {len(q):,} of {n:,} ruptures ({len(q) / n:.2%}) in {time.time() - t0:.0f} s')
    bins = np.floor(M * 10 + 1e-9) / 10
    log('ruptures per magnitude: ' + ', '.join(f'M{lo:.0f}-{lo + 1:.0f} {((bins >= lo) & (bins < lo + 1))[q].sum():,} of '
                                               f'{((bins >= lo) & (bins < lo + 1)).sum():,}' for lo in range(5, 9)))
    open(os.path.join(a.run, 'thinning.log'), 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
