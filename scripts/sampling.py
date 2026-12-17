"""Thinning, step 2 of 2 (2026-12-16, the user's choice; the notebook's SAMPLE_RUNS): the families that step 1
(scripts/thinning.py, the Jaccard thinning by P) kept, sampled by their probability.

Each rupture that step 1 kept, and with it its family, is kept again with chance pi = 1 - (1 - P)^K, P its own (the most
probable of its family; capped at 1, since the parameter nodes' weighted mean can exceed 1 by a rounding unit): the
chance that a rupture like it occurs at least once in K independent runs of the probability model. Its uniform draw u
comes from a hash of its subsection set and --seed, so row order and the rest of the build play no part, and a rupture
has the same draw in any build that has it; kept where u < pi. A family with P above a few / K is nearly always kept, a
less probable one about K x P of the time: the kept set thins the improbable families in proportion to P instead of
keeping every one (step 1 alone) or none (the count cut, retired). The family's P is its most probable member's, not the
sum of its members': near-copies overlap (often one is a prefix of another), so the chance that one of them happens is
the largest P, as Build's P of a rupture is the largest over the paths that build it; a sum would grow with the number of
near-copies, a combinatorial count. Each kept rupture's Horvitz-Thompson weight 1 / pi (sampling.npz weight) makes a sum
over the kept set, weighted, an unbiased estimate of the same sum over the families of step 1.

Its own step since 2026-12-16 (the user's choice; until then thinning.py --runs K, whose runs have thinning.npz method
'sample' and no sampling.npz): step 1's set is kept as ruptures_jaccard.bin, and a new K or seed needs only this step.

    python sampling.py RUN_DIR --runs K [--seed S]
reads RUN_DIR/ruptures_all.bin, ruptures_all_relp.bin, thinning.npz (step 1's kept rows and stand-ins) and
scalars_all.npz, and writes in RUN_DIR:
    ruptures.bin        the kept ruptures, in the build's order, in the format of ruptures_all.bin: the final set
    sampling.npz        kept (the kept ruptures' indices in ruptures_all.bin, ascending; a subset of thinning.npz's kept;
                        row k of ruptures.bin is kept[k]); pi and u (each of thinning.npz's kept rows' chance and uniform
                        draw, in its order), weight (1 / pi per kept row), runs (K), seed, expected (sum of pi)
    sampling.log        the summary
"""
import argparse, math, os, sys, time
import numpy as np
import numba as nb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from thinning import read_bin, parse, gather, read_relp, jump_brackets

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
    subsections that thinning.hashes() takes before its last shift (FNV-1a, with x ^= x >> 29 at each step). It depends
    only on the rupture's subsections and the seed."""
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


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('run')
    ap.add_argument('--runs', type=int, required=True,
                    help='K: each family kept with chance 1 - (1 - P)^K, the chance that it occurs at least once in K runs '
                         'of the probability model')
    ap.add_argument('--seed', type=int, default=0, help='the seed of the draws (default 0)')
    a = ap.parse_args()
    if a.runs < 1:
        raise SystemExit(f'--runs {a.runs}: K must be at least 1 (without the sampling, step 1\'s set is the final one)')
    lines = []
    def log(s):
        print(s, flush=True); lines.append(s)
    t0 = time.time()
    t = np.load(os.path.join(a.run, 'thinning.npz'))
    if str(t['method']) != 'jaccard':
        raise SystemExit(f'thinning.npz method {str(t["method"])!r}: step 1 must be the Jaccard thinning alone '
                         '(a run thinned by the retired thinning.py --runs is already sampled)')
    g = t['kept'].astype(np.int64)
    buf = read_bin(os.path.join(a.run, 'ruptures_all.bin'))
    so, S = parse(buf)
    n = len(so) - 1
    P, src = read_relp(a.run)
    sc = np.load(os.path.join(a.run, 'scalars_all.npz'))
    R, M = sc['R_m'].astype(np.int64), sc['M']
    if not (len(P) == len(R) == n) or (len(g) and g[-1] >= n):
        raise SystemExit(f'ruptures_all.bin has {n:,} ruptures, its P {len(P):,}, scalars_all.npz {len(R):,}; '
                         f'thinning.npz keeps up to row {int(g[-1]) if len(g) else -1:,}')
    pi = run_chance(P[g], a.runs)
    u = draws(so, S, g, a.seed)
    take = u < pi
    q = g[take]
    fam = np.bincount(np.searchsorted(g, t['stand_in'].astype(np.int64)), minlength=len(g)) + 1   # family sizes, in g's order
    sd = math.sqrt(float((pi * (1 - pi)).sum()))
    ht = float((P[q] / pi[take]).sum())
    np.savez(os.path.join(a.run, 'sampling.npz'), kept=q.astype(np.int32), pi=pi, u=u, weight=1.0 / pi[take],
             runs=a.runs, seed=a.seed, expected=float(pi.sum()))
    out = gather(buf, so, q); out.byteswap(inplace=True); out.tofile(os.path.join(a.run, 'ruptures.bin'))
    log(f'sampling the {len(g):,} ruptures kept by the Jaccard thinning (each with its family; P {src}) as {a.runs} runs '
        f'of the probability model: each kept again with chance 1 - (1 - P)^{a.runs} (P capped at 1), by a uniform draw '
        f'from a hash of its subsections (seed {a.seed}): expected {pi.sum():,.0f} (sd {sd:.0f}), kept {len(q):,}; chance '
        f'above 0.99 for {int((pi > 0.99).sum()):,}, below 0.01 for {int((pi < 0.01).sum()):,}; kept P median '
        f'{np.median(P[q]) if len(q) else 0:.3g}, min {P[q].min() if len(q) else 0:.3g}; the kept families hold '
        f'{int(fam[take].sum()):,} of the {int(fam.sum()):,} candidates; Horvitz-Thompson estimate of the families\' '
        f'summed P from the kept set {ht:,.1f} (actual {float(P[g].sum()):,.1f})')
    log(f'kept {len(q):,} of {len(g):,} ({len(q) / max(len(g), 1):.2%}) in {time.time() - t0:.0f} s')
    log(f'kept per 10 km of total jump: {jump_brackets(R, q, g)} (of the Jaccard thinning\'s)')
    bins = np.floor(M * 10 + 1e-9) / 10
    log('ruptures per magnitude: ' + ', '.join(f'M{lo:.0f}-{lo + 1:.0f} {((bins >= lo) & (bins < lo + 1))[q].sum():,} of '
                                               f'{((bins >= lo) & (bins < lo + 1))[g].sum():,}' for lo in range(5, 9))
        + ' (of the Jaccard thinning\'s)')
    open(os.path.join(a.run, 'sampling.log'), 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
