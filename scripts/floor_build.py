"""The build's P floor (2026-12-20; the notebook's BUILD_P_FLOOR, for the 100 km benchmark): keeps the ruptures with Build's P
above the floor, in place, before the thinning by cost. Exact for any MAX_DROP_COST at or above the floor: the thinning
leaves out every rupture with P h <= x, h <= 1, so none of those set aside could be kept, nor stand in for one (a stand-in
is kept). The 100 km build's 83.9 million ruptures do not fit in memory for the thinning and the checkup (about 270 bytes
each); with the floor at 1e-7, 5.65 million do (validated on the 75 km benchmark: the same kept set and the same ruptures
left out at 1e-5, dev/budget100/val75_floor).
(2026-12-31) Build now prunes at this floor (the notebook's P floor, its lowest cutoff), so this sets none aside: it
checks and records the counts.

Streams ruptures_all.bin in chunks and ruptures_all_pexp.bin through a memory map, writes the kept ruptures' files (the
build's order and format: ruptures_all.bin, ruptures_all_relp.bin, ruptures_all_pexp.bin) beside them, then moves the
build's own to build_full/ (--keep-full) or deletes them, and puts the new ones in their place. Writes:
    build_floor.json    p_floor, n_built and n_kept, P_sum_built and P_sum_kept (Build's P), the full build's folder (or null)
    build_floor_index.npy   each kept rupture's index in the full build (int32)
A run with build_floor.json is left alone (already floored).

    python floor_build.py RUN_DIR --p-floor 1e-7 [--keep-full]"""
import argparse, json, math, os, shutil, time
import numpy as np
import numba as nb

FILES = ('ruptures_all.bin', 'ruptures_all_relp.bin', 'ruptures_all_pexp.bin')


@nb.njit(cache=True)
def scan(a):
    """Header positions of the complete ruptures in a (native int16), and where the incomplete tail starts."""
    pos = np.empty(len(a) // 2 + 1, np.int64); m = 0; k = 0
    while k < len(a):
        L = a[k]
        if k + 1 + L > len(a):
            break
        pos[m] = k; m += 1; k += 1 + L
    return pos[:m], k


@nb.njit(cache=True)
def pick(a, pos, keep):
    tot = 0
    for i in range(len(pos)):
        if keep[i]:
            tot += 1 + a[pos[i]]
    out = np.empty(tot, np.int16); k = 0
    for i in range(len(pos)):
        if keep[i]:
            L = 1 + a[pos[i]]; out[k:k + L] = a[pos[i]:pos[i] + L]; k += L
    return out


def floor_build(run, p_floor, keep_full=False):
    if os.path.exists(os.path.join(run, 'build_floor.json')):
        return json.load(open(os.path.join(run, 'build_floor.json')))
    t0 = time.time()
    tmp = os.path.join(run, '.floor_tmp'); os.makedirs(tmp, exist_ok=True)
    P = np.fromfile(os.path.join(run, 'ruptures_all_relp.bin'), dtype='>f8'); n = len(P)
    mask = P > p_floor; idx = np.flatnonzero(mask)
    CH = 1 << 26
    with open(os.path.join(run, 'ruptures_all.bin'), 'rb') as f, open(os.path.join(tmp, 'ruptures_all.bin'), 'wb') as g:
        carry = np.empty(0, np.int16); r0 = 0
        while True:
            c = np.fromfile(f, dtype='>i2', count=CH)
            buf = np.concatenate([carry, c.astype(np.int16)])
            pos, end = scan(buf)
            pick(buf, pos, mask[r0:r0 + len(pos)]).astype('>i2').tofile(g)
            r0 += len(pos); carry = buf[end:]
            if len(c) < CH:
                break
    if len(carry) or r0 != n:
        raise SystemExit(f'ruptures_all.bin: {r0:,} ruptures and {len(carry)} values left over, for {n:,} P values')
    P[mask].tofile(os.path.join(tmp, 'ruptures_all_relp.bin'))          # big-endian, as Build writes it
    fx = os.path.join(run, 'ruptures_all_pexp.bin')
    if os.path.exists(fx):
        X = np.memmap(fx, dtype='>f8', mode='r'); nx = len(X) // n
        if nx * n != len(X):
            raise SystemExit(f'ruptures_all_pexp.bin: {len(X):,} doubles for {n:,} ruptures')
        X = X.reshape(n, nx)
        with open(os.path.join(tmp, 'ruptures_all_pexp.bin'), 'wb') as g:
            for s in range(0, n, 1 << 22):
                np.ascontiguousarray(X[s:s + (1 << 22)][mask[s:s + (1 << 22)]]).tofile(g)
        del X
    np.save(os.path.join(tmp, 'build_floor_index.npy'), idx.astype(np.int32))
    full = os.path.abspath(os.path.join(run, 'build_full')) if keep_full else None
    if full:
        os.makedirs(full, exist_ok=True)
    for f in FILES:
        src = os.path.join(run, f)
        if os.path.exists(src):
            if full: os.rename(src, os.path.join(full, f))
            else: os.remove(src)
            os.rename(os.path.join(tmp, f), src)
    os.rename(os.path.join(tmp, 'build_floor_index.npy'), os.path.join(run, 'build_floor_index.npy'))
    shutil.rmtree(tmp)
    info = dict(p_floor=p_floor, n_built=int(n), n_kept=int(len(idx)), P_sum_built=math.fsum(P.tolist()),
                P_sum_kept=math.fsum(P[mask].tolist()), full_build=full,
                note='ruptures with Build P <= p_floor set aside before the thinning (scripts/floor_build.py); exact for any '
                     'MAX_DROP_COST >= p_floor', seconds=round(time.time() - t0))
    json.dump(info, open(os.path.join(run, 'build_floor.json'), 'w'), indent=1)
    return info


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('run'); ap.add_argument('--p-floor', type=float, required=True); ap.add_argument('--keep-full', action='store_true')
    a = ap.parse_args()
    i = floor_build(a.run, a.p_floor, a.keep_full)
    print(f'the P floor {i["p_floor"]:g}: {i["n_kept"]:,} of {i["n_built"]:,} ruptures kept for the thinning (Build P above it; '
          f'sum of P {i["P_sum_kept"]:,.2f} of {i["P_sum_built"]:,.2f}); the full build ' + (f'in {i["full_build"]}' if i['full_build'] else 'deleted')
          + f'; {i["seconds"]} s')
