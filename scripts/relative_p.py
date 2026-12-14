"""Relative Coulomb probability of every rupture of a build (2026-12-14, the user's definition, after OpenSHA's
RelativeCoulombProb), for the thinning (thinning.py --weights).

At every step of a rupture, from the rupture so far p[0..q) (the departure s = p[q-1], the direction of travel d on its
fault):
  - where Build allows a switch (q >= 2 and at least min(MIN_PER_FAULT, the fault's size) subsections on the current
    fault so far), the options are
      continuing: the next subsection ahead on the fault, where it passes the stress test (both models above
        DCFF_MIN_MPA, as at a switch);
      bestpair's planned jumps from s: on entering the fault, Build plans for each neighbouring fault the departure and
        landing with the highest model 1 score among the landings that pass (Build.plan, reproduced here: its
        candidates, no fault already in the rupture, the receivers' stiffness, the whole-rupture checks (no indirect
        paths, the detour rule, direction and Kagan against every subsection so far) and the stress test); the options at
        s are the faults whose planned departure is s, in a direction Build would take (those checks, and the jump budget
        left);
    each option's score: model 1's pooled dCFF median (the ranking score); the step's P = the score of the option taken
    / the best option's; continuing that fails the test: 0; a switch that is not a planned option from s: 0 (the
    rupture is not one Build builds in this order);
  - where Build allows no switch, P = 1; continuing along the rupture's first fault section, P = 1 too (the user's
    choice, as OpenSHA's RelativeCoulombProb adds its nucleation cluster whole; the switch leaving it is scored).
A rupture's P is the product over its steps, in its stored order or reversed, whichever is higher; the reversed order
counts only where every one of its switches is a planned option (Build could have built it that way). Every stored-order
switch must be one (the self-check: the plans reproduce Build's; the run is refused otherwise).

The detour rule (Build's detourOK) makes a fault's plan depend on the plans of the faults the rupture left before it:
the plans are made in waves, by the number of faults left.

One-subsection runs: Build's direction on a fault the rupture entered and left (or holds) at one subsection is not in the
path; its plan here takes both directions' candidates (as when it was checked, 2026-12-14: no stored-order switch
unplanned on the 50 km build).

Supported: CONNECTION 'bestpair' with selectall, STRESS_TEST 'cff' (no taper), LANDING_RECEIVER 'subsection', no width
rule; every other setting from the run's settings.json. Anything else is refused.

    python relative_p.py RUN_DIR GEOM_DIR STIFF_DIR
    python relative_p.py RUN_DIR GEOM_DIR STIFF_DIR --no-detour     (a build made before the detour rule, 2026-12-14)
reads RUN_DIR/ruptures_all.bin and settings.json; writes RUN_DIR/relative_p.npz (per rupture of ruptures_all.bin:
logP, log10 of the combined P, -inf where P = 0; logP_stored, logP_reversed; reversed_ok, the reversed order buildable)
and RUN_DIR/relative_p.log. About an hour per order on the 3.7-million-rupture 50 km build (all cores; NUMBA_NUM_THREADS).
"""
import glob, math, os, struct, sys, time
import numpy as np
import numba as nb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, 'checks'))
from thinning import read_bin, offsets
from common import Work, angle, dc_axes, run_settings
from reference_build import kagan_axes

H0 = np.uint64(0x2545F4914F6CDD1D)


# ---------------------------------------------------------------------------------------------------- set-up
def settings(run):
    st = run_settings(run)
    bad = []
    if st['connection'] != 'bestpair': bad.append(f"CONNECTION {st['connection']} (bestpair only)")
    if not st['selectall']: bad.append('selectall off')
    if st['rule'] != 'cff': bad.append(f"STRESS_TEST {st['rule']} ('cff' only)")
    if st['taper']: bad.append('a friction taper')
    if st['landing'] != 'subsection': bad.append(f"LANDING_RECEIVER {st['landing']}")
    if st['widths']: bad.append('a width rule')
    if st['jump_limit'] != 'distance' or st.get('length_rule'): bad.append('a retired jump or length rule')
    if bad:
        raise SystemExit('relative_p.py does not reproduce this run\'s rules: ' + '; '.join(bad))
    return st


def candidates(W, dist, turn, kagan, tol):
    """Build's candidate landings per departure s and direction d (cp offsets into cj, ce, cdm: landing, its direction,
    the jump toward the total, 0 at a junction), in near.csv's order, as reference_build.py makes them."""
    n = W.n
    junction = W.junctions(tol)
    kag = W.kagan_pairs() if kagan < 180 else {}
    nb_ = W.near(dist)
    cj, ce, cdm = [], [], []
    cp = np.zeros(2 * n + 1, np.int64)
    for s in range(n):
        for d in (0, 1):
            k = 0
            if W.ins[s]:
                v = W.travel(s, d)
                for j, dm in nb_[s]:
                    if not W.ins[j]:
                        continue
                    if kagan < 180 and kag.get((s, j), 0.0) > kagan:
                        continue
                    for e in (0, 1):
                        path = W.trail(j, e) - W.lead(s, d)
                        aD = angle(v, W.travel(j, e))
                        jn = (s, 1 if d == 0 else 0, j, 0 if e == 0 else 1) in junction
                        aE = 0.0 if jn else angle(v, path)
                        aF = 0.0 if jn else angle(path, W.travel(j, e))
                        if aE < turn and aD < turn and aF < 90:
                            cj.append(j); ce.append(e); cdm.append(0 if jn else dm); k += 1
            cp[2 * s + d + 1] = k
    return np.cumsum(cp), np.array(cj, np.int64), np.array(ce, np.int64), np.array(cdm, np.int64)


def fault_tables(W, tol, glob_, kagan):
    """Fault-section index per subsection; Kagan angles between fault sections (float32, as Build; zeros when not
    checked); touching fault sections."""
    par = W.parent
    pids = np.unique(par); pidx = np.full(par.max() + 1, -1, np.int64); pidx[pids] = np.arange(len(pids))
    NP_ = len(pids)
    KP = np.zeros((NP_, NP_), np.float32)
    if glob_ and kagan < 180:
        mech = W.mechanisms(); first = {}
        for i in range(W.n):
            first.setdefault(int(par[i]), i)
        ax = {p: dc_axes(*mech[i]) for p, i in first.items()}
        for a in pids:
            for b in pids:
                if b >= a:
                    v = np.float32(kagan_axes(ax[int(a)], ax[int(b)]))
                    KP[pidx[a], pidx[b]] = KP[pidx[b], pidx[a]] = v
    TOUCH = np.zeros((NP_, NP_), bool)
    for a, b in W.touching(tol):
        TOUCH[pidx[a], pidx[b]] = TOUCH[pidx[b], pidx[a]] = True
    U = np.array([(W.E[i] - W.S[i]) / math.sqrt(float((W.E[i] - W.S[i]) @ (W.E[i] - W.S[i]))) for i in range(W.n)])
    return pidx[par].astype(np.int64), KP, TOUCH, U


def stiffness(stiff_dir, ins):
    """The stiffness cache, CSR by receiver: rp[j]..rp[j+1] its sources src (ascending) and offsets off into V (L tau
    sums then L sigma sums, float64 from the cache's float32); Lrec[j] its patches. Receivers and sources in the subset."""
    recs = []
    data = {}
    for f in sorted(glob.glob(os.path.join(stiff_dir, 'stiff_*.bin'))):
        b = open(f, 'rb').read(); data[f] = b; p = 0
        while p < len(b):
            j, i, L = struct.unpack_from('>iii', b, p)
            if b[p + 12] == 1:
                raise SystemExit(f'{stiff_dir} has capped patch pairs (made before 2026-12-08)')
            p += 13
            if ins[j] and ins[i]:
                recs.append((j, i, L, f, p))
            p += 8 * L
    recs.sort(key=lambda r: (r[0], r[1]))
    n = len(ins)
    rp = np.zeros(n + 1, np.int64); src = np.empty(len(recs), np.int64); off = np.empty(len(recs), np.int64)
    Lrec = np.zeros(n, np.int64); chunks = []; tot = 0
    for k, (j, i, L, f, p) in enumerate(recs):
        chunks.append(np.frombuffer(data[f], dtype='>f4', count=2 * L, offset=p).astype(np.float64))
        src[k] = i; off[k] = tot; tot += 2 * L
        rp[j + 1] += 1; Lrec[j] = L
    return np.cumsum(rp), src, off, np.concatenate(chunks) if chunks else np.zeros(0), Lrec


def junction_keys(W, tol):
    n = W.n
    ks = []
    for (i, ei, j, ej) in W.junctions(tol):
        ks.append((i * n + j) * 4 + ei * 2 + ej)
    return np.unique(np.array(ks, np.int64))


def near_keys(W):
    """Every near.csv pair's distance, metres (as Build rounds it), sorted by key i * n + j (both orders)."""
    n = W.n; k, v = [], []
    for i, lst in enumerate(W.near(math.inf)):
        for j, dm in lst:
            k.append(i * n + j); v.append(dm)
    k = np.array(k, np.int64); v = np.array(v, np.int64); o = np.argsort(k)
    return k[o], v[o]


# ---------------------------------------------------------------------------------------------------- numba kernels
@nb.njit(inline='always')
def mix(h, s):
    z = h + np.uint64(s + 1) * np.uint64(0x9E3779B97F4A7C15)
    z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return z ^ (z >> np.uint64(31))


@nb.njit(cache=True)
def lookup(keys, vals, k):
    i = np.searchsorted(keys, k)
    return vals[i] if i < len(keys) and keys[i] == k else -1


@nb.njit(parallel=True, cache=True)
def switches(buf, so, parent, nkeys, nvals, jk, n, swo, swq, swd, miss):
    """Each rupture's switches in order of travel: the landing's position and the jump as Build counts it (near.csv
    metres; 0 at a junction of the departing end edge and the landing's start edge, a one-subsection run either way)."""
    for r in nb.prange(len(so) - 1):
        k0 = so[r] + r; m = buf[k0]; w = swo[r]
        st = np.empty(m + 1, np.int64); ns = 1; st[0] = 0
        for t in range(1, m):
            if parent[buf[k0 + 1 + t]] != parent[buf[k0 + t]]:
                st[ns] = t; ns += 1
        for t in range(ns - 1):
            a0 = st[t]; a1 = st[t + 1]; s = np.int64(buf[k0 + a1]); j = np.int64(buf[k0 + 1 + a1])
            ne = st[t + 2] if t + 2 < ns else m
            d = -1; e = -1
            if a1 - a0 >= 2: d = 0 if buf[k0 + a1] == buf[k0 + a1 - 1] + 1 else 1
            if ne - a1 >= 2: e = 0 if buf[k0 + 2 + a1] == buf[k0 + 1 + a1] + 1 else 1
            isj = False
            for dd in range(2):
                if d >= 0 and dd != d: continue
                for ee in range(2):
                    if e >= 0 and ee != e: continue
                    key = ((s * n + j) * 4) + (1 if dd == 0 else 0) * 2 + (0 if ee == 0 else 1)
                    i_ = np.searchsorted(jk, key)
                    if i_ < len(jk) and jk[i_] == key: isj = True
            swq[w] = a1
            if isj:
                swd[w] = 0
            else:
                v = lookup(nkeys, nvals, s * n + j)
                if v < 0: miss[r] = 1
                swd[w] = max(v, 0)
            w += 1


@nb.njit(parallel=True, cache=True)
def count_switches(buf, so, parent, c):
    for r in nb.prange(len(so) - 1):
        k0 = so[r] + r; m = buf[k0]; x = 0
        for t in range(1, m):
            if parent[buf[k0 + 1 + t]] != parent[buf[k0 + t]]: x += 1
        c[r] = x


@nb.njit(parallel=True, cache=True)
def reverse_paths(buf, so, out):
    for r in nb.prange(len(so) - 1):
        k0 = so[r] + r; m = buf[k0]; out[k0] = m
        for t in range(m): out[k0 + 1 + t] = buf[k0 + m - t]


@nb.njit(inline='always')
def step_flag(buf, k0, m, q, parent):
    """The step from p[0..q) to p[q]: 3 continuing; else the landing's direction e (0, 1; 2 if unknown)."""
    t = buf[k0 + 1 + q]
    if parent[t] == parent[buf[k0 + q]]:
        return 3
    if q + 1 < m and parent[buf[k0 + 2 + q]] == parent[t]:
        return 0 if buf[k0 + 2 + q] > t else 1
    return 2


@nb.njit(parallel=True, cache=True)
def full_hash(buf, so, out, mlen):
    for r in nb.prange(len(so) - 1):
        k0 = so[r] + r; m = buf[k0]; h = H0
        for t in range(m):
            h = mix(h, buf[k0 + 1 + t])
        out[r] = h; mlen[r] = m


@nb.njit(parallel=True, cache=True)
def find_parent(buf, so, Hs, Hr, mlen, par_r, kpar):
    """Each rupture's longest proper prefix that is itself a rupture of the set (the same subsections in the same order)."""
    for r in nb.prange(len(so) - 1):
        k0 = so[r] + r; m = buf[k0]
        hs = np.empty(m + 1, np.uint64); hs[0] = H0
        for t in range(m):
            hs[t + 1] = mix(hs[t], buf[k0 + 1 + t])
        par_r[r] = -1; kpar[r] = 1
        for k in range(m - 1, 1, -1):
            i = np.searchsorted(Hs, hs[k])
            found = -1
            while i < len(Hs) and Hs[i] == hs[k]:
                r2 = Hr[i]
                if mlen[r2] == k:
                    k2 = so[r2] + r2; same = True
                    for t in range(k):
                        if buf[k2 + 1 + t] != buf[k0 + 1 + t]:
                            same = False; break
                    if same:
                        found = r2; break
                i += 1
            if found >= 0:
                par_r[r] = found; kpar[r] = k; break


@nb.njit(parallel=True, cache=True)
def make_steps(buf, so, mlen, kpar, stoff, parent, srid, sq, hsrc, hkey):
    for r in nb.prange(len(so) - 1):
        k0 = so[r] + r; m = mlen[r]
        hs = np.empty(m + 1, np.uint64); hs[0] = H0
        for t in range(m):
            hs[t + 1] = mix(hs[t], buf[k0 + 1 + t])
        w = stoff[r]
        for q in range(kpar[r], m):
            srid[w] = r; sq[w] = q; hsrc[w] = hs[q]
            hkey[w] = mix(hs[q + 1], 1000000 + step_flag(buf, k0, m, q, parent)); w += 1


@nb.njit(cache=True)
def find(rp, src, j, i):
    lo, hi = rp[j], rp[j + 1]
    while lo < hi:
        mid = (lo + hi) >> 1
        if src[mid] < i: lo = mid + 1
        else: hi = mid
    if lo < rp[j + 1] and src[lo] == i: return lo
    return -1


@nb.njit(cache=True)
def score(j, p, q, rp, src, off, V, Lrec, mus, thr):
    """(model 1's pooled dCFF median, both models > thr) for receiver j after p[0..q): model 2 summed first (sources in
    path order), then the last source added, as Build's sums."""
    L = Lrec[j]; T = np.zeros(L); S = np.zeros(L); nmu = len(mus)
    for t in range(q - 1):
        e = find(rp, src, j, p[t])
        if e < 0: continue
        o_ = off[e]
        for u in range(L):
            T[u] += V[o_ + u]; S[u] += V[o_ + L + u]
    y = np.empty(L * nmu)
    for im in range(nmu):
        for u in range(L): y[im * L + u] = T[u] - mus[im] * S[u]
    m2 = np.median(y)
    e = find(rp, src, j, p[q - 1])
    if e >= 0:
        o_ = off[e]
        for u in range(L):
            T[u] += V[o_ + u]; S[u] += V[o_ + L + u]
    for im in range(nmu):
        for u in range(L): y[im * L + u] = T[u] - mus[im] * S[u]
    m1 = np.median(y)
    return m1, (m1 > thr) and (m2 > thr) and q >= 2


@nb.njit(parallel=True, cache=True)
def entry_keys(gstart, gorder, srid, sq, buf, so, parent, psize, minper, ekey, ecode):
    """Each rupture-so-far's fault entry: the prefix through the current fault's first subsection, and the direction
    (2 for a one-subsection run so far); ecode -1 where Build allows no switch."""
    for g in nb.prange(len(gstart) - 1):
        w0 = gorder[gstart[g]]; r = srid[w0]; q = sq[w0]
        k0 = so[r] + r
        s = buf[k0 + q]
        c = 1; t = q - 2
        while t >= 0 and parent[buf[k0 + 1 + t]] == parent[s]:
            c += 1; t -= 1
        if q < 2 or c < min(minper, psize[s]):
            ecode[g] = -1; ekey[g] = 0; continue
        i0 = q - c
        d = 2
        if c >= 2:
            d = 0 if buf[k0 + 2 + i0] > buf[k0 + 1 + i0] else 1
        h = H0
        for t in range(i0 + 1):
            h = mix(h, buf[k0 + 1 + t])
        ekey[g] = mix(h, 5000000 + d); ecode[g] = d


@nb.njit(parallel=True, cache=True)
def ancestry(ents_r, ents_i0, buf, so, parent, swo, swd, ekeys_sorted, depth, anc, acum, rentry):
    """For each entry (its representative rupture ents_r and the current fault's first position ents_i0): the faults the
    rupture left before it, each's entry (anc, an index into the entries; -1 if missing) and the total jump before leaving
    it (acum); the total jump at the entry (rentry). anc and acum: row e, columns 0..depth[e]."""
    for e in nb.prange(len(ents_r)):
        r = ents_r[e]; i0 = ents_i0[e]; k0 = so[r] + r; m = buf[k0]
        h = H0; f = 0; a = 0; cum = 0
        hs = np.empty(i0 + 2, np.uint64); hs[0] = H0
        for t in range(i0 + 1):
            hs[t + 1] = mix(hs[t], buf[k0 + 1 + t])
        w = swo[r]
        for t in range(1, i0 + 1):
            if parent[buf[k0 + 1 + t]] != parent[buf[k0 + t]]:      # fault f runs a..t-1; t is the next fault's first
                L = t - a
                d = 2
                if L >= 2:
                    d = 0 if buf[k0 + 2 + a] > buf[k0 + 1 + a] else 1
                key = mix(hs[a + 1], 5000000 + d)
                i_ = np.searchsorted(ekeys_sorted, key)
                anc[e, f] = i_ if (i_ < len(ekeys_sorted) and ekeys_sorted[i_] == key) else -1
                acum[e, f] = cum
                cum += swd[w]; w += 1
                f += 1; a = t
        depth[e] = f; rentry[e] = cum


@nb.njit(cache=True)
def dirs_of(p, n, parent, out):
    for t in range(n):
        out[t] = 0
        if t + 1 < n and parent[p[t + 1]] == parent[p[t]]:
            out[t] = 0 if p[t + 1] > p[t] else 1
        elif t >= 1 and parent[p[t - 1]] == parent[p[t]]:
            out[t] = 0 if p[t] > p[t - 1] else 1


@nb.njit(cache=True)
def gok(j, e, pp, dr, ln, parent, fidx, U, KP, TOUCH, glob_, noind, costurn, kagan):
    """Build's globalOK: no indirect paths (touching), then direction and Kagan against every subsection so far."""
    pj = fidx[j]
    if noind:
        cur = parent[pp[ln - 1]]
        for t in range(ln):
            if parent[pp[t]] != cur and TOUCH[pj, fidx[pp[t]]]:
                return False
    if not glob_:
        return True
    sj = 1.0 if e == 0 else -1.0
    for t in range(ln):
        sp = 1.0 if dr[t] == 0 else -1.0
        dot = U[pp[t], 0] * U[j, 0] + U[pp[t], 1] * U[j, 1] + U[pp[t], 2] * U[j, 2]
        if sp * sj * dot <= costurn:
            return False
        if kagan < 180 and KP[fidx[pp[t]], pj] > kagan:
            return False
    return True


@nb.njit(cache=True)
def detour_ok(pj, dm, e, anc, acum, depth, rentry, pm_off, pm_len, pm_fault, pm_dm):
    """Build's detourOK: no fault left earlier had, in its plan, a crossing to fault pj shorter than the jumps taken
    from its departure to here, this one (dm) included."""
    for f in range(depth[e]):
        a = anc[e, f]
        if a < 0:
            continue
        for k in range(pm_off[a], pm_off[a] + pm_len[a]):
            if pm_fault[k] == pj:
                if pm_dm[k] < rentry[e] - acum[e, f] + dm:
                    return False
                break
    return True


@nb.njit(parallel=True, cache=True)
def kern(ents, estart, eorder, ecode, gstart, gorder, srid, sq, buf, so, mlen, swo, swq, swd, parent, psize, fidx, cp, cj,
         ce, cdm, U, KP, TOUCH, rp, src, off, V, Lrec, TOT, NPAR, P, flag, anc, acum, depth, rentry, pm_off, pm_len, pm_fault,
         pm_dm, out_n, out_fault, out_dm, minper, thr, mus, glob_, noind, detour, costurn, kagan):
    for ii in nb.prange(len(ents)):
        one_entry(ii, ents[ii], estart, eorder, ecode, gstart, gorder, srid, sq, buf, so, mlen, swo, swq, swd, parent, psize,
                  fidx, cp, cj, ce, cdm, U, KP, TOUCH, rp, src, off, V, Lrec, TOT, NPAR, P, flag, anc, acum, depth, rentry,
                  pm_off, pm_len, pm_fault, pm_dm, out_n, out_fault, out_dm, minper, thr, mus, glob_, noind, detour, costurn, kagan)


@nb.njit(cache=True)
def one_entry(ii, en, estart, eorder, ecode, gstart, gorder, srid, sq, buf, so, mlen, swo, swq, swd, parent, psize, fidx,
              cp, cj, ce, cdm, U, KP, TOUCH, rp, src, off, V, Lrec, TOT, NPAR, P, flag, anc, acum, depth, rentry, pm_off,
              pm_len, pm_fault, pm_dm, out_n, out_fault, out_dm, minper, thr, mus, glob_, noind, detour, costurn, kagan):
    """One fault entry: bestpair's plan (written to out_*[ii] for the faults after it), then the P of every step from
    every rupture-so-far from it. (A function of its own: inlined in the prange body, its locals were shared between
    threads.)"""
    NP = len(parent)
    g0 = eorder[estart[en]]; d = ecode[g0]
    w0 = gorder[gstart[g0]]; r0 = srid[w0]; q0 = sq[w0]; k0 = so[r0] + r0
    s_ = buf[k0 + q0]; c = 1; t = q0 - 2
    while t >= 0 and parent[buf[k0 + 1 + t]] == parent[s_]:
        c += 1; t -= 1
    i0 = q0 - c
    s0 = buf[k0 + 1 + i0]
    cap = i0 + 1 + psize[s0] + 1
    pp = np.empty(cap, np.int64); dr = np.zeros(cap, np.int64)
    for t in range(i0 + 1): pp[t] = buf[k0 + 1 + t]
    dirs_of(pp, i0, parent, dr)
    dr[i0] = 0 if d == 2 else d
    # ---- the plan (Build.plan): per landing fault the best (departure, landing) over the fault ahead
    slot = np.full(NPAR, -1, np.int64)
    bdep = np.empty(NPAR, np.int64); bj = np.empty(NPAR, np.int64); bv = np.empty(NPAR)
    bok = np.zeros((NPAR, 2), np.bool_); bdm = np.zeros((NPAR, 2), np.int64); nbst = 0
    x = s0; cl = 1; ln = i0 + 1
    ndd = 2 if d == 2 else 1
    while True:
        if cl >= min(minper, psize[x]) and ln > 1:
            for di in range(ndd):
                dd = di if d == 2 else d
                dr[ln - 1] = dd
                a = cp[2 * x + dd]; b = cp[2 * x + dd + 1]
                scj = np.empty(b - a, np.int64); nsc = 0
                for e_ in range(a, b):
                    j = cj[e_]; pj = parent[j]
                    if Lrec[j] == 0: continue
                    vis = False
                    for t in range(ln):
                        if parent[pp[t]] == pj:
                            vis = True; break
                    if vis: continue
                    dup = False
                    for t in range(nsc):
                        if scj[t] == j:
                            dup = True; break
                    if dup: continue
                    ok0 = False; ok1 = False; dm0 = 0; dm1 = 0
                    for e2 in range(a, b):
                        if cj[e2] == j:
                            if ce[e2] == 0:
                                dm0 = cdm[e2]
                                if not ok0 and gok(j, 0, pp, dr, ln, parent, fidx, U, KP, TOUCH, glob_, noind, costurn, kagan) \
                                        and (not detour or detour_ok(fidx[j], dm0, ii, anc, acum, depth, rentry, pm_off, pm_len, pm_fault, pm_dm)):
                                    ok0 = True
                            else:
                                dm1 = cdm[e2]
                                if not ok1 and gok(j, 1, pp, dr, ln, parent, fidx, U, KP, TOUCH, glob_, noind, costurn, kagan) \
                                        and (not detour or detour_ok(fidx[j], dm1, ii, anc, acum, depth, rentry, pm_off, pm_len, pm_fault, pm_dm)):
                                    ok1 = True
                    if not (ok0 or ok1): continue
                    scj[nsc] = j; nsc += 1
                    v, ps = score(j, pp, ln, rp, src, off, V, Lrec, mus, thr)
                    if not ps: continue
                    k = slot[fidx[j]]
                    if k < 0:
                        k = nbst; nbst += 1; slot[fidx[j]] = k
                    elif not (v > bv[k]):
                        continue
                    bdep[k] = x; bj[k] = j; bv[k] = v
                    bok[k, 0] = ok0; bok[k, 1] = ok1; bdm[k, 0] = dm0; bdm[k, 1] = dm1
        if d == 2: break
        nx = x + 1 if d == 0 else x - 1
        if nx < 0 or nx >= NP or parent[nx] != parent[x]: break
        pp[ln] = nx; dr[ln] = d; ln += 1; x = nx; cl += 1
    # the plan for the detour rule of the faults after: per landing fault, the shortest takeable direction's jump
    no = 0
    for k in range(nbst):
        best = -1
        for e in range(2):
            if bok[k, e] and (best < 0 or bdm[k, e] < best): best = bdm[k, e]
        if best >= 0:
            out_fault[ii, no] = fidx[bj[k]]; out_dm[ii, no] = best; no += 1
    out_n[ii] = no
    # ---- each rupture-so-far from this entry: its options and the P of its steps
    for gk in range(estart[en], estart[en + 1]):
        g = eorder[gk]
        wg = gorder[gstart[g]]; r = srid[wg]; q = sq[wg]
        s = buf[so[r] + r + q]
        R = 0
        for w in range(swo[r], swo[r + 1]):
            if swq[w] < q: R += swd[w]
        mx = -np.inf
        av = np.zeros((nbst, 2), np.bool_)
        for k in range(nbst):
            if bdep[k] != s: continue
            any_ = False
            for e in range(2):
                if bok[k, e] and R + bdm[k, e] <= TOT:
                    av[k, e] = True; any_ = True
            if any_ and bv[k] > mx: mx = bv[k]
        p = np.empty(q, np.int64)
        for t in range(q): p[t] = buf[so[r] + r + 1 + t]
        for u in range(gstart[g + 1] - gstart[g]):
            w = gorder[gstart[g] + u]; rr = srid[w]; kk = so[rr] + rr
            tk = buf[kk + 1 + q]; fl = step_flag(buf, kk, mlen[rr], q, parent)
            if fl == 3 and i0 == 0:                      # on the first fault section: free
                P[w] = 1.0; flag[w] = 8
            elif fl == 3:                                # continuing (one-subsection runs: its direction from the step)
                if Lrec[tk] > 0:
                    vc, cok = score(tk, p, q, rp, src, off, V, Lrec, mus, thr)
                else:
                    vc, cok = -np.inf, False
                if cok:
                    P[w] = vc / max(mx, vc); flag[w] = 2
                else:
                    P[w] = 0.0; flag[w] = 3
            else:
                vc = -np.inf; cok = False                # continuing ahead, as an option (direction known)
                if d != 2:
                    nx = s + 1 if d == 0 else s - 1
                    if nx >= 0 and nx < NP and parent[nx] == parent[s] and Lrec[nx] > 0:
                        vc, cok = score(nx, p, q, rp, src, off, V, Lrec, mus, thr)
                mxs = max(mx, vc) if cok else mx
                k = slot[fidx[tk]]
                if k >= 0 and bdep[k] == s and bj[k] == tk and ((fl == 2 and (av[k, 0] or av[k, 1])) or (fl < 2 and av[k, fl])):
                    P[w] = bv[k] / mxs; flag[w] = 4
                else:
                    P[w] = 0.0; flag[w] = 5


@nb.njit(parallel=True, cache=True)
def forced(groups, gstart, gorder, srid, sq, buf, so, mlen, parent, P, flag):
    for gi in nb.prange(len(groups)):
        g = groups[gi]; q = sq[gorder[gstart[g]]]
        for u in range(gstart[g + 1] - gstart[g]):
            w = gorder[gstart[g] + u]; rr = srid[w]
            if step_flag(buf, so[rr] + rr, mlen[rr], q, parent) == 3:
                P[w] = 1.0; flag[w] = 1
            else:
                P[w] = 0.0; flag[w] = 7


@nb.njit(cache=True)
def cumulate(order, buf, so, mlen, par_r, kpar, parent, ukeys, P, flag, cumA, unpl):
    for ii in range(len(order)):
        r = order[ii]; k0 = so[r] + r; m = mlen[r]
        hs = np.empty(m + 1, np.uint64); hs[0] = H0
        for t in range(m):
            hs[t + 1] = mix(hs[t], buf[k0 + 1 + t])
        A = 0.0; u = False
        if par_r[r] >= 0:
            A = cumA[par_r[r]]; u = unpl[par_r[r]]
        for q in range(kpar[r], m):
            key = mix(hs[q + 1], 1000000 + step_flag(buf, k0, m, q, parent))
            w = np.searchsorted(ukeys, key)
            A += math.log10(P[w]) if P[w] > 0 else -np.inf
            if flag[w] == 5 or flag[w] == 7:
                u = True
        cumA[r] = A; unpl[r] = u


# ---------------------------------------------------------------------------------------------------- one order
def one_order(buf, so, ctx, log, label, chunk=20000):
    """log10 P of every rupture in this order of travel, and whether any switch is not a planned option."""
    t0 = time.time()
    (parent, psize, fidx, cp, cj, ce, cdm, U, KP, TOUCH, rp, src, off, V, Lrec, TOT, nkeys, nvals, jk, n, minper, thr,
     mus, glob_, noind, detour, costurn, kagan) = ctx
    N = len(so) - 1
    c = np.zeros(N, np.int64); count_switches(buf, so, parent, c)
    swo = np.concatenate([[0], np.cumsum(c)]).astype(np.int64)
    swq = np.zeros(int(swo[-1]), np.int64); swd = np.zeros(int(swo[-1]), np.int64); miss = np.zeros(N, np.int8)
    switches(buf, so, parent, nkeys, nvals, jk, n, swo, swq, swd, miss)
    if miss.any():
        raise SystemExit(f'{int(miss.sum())} ruptures with a jump between subsections not in near.csv')
    hfull = np.empty(N, np.uint64); mlen = np.empty(N, np.int64)
    full_hash(buf, so, hfull, mlen)
    oH = np.argsort(hfull, kind='stable'); Hs = hfull[oH]
    if np.any(Hs[1:] == Hs[:-1]):
        raise SystemExit('two ruptures with the same path hash')
    par_r = np.empty(N, np.int64); kpar = np.empty(N, np.int64)
    find_parent(buf, so, Hs, oH.astype(np.int64), mlen, par_r, kpar)
    nst = mlen - kpar; stoff = np.concatenate([[0], np.cumsum(nst)]).astype(np.int64); NS = int(stoff[-1])
    srid = np.empty(NS, np.int64); sq = np.empty(NS, np.int64); hsrc = np.empty(NS, np.uint64); hkey = np.empty(NS, np.uint64)
    make_steps(buf, so, mlen, kpar, stoff, parent, srid, sq, hsrc, hkey)
    ukeys, ufirst = np.unique(hkey, return_index=True)
    srid, sq, hsrc = srid[ufirst], sq[ufirst], hsrc[ufirst]; del hkey
    US = len(ukeys)
    gorder = np.argsort(hsrc, kind='stable'); hs_ = hsrc[gorder]
    gstart = np.concatenate([[0], np.flatnonzero(hs_[1:] != hs_[:-1]) + 1, [US]]).astype(np.int64); G = len(gstart) - 1
    del hs_, hsrc
    ekey = np.zeros(G, np.uint64); ecode = np.zeros(G, np.int64)
    entry_keys(gstart, gorder, srid, sq, buf, so, parent, psize, minper, ekey, ecode)
    alw = np.flatnonzero(ecode >= 0)
    eorder = alw[np.argsort(ekey[alw], kind='stable')]; ek = ekey[eorder]
    estart = np.concatenate([[0], np.flatnonzero(ek[1:] != ek[:-1]) + 1, [len(eorder)]]).astype(np.int64); E = len(estart) - 1
    ekeys_sorted = ek[estart[:-1]]
    # each entry's representative rupture and the current fault's first position
    g0 = eorder[estart[:-1]]; w0 = gorder[gstart[g0]]
    ents_r = srid[w0]; q0 = sq[w0]
    ents_i0 = np.empty(E, np.int64)
    for e in range(E):                                            # (cheap: one pass back along the current fault)
        r = ents_r[e]; k0 = so[r] + r; q = q0[e]; s = buf[k0 + q]; t = q - 2; cc = 1
        while t >= 0 and parent[buf[k0 + 1 + t]] == parent[s]:
            cc += 1; t -= 1
        ents_i0[e] = q - cc
    log(f'{label}: {N:,} ruptures, {int(swo[-1]):,} switches; {US:,} distinct steps, {G:,} ruptures-so-far '
        f'({len(alw):,} where Build allows a switch) from {E:,} fault entries; {time.time() - t0:.0f} s')
    maxf = int(c.max()) + 1 if N else 1
    depth = np.zeros(E, np.int64); anc = np.full((E, maxf), -1, np.int64); acum = np.zeros((E, maxf), np.int64)
    rentry = np.zeros(E, np.int64)
    ancestry(ents_r, ents_i0, buf, so, parent, swo, swd, ekeys_sorted, depth, anc, acum, rentry)
    nmiss = int(np.sum((anc[:, :maxf] >= 0).sum(1) != depth))
    if nmiss:      # a fault left where Build allows no switch: every rupture through it has a switch flagged 7 (unplanned)
        log(f'  {label}: {nmiss:,} fault entries after a switch Build does not allow')
    P = np.full(US, np.nan); flag = np.zeros(US, np.int8)
    forced(np.flatnonzero(ecode < 0), gstart, gorder, srid, sq, buf, so, mlen, parent, P, flag)
    NPAR = KP.shape[0]
    pm_off = np.zeros(E, np.int64); pm_len = np.zeros(E, np.int64)
    pm_fault = np.zeros(0, np.int64); pm_dm = np.zeros(0, np.int64)
    t1 = time.time()
    for f in range(int(depth.max()) + 1 if E else 0):            # waves: by the number of faults left before the entry
        wave = np.flatnonzero(depth == f)
        for c0 in range(0, len(wave), chunk):
            ents = wave[c0:c0 + chunk]
            out_n = np.zeros(len(ents), np.int64)
            out_fault = np.zeros((len(ents), NPAR), np.int64); out_dm = np.zeros((len(ents), NPAR), np.int64)
            # each entry in this chunk reads only the plans of earlier waves; its own row ii of out_* (ii: its place here)
            anc_c = anc[ents]; acum_c = acum[ents]; depth_c = depth[ents]; rentry_c = rentry[ents]
            kern(ents, estart, eorder, ecode, gstart, gorder, srid, sq, buf, so, mlen, swo, swq, swd, parent, psize, fidx, cp,
                 cj, ce, cdm, U, KP, TOUCH, rp, src, off, V, Lrec, TOT, NPAR, P, flag, anc_c, acum_c, depth_c, rentry_c,
                 pm_off, pm_len, pm_fault, pm_dm, out_n, out_fault, out_dm, minper, thr, mus, glob_, noind, detour, costurn, kagan)
            mask = np.arange(NPAR)[None, :] < out_n[:, None]
            pm_off[ents] = len(pm_fault) + np.concatenate([[0], np.cumsum(out_n)[:-1]])
            pm_len[ents] = out_n
            pm_fault = np.concatenate([pm_fault, out_fault[mask]]); pm_dm = np.concatenate([pm_dm, out_dm[mask]])
        log(f'  {label}: wave {f} ({len(wave):,} entries with {f} faults left before them) done; {time.time() - t1:.0f} s')
    if np.any(flag == 0) or np.any(~np.isfinite(P)):
        raise SystemExit(f'{label}: {int(np.sum(flag == 0))} steps not scored')
    names = {1: 'no switch allowed: P = 1', 8: 'continuing on the first fault section: P = 1', 2: 'continuing, passes',
             3: 'continuing, fails the test: P = 0', 4: 'switch, planned', 5: 'switch, not a planned option: P = 0',
             7: 'switch where Build allows none: P = 0'}
    for k, v in names.items():
        x = P[flag == k]
        if len(x):
            log(f'  {v:46s} {len(x):>11,}  P median {np.median(x):.3f}, P = 1 {np.mean(x >= 0.9999)*100:5.1f}%, '
                f'P < 0.1 {np.mean(x < 0.1)*100:5.1f}%')
    order = np.argsort(mlen, kind='stable')
    cumA = np.zeros(N); unpl = np.zeros(N, np.bool_)
    cumulate(order, buf, so, mlen, par_r, kpar, parent, ukeys, P, flag, cumA, unpl)
    log(f'  {label}: ruptures with P = 0 {np.mean(np.isneginf(cumA)):.1%}; with a switch that is not a planned option '
        f'{int(unpl.sum()):,}; {time.time() - t0:.0f} s')
    return cumA, unpl


def main():
    args = [a for a in sys.argv[1:] if a != '--no-detour']
    if len(args) != 3:
        raise SystemExit(__doc__)
    run, geom, stiff = args
    detour = '--no-detour' not in sys.argv
    lines = []
    def log(s):
        print(s, flush=True); lines.append(s)
    t0 = time.time()
    st = settings(run)
    W = Work(geom, st['subset'])
    cp, cj, ce, cdm = candidates(W, st['dist'], st['turn'], st['kagan'], st['tol'])
    fidx, KP, TOUCH, U = fault_tables(W, st['tol'], st['glob'], st['kagan'])
    rp, src, off, V, Lrec = stiffness(stiff, W.ins)
    nkeys, nvals = near_keys(W)
    jk = junction_keys(W, st['tol'])
    parent = W.parent.astype(np.int64); psize = W.psize.astype(np.int64)
    nmu = int(round(st['mumax'] * 100)) + 1
    mus = np.arange(nmu) * 0.01
    TOT = int(round(st['cumjump'] * 1000)) if st['cumjump'] else 2 ** 62
    ctx = (parent, psize, fidx, cp, cj, ce, cdm, U, KP, TOUCH, rp, src, off, V, Lrec, TOT, nkeys, nvals, jk, W.n,
           int(st['minper']), float(st['thr']), mus, bool(st['glob']), bool(st['noindirect']), bool(st['noindirect']) and detour,
           math.cos(math.radians(st['turn'])), float(st['kagan']))
    log(f'relative Coulomb P, {os.path.basename(os.path.normpath(run))}: candidates {len(cj):,}, stiffness pairs {len(src):,}; '
        f'MIN_PER_FAULT {st["minper"]}, DCFF_MIN_MPA {st["thr"]:g}, TOTAL_JUMP_KM {st["cumjump"]}'
        f'{"" if detour else "; without the detour rule (--no-detour: a build made before 2026-12-14)"}; {time.time() - t0:.0f} s')
    buf = read_bin(os.path.join(run, 'ruptures_all.bin')); so = offsets(buf).astype(np.int64)
    LS, US_ = one_order(buf, so, ctx, log, 'stored order')
    if US_.any():
        raise SystemExit(f'{int(US_.sum()):,} ruptures in their stored order have a switch that is not one of bestpair\'s '
                         f'planned options: the plans here do not reproduce Build\'s (relative_p.log)')
    rev = np.empty_like(buf); reverse_paths(buf, so, rev); del buf
    LR, UR = one_order(rev, so, ctx, log, 'reversed order')
    ok = ~UR
    L = np.where(ok, np.maximum(LS, LR), LS)
    log(f'combined: reversed order buildable for {ok.sum():,} ({ok.mean():.1%}), higher for {np.sum(ok & (LR > LS)):,}; '
        f'P = 0 {np.mean(np.isneginf(L)):.1%}; sum of P {math.fsum((10.0 ** L).tolist()):,.1f}; {time.time() - t0:.0f} s')
    np.savez(os.path.join(run, 'relative_p.npz'), logP=L, logP_stored=LS, logP_reversed=LR, reversed_ok=ok)
    open(os.path.join(run, 'relative_p.log'), 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
