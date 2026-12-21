"""The jump-to-length penalty h(x) (2026-12-19, the user's choice; the notebook's JUMP_TO_LENGTH_PENALTY): a factor on
each rupture's P, before the thinning by cost, that grows as its total jump outgrows its on-fault length. In place of
the fixed ratio cap (MAX_JUMP_TO_LENGTH, retired the same day, which stays the fallback): more severe above a ratio of
1 and graded below it.

x = R / L: R a rupture's total jump, L its on-fault length. For the model, R the jumps summed on the fault traces (as the
budget counts them) and L the summed lengths of its subsections; for the data, R the gaps and steps crossed and L the
surface rupture length less its gaps.

The data: Biasi & Wesnousky (2016), Tables 1-2 (bw2016_events.csv): their 75 ruptures, of which 56 crossed a gap or a
step (34 strike-slip, 22 dip-slip, normal and reverse pooled). Per class, x among those with a jump is fitted by a
lognormal (maximum likelihood: mu the mean of ln x, sigma their root-mean-square deviation); a fixed ratio has no support
(their total jumps are 1-28 km at every length, 4 to 420 km), but their ratios fall smoothly, none above 0.81.
Rodriguez Padilla et al.'s (2024) are not used: their surface gaps on single continuous faults (Yushu, Denali) are not
jumps between a fault model's faults.

    h_c(x) = min(1, 2 S_c(x)),   S_c(x) = Pr(t_(n-1) >= (ln x - mu) / (sigma sqrt(1 + 1/n))),
the predictive exceedance of the fit (Student t with n - 1 degrees of freedom), doubled and capped: 1 (no penalty) up to
the median ratio (strike-slip 0.049, dip-slip 0.18), then falling (at x = 1, 0.015 strike-slip and 0.11 dip-slip; at 6,
2.6e-4 and 2.6e-3). A rupture blends the two in logs by its strike-slip share w, the mean of thinning.ss_share (2026-12-22) over its
subsections: ln h = w ln h_SS + (1 - w) ln h_DS. A rupture without a jump (R = 0) has h = 1.

The thinning (scripts/cost_cut.py --jump-to-length FIT_JSON) takes P h in place of Build's P throughout: the order, the
floor and the costs. Build's P (ruptures_all_relp.bin) is unchanged. Tried on the 75 km benchmark of 2026-12-19
(1797637279) at 1e-5: 90,436 kept (165,475 without; 148,249 with the ratio cap); 12 with 70-75 km of total jump (3,978;
1,347).

    python jump_to_length.py [OUT_JSON]     prints the fit (and writes it)"""
import csv, json, math, os, sys
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
EVENTS = os.path.join(HERE, 'bw2016_events.csv')


def events(path=EVENTS):
    """B&W 2016's ruptures: (event, class 'SS' or 'DS', length km, gaps km, steps km), and x = R / (length - gaps)"""
    out = []
    with open(path) as f:
        for r in csv.DictReader(l for l in f if not l.startswith('#')):
            nums = lambda s: [float(v) for v in s.split(';') if v]
            g, s = nums(r['gaps_km']), nums(r['steps_km'])
            L = float(r['length_km'])
            out.append(dict(event=int(r['event']), cls='SS' if r['mech'] == 'S' else 'DS', L=L, gaps=g, steps=s,
                            x=(sum(g) + sum(s)) / (L - sum(g))))
    return out


def fit(path=EVENTS):
    """Per class, the lognormal fit to x among the ruptures with a jump: dict(mu, sigma, n)"""
    ev = events(path)
    res = {}
    for c in ('SS', 'DS'):
        lx = np.log([e['x'] for e in ev if e['cls'] == c and e['x'] > 0])
        mu = float(lx.mean())
        res[c] = dict(mu=mu, sigma=float(math.sqrt(np.mean((lx - mu) ** 2))), n=int(len(lx)))
    return res


def write_fit(path, events_path=EVENTS):
    """The fit as the thinning reads it (cost_cut.py --jump-to-length): JSON"""
    f = fit(events_path)
    json.dump(dict(form='h = min(1, 2 S(x)), S the Student t (n - 1 dof) exceedance of (ln x - mu) / (sigma sqrt(1 + 1/n)); '
                        'ln h = w ln h_SS + (1 - w) ln h_DS, w the mean strike-slip share over the subsections (the run\'s STRIKE_SLIP_SHARE); h = 1 at x = 0',
                   data='Biasi & Wesnousky (2016) Tables 1-2, the ruptures with a gap or step crossed (bw2016_events.csv)',
                   **f), open(path, 'w'), indent=1)
    return path


def log_h1(x, c):
    """ln h for one class c (dict mu, sigma, n) at ratios x > 0"""
    z = (np.log(x) - c['mu']) / (c['sigma'] * math.sqrt(1 + 1 / c['n']))
    return np.minimum(0.0, math.log(2) + stats.t.logsf(z, c['n'] - 1))


def log_h(x, w, f):
    """ln h for ratios x (0 for none) and strike-slip shares w, from a fit f (dict with 'SS' and 'DS')"""
    x, w = np.asarray(x, float), np.asarray(w, float)
    out = np.zeros(len(x))
    j = x > 0
    out[j] = w[j] * log_h1(x[j], f['SS']) + (1 - w[j]) * log_h1(x[j], f['DS'])
    return out


if __name__ == '__main__':
    f = fit()
    for c, v in f.items():
        print(f"{c}: n {v['n']}, median ratio {math.exp(v['mu']):.3f}, sigma {v['sigma']:.3f}; h at 0.3, 1, 2, 6: "
              + ', '.join(f'{math.exp(float(log_h1(np.array([x]), v)[0])):.2e}' for x in (0.3, 1, 2, 6)))
    if len(sys.argv) > 1:
        print('written', write_fit(sys.argv[1]))
