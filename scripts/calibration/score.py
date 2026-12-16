import json, struct, glob, sys, numpy as np
C = sys.argv[1]
cfgs = json.load(open(f'{C}/configs.json'))
stiff = {}
for f in glob.glob(f'{C}/stiff/stiff_*.bin'):
    b = open(f, 'rb').read(); p = 0
    while p < len(b):
        j, i, L = struct.unpack_from('>iii', b, p); p += 13
        v = np.frombuffer(b, dtype='>f4', count=2 * L, offset=p).astype(np.float64); p += 8 * L
        stiff.setdefault(j, {})[i] = (v[:L], v[L:])
mus = 0.01 * np.arange(101)
def score(j, sources):
    T = sum(stiff[j][s][0] for s in sources); S = sum(stiff[j][s][1] for s in sources)
    return float(np.median(T[:, None] - mus[None, :] * S[:, None])), float(np.median(T)), float(np.median(-S))
rows = []
for c in cfgs:
    for n in (2, 4, 8):
        src = c['src'][-n:]
        sc = [score(j, src) for j in c['rec']]
        best = max(range(len(sc)), key=lambda q: sc[q][0])
        rows.append(dict({k: c[k] for k in c if k not in ('src', 'rec')}, src_km=10 * n, best_sub=best,
                         s=sc[best][0], s_first=sc[0][0], shear=sc[best][1], unclamp=sc[best][2]))
json.dump(rows, open(f'{C}/scores.json', 'w'))
import pandas as pd
d = pd.DataFrame(rows)
pd.set_option('display.width', 250)
for n in (20, 40, 80):
    x = d[(d.kind == 'step') & (d.src_km == n)].pivot_table(index='w', columns=['side', 'overlap'], values='s')
    print(f'\nSTEPS, source {n} km: best-landing median dCFF per 1 m slip (MPa)'); print(x.round(4).to_string())
for n in (20, 40, 80):
    x = d[(d.kind == 'bend') & (d.src_km == n)].pivot_table(index='A', columns='side', values='s')
    print(f'\nBENDS, source {n} km'); print(x.round(4).to_string())
