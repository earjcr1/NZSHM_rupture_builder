"""Synthetic step and bend configurations as an NZ-style subsection geojson, for Stiff.java: vertical right-lateral faults
(rake 180), 0-20 km deep, 10 km subsections. Each configuration: an 80 km source fault (8 subsections) ending at the
origin heading east, and a 40 km receiver fault (4 subsections). Configurations are placed far apart (no interactions
are computed between them: Stiff's 150 km source radius)."""
import json, math, sys
out = sys.argv[1]
SUB, NSRC, NREC, LOW = 10.0, 8, 4, 20.0
configs = []
for side in ('releasing', 'restraining'):          # right-lateral heading east: a step to the right (south) releases
    for ov in ('0', 'w'):
        for w in (0.5, 1, 1.5, 2, 3, 4, 5, 6, 8, 10, 15, 20):
            configs.append(dict(kind='step', side=side, overlap=ov, w=w))
for side in ('releasing', 'restraining'):          # a bend to the right (south) releases
    for A in (5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 90):
        configs.append(dict(kind='bend', side=side, A=A))
feats, cfg_out = [], []
fid = pid = 0
for k, c in enumerate(configs):
    lat0, lon0 = -44.0 + 4.0 * (k // 10), 150.0 + 5.0 * (k % 10)
    def ll(x, y):           # km east, km north of the configuration's origin -> lon, lat
        return [lon0 + x / (111.32 * math.cos(math.radians(lat0))), lat0 + y / 111.32]
    def fault(pts_km, name):
        global fid, pid
        ids = []
        for s in range(len(pts_km) - 1):
            (x0, y0), (x1, y1) = pts_km[s], pts_km[s + 1]
            az = math.degrees(math.atan2(x1 - x0, y1 - y0)) % 360
            feats.append(dict(type='Feature', id=fid, properties=dict(
                FaultID=fid, FaultName=f'{name}, Subsection {s}', DipDeg=90.0, Rake=180.0, LowDepth=LOW, UpDepth=0.0,
                DipDir=(az + 90) % 360, AseismicSlipFactor=0.0, CouplingCoeff=1.0, SlipRate=10.0, ParentID=pid,
                ParentName=name, SubSectIndex=s, SubSectIndexAlong=s, SubSectIndexDown=-1, SlipRateStdDev=1.0,
                Partition='CRUSTAL', Domain='0'), geometry=dict(type='LineString', coordinates=[ll(x0, y0), ll(x1, y1)])))
            ids.append(fid); fid += 1
        pid += 1
        return ids
    src = fault([(-SUB * (NSRC - i), 0.0) for i in range(NSRC + 1)], f'cfg{k} source')
    if c['kind'] == 'step':
        y = -c['w'] if c['side'] == 'releasing' else c['w']
        x0 = -(c['w'] if c['overlap'] == 'w' else 0.0)
        rec = fault([(x0 + SUB * i, y) for i in range(NREC + 1)], f'cfg{k} receiver')
    else:
        th = math.radians(-c['A'] if c['side'] == 'releasing' else c['A'])    # counterclockwise from east
        rec = fault([(SUB * i * math.cos(th), SUB * i * math.sin(th)) for i in range(NREC + 1)], f'cfg{k} receiver')
    cfg_out.append(dict(c, src=src, rec=rec))
json.dump(dict(type='FeatureCollection', features=feats), open(f'{out}/fault_sections.geojson', 'w'))
json.dump(cfg_out, open(f'{out}/configs.json', 'w'), indent=0)
with open(f'{out}/near.csv', 'w') as f:      # Stiff's receivers: each receiver-fault subsection
    f.write('i,j,dist_km\n')
    for c in cfg_out:
        for j in c['rec']:
            f.write(f'{j},{j},0.0\n')
print(len(configs), 'configurations,', fid, 'subsections')
