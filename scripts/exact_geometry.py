"""Exact contact geometry for the rupture builder (2026-12-07): OpenSHA's subsection surfaces without its 1 km grid.

Surfaces as OpenSHA's Stirling surface defines them: each trace vertex (UpDepth) projected down dip along DipDir on the
sphere (R = 6371.0072 km, as LocationUtils) to LowDepth; flat panels between consecutive vertices, split into triangles.
Edge midpoints match OpenSHA's gridded surface to < 1 m, and its grids never read shorter than these distances (the 1 km
grid reads up to ~0.7 km longer). Distances are computed in a local azimuthal frame centred on each pair (< 1 m error).

Writes, for pairs of subsections on different faults with OpenSHA distance <= 3 km in near.csv (exact <= ~2.3 km):
  contacts.csv  i, j, dist_km: exact closest approach of the two surfaces (the no-indirect-paths rule, TOUCH)
  edge_gaps.csv i, ei, j, ej, gap_km: exact closest approach of edge ei of i and edge ej of j (0 start, 1 end of the
                trace; each edge top to bottom), for gaps <= 2 km (the junction test)
and, for every pair in near.csv (2026-12-18, the user's choice: the empirical probability charges a jump its distance on
the fault traces, as Biasi & Wesnousky and Rodriguez Padilla et al. measured theirs; the 3D distance still sets the
candidates, the budget and the junctions):
  trace_dist.csv i, j, trace_km: exact closest approach of the two subsections' surface traces in map view (the geojson
                LineStrings, in the pair's azimuthal frame; 0 where they cross or touch)
Usage: python exact_geometry.py fault_sections.geojson work_dir
"""
import sys, json, numpy as np, pandas as pd
R = 6371.0072
def dest(lon,lat,az,d):
    la,lo,az,dd=np.radians(lat),np.radians(lon),np.radians(az),d/R
    la2=np.arcsin(np.sin(la)*np.cos(dd)+np.cos(la)*np.sin(dd)*np.cos(az))
    lo2=lo+np.arctan2(np.sin(az)*np.sin(dd)*np.cos(la),np.cos(dd)-np.sin(la)*np.sin(la2))
    return np.degrees(lo2),np.degrees(la2)
def frame(lon0,lat0):
    l0,p0=np.radians(lon0),np.radians(lat0)
    def xyz(lon,lat,dep):
        la,lo=np.radians(lat),np.radians(lon)
        a=np.sin((la-p0)/2)**2+np.cos(p0)*np.cos(la)*np.sin((lo-l0)/2)**2; d=2*R*np.arcsin(np.sqrt(np.clip(a,0,1)))
        az=np.arctan2(np.sin(lo-l0)*np.cos(la),np.cos(p0)*np.sin(la)-np.sin(p0)*np.cos(la)*np.cos(lo-l0))
        return np.c_[d*np.sin(az),d*np.cos(az),-np.asarray(dep,float)*np.ones_like(d)]
    return xyz
# ---- primitives (Ericson, Real-Time Collision Detection) ----
def segseg(p1,q1,p2,q2):
    d1,d2,r=q1-p1,q2-p2,p1-p2; a,e,f=d1@d1,d2@d2,d2@r
    if a<1e-18 and e<1e-18: return np.linalg.norm(r)
    if a<1e-18: s=0.0; t=np.clip(f/e,0,1)
    else:
        c=d1@r
        if e<1e-18: t=0.0; s=np.clip(-c/a,0,1)
        else:
            b=d1@d2; den=a*e-b*b; s=np.clip((b*f-c*e)/den,0,1) if den>1e-18 else 0.0
            t=(b*s+f)/e
            if t<0: t=0.0; s=np.clip(-c/a,0,1)
            elif t>1: t=1.0; s=np.clip((b-c)/a,0,1)
    return np.linalg.norm(p1+d1*s-(p2+d2*t))
def pttri(p,a,b,c):
    ab,ac,ap=b-a,c-a,p-a; d1,d2=ab@ap,ac@ap
    if d1<=0 and d2<=0: return np.linalg.norm(p-a)
    bp=p-b; d3,d4=ab@bp,ac@bp
    if d3>=0 and d4<=d3: return np.linalg.norm(p-b)
    vc=d1*d4-d3*d2
    if vc<=0 and d1>=0 and d3<=0: return np.linalg.norm(p-(a+ab*d1/(d1-d3)))
    cp=p-c; d5,d6=ab@cp,ac@cp
    if d6>=0 and d5<=d6: return np.linalg.norm(p-c)
    vb=d5*d2-d1*d6
    if vb<=0 and d2>=0 and d6<=0: return np.linalg.norm(p-(a+ac*d2/(d2-d6)))
    va=d3*d6-d5*d4
    if va<=0 and (d4-d3)>=0 and (d5-d6)>=0: return np.linalg.norm(p-(b+(c-b)*(d4-d3)/((d4-d3)+(d5-d6))))
    den=1/(va+vb+vc); return np.linalg.norm(p-(a+ab*vb*den+ac*vc*den))
def segtri_hit(p,q,a,b,c):
    d=q-p; e1,e2=b-a,c-a; h=np.cross(d,e2); det=e1@h
    if abs(det)<1e-14: return False
    s=p-a; u=(s@h)/det
    if u<0 or u>1: return False
    qq=np.cross(s,e1); v=(d@qq)/det
    if v<0 or u+v>1: return False
    t=(e2@qq)/det; return 0<=t<=1
def tritri(T1,T2):
    for (A,B) in ((T1,T2),(T2,T1)):
        for k in range(3):
            if segtri_hit(A[k],A[(k+1)%3],*B): return 0.0
    m=min(pttri(v,*T2) for v in T1); m=min(m,min(pttri(v,*T1) for v in T2))
    for k in range(3):
        for l in range(3): m=min(m,segseg(T1[k],T1[(k+1)%3],T2[l],T2[(l+1)%3]))
    return m

def polydist(A, B):
    """closest approach of two polylines in the plane (rows x, y): 0 if two of their segments cross, else the least
    distance from a vertex of one to a segment of the other"""
    a0, a1, b0, b1 = A[:-1], A[1:], B[:-1], B[1:]
    def orient(p, q, r):   # sign of the turn p -> q -> r, every p, q (rows) against every r
        return (q[:, None, 0] - p[:, None, 0]) * (r[None, :, 1] - p[:, None, 1]) - (q[:, None, 1] - p[:, None, 1]) * (r[None, :, 0] - p[:, None, 0])
    o1, o2 = orient(a0, a1, b0), orient(a0, a1, b1)
    o3, o4 = orient(b0, b1, a0).T, orient(b0, b1, a1).T
    if ((o1 * o2 < 0) & (o3 * o4 < 0)).any():
        return 0.0
    def ptseg(P, s0, s1):  # every point of P to every segment s0 -> s1
        v = s1 - s0; L2 = (v * v).sum(1)
        t = ((P[:, None, :] - s0[None]) * v[None]).sum(2) / np.where(L2 > 0, L2, 1)[None]
        t = np.clip(t, 0, 1); q = s0[None] + t[..., None] * v[None]
        return np.sqrt(((P[:, None, :] - q) ** 2).sum(2)).min()
    return float(min(ptseg(A, b0, b1), ptseg(B, a0, a1)))

def surfaces(F):
    SUB = []
    for f in F:
        p = f['properties']; c = np.array(f['geometry']['coordinates'], float)
        h = 0.0 if p['DipDeg'] >= 90 else (p['LowDepth'] - p['UpDepth']) / np.tan(np.radians(p['DipDeg']))
        blo, bla = dest(c[:, 0], c[:, 1], p['DipDir'], h)
        SUB.append(dict(tlon=c[:, 0], tlat=c[:, 1], blon=blo, blat=bla, up=p['UpDepth'], lo=p['LowDepth']))
    return SUB

def main(geojson, work):
    F = json.load(open(geojson))['features']
    assert all(f['properties']['FaultID'] == i for i, f in enumerate(F)), 'FaultID must equal the feature index'
    SUB = surfaces(F)
    def surf(i, xyz): S = SUB[i]; return xyz(S['tlon'], S['tlat'], S['up']), xyz(S['blon'], S['blat'], S['lo'])
    def tris(i, xyz):
        T, B = surf(i, xyz); out = []
        for k in range(len(T) - 1): out += [(T[k], T[k+1], B[k+1]), (T[k], B[k+1], B[k])]
        return out
    near_all = pd.read_csv(f'{work}/near.csv'); near = near_all[near_all.dist_km <= 3.0]
    tr = []
    for i, j in zip(near_all.i.values, near_all.j.values):
        xyz = frame(SUB[i]['tlon'][0], SUB[i]['tlat'][0])
        A = xyz(SUB[i]['tlon'], SUB[i]['tlat'], 0.0)[:, :2]; B = xyz(SUB[j]['tlon'], SUB[j]['tlat'], 0.0)[:, :2]
        tr.append((i, j, polydist(A, B)))
    pd.DataFrame(tr, columns=['i', 'j', 'trace_km']).to_csv(f'{work}/trace_dist.csv', index=False, float_format='%.4f')
    print(f'trace distances for {len(tr):,} subsection pairs')
    con, gaps = [], []
    for i, j in zip(near.i.values, near.j.values):
        xyz = frame(SUB[i]['tlon'][0], SUB[i]['tlat'][0])
        A, B = tris(i, xyz), tris(j, xyz)
        con.append((i, j, min(tritri(a, b) for a in A for b in B)))
        Ti, Bi = surf(i, xyz); Tj, Bj = surf(j, xyz)
        for ei, ki in ((0, 0), (1, -1)):
            for ej, kj in ((0, 0), (1, -1)):
                g = segseg(Ti[ki], Bi[ki], Tj[kj], Bj[kj])
                if g <= 2.0: gaps.append((i, ei, j, ej, g))
    pd.DataFrame(con, columns=['i', 'j', 'dist_km']).to_csv(f'{work}/contacts.csv', index=False, float_format='%.4f')
    pd.DataFrame(gaps, columns=['i', 'ei', 'j', 'ej', 'gap_km']).to_csv(f'{work}/edge_gaps.csv', index=False, float_format='%.4f')
    print(f'exact contacts for {len(con):,} subsection pairs; {len(gaps):,} edge pairs within 2 km')

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
