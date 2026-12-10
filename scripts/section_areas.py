"""Each subsection's area (km2) from a fault-sections GeoJSON, as OpenSHA computes it and the export stores it (2026-12-08):
great-circle trace length x down-dip width ((LowDepth - UpDepth) / sin(dip)) x (1 - AseismicSlipFactor). On the 387k
fault model, rupture areas from these match the exported properties.csv to 1e-6. Build reads them under JUMP_LIMIT
'stress' (a rupture's slip so far).

    python section_areas.py FAULT_SECTIONS OUT.csv
"""
import json
import math
import sys

R_EARTH_KM = 6371.0


def section_areas(fault_sections, lengths=False):
    """Areas (km2) in the order of the file's features (the subsection ids); with lengths, the trace lengths (km) instead."""
    out = []
    for f in json.load(open(fault_sections))['features']:
        p = f['properties']
        c = f['geometry']['coordinates']
        if f['geometry']['type'] == 'MultiLineString':
            c = [x for part in c for x in part]
        L = 0.0
        for (lo1, la1), (lo2, la2) in zip(c[:-1], c[1:]):
            lo1, la1, lo2, la2 = (math.radians(v) for v in (lo1, la1, lo2, la2))
            L += R_EARTH_KM * 2 * math.asin(math.sqrt(math.sin((la2 - la1) / 2) ** 2
                                                       + math.cos(la1) * math.cos(la2) * math.sin((lo2 - lo1) / 2) ** 2))
        ddw = (p['LowDepth'] - p['UpDepth']) / math.sin(math.radians(p['DipDeg']))
        out.append(L if lengths else L * ddw * (1 - (p.get('AseismicSlipFactor') or 0.0)))
    return out


def write_lengths(fault_sections, path):
    """Each subsection's great-circle trace length (km), as OpenSHA measures it: Build's on-fault length (LENGTH_RULE)."""
    with open(path, 'w') as f:
        f.write('id,length_km\n')
        for i, a in enumerate(section_areas(fault_sections, lengths=True)):
            f.write(f'{i},{a!r}\n')
    return path


def write_areas(fault_sections, path):
    with open(path, 'w') as f:
        f.write('id,area_km2\n')
        for i, a in enumerate(section_areas(fault_sections)):
            f.write(f'{i},{a!r}\n')
    return path


if __name__ == '__main__':
    write_areas(sys.argv[1], sys.argv[2])
