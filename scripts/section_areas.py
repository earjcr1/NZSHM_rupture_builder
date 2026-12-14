"""Each subsection's area (km2) from a fault-sections GeoJSON, as OpenSHA computes it and the export stores it (2026-12-08):
great-circle trace length x down-dip width ((LowDepth - UpDepth) / sin(dip)) x (1 - AseismicSlipFactor). On the 387k
fault model, rupture areas from these match the exported properties.csv to 1e-6. thinning.py uses the areas and lengths;
Build reads the down-dip widths alone, for its width rule (write_widths). (Build read the areas under JUMP_LIMIT 'stress'
and 'cff_01_C', both removed 2026-12-14.)

    python section_areas.py FAULT_SECTIONS OUT.csv
"""
import json
import math
import sys

R_EARTH_KM = 6371.0


def section_areas(fault_sections, widths=False, lengths=False):
    """Areas (km2) in the order of the file's features (the subsection ids); with widths, the down-dip widths (km) instead;
    with lengths, the great-circle trace lengths (km) instead (thinning.py's on-fault length)."""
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
        out.append(ddw if widths else L if lengths else L * ddw * (1 - (p.get('AseismicSlipFactor') or 0.0)))
    return out


def write_widths(fault_sections, path):
    """Each subsection's down-dip width (km), (LowDepth - UpDepth) / sin(dip), and trace length (km): Build's width rule
    (WIDTH_RULE; 'total' weights the widths by the lengths)."""
    with open(path, 'w') as f:
        f.write('id,width_km,length_km\n')
        for i, (w, l) in enumerate(zip(section_areas(fault_sections, widths=True), section_areas(fault_sections, lengths=True))):
            f.write(f'{i},{w!r},{l!r}\n')
    return path


def write_areas(fault_sections, path):
    with open(path, 'w') as f:
        f.write('id,area_km2\n')
        for i, a in enumerate(section_areas(fault_sections)):
            f.write(f'{i},{a!r}\n')
    return path


if __name__ == '__main__':
    write_areas(sys.argv[1], sys.argv[2])
