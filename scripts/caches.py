"""Labeled caches (2026-12-07): each cache lives in its own folder under WORK_DIR/caches/, named after everything that
shapes its contents, so that a change to any of them gives a new folder and nothing is ever overwritten or reused wrongly.

  geometry_fs-<fault sections>_near<NEAR_KM>_code-<code>/    geom.csv, near.csv, geom2.csv, mech.csv, kagan.csv,
                                                              contacts.csv, edge_gaps.csv, traces.csv, trace_dist.csv
                                                              (2026-12-18), exact3_all.csv (2026-12-29) (and their logs)
      shaped by: the fault-sections file's contents; NEAR_KM (how far near.csv lists pairs: max(100, DIST_KM + 1) km by
      their exact 3D closest approach (2026-12-29; OpenSHA's estimate before), so the knobs' DIST_KM does not change it
      below 99 km; every pair within DIST_KM on the traces or in 3D is among them, the 3D distance never longer than the
      traces'); the code: Geom.java, Geom2.java, kagan_pairs.py, exact_geometry.py, exact_all3.py, exact_dist3.py, and
      the OpenSHA jar (by file name). Geom lists OpenSHA's pairs out to reach_needed (NEAR_KM plus the most its distance
      can read long), and exact_all3.py cuts near.csv, trace_dist.csv and kagan.csv to the pairs within NEAR_KM exact
      (near.csv's dist_km the exact distance) and writes exact3_all.csv (i, j, OpenSHA's grid_km, exact_km: Build's
      -Dfsexact).
  stiffness_fs-<fault sections>_r<SOURCE_RADIUS_KM>_code-<code>/    stiff_*.bin, receivers.txt (receivers computed so far)
      shaped by: the fault-sections file's contents; SOURCE_RADIUS_KM; Stiff.java and the jar. (Patch size, Lame
      constants and the stored quantities (raw tau and sigma sums; no cap since 2026-12-08) are fixed in Stiff.java, so
      its code covers them.) The stiffness of a
      receiver does not depend on the geometry cache, which only says which receivers a run needs.

  (2026-12-28 to 12-29: exact3_<the geometry cache's label>_exactcode-<code>/exact3_all.csv, the exact distances of an
  OpenSHA-listed geometry cache's pairs in their own cache; now in the geometry cache. Older runs' settings.json name it.)

<fault sections> and <code> are the first 8 hex digits of SHA-256 hashes: of the file's bytes, and of the code with its
comments, docstrings and blank lines removed (editing a comment does not make a new cache; editing code does). Each folder
has cache.json with the full hashes, the parameters, the code files hashed and when it was made.
"""
import glob
import hashlib
import io
import json
import os
import re
import time
import tokenize

GEOMETRY_CODE = ['java/Geom.java', 'java/Geom2.java', 'kagan_pairs.py', 'exact_geometry.py', 'exact_all3.py', 'exact_dist3.py']
STIFFNESS_CODE = ['java/Stiff.java']
NEAR_KM_MIN = 100.0
GEOMETRY_FILES = ['geom.csv', 'near.csv', 'geom2.csv', 'mech.csv', 'kagan.csv', 'contacts.csv', 'edge_gaps.csv', 'traces.csv',
                  'trace_dist.csv', 'exact3_all.csv']


def _strip_java(src):
    out, i, n = [], 0, len(src)
    while i < n:
        c = src[i]
        if src.startswith('//', i):
            j = src.find('\n', i)
            i = n if j < 0 else j
        elif src.startswith('/*', i):
            j = src.find('*/', i + 2)
            i = n if j < 0 else j + 2
        elif c in '"\'':
            j = i + 1
            while j < n and src[j] != c:
                j += 2 if src[j] == '\\' else 1
            out.append(src[i:j + 1])
            i = j + 1
        else:
            out.append(c)
            i += 1
    return '\n'.join(' '.join(l.split()) for l in ''.join(out).splitlines() if l.strip())


def _strip_python(src):
    toks, at_start, in_doc = [], True, False
    for t in tokenize.generate_tokens(io.StringIO(src).readline):
        if t.type in (tokenize.COMMENT, tokenize.NL):
            continue
        if in_doc:                       # the NEWLINE that ends a docstring statement
            in_doc = False
            if t.type == tokenize.NEWLINE:
                continue
        if t.type == tokenize.STRING and at_start:
            in_doc = True                # a string standing alone at the start of a statement: a docstring
            continue
        toks.append(t.string)
        at_start = t.type in (tokenize.NEWLINE, tokenize.INDENT, tokenize.DEDENT)
    return ' '.join(toks)


def code_text(path):
    src = open(path).read()
    return _strip_java(src) if path.endswith('.java') else _strip_python(src)


def sha(b):
    return hashlib.sha256(b if isinstance(b, bytes) else b.encode()).hexdigest()


def file_sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for blk in iter(lambda: f.read(1 << 20), b''):
            h.update(blk)
    return h.hexdigest()


def _code_hash(scripts, files, jar):
    parts = {f: sha(code_text(os.path.join(scripts, f))) for f in files}
    parts['jar'] = os.path.basename(jar)
    return sha(json.dumps(parts, sort_keys=True)), parts


def _folder(work, kind, label, info):
    d = os.path.join(work, 'caches', f'{kind}_{label}')
    os.makedirs(d, exist_ok=True)
    f = os.path.join(d, 'cache.json')
    if not os.path.exists(f):
        json.dump(dict(info, made=time.strftime('%Y-%m-%d %H:%M:%S %Z')), open(f, 'w'), indent=1)
    return d


def geometry_cache(work, scripts, fault_sections, jar, dist_km):
    """The geometry cache folder for these inputs (made if new; filled by the notebook's step 1)."""
    fs = file_sha(fault_sections)
    near_km = max(NEAR_KM_MIN, float(dist_km) + 1.0)   # (2026-12-18: + 1 km, when near.csv's 3D distance was OpenSHA's grid's, up to ~0.7 km long)
    code, parts = _code_hash(scripts, GEOMETRY_CODE, jar)
    label = f'fs-{fs[:8]}_near{near_km:g}_code-{code[:8]}'
    return _folder(work, 'geometry', label, dict(kind='geometry', fault_sections=fault_sections, fault_sections_sha256=fs,
                                                 near_km=near_km, code_sha256=code, code=parts, files=GEOMETRY_FILES)), near_km


def stiffness_cache(work, scripts, fault_sections, jar, source_radius_km):
    """The stiffness cache folder for these inputs (made if new; receivers are added to it as runs need them)."""
    fs = file_sha(fault_sections)
    code, parts = _code_hash(scripts, STIFFNESS_CODE, jar)
    label = f'fs-{fs[:8]}_r{float(source_radius_km):g}_code-{code[:8]}'
    return _folder(work, 'stiffness', label, dict(kind='stiffness', fault_sections=fault_sections, fault_sections_sha256=fs,
                                                  source_radius_km=float(source_radius_km), code_sha256=code, code=parts,
                                                  fixed_in_code='2 km patches, lambda = mu = 30 GPa, raw tau and sigma sums per receiver patch, no cap'))


def opensha_reach(fault_sections, near_km):
    """(2026-12-29) How far Geom must list OpenSHA's pairs (km) for the geometry cache to hold every pair within near_km
    by exact 3D distance (exact_all3.reach_needed)."""
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from exact_all3 import reach_needed
    return reach_needed(fault_sections, near_km)


def exact3_file(geom_dir, scripts=None, nproc=7, say=print):
    """(2026-12-28; 2026-12-29 in the geometry cache) The exact 3D distances of every near.csv pair of the geometry cache
    geom_dir (complete): its exact3_all.csv. (scripts, nproc, say: unused since 2026-12-29.)"""
    if not geometry_complete(geom_dir):
        raise ValueError(f'{geom_dir}: the geometry cache is not complete (or predates exact3_all.csv, 2026-12-29)')
    return os.path.join(geom_dir, 'exact3_all.csv')


def geometry_complete(d):
    return all(os.path.exists(os.path.join(d, f)) for f in GEOMETRY_FILES)


def stiffness_receivers(d):
    f = os.path.join(d, 'receivers.txt')
    return set(int(l) for l in open(f).read().split()) if os.path.exists(f) else set()


# Stiff writes stiff_<batch>_<thread>.bin as it goes and adds the batch's receivers to receivers.txt only at the end, so an
# interrupted batch leaves files whose receivers a later batch computes again (and Build would load both). The notebook
# records each finished batch in batches.txt and sets the files of any other batch aside before computing more.
def _batch_of(name):
    return re.match(r'stiff_(.+)_\d+\.bin$', name).group(1)


def batch_finished(d, tag):
    with open(os.path.join(d, 'batches.txt'), 'a') as f:
        f.write(tag + '\n')


def set_aside_unfinished(d):
    f = os.path.join(d, 'batches.txt')
    ok = set(open(f).read().split()) if os.path.exists(f) else set()
    bad = [p for p in glob.glob(os.path.join(d, 'stiff_*.bin')) if _batch_of(os.path.basename(p)) not in ok]
    if bad:
        aside = os.path.join(d, f'unfinished_{int(time.time())}')
        os.makedirs(aside)
        for p in bad:
            os.rename(p, os.path.join(aside, os.path.basename(p)))
        print(f'set aside {len(bad)} stiffness files of unfinished batches in {aside}')
    return bad
