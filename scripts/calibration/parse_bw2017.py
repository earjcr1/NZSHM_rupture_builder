"""Parse Biasi & Wesnousky (2017) Table 1 (bend angles per rupture) from the PDF's word positions.
The table is printed rotated: PDF x runs down the rows, PDF y identifies the column.
Writes bw2017_table1.csv: event, mech, end1, end2, maxib, interior (semicolon-separated)."""
import sys, re, csv
import fitz

pdf, out = sys.argv[1], sys.argv[2]
doc = fitz.open(pdf)
# column y-centre ranges (identical on every page, from the header words)
COLS = {'event': (700, 722), 'mech': (545, 575), 'end1': (436, 453), 'end1d': (404, 430),
        'end2': (378, 399), 'end2d': (346, 376), 'maxib': (185, 217), 'interior': (141, 183)}
rows = []
for i in range(5, 10):
    W = doc[i].get_text('words')
    hx = max(w[2] for w in W if w[4] in ('Complexities', 'Notes', 'Bends'))   # bottom of the header block
    fx = min([w[0] for w in W if w[4] in ('IB,', '*Mechanism:', '(continued)')] + [1e9])   # footnotes / page end
    body = [w for w in W if hx < w[0] < fx]   # below the header, above the footnotes
    starts = sorted((w[0], int(w[4])) for w in body
                    if COLS['event'][0] <= (w[1]+w[3])/2 <= COLS['event'][1] and re.fullmatch(r'\d+', w[4]))
    for k, (x0, ev) in enumerate(starts):
        x1 = starts[k+1][0] - 0.5 if k+1 < len(starts) else 1e9
        r = {c: [] for c in COLS}
        for w in body:
            if not (x0 - 1 <= w[0] < x1): continue
            yc = (w[1]+w[3])/2
            for c, (a, b) in COLS.items():
                if a <= yc <= b: r[c].append((w[0], -w[1], w[4]))
        get = lambda c: ' '.join(t for _, _, t in sorted(r[c]))
        rows.append({'event': ev, 'mech': get('mech'), 'end1': get('end1'), 'end1d': get('end1d'),
                     'end2': get('end2'), 'end2d': get('end2d'), 'maxib': get('maxib'),
                     'interior': ';'.join(re.findall(r'\d+', get('interior').replace('−', '-')))})
num = lambda s: s.replace('−', '-')
with open(out, 'w', newline='') as f:
    wr = csv.DictWriter(f, fieldnames=list(rows[0]))
    wr.writeheader()
    for r in rows: wr.writerow({k: num(str(v)) for k, v in r.items()})
print(len(rows), 'events')
