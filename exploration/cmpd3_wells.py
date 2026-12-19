"""Per-well look at dose dependence and at Cmpd 3 (EC90 weaker than EC50).
Usage (from repo root): python exploration/cmpd3_wells.py [path to raw main-task CSV]
Writes: exploration/dose_per_well.csv, exploration/cmpd3_wells.txt, exploration/dose_per_well.svg
Exploratory, not covered by tests. Wells are technical replicates; EC levels are effect levels, not uM doses."""
import csv, math, statistics as st, sys, json
RAW = sys.argv[1] if len(sys.argv) > 1 else 'data/raw/main-task/CP_4T1summary_by_well_raw_data_main_task.csv'
raw = list(csv.DictReader(open(RAW, encoding='utf-8-sig')))
pm = {r['well']: r for r in csv.DictReader(open('results/metadata/main_plate_map_verified.csv', encoding='utf-8-sig'))}
feats = [c for c in csv.DictReader(open('results/warmup/profiles.csv', encoding='utf-8-sig')).fieldnames if c != 'condition']
W = {r['WELL LABEL'].replace(' ', '').replace('-', ''): {f: float(r[f]) for f in feats} for r in raw}
ctrl = [w for w, m in pm.items() if m['compound'] == 'DMSO']
mu = {f: st.mean(W[w][f] for w in ctrl) for f in feats}
sd = {f: st.stdev([W[w][f] for w in ctrl]) for f in feats}
Z = {w: {f: (W[w][f] - mu[f]) / sd[f] for f in feats} for w in W}
CNT, AREA = 'Nuclei Nuclei Count wv1', 'Nuclei Area wv1'
nc = [f for f in feats if f != CNT]
rms = lambda v: math.sqrt(sum(x * x for x in v) / len(v))
def pear(a, b):
    ma, mb = st.mean(a), st.mean(b)
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
comps = ['Piperine', 'Cmpd 1', 'Cmpd 2', 'Cmpd 3']; doses = ['EC20', 'EC50', 'EC90']
cond = {}
for w, m in pm.items():
    if m['compound'] == 'DMSO' or m['role'] == 'control': continue
    cond.setdefault((m['compound'], m['dose']), []).append(w)
med = lambda ws: [st.median(Z[w][f] for w in ws) for f in feats]
out = []
with open('exploration/dose_per_well.csv', 'w', newline='', encoding='utf-8') as fh:
    cw = csv.writer(fh); cw.writerow(['compound', 'dose', 'well', 'rms_all', 'rms_without_count', 'nuclei_count', 'nuclei_area_wv1'])
    for c in comps:
        for d in doses:
            for w in cond[(c, d)]:
                cw.writerow([c, d, w, round(rms([Z[w][f] for f in feats]), 2), round(rms([Z[w][f] for f in nc]), 2), int(W[w][CNT]), round(W[w][AREA], 1)])
L = []
p = L.append
m50 = med(cond[('Cmpd 3', 'EC50')])
p('DMSO count: %s; DMSO nuclei area: %s' % ([int(W[w][CNT]) for w in ctrl], [round(W[w][AREA]) for w in ctrl]))
p('\nCmpd 3 wells: Pearson with EC50 median profile, amplitude relative to it (projection coefficient), RMS, count, nuclei area')
for w in cond[('Cmpd 3', 'EC90')] + cond[('Cmpd 3', 'EC50')]:
    z = [Z[w][f] for f in feats]
    k = sum(a * b for a, b in zip(z, m50)) / sum(b * b for b in m50)
    p('%s %s r=%.2f amplitude=%.2f RMS=%.1f n=%d area=%.0f' % (w, pm[w]['dose'], pear(z, m50), k, rms(z), W[w][CNT], W[w][AREA]))
l5 = Z['L5']; oth = [Z[w] for w in ('L2', 'L3', 'L4')]
d = sorted(feats, key=lambda f: -(l5[f] ** 2 - st.mean(o[f] ** 2 for o in oth)))
p('\nFeatures where L5 exceeds L2-L4 (z in L5 | mean z in L2-L4):')
for f in d[:10]: p(' %-45s %7.1f | %6.1f' % (f, l5[f], st.mean(o[f] for o in oth)))
share = sum(max(0, l5[f] ** 2 - st.mean(o[f] ** 2 for o in oth)) for f in d[:10]) / sum(l5[f] ** 2 for f in feats)
p('share of L5 sum z^2 in these 10 features: %.0f%%' % (100 * share))
def within(sel):
    xs, ys = [], []
    for (c, dd), ws in cond.items():
        if not sel(c): continue
        lc = [math.log(W[w][CNT]) for w in ws]; r = [rms([Z[w][f] for f in nc]) for w in ws]
        ml, mr = st.mean(lc), st.mean(r)
        xs += [a - ml for a in lc]; ys += [b - mr for b in r]
    return pear(xs, ys)
p('\nWithin-condition correlation of log(cell count) and RMS without Count (condition means removed):')
p(' all compounds r=%.2f' % within(lambda c: True))
for c in comps: p(' %s r=%.2f (12 wells)' % (c, within(lambda x, c=c: x == c)))
open('exploration/cmpd3_wells.txt', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('\n'.join(L))
# static figure
S = {(r[0], r[1]): r for r in json.load(open('exploration/dose_rms.json'))}
rows = list(csv.DictReader(open('exploration/dose_per_well.csv', encoding='utf-8')))
Wd, Hd, Lm, Rm, Tm, Bm, YM = 330, 215, 34, 12, 34, 30, 22
X = lambda i: Lm + (Wd - Lm - Rm) * (i + .5) / 3
Y = lambda v: Hd - Bm - (Hd - Bm - Tm) * v / YM
svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" font-family="sans-serif" font-size="12">' % (2 * Wd + 10, 2 * Hd + 40), '<rect width="100%" height="100%" fill="#fff"/>']
svg.append('<g font-size="12" fill="#444"><circle cx="20" cy="12" r="3.5" fill="none" stroke="#878787" stroke-width="1.5"/><text x="30" y="16">лунка</text><line x1="90" x2="114" y1="12" y2="12" stroke="#257de0" stroke-width="2"/><circle cx="102" cy="12" r="4" fill="#257de0"/><text x="120" y="16">медіанний профіль, 90% CI</text><line x1="300" x2="324" y1="12" y2="12" stroke="#f47230" stroke-width="2" stroke-dasharray="2 3"/><text x="330" y="16">без ознак фону</text></g>')
for n, c in enumerate(comps):
    ox, oy = (n % 2) * (Wd + 10), 24 + (n // 2) * Hd
    g = ['<g transform="translate(%d,%d)">' % (ox, oy), '<text x="%d" y="14" font-size="14" font-weight="500" fill="#1a1a1a">%s</text>' % (Lm, c)]
    for v in (0, 5, 10, 15, 20):
        g.append('<line x1="%d" x2="%d" y1="%.1f" y2="%.1f" stroke="%s"/><text x="%d" y="%.1f" text-anchor="end" font-size="11" fill="#666">%d</text>' % (Lm, Wd - Rm, Y(v), Y(v), '#c2c2c2' if v == 0 else '#e7e7e7', Lm - 6, Y(v) + 4, v))
    for i, k in enumerate(doses): g.append('<text x="%.1f" y="%d" text-anchor="middle" fill="#666">%s</text>' % (X(i), Hd - 10, k))
    pts = [S[(c, k)] for k in doses]
    g.append('<polyline fill="none" stroke="#f47230" stroke-width="2" stroke-dasharray="2 3" points="%s"/>' % ' '.join('%.1f,%.1f' % (X(i), Y(q[5])) for i, q in enumerate(pts)))
    g.append('<polyline fill="none" stroke="#257de0" stroke-width="2" points="%s"/>' % ' '.join('%.1f,%.1f' % (X(i), Y(q[2])) for i, q in enumerate(pts)))
    for i, k in enumerate(doses):
        q = pts[i]
        g.append('<line x1="%.1f" x2="%.1f" y1="%.1f" y2="%.1f" stroke="#257de0" stroke-width="1.5"/>' % (X(i) + 16, X(i) + 16, Y(q[3]), Y(q[4])))
        for j, r in enumerate([r for r in rows if r['compound'] == c and r['dose'] == k]):
            g.append('<circle cx="%.1f" cy="%.1f" r="3" fill="none" stroke="#878787" stroke-width="1.3"/>' % (X(i) - 14 + j * 4.5, Y(float(r['rms_all']))))
        g.append('<circle cx="%.1f" cy="%.1f" r="4.5" fill="#257de0" stroke="#fff" stroke-width="2"/>' % (X(i), Y(q[2])))
    g.append('</g>'); svg += g
svg.append('<text x="10" y="%d" font-size="11" fill="#666">Вісь Y: RMS z відносно DMSO, 108 ознак. EC-рівні — рівні ефекту, не мкМ. Сірі кола — RMS власного z кожної лунки.</text></svg>' % (2 * Hd + 34))
open('exploration/dose_per_well.svg', 'w', encoding='utf-8').write('\n'.join(svg))
