"""Can plate position explain the results? Layout check + permutation test on columns.

Usage (from repo root): python exploration/plate_position.py [path to raw main-task CSV]
Writes: exploration/plate_position.txt

Dose is perfectly confounded with plate row (each condition sits in exactly one row),
so a row effect CANNOT be tested at all. Columns 2-5 ARE fully crossed with condition,
so the column direction can be tested properly. That is what this script does.
Exploratory, not covered by tests.
"""
import csv, math, random, statistics as st, itertools, sys

RAW = sys.argv[1] if len(sys.argv) > 1 else 'data/raw/main-task/CP_4T1summary_by_well_raw_data_main_task.csv'
SEED, B = 11, 2000
random.seed(SEED)

pm = {r['well']: r for r in csv.DictReader(open('results/metadata/main_plate_map_verified.csv', encoding='utf-8-sig'))}
feats = [c for c in csv.DictReader(open('results/warmup/profiles.csv', encoding='utf-8-sig')).fieldnames if c != 'condition']
raw = list(csv.DictReader(open(RAW, encoding='utf-8-sig')))
W = {r['WELL LABEL'].replace(' ', '').replace('-', ''): {f: float(r[f]) for f in feats} for r in raw}
ctrl = [w for w, m in pm.items() if m['compound'] == 'DMSO']
mu = {f: st.mean(W[w][f] for w in ctrl) for f in feats}
sd = {f: st.stdev([W[w][f] for w in ctrl]) for f in feats}
Z = {w: [(W[w][f] - mu[f]) / sd[f] for f in feats] for w in W}
CNT = feats.index('Nuclei Nuclei Count wv1')
n = len(feats)

cond = {}
for w, m in pm.items():
    cond.setdefault((m['compound'], m['dose']), []).append(w)

L = []
p = L.append
p('== Розкладка: доза збігається з рядом у кожної сполуки ==')
for k in sorted(cond, key=lambda k: (k[0], k[1])):
    p('  %-9s %-8s %s' % (k[0], k[1], ' '.join(sorted(cond[k]))))
rows = sorted({w[0] for w in pm}); cols = sorted({w[1:] for w in pm})
p('  використані ряди: %s (K порожній); стовпці: %s' % (','.join(rows), ','.join(cols)))
p('  DMSO стоїть лише в ряду %s' % ','.join(sorted({w[0] for w in ctrl})))
p('  Наслідок: ряд і доза — одна й та сама змінна, ефект ряду НЕ вимірюваний.')
p('  Увесь z рахується від контролів з однієї позиції планшета, тож будь-яка')
p('  систематика, залежна від ряду, z-оцінкою не знімається для жодної сполуки.')

# residuals after removing the condition mean
R = {}
for k, ws in cond.items():
    for i in range(n):
        m = st.mean(Z[w][i] for w in ws)
        for w in ws:
            R.setdefault(w, [0.0] * n)[i] = Z[w][i] - m
groups = [sorted(ws) for ws in cond.values()]   # each group: wells in column order 2,3,4,5
K = len(groups)
perms = list(itertools.permutations(range(4)))

def ss_col(assign):
    """Sum of squares explained by column, for a given assignment of column labels."""
    sums = [[0.0] * n for _ in range(4)]
    for g, a in zip(groups, assign):
        for w, c in zip(g, a):
            rv, s = R[w], sums[c]
            for i in range(n):
                s[i] += rv[i]
    return sum(v * v for s in sums for v in s) / K

base = [(0, 1, 2, 3)] * K
sst = sum(v * v for w in R for v in R[w])
obs = ss_col(base)
null = [ss_col([random.choice(perms) for _ in groups]) for _ in range(B)]
pv = (sum(v >= obs for v in null) + 1) / (B + 1)

p('\n== Перестановочний тест ефекту стовпця (%d перестановок, seed %d) ==' % (B, SEED))
p('  МОРФОЛОГІЯ (108 ознак, 52 лунки)')
p('    пояснено стовпцем: %.1f%%' % (100 * obs / sst))
p('    очікувано випадково (медіана перестановок): %.1f%%' % (100 * st.median(null) / sst))
p('    p = %.3f' % pv)

rc = {w: R[w][CNT] for w in R}
def ss_col_c(assign):
    s = [0.0] * 4
    for g, a in zip(groups, assign):
        for w, c in zip(g, a):
            s[c] += rc[w]
    return sum(x * x for x in s) / K
sstc = sum(v * v for v in rc.values()); obsc = ss_col_c(base)
pvc = (sum(ss_col_c([random.choice(perms) for _ in groups]) >= obsc for _ in range(B)) + 1) / (B + 1)
p('  КІЛЬКІСТЬ КЛІТИН (z цієї ознаки)')
p('    пояснено стовпцем: %.1f%%   p = %.3f' % (100 * obsc / sstc, pvc))

s = math.sqrt(sst / (len(R) * n))
p('\n== Чутливість тесту ==')
p('  SD залишку після вилучення середнього умови: %.2f z на ознаку' % s)
p('  SE середнього по стовпцю (13 лунок на стовпець): %.2f z' % (s / math.sqrt(13)))
p('  виявили б лише рівномірний зсув більший за ~%.1f z' % (2 * s / math.sqrt(13)))
p('  Тобто «незначущий» означає «менший за нашу чутливість», а не «нульовий».')
p('  Для порівняння: |z| провідних ознак при EC90 — десятки.')

# raw cell-count residual by column, in cells (descriptive)
p('\n== Описово: залишок кількості клітин по стовпцях ==')
for c in '2345':
    v = [W[w]['Nuclei Nuclei Count wv1'] - st.mean(W[x]['Nuclei Nuclei Count wv1'] for x in g)
         for g in groups for w in g if w[1:] == c]
    p('  стовпець %s: %+.0f клітин' % (c, st.mean(v)))

open('exploration/plate_position.txt', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('\n'.join(L))
