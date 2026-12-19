"""Build extra.json: methods, plate maps, feature axes, method validation, bonus task.

Reads the repo's committed tables. The validation block carries numbers produced by
scripts/profile_validation.py; each sub-block records the exact command and seed that
produced it, so nothing here is a number without provenance.
"""
import csv, json, math, os, statistics as st
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))   # exploration/overview/ -> repo root
rd = lambda *p: list(csv.DictReader(open(os.path.join(REPO, *p), encoding='utf-8-sig')))

out = {}

# ---------------------------------------------------------------- plate maps
def plate(rows, label):
    cells, rset, cset = {}, set(), set()
    for r in rows:
        well = r['well']
        row, col = well[0], int(well[1:])
        rset.add(row)
        cset.add(col)
        cells[well] = {'r': row, 'c': col, 'cmp': r['compound'] or '',
                       'dose': r['dose'] or '', 'role': r['role'],
                       'src': r.get('source_label', '')}
    return {'label': label, 'rows': sorted(rset),
            'cols': sorted(cset), 'cells': cells}

main_map = rd('results', 'metadata', 'main_plate_map_verified.csv')
bonus_map = rd('results', 'metadata', 'bonus_plate_map_verified.csv')
out['plates'] = {
    'main': plate(main_map, 'Основне завдання · 4T1 · 52 лунки'),
    'bonus': plate([r for r in bonus_map if r['role'] != 'ignore'],
                   'Бонус · MDA-MB-231 · 20 лунок'),
    'bonus_ignored': sum(1 for r in bonus_map if r['role'] == 'ignore'),
}

# ---------------------------------------------------------------- feature axes
feats = [c for c in rd('results', 'warmup', 'profiles.csv')[0] if c != 'condition']


def parse(name):
    """Split '<Object> <Measure> wv<N>' without inventing anything it does not say."""
    chan = name.rsplit(' ', 1)[-1] if name.rsplit(' ', 1)[-1].startswith('wv') else ''
    body = name[:-(len(chan) + 1)] if chan else name
    for obj in ('Organelles 1', 'Organelles 2', 'Organelles', 'Nuclei', 'Cells', 'Cyto'):
        if body.startswith(obj):
            return obj, body[len(obj):].strip(), chan
    return body.split(' ')[0], ' '.join(body.split(' ')[1:]), chan


grid = Counter()
objs, chans = [], []
for f in feats:
    o, _m, c = parse(f)
    grid[(o, c)] += 1
    if o not in objs:
        objs.append(o)
    if c not in chans:
        chans.append(c)
out['axes'] = {
    'objects': sorted(objs), 'channels': sorted(chans),
    'grid': {f'{o}|{c}': n for (o, c), n in grid.items()},
    'total': len(feats),
    'dyes': {'wv1': 'ДНК', 'wv2': 'ЕР', 'wv3': 'ядерця',
             'wv4': 'мембрана/Гольджі', 'wv5': 'мітохондрії'},
}

# ---------------------------------------------------------------- bonus task
bfeats_all = [c for c in rd('results', 'bonus', 'profiles.csv')[0] if c != 'condition']
bwells = rd('results', 'bonus', 'normalized_wells.csv')
bpro = rd('results', 'bonus', 'profiles.csv')
META = {'well', 'compound', 'dose', 'role', 'map_cell', 'legend_cell', 'source_label'}

# two of the nineteen columns are the same measurement; find such pairs, do not assume
dupes = []
for i, a in enumerate(bfeats_all):
    for b in bfeats_all[i + 1:]:
        if all(abs(float(r[a]) - float(r[b])) < 1e-12 for r in bwells):
            dupes.append([a, b])

rms = lambda v: math.sqrt(sum(x * x for x in v) / len(v))
border = ['DMSO | vehicle', 'X | EC20', 'X | EC50', 'X | EC80']
bz = {r['condition']: [float(r[f]) for f in bfeats_all] for r in bpro}


def cosine(u, v):
    nu = math.sqrt(sum(x * x for x in u))
    nv = math.sqrt(sum(x * x for x in v))
    return sum(x * y for x, y in zip(u, v)) / (nu * nv) if nu and nv else 0.0


out['bonus'] = {
    'line': 'MDA-MB-231',
    'features': bfeats_all,
    'duplicate_pairs': dupes,
    'conditions': border,
    'z': {c: bz[c] for c in border},
    'wells': [{'well': r['well'], 'cond': f"{r['compound']} | {r['dose']}",
               'z': [float(r[f]) for f in bfeats_all]} for r in bwells],
    'effect': {c: {'rms': rms(bz[c]),
                   'mean_abs': st.mean(abs(x) for x in bz[c]),
                   'max_abs': max(abs(x) for x in bz[c])} for c in border},
    'cosines': {f'{a} vs {b}': cosine(bz[a], bz[b])
                for a, b in (('X | EC80', 'X | EC50'), ('X | EC80', 'X | EC20'),
                             ('X | EC50', 'X | EC20'))},
    'n_wells': {c: sum(1 for r in bwells
                       if f"{r['compound']} | {r['dose']}" == c) for c in border},
    'checks': [
        ['profiles.csv = медіана normalized_wells.csv по умові', 'розбіжність 0'],
        ['feature_summary.csv median_z = profiles.csv', 'розбіжність 0'],
        ['n_wells у summary = фактична кількість лунок', '11 / 3 / 3 / 3, збігається'],
        ['обсяг карти = H–L × 14–17, 11 контролів, дози по колонках', 'збігається'],
        ['перерахунок із сирих вимірювань', 'НЕ зроблено: сирого файла бонусу в клоні немає'],
    ],
}

# ------------------------------------------------- validation of the method
out['validation'] = {
    'main': {
        'command': ('python scripts/profile_validation.py --input <таблиця> '
                    '--group-column group --control-group "DMSO vehicle" '
                    '--id-column sample --reps 1000 --positive-reps 200 --seed 1'),
        'shape': '13 груп × 4 повтори × 108 ознак, контроль 4 лунки (3 ст. св.)',
        'inflation': 3.0,
        'floor': 1.02,
        'thr95': 3.17, 'thr99': 4.71,
        'thr_range': 'три незалежні реалізації: 3,17 / 3,23 / 3,39',
        'quote': 'RMS > 3,4 (p<0,05), > 5,1 (p<0,01)',
        'verdicts': [
            ['Cmpd 2 EC90', 17.70, 0.0], ['Piperine EC90', 13.01, 0.0],
            ['Cmpd 3 EC50', 12.34, 0.0], ['Cmpd 1 EC90', 11.12, 0.0],
            ['Cmpd 2 EC50', 8.51, 0.0], ['Cmpd 3 EC90', 7.51, 0.002],
            ['Cmpd 2 EC20', 6.81, 0.002], ['Piperine EC50', 6.15, 0.004],
            ['Cmpd 1 EC50', 5.76, 0.005], ['Piperine EC20', 2.13, 0.253],
            ['Cmpd 3 EC20', 2.01, 0.314], ['Cmpd 1 EC20', 1.30, 0.748],
        ],
        'positive': [[1, 20, 0.43, 1.28, 0.45, 0.02], [2, 20, 0.86, 1.85, 0.70, 0.10],
                     [3, 20, 1.29, 2.63, 0.85, 0.30], [5, 5, 1.08, 2.00, 0.80, 0.14],
                     [5, 20, 2.15, 4.10, 0.95, 0.76], [10, 5, 2.15, 3.50, 1.00, 0.61]],
        'cost': [['оцінка / оцінка (як зараз)', 1.65, 3.11],
                 ['оцінка / справжній', 0.92, 1.26],
                 ['справжній / оцінка', 1.34, 2.80],
                 ['справжній / справжній', 0.70, 0.94]],
        'sep_chance': 0.0077, 'sep_max_p95': 1.26, 'sep_max_p99': 1.52,
        'monotone': 0.182,
        'notes': [
            'Три умови EC20 не відрізняються від шуму, але сліпий кейс показує, що ефект '
            'такого розміру при 4 лунках невидимий: це межа чутливості, а не доказ '
            'відсутності ефекту.',
            'Cmpd 2 EC20 формально вище порога, та тримається на одній лунці: RMS по '
            'лунках 5,1 / 17,3 / 10,3 / 6,3, розкид повторів 108,8 проти ≈29 у моделі.',
            '«1 із 6 пар на EC20» не витримує: Piperine проти Cmpd 2, відношення 1,06, '
            'парна p = 0,004, сімейна p ≈ 0,11.',
        ],
    },
    'bonus': {
        'command': ('python scripts/profile_validation.py --input <таблиця бонусу> '
                    '--group-column group --control-group "DMSO vehicle" '
                    '--id-column sample --reps 4000 --positive-reps 400 --seed 3'),
        'shape': '4 групи × 11 контрольних і по 3 на дозу × 19 ознак (10 ст. св.)',
        'inflation': 1.25,
        'floor': 0.64,
        'thr95': 1.42, 'thr99': 1.77,
        'verdicts': [['X EC80', 4.06, 0.0], ['X EC50', 1.50, 0.0315],
                     ['X EC20', 0.93, 0.401]],
        'positive': [[1, 5, 0.51, 0.84, 0.60, 0.06], [2, 5, 1.03, 1.21, 0.80, 0.24],
                     [3, 5, 1.54, 1.68, 1.00, 0.90], [5, 5, 2.56, 2.70, 1.00, 1.00]],
        'cost': [['оцінка / оцінка (як зараз)', 0.86, 1.36],
                 ['оцінка / справжній', 0.79, 1.15],
                 ['справжній / оцінка', 0.81, 1.31],
                 ['справжній / справжній', 0.75, 1.07]],
        'sep_chance': 0.0301, 'sep_max_p95': 1.16, 'sep_max_p99': 1.39,
        'monotone': 0.162,
        'notes': [
            '11 контрольних лунок замість 4 опускають шумову підлогу з ≈1,0 до 0,64, '
            'а накрутку розміру — з ≈2× до ≈1,1×. Бонус статистично в кращому стані '
            'за основне завдання.',
            'Пул залишків — лише 20 векторів, тому ця нульова модель груба.',
        ],
    },
    'blind': {
        'command': ('python scripts/profile_validation.py --make-case <папка> '
                    '--groups 13 --replicates 4 --features 108 --factor-share 0.5 '
                    '--seed 7, потім --score <папка> --reps 1500 --seed 7'),
        'threshold': 2.58,
        'rows': [
            ['group_01', 1.72, 1.08, 'пропущено', 'ряд, що зростає'],
            ['group_02', 2.69, 2.15, 'знайдено', 'ряд, що зростає'],
            ['group_03', 5.18, 4.30, 'знайдено', 'ряд, що зростає'],
            ['group_04', 1.95, 1.08, 'пропущено', 'ряд із піком посередині'],
            ['group_05', 7.31, 4.30, 'знайдено', 'ряд із піком посередині'],
            ['group_06', 3.62, 2.15, 'знайдено', 'ряд із піком посередині'],
            ['group_07', 4.00, 3.23, 'знайдено', 'той самий механізм'],
            ['group_08', 1.08, 0.00, 'правильно проігноровано', 'ефект в одній лунці'],
            ['group_09', 0.88, 0.00, 'правильно мовчить', 'без ефекту'],
            ['group_10', 1.25, 0.00, 'правильно мовчить', 'без ефекту'],
            ['group_11', 0.93, 0.00, 'правильно мовчить', 'без ефекту'],
            ['group_12', 1.31, 0.00, 'правильно мовчить', 'без ефекту'],
        ],
        'summary': ['знайдено 5', 'пропущено 2', 'хибних тривог 0',
                    'правильно мовчить 4', 'правильно проігноровано 1'],
        'extras': [
            ['ознаки механізму у верхівці за |z|', '90–100% проти 19% випадково'],
            ['однаковий механізм, косинус', 'від +0,82 до +0,98'],
            ['різний механізм, косинус', 'від −0,10 до +0,23'],
            ['порядок рівнів', 'відтворено в обох рядах'],
            ['пік посередині', 'знайдено правильно'],
            ['розкид повторів групи з однією лункою', '70 проти 18–24 в інших'],
            ['показаний / підсаджений розмір', '1,20–1,81, медіана 1,60'],
        ],
    },
}

# ---------------------------------------------------------------- method steps
out['steps'] = [
    {'n': 1, 'title': 'Зчитування вимірювань',
     'what': '52 лунки × 238 ознак для основного завдання; 20 лунок × 19 ознак '
             'для бонусу (інша лінія, MDA-MB-231).',
     'how': 'Звірка карти планшета зі слайдом і з офіційним PDF; перевірка, що в '
            'межах обсягу немає порожніх і нескінченних значень.',
     'where': 'analysis/warmup.py', 'out': 'results/input_audit.json',
     'check': 'Обсяг бонусу H–L × 14–17, 11 контролів — перевірено, збігається.'},
    {'n': 2, 'title': 'Відбір ознак: 238 → 108',
     'what': 'Прибрано ознаки з нульовою дисперсією, потім із CV контролю < 0,001, '
             'потім жадібно по одній з кожної пари з |r| > 0,95.',
     'how': 'Кореляції рахуються за всіма 52 лунками (офіційний PDF, с. 4), у '
            'порядку колонок файла.',
     'where': 'analysis/warmup.py', 'out': 'results/warmup/profiles.csv',
     'check': 'Відтворено незалежною реалізацією. Склад 108 нестійкий до порядку '
              'відбору: при зворотному порядку перекриття 62%, RMS зсувається до '
              '≈19,8%.'},
    {'n': 3, 'title': 'Нормування до контролю',
     'what': 'z = (x − середнє DMSO) / SD DMSO для кожної ознаки окремо.',
     'how': 'SD вибіркова, ddof = 1, за 4 лунками DMSO (B2–B5) для основного '
            'завдання і за 11 лунками для бонусу.',
     'where': 'analysis/warmup.py', 'out': '52 × 108 матриця z',
     'check': 'SD із 4 лунок має 3 ступені свободи, тож E[σ²/s²] = 3: z і RMS '
              'систематично завищені приблизно вдвічі. У бонусі (10 ст. св.) — лише 1,25.'},
    {'n': 4, 'title': 'Профіль умови',
     'what': 'Медіана z по 4 технічних лунках, окремо для кожної ознаки.',
     'how': 'Медіана, а не середнє: одна аномальна лунка не тягне профіль за собою.',
     'where': 'analysis/warmup.py', 'out': 'results/warmup/profiles.csv (13 × 108)',
     'check': 'Саме тому група, де ефект лише в одній лунці з чотирьох, профілем '
              'майже не видно — підтверджено сліпим кейсом.'},
    {'n': 5, 'title': 'Розмір ефекту',
     'what': 'RMS профілю; поруч середнє |z| і відношення RMS / середнє|z| як міра '
             'того, широкий ефект чи точковий.',
     'how': 'RMS = евклідова норма, поділена на √(кількість ознак).',
     'where': 'analysis/main_task.py', 'out': 'results/main/effect_measures.csv',
     'check': 'Поріг із перевірки шумом: для найбільшої з 12 умов RMS має '
              'перевищити 3,4 (p<0,05).'},
    {'n': 6, 'title': 'Розкид повторів і розділення умов',
     'what': 'Розкид = середня попарна евклідова відстань між z-векторами лунок '
             'умови. Відношення розділення = відстань між профілями / середній розкид пари.',
     'how': 'Пара вважається розділеною при відношенні > 1.',
     'where': 'analysis/main_task.py', 'out': 'results/main/condition_separation.csv',
     'check': 'Випадково пара розділяється у 0,8% випадків; EC50 і EC90 витримують, '
              'EC20 — ні.'},
    {'n': 7, 'title': 'Доза і монотонність',
     'what': 'RMS по трьох рівнях EC з bootstrap-інтервалом по лунках.',
     'how': 'EC20/50/90 — три категорії рівня ефекту, не спільна шкала мкМ.',
     'where': 'analysis/main_task.py', 'out': 'results/main/dose_response.csv',
     'check': 'Три рівні випадково зростають у 16,6% випадків, тож сам факт '
              'зростання майже нічого не важить.'},
    {'n': 8, 'title': 'Положення на планшеті',
     'what': 'Чи пояснює результат місце лунки, а не обробка.',
     'how': 'Доза збігається з рядом, тому ефект ряду не вимірюваний. Ефект '
            'стовпця перевірено перестановочним тестом.',
     'where': 'exploration/plate_position.py', 'out': 'exploration/plate_position.md',
     'check': 'Стовпець: 7,8% проти 7,1% випадково, p = 0,40. Чутливість ≈1,8 z.'},
    {'n': 9, 'title': 'Перевірка самого методу',
     'what': 'Порожня перевірка (шум без ефекту), підсаджений ефект відомого '
             'розміру і сліпий кейс із відповіддю в окремому ключі.',
     'how': 'Модель шуму — реальні залишки, перемішані у фейкові умови.',
     'where': 'scripts/profile_validation.py',
     'out': 'exploration/validation-null-model.md',
     'check': '37 тестів на фікстурах; код не прив’язаний до цих даних і без '
              'аргументів генерує їх сам.'},
]

with open(os.path.join(HERE, 'extra.json'), 'w', encoding='utf-8') as fh:
    json.dump(out, fh, ensure_ascii=False, separators=(',', ':'))
print('extra.json', os.path.getsize(os.path.join(HERE, 'extra.json')), 'bytes')
print('axes grid:', dict(grid))
print('bonus duplicate pairs:', dupes)
