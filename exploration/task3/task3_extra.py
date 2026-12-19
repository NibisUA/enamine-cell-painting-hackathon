"""Extra: (1) feature concordance classes, (2) tie-break robustness by re-running the greedy |r|>0.95 filter in other column orders."""
import sys, random, itertools
sys.stdout.reconfigure(encoding="utf-8")
from t3lib import *

feats_all, data = load_raw(); plate = load_plate(); kept = load_kept()
z, stats = zscores(feats_all, data, plate); cw = cond_wells(plate)
TREAT = [(c, l) for c in COMPOUNDS for l in LEVELS]

# ---- (1) concordance classes of top-20 (NoBckg95) per compound at EC90 and EC50
def ann(f):
    o, m, c = parse_feature(f); return o, m, c, family(m), flags(f)
nb = [i for i, f in enumerate(kept) if not flags(f)["bckg"]]
prof = {k: profile(z, cw[k], kept) for k in TREAT}
rows = []
for level in ["EC90", "EC50"]:
    for c in COMPOUNDS:
        p = prof[(c, level)]
        for r, i in enumerate(sorted(nb, key=lambda i: -abs(p[i]))[:20], 1):
            others = [o for o in COMPOUNDS if o != c]
            conc = [o for o in others if abs(prof[(o, level)][i]) >= 2 and prof[(o, level)][i] * p[i] > 0]
            opp = [o for o in others if abs(prof[(o, level)][i]) >= 2 and prof[(o, level)][i] * p[i] < 0]
            weak = [o for o in others if abs(prof[(o, level)][i]) < 2]
            cls = {3: "core(all4)", 2: "shared(3)", 1: "shared(2)", 0: "compound-specific"}[len(conc)]
            o_, m_, ch_, fam, fl = ann(kept[i])
            rows.append([level, c, r, kept[i], round(p[i], 2), cls, "+".join(conc), "+".join(opp), "+".join(weak), o_ + " " + ch_, fam, int(fl["ratio"])])
with open(os.path.join(OUT, "C_top20_concordance_classes.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(["level", "compound", "rank_noBckg", "feature", "z", "class", "concordant(|z|>=2,same sign)", "opposite_sign(|z|>=2)", "weak(|z|<2)", "object_channel", "family", "ratio"]); w.writerows(rows)
from collections import Counter
for level in ["EC90", "EC50"]:
    for c in COMPOUNDS:
        print(level, c, dict(Counter(r[5] for r in rows if r[0] == level and r[1] == c)))

# ---- (2) tie-break robustness
wells = list(data)
cand = []
for f in feats_all:
    v = [data[w][f] for w in wells]
    ctrl = [data[w][f] for w, (cc, d) in plate.items() if cc == "DMSO"]
    var = sd1(v) ** 2
    if var == 0: continue
    m, s = mean(ctrl), sd1(ctrl)
    if s == 0 or s / abs(m) < 0.001: continue
    cand.append(f)
print("candidates after zero-var and low-CV filters:", len(cand))
cols = {f: [data[w][f] for w in wells] for f in cand}
cen = {f: [x - mean(cols[f]) for x in cols[f]] for f in cand}
nrm = {f: math.sqrt(sum(x * x for x in cen[f])) for f in cand}
corr = {}
for a, b in itertools.combinations(cand, 2):
    r = dot(cen[a], cen[b]) / (nrm[a] * nrm[b]); corr[(a, b)] = corr[(b, a)] = r
def greedy(order):
    kept_ = []
    for f in order:
        if not any(abs(corr[(f, o)]) > 0.95 for o in kept_): kept_.append(f)
    return kept_
k0 = greedy(cand)
print("original-order greedy reproduces repo list:", k0 == kept, len(k0))
orders = {"original": cand, "reversed": cand[::-1]}
rng = random.Random(20260101)
for i in range(30):
    o = cand[:]; rng.shuffle(o); orders[f"random{i+1}"] = o
res = {}
def group_top(p, kp, dim, excl_bckg=True):
    g = defaultdict(float); n = defaultdict(int); tot = 0
    for f, v in zip(kp, p):
        o, m, c = parse_feature(f)
        if excl_bckg and "Bckg" in m: continue
        key = {"objchan": o + " " + c, "channel": c, "object": o, "family": family(m)}[dim]
        g[key] += v * v; n[key] += 1; tot += v * v
    return max(g, key=g.get), {k: g[k] / tot for k in g}
out = []
base_top = {}
for name, order in orders.items():
    kp = greedy(order)
    pr = {k: [median([(data[w][f] - stats[f][0]) / stats[f][1] for w in cw[k]]) for f in kp] for k in TREAT}
    res[name] = (kp, pr)
    nshared = len(set(kp) & set(kept))
    row = [name, len(kp), nshared]
    for lvl in ["EC50", "EC90"]:
        for c in COMPOUNDS:
            row.append(group_top(pr[(c, lvl)], kp, "objchan", True)[0] + " / " + group_top(pr[(c, lvl)], kp, "channel", True)[0])
    # pair cosines (noBckg) at EC90
    for lvl in ["EC50", "EC90"]:
        for a, b in itertools.combinations(COMPOUNDS, 2):
            idx = [j for j, f in enumerate(kp) if "Bckg" not in f]
            row.append(round(cosine([pr[(a, lvl)][j] for j in idx], [pr[(b, lvl)][j] for j in idx]), 3))
    out.append(row)
hdr = ["order", "n_kept", "n_shared_with_repo108"] + [f"top_objchan/channel_noBckg_{c}_{l}" for l in ["EC50", "EC90"] for c in COMPOUNDS] + [f"cos_noBckg_{a}|{b}_{l}" for l in ["EC50", "EC90"] for a, b in itertools.combinations(COMPOUNDS, 2)]
with open(os.path.join(OUT, "D_tiebreak_orders.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(hdr); w.writerows(out)
# summary
print("n_kept range", min(r[1] for r in out), max(r[1] for r in out), "shared range", min(r[2] for r in out), max(r[2] for r in out))
for ci, h in enumerate(hdr[3:7 + 4 + 0], 3):
    pass
for ci in range(3, 11):
    vals = Counter(r[ci] for r in out); print(hdr[ci], dict(vals))
for ci in range(11, 23):
    v = [r[ci] for r in out]; print(hdr[ci], "orig", out[0][ci], "min", min(v), "max", max(v))
# tie-break also: do all 31 orders give same top share ranking? EC90 & EC50 closest pair (cosine noBckg)
for lvl_i, lvl in enumerate(["EC50", "EC90"]):
    pairs = list(itertools.combinations(COMPOUNDS, 2)); cnt = Counter()
    for r in out:
        cs = {p: r[11 + lvl_i * 6 + j] for j, p in enumerate(pairs)}
        cnt[max(cs, key=cs.get)] += 1
    print(lvl, "closest pair counts", dict(cnt))
    cnt = Counter()
    for r in out:
        cs = {p: r[11 + lvl_i * 6 + j] for j, p in enumerate(pairs)}
        cnt[min(cs, key=cs.get)] += 1
    print(lvl, "most distant pair counts", dict(cnt))

# ---- tie-break summary: how often the original top group stays top, over 32 orders (original, reversed, 30 random)
summ = []
for excl in [False, True]:
    for lvl in ["EC50", "EC90"]:
        for c in COMPOUNDS:
            for dim in ["object", "channel", "objchan", "family"]:
                tops = [group_top(res[n][1][(c, lvl)], res[n][0], dim, excl)[0] for n in orders]
                orig = tops[0]; cnt = Counter(tops)
                summ.append(["NoBckg" if excl else "ALL", lvl, c, dim, orig, cnt[orig], len(tops), "; ".join(f"{k}:{v}" for k, v in cnt.most_common())])
with open(os.path.join(OUT, "D_tiebreak_summary.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(["set", "level", "compound", "dimension", "top_group_original_order", "n_orders_same_top", "n_orders", "distribution"]); w.writerows(summ)
print("---- tie-break top-group stability")
for r in summ:
    if r[3] in ("object", "channel", "objchan"): print(r[0], r[1], r[2], r[3], r[4], f"{r[5]}/{r[6]}", "|", r[7])

print("---- Nuclei wv1 / Cells wv4 within top-2 / top-3 (NoBckg objchan share) over 32 orders; also share ranges")
tb = []
for lvl in ["EC50", "EC90"]:
    for c in COMPOUNDS:
        t2 = t3 = 0; shN = []; shC = []
        for n in orders:
            top, sh = group_top(res[n][1][(c, lvl)], res[n][0], "objchan", True)
            rk = sorted(sh, key=lambda k: -sh[k])
            if set(rk[:2]) == {"Nuclei wv1", "Cells wv4"}: t2 += 1
            if {"Nuclei wv1", "Cells wv4"} <= set(rk[:3]): t3 += 1
            shN.append(sh.get("Nuclei wv1", 0)); shC.append(sh.get("Cells wv4", 0))
        tb.append([lvl, c, t2, t3, round(min(shN), 3), round(max(shN), 3), round(min(shC), 3), round(max(shC), 3)])
        print(lvl, c, f"top2=={{N wv1, C wv4}}: {t2}/32; both in top3: {t3}/32; Nuclei wv1 share {min(shN):.2f}-{max(shN):.2f}; Cells wv4 share {min(shC):.2f}-{max(shC):.2f}")
with open(os.path.join(OUT, "D_tiebreak_NucWv1_CellsWv4.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(["level", "compound", "n_top2_exactly_NucWv1_CellsWv4", "n_both_in_top3", "NucWv1_share_min", "NucWv1_share_max", "CellsWv4_share_min", "CellsWv4_share_max"]); w.writerows(tb)
