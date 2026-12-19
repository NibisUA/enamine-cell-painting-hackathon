"""All numbers quoted in the report/figures. Writes stats.json + condition_stats.csv + stats.txt into task5/."""
import json, math, random, sys
sys.stdout.reconfigure(encoding="utf-8")
from common import *

D = load()
feats, Z, prof, wells = D["feats"], D["Z"], D["prof"], D["wells"]
info = ordered_features(feats)
bck_idx = [j for j, f in enumerate(feats) if "Bckg" in f]
cnt_idx = [j for j, f in enumerate(feats) if f == "Nuclei Nuclei Count wv1"]
nb_idx = [j for j in range(len(feats)) if j not in bck_idx]
nc_idx = [j for j in range(len(feats)) if j not in cnt_idx]
sub = lambda v, idx: [v[j] for j in idx]
out = {"n_features": len(feats), "n_bckg": len(bck_idx), "bckg_features": [feats[j] for j in bck_idx]}
lines = []

# ---------------- per condition -------------
rng = random.Random(20261219)
rows = []
for c, ws in wells.items():
    p = prof[c]
    per_well = [rms(Z[w]) for w in ws]
    per_well_nb = [rms(sub(Z[w], nb_idx)) for w in ws]
    boots = []
    for _ in range(10000):
        pick = [rng.choice(ws) for _ in range(4)]
        bp = [median([Z[w][j] for w in pick]) for j in range(len(feats))]
        boots.append(rms(bp))
    boots.sort()
    lo, hi = boots[int(0.05 * len(boots))], boots[int(0.95 * len(boots))]
    boots_nb = []
    rng2 = random.Random(7)
    for _ in range(10000):
        pick = [rng2.choice(ws) for _ in range(4)]
        bp = [median([Z[w][j] for w in pick]) for j in nb_idx]
        boots_nb.append(rms(bp))
    boots_nb.sort()
    mabs = mean([abs(v) for v in p])
    rows.append(dict(condition=c, rms_profile=rms(p), rms_profile_noBckg=rms(sub(p, nb_idx)),
                     rms_profile_noCount=rms(sub(p, nc_idx)), mean_abs_z=mabs, breadth=rms(p) / mabs if mabs else float("nan"),
                     well_rms=per_well, well_rms_noBckg=per_well_nb, ci90_lo=lo, ci90_hi=hi,
                     ci90_noBckg=(boots_nb[500], boots_nb[9500]),
                     cells_pct=[100 * D["cells"][w] / D["ctrl_cells"] for w in ws], wells=ws,
                     nuclei_count_z=p[cnt_idx[0]]))
out["conditions"] = rows
with open(HERE / "condition_stats.csv", "w", encoding="utf-8", newline="") as fh:
    wr = csv.writer(fh)
    wr.writerow(["condition", "rms_profile_108", "rms_profile_95_noBckg", "rms_profile_107_noCount", "mean_abs_z", "breadth_rms_over_meanabs",
                 "boot90_lo", "boot90_hi", "well1_rms", "well2_rms", "well3_rms", "well4_rms", "wells", "cells_pct_of_DMSO_per_well", "nuclei_count_z_median"])
    for r in rows:
        wr.writerow([r["condition"]] + [f"{r[k]:.3f}" for k in ("rms_profile", "rms_profile_noBckg", "rms_profile_noCount", "mean_abs_z", "breadth", "ci90_lo", "ci90_hi")]
                    + [f"{x:.2f}" for x in r["well_rms"]] + [" ".join(r["wells"]), " ".join(f"{x:.0f}" for x in r["cells_pct"]), f"{r['nuclei_count_z']:.2f}"])
lines.append("== per condition (RMS of median profile; per-well RMS; bootstrap 90% over wells) ==")
for r in rows:
    lines.append(f"{r['condition']:16s} rms108={r['rms_profile']:.2f} rms95noBckg={r['rms_profile_noBckg']:.2f} rms107noCount={r['rms_profile_noCount']:.2f} "
                 f"wells={[round(x,1) for x in r['well_rms']]} CI90=[{r['ci90_lo']:.1f},{r['ci90_hi']:.1f}] breadth={r['breadth']:.2f} cells%={[round(x) for x in r['cells_pct']]}")

# ranking stability with/without Bckg within each EC level
lines.append("\n== ranking by EC level, 108 vs without Bckg ==")
for d in DOSES:
    rr = [r for r in rows if r["condition"].endswith(d)]
    a = [r["condition"].split(" | ")[0] for r in sorted(rr, key=lambda r: -r["rms_profile"])]
    b = [r["condition"].split(" | ")[0] for r in sorted(rr, key=lambda r: -r["rms_profile_noBckg"])]
    lines.append(f"{d}: 108 {a}; no-Bckg {b}; same={a == b}")
out["rank_same_noBckg"] = {}
dev = max(abs(r["rms_profile_noBckg"] / r["rms_profile"] - 1) for r in rows if r["condition"] != "DMSO | vehicle")
lines.append(f"max relative change of profile RMS without Bckg (treatments): {100*dev:.1f}%")
out["max_rel_change_noBckg_pct"] = 100 * dev

# ---------------- clip ----------------
treat = [c for c in prof if c != "DMSO | vehicle"]
vals = [abs(v) for c in treat for v in prof[c]]
CLIP = 40
out["clip"] = CLIP
out["n_cells_total"] = len(vals)
out["n_clipped"] = sum(1 for v in vals if v > CLIP)
out["n_abs_gt10"] = sum(1 for v in vals if v > 10)
out["n_abs_gt2"] = sum(1 for v in vals if v > 2)
out["max_abs_profile_z"] = max(vals)
clipped_by = {}
for c in treat:
    k = sum(1 for v in prof[c] if abs(v) > CLIP)
    if k: clipped_by[c] = k
out["clipped_by_condition"] = clipped_by
lines.append(f"\n== clip |z|>{CLIP}: {out['n_clipped']} of {out['n_cells_total']} ({100*out['n_clipped']/out['n_cells_total']:.1f}%), by cond {clipped_by}; max {out['max_abs_profile_z']:.1f}; |z|>10: {out['n_abs_gt10']} ({100*out['n_abs_gt10']/len(vals):.1f}%); |z|>2: {out['n_abs_gt2']} ({100*out['n_abs_gt2']/len(vals):.0f}%)")
# linear clip alternatives
for t in (10, 20):
    lines.append(f"linear clip +-{t} would clip {sum(1 for v in vals if v > t)} ({100*sum(1 for v in vals if v > t)/len(vals):.1f}%)")
nz = [(c, feats[j], prof[c][j]) for c in treat for j in range(len(feats)) if abs(prof[c][j]) > CLIP]
for c, f, v in nz: lines.append(f"  clipped: {c} {f} z={v:.1f}")

# ---------------- cosine similarity ----------------
tc = treat
def cosmat(idx):
    return {(a, b): cosine(sub(prof[a], idx), sub(prof[b], idx)) for a in tc for b in tc}
allidx = list(range(len(feats)))
C1, C2 = cosmat(allidx), cosmat(nb_idx)
out["cos_max_abs_diff_noBckg"] = max(abs(C1[k] - C2[k]) for k in C1)
lines.append(f"\n== cosine: max |cos108 - cos95noBckg| = {out['cos_max_abs_diff_noBckg']:.3f}")
rep = {}
for c in tc:
    ws = wells[c]
    cs = [cosine(Z[a], Z[b]) for i, a in enumerate(ws) for b in ws[i + 1:]]
    pr = [pearson(Z[a], Z[b]) for i, a in enumerate(ws) for b in ws[i + 1:]]
    rep[c] = (median(cs), median(pr), min(cs))
    lines.append(f"{c:16s} within-condition median cosine {median(cs):.2f} (min {min(cs):.2f}); median pearson {median(pr):.2f}")
out["rep_cos"] = {c: v[0] for c, v in rep.items()}
out["rep_pear"] = {c: v[1] for c, v in rep.items()}
lines.append("cosine between conditions (108):")
lines.append(" " * 17 + " ".join(f"{c[:5]}{c[-2:]:>3s}" for c in tc))
for a in tc:
    lines.append(f"{a:16s} " + " ".join(f"{C1[(a,b)]:7.2f}" for b in tc))
out["cos"] = {f"{a}~{b}": C1[(a, b)] for a in tc for b in tc}
# same dose cross compound extremes
off = [(C1[(a, b)], a, b) for i, a in enumerate(tc) for b in tc[i + 1:] if a.split(" | ")[0] != b.split(" | ")[0]]
off.sort()
lines.append("lowest cross-compound cosines: " + "; ".join(f"{a} / {b} {v:.2f}" for v, a, b in off[:5]))
lines.append("highest cross-compound cosines: " + "; ".join(f"{a} / {b} {v:.2f}" for v, a, b in off[-5:]))
cc = [C1[(a, b)] for (_, a, b) in off]
lines.append(f"cross-compound cos range {min(cc):.2f}..{max(cc):.2f}; median {median(cc):.2f}")

# ---------------- PCA of wells (centered, Gram-matrix power iteration) ----------------
W = [w for ws in wells.values() for w in ws]
Xc = [Z[w][:] for w in W]
m = [mean([r[j] for r in Xc]) for j in range(len(feats))]
Xc = [[v - m[j] for j, v in enumerate(r)] for r in Xc]
n = len(W)
G = [[sum(a * b for a, b in zip(Xc[i], Xc[k])) for k in range(n)] for i in range(n)]
trace = sum(G[i][i] for i in range(n))
comps = []
Gd = [r[:] for r in G]
for k in range(4):
    v = [random.Random(k).random() - .5 for _ in range(n)]
    for _ in range(3000):
        u = [sum(Gd[i][j] * v[j] for j in range(n)) for i in range(n)]
        nu = math.sqrt(sum(x * x for x in u)); u = [x / nu for x in u]
        if max(abs(a - b) for a, b in zip(u, v)) < 1e-13: v = u; break
        v = u
    lam = sum(v[i] * sum(Gd[i][j] * v[j] for j in range(n)) for i in range(n))
    comps.append((lam, v))
    Gd = [[Gd[i][j] - lam * v[i] * v[j] for j in range(n)] for i in range(n)]
ev = [100 * l / trace for l, _ in comps]
out["pca_var_pct"] = ev
lines.append(f"\n== PCA (52 wells x 108, centred, unscaled z) var% PC1-4: {[round(x,1) for x in ev]}")
# scores = sqrt(lam)*v
scores = [[math.sqrt(comps[k][0]) * comps[k][1][i] for k in range(4)] for i in range(n)]
# share of centred SS by condition
ss = {}
for i, w in enumerate(W):
    c = cname(*D["pmap"][w]); ss[c] = ss.get(c, 0) + G[i][i]
top = sorted(ss.items(), key=lambda kv: -kv[1])[:4]
lines.append("share of total centred sum of squares by condition: " + "; ".join(f"{c} {100*v/trace:.0f}%" for c, v in top))
out["pca_ss_share"] = {c: 100 * v / trace for c, v in ss.items()}
# PC2 dominated by few wells?
pc2 = sorted(((scores[i][1] ** 2 / comps[1][0], W[i]) for i in range(n)), reverse=True)[:3]
lines.append("PC2: wells with largest share of PC2 variance: " + "; ".join(f"{w} {100*s:.0f}%" for s, w in pc2))
pc1 = sorted(((scores[i][0] ** 2 / comps[0][0], W[i]) for i in range(n)), reverse=True)[:5]
lines.append("PC1: " + "; ".join(f"{w}({cname(*D['pmap'][w])}) {100*s:.0f}%" for s, w in pc1))
c2e90 = sum(scores[i][0] ** 2 for i, w in enumerate(W) if D["pmap"][w] == ("Cmpd 2", "EC90")) / comps[0][0]
lines.append(f"Cmpd 2 EC90 wells carry {100*c2e90:.0f}% of PC1 variance")
# PCA distance vs RMS correlation (condition level): PC1-2 distance to DMSO centroid vs profile RMS
cent = {}
for c, ws in wells.items():
    idx = [W.index(w) for w in ws]
    cent[c] = [mean([scores[i][k] for i in idx]) for k in range(2)]
dd = {c: math.dist(cent[c], cent["DMSO | vehicle"]) for c in cent}
rr = {r["condition"]: r["rms_profile"] for r in rows}
cs = [c for c in cent if c != "DMSO | vehicle"]
lines.append(f"corr(PC1-2 distance to DMSO, RMS) over 12 conditions: pearson {pearson([dd[c] for c in cs],[rr[c] for c in cs]):.3f}")
for c in cs: lines.append(f"  {c:16s} PC12dist={dd[c]:6.1f} rms={rr[c]:5.2f} ratio={dd[c]/rr[c]:.2f}")
# rank consistency
def rank(v):
    s = sorted(range(len(v)), key=lambda i: v[i]); r = [0]*len(v)
    for k, i in enumerate(s): r[i] = k
    return r
lines.append(f"spearman(PC1-2 dist, RMS) = {pearson(rank([dd[c] for c in cs]), rank([rr[c] for c in cs])):.3f}")
# first-two-PC distance Cmpd3 EC50 vs EC90
lines.append(f"PC1-2: Cmpd3 EC50 dist {dd['Cmpd 3 | EC50'.replace('Cmpd 3 |','Cmpd 3 |')]:.1f} vs EC90 {dd['Cmpd 3 | EC90']:.1f}")
out["pca_cent"] = cent

# ---------------- sign consistency ----------------
cons = {}
tot = agree = 0
weak_cells = 0
for c in treat:
    for j in range(len(feats)):
        med = prof[c][j]
        if abs(med) >= 3:
            tot += 1
            same = sum(1 for w in wells[c] if Z[w][j] * med > 0)
            if same >= 3: agree += 1
out["sign_cells"] = (agree, tot)
lines.append(f"\n== of {tot} treatment cells with |median z|>=3, {agree} ({100*agree/tot:.1f}%) have >=3 of 4 wells with the same sign")

# ---------------- block (object x channel) summary: share of wells ----------------
# Cmpd 3 EC50 vs EC90: top features
lines.append("\n== Cmpd 3 EC90 vs EC50 mean |z| by block ==")
blocks = {}
for r in info:
    blocks.setdefault((r["object"], r["channel"]), []).append(feats.index(r["feature"]))
for b, idx in blocks.items():
    lines.append(f"{b[0]} {b[1]} n={len(idx)} " + " ".join(f"{c.split(' | ')[0][-1]}{c[-2:]}:{mean([abs(prof[c][j]) for j in idx]):.1f}" for c in treat))
save_text(HERE / "stats.txt", "\n".join(lines))
(HERE / "stats.json").write_text(json.dumps(out, ensure_ascii=False, indent=1, default=list), encoding="utf-8")
print("\n".join(lines))
