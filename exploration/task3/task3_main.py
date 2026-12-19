"""Task 3 main analysis: A (group shares), B (top features), C (compound comparison), D (LOO robustness).
Pure Python. Outputs CSVs in this folder. Reads repo + raw CSV read-only."""
import sys, itertools
sys.stdout.reconfigure(encoding="utf-8")
from t3lib import *

feats_all, data = load_raw(); plate = load_plate(); kept = load_kept()
z, _ = zscores(feats_all, data, plate); cw = cond_wells(plate)
ann = {f: dict(zip(("object", "measure", "channel"), parse_feature(f))) for f in kept}
for f in kept:
    ann[f]["family"] = family(ann[f]["measure"]); ann[f].update(flags(f))
    ann[f]["objchan"] = ann[f]["object"] + " " + ann[f]["channel"]
SETS = {
    "ALL108": list(range(len(kept))),
    "NoBckg95": [i for i, f in enumerate(kept) if not ann[f]["bckg"]],
    "NoBckg_NoCount94": [i for i, f in enumerate(kept) if not ann[f]["bckg"] and f != COUNT],
}
assert [len(v) for v in SETS.values()] == [108, 95, 94], [len(v) for v in SETS.values()]
DIMS = ["object", "channel", "objchan", "family"]
TREAT = [(c, l) for c in COMPOUNDS for l in LEVELS]
prof = {k: profile(z, cw[k], kept) for k in cw}          # full 4-well median profiles
prof_t = {k: prof[k] for k in TREAT}

def shares(p, idx, dim, fl=kept):
    tot = sum(p[i] ** 2 for i in idx); g = defaultdict(float); n = defaultdict(int)
    for i in idx: g[ann[fl[i]][dim]] += p[i] ** 2; n[ann[fl[i]][dim]] += 1
    out = {}
    for k in g:
        sh = g[k] / tot; exp = n[k] / len(idx)
        out[k] = (sh, n[k], exp, sh / exp)
    return out

def ranked(sh, metric):  # metric 0=share 3=enrichment
    return sorted(sh, key=lambda k: -sh[k][metric])

# ---------- A: group shares ----------
rows = []
for (c, l) in TREAT:
    for sname, idx in SETS.items():
        for dim in DIMS:
            sh = shares(prof[(c, l)], idx, dim)
            rk = {k: r + 1 for r, k in enumerate(ranked(sh, 0))}
            rke = {k: r + 1 for r, k in enumerate(ranked(sh, 3))}
            for k, (s, n, e, en) in sorted(sh.items(), key=lambda kv: rk[kv[0]]):
                rows.append([c, l, sname, dim, k, n, round(s, 5), round(e, 5), round(en, 3), rk[k], rke[k]])
with open(os.path.join(OUT, "A_group_shares.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(["compound", "level", "set", "dimension", "group", "n_features", "share_sumsq", "expected_share_by_n", "enrichment", "rank_share", "rank_enrichment"]); w.writerows(rows)

# ranking change table
rc = []
for (c, l) in TREAT:
    for dim in DIMS:
        shA = shares(prof[(c, l)], SETS["ALL108"], dim); shB = shares(prof[(c, l)], SETS["NoBckg95"], dim); shC = shares(prof[(c, l)], SETS["NoBckg_NoCount94"], dim)
        keys = sorted(set(shA) | set(shB))
        rA = [shA.get(k, (0,))[0] for k in keys]; rB = [shB.get(k, (0,))[0] for k in keys]
        eA = [shA.get(k, (0, 0, 0, 0))[3] for k in keys]; eB = [shB.get(k, (0, 0, 0, 0))[3] for k in keys]
        rc.append([c, l, dim, ranked(shA, 0)[0], ranked(shB, 0)[0], ranked(shC, 0)[0],
                   ranked(shA, 3)[0], ranked(shB, 3)[0], ranked(shC, 3)[0],
                   round(spearman(rA, rB), 3) if len(keys) > 2 else "", round(spearman(eA, eB), 3) if len(keys) > 2 else ""])
with open(os.path.join(OUT, "A_ranking_change_bckg.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(["compound", "level", "dimension", "top_share_ALL", "top_share_NoBckg", "top_share_NoBckgNoCount", "top_enrich_ALL", "top_enrich_NoBckg", "top_enrich_NoBckgNoCount", "spearman_share_ALL_vs_NoBckg", "spearman_enrich_ALL_vs_NoBckg"]); w.writerows(rc)

# count feature separately
ci = kept.index(COUNT)
cnt_rows = []
for k in [("DMSO", "vehicle")] + TREAT:
    wells = cw[k]; cnts = [data[w_][COUNT] for w_ in wells]
    cnt_rows.append([k[0], k[1], round(prof[k][ci], 3), round(mean(cnts), 1), round(100 * mean(cnts) / mean([data[w_][COUNT] for w_ in cw[("DMSO", "vehicle")]]), 1),
                     " / ".join(str(int(v)) for v in cnts),
                     round(prof[k][ci] ** 2 / sum(v ** 2 for v in prof[k]), 4) if k != ("DMSO", "vehicle") else ""])
with open(os.path.join(OUT, "A_count_feature.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(["compound", "level", "median_z_count", "mean_count", "pct_of_DMSO", "wells_counts", "share_of_sumsq_ALL108"]); w.writerows(cnt_rows)

# ---------- B: top features ----------
_, rawstats = zscores(feats_all, data, plate)
def pct_change(f, k):
    m, s_ = rawstats[f]; med = median([data[w_][f] for w_ in cw[k]]); return 100 * (med - m) / abs(m), 100 * s_ / abs(m)
tb = []
for (c, l) in TREAT:
    p = prof[(c, l)]
    for sname in ["ALL108", "NoBckg95"]:
        idx = SETS[sname]; order = sorted(idx, key=lambda i: -abs(p[i]))[:20]
        for r, i in enumerate(order, 1):
            a = ann[kept[i]]
            tb.append([c, l, sname, r, kept[i], round(p[i], 3), a["object"], a["channel"], a["family"], int(a["bckg"]), int(a["ratio"]), int(a["bckg"] and a["ratio"]), round(pct_change(kept[i], (c, l))[0], 1), round(pct_change(kept[i], (c, l))[1], 2)])
with open(os.path.join(OUT, "B_top_features.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(["compound", "level", "set", "rank", "feature", "median_z", "object", "channel", "family", "bckg_derived", "ratio_feature", "bckg_ratio", "raw_pct_change_vs_DMSO_mean", "DMSO_CV_pct"]); w.writerows(tb)

# ---------- C: pairwise ----------
def top_ids(p, idx, n=20): return [i for i in sorted(idx, key=lambda i: -abs(p[i]))[:n]]
def vec(p, idx): return [p[i] for i in idx]
# noise ceiling: split-half cosine of 2-well medians (mean of 2), averaged over 3 splits
def split_half(k, idx):
    ws = cw[k]; res = []
    for a, b in [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]:
        pa = [mean([z[ws[j]][kept[i]] for j in a]) for i in idx]; pb = [mean([z[ws[j]][kept[i]] for j in b]) for i in idx]
        res.append(cosine(pa, pb))
    return mean(res)
ceil_rows = []
for k in TREAT:
    ceil_rows.append([k[0], k[1]] + [round(split_half(k, idx), 3) for idx in SETS.values()])
with open(os.path.join(OUT, "C_split_half_cosine_ceiling.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(["compound", "level"] + list(SETS)); w.writerows(ceil_rows)

pw = []
for a, b in itertools.combinations(TREAT, 2):
    pa, pb = prof[a], prof[b]
    row = [f"{a[0]} {a[1]}", f"{b[0]} {b[1]}", "same_level" if a[1] == b[1] else ("same_compound" if a[0] == b[0] else "cross")]
    for sname, idx in SETS.items():
        va, vb = vec(pa, idx), vec(pb, idx)
        ta, tb_ = top_ids(pa, idx), top_ids(pb, idx)
        both = set(ta) & set(tb_); same_sign = sum(1 for i in both if pa[i] * pb[i] > 0)
        sa = shares(pa, idx, "objchan"); sb = shares(pb, idx, "objchan"); keys = sorted(set(sa) | set(sb))
        spA = spearman([sa.get(k, (0,))[0] for k in keys], [sb.get(k, (0,))[0] for k in keys])
        diff = max(keys, key=lambda k: abs(sa.get(k, (0,))[0] - sb.get(k, (0,))[0]))
        row += [round(cosine(va, vb), 3), round(pearson(va, vb), 3), round(spearman(va, vb), 3), round(jaccard(ta, tb_), 3), f"{same_sign}/{len(both)}", round(spA, 3), diff]
    pw.append(row)
hdr = ["A", "B", "type"]
for s in SETS: hdr += [f"{s}_cosine", f"{s}_pearson", f"{s}_spearman_feat", f"{s}_jaccard_top20", f"{s}_top20_overlap_same_sign", f"{s}_spearman_objchan_share", f"{s}_objchan_max_share_diff"]
with open(os.path.join(OUT, "C_pairwise.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(hdr); w.writerows(pw)

# core vs specific (NoBckg95), at EC90 for all 4 compounds, and EC50 variant
def core_specific(level, thr=2.0, idxname="NoBckg95"):
    idx = SETS[idxname]; ps = {c: prof[(c, level)] for c in COMPOUNDS}
    core = []
    for i in idx:
        vals = [ps[c][i] for c in COMPOUNDS]
        if all(abs(v) >= thr for v in vals) and (all(v > 0 for v in vals) or all(v < 0 for v in vals)):
            core.append(i)
    core.sort(key=lambda i: -min(abs(ps[c][i]) for c in COMPOUNDS))
    spec = {}
    for c in COMPOUNDS:
        others = [o for o in COMPOUNDS if o != c]
        lst = []
        for i in top_ids(ps[c], idx, 20):
            ov = [ps[o][i] for o in others]
            n_weak_or_opp = sum(1 for v in ov if abs(v) < 1.0 or v * ps[c][i] < 0)
            if n_weak_or_opp >= 2: lst.append(i)
        spec[c] = lst
    return core, spec, ps
cs_rows = []
for level in ["EC90", "EC50"]:
    core, spec, ps = core_specific(level)
    for i in core:
        a = ann[kept[i]]
        cs_rows.append(["core", level, "all4", kept[i], a["objchan"], a["family"], int(a["ratio"])] + [round(ps[c][i], 2) for c in COMPOUNDS])
    for c in COMPOUNDS:
        for i in spec[c]:
            a = ann[kept[i]]
            cs_rows.append(["specific", level, c, kept[i], a["objchan"], a["family"], int(a["ratio"])] + [round(ps[x][i], 2) for x in COMPOUNDS])
with open(os.path.join(OUT, "C_core_vs_specific.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(["kind", "level", "for", "feature", "object_channel", "family", "ratio"] + [f"z_{c}" for c in COMPOUNDS]); w.writerows(cs_rows)

# sign concordance across all features per pair (for features with |z|>=2 in both)
sg = []
for level in LEVELS:
    for a, b in itertools.combinations(COMPOUNDS, 2):
        pa, pb = prof[(a, level)], prof[(b, level)]; idx = SETS["NoBckg95"]
        both = [i for i in idx if abs(pa[i]) >= 2 and abs(pb[i]) >= 2]
        same = sum(1 for i in both if pa[i] * pb[i] > 0)
        sg.append([level, a, b, len(both), same, len(both) - same])
with open(os.path.join(OUT, "C_sign_concordance_abs2.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(["level", "A", "B", "n_features_both_abs_z_ge_2", "same_sign", "opposite_sign"]); w.writerows(sg)

# ---------- D: leave-one-out ----------
loo = []
fullrank = {}
def struct_summary(p, sname):
    out = {}
    for dim in DIMS:
        sh = shares(p, SETS[sname], dim); out[dim] = sh
    return out
for (c, l) in TREAT:
    for sname in ["ALL108", "NoBckg95"]:
        full = struct_summary(prof[(c, l)], sname)
        variants = [struct_summary(profile(z, cw[(c, l)], kept, drop=d), sname) for d in range(4)]
        for dim in DIMS:
            for mi, mname in [(0, "share"), (3, "enrichment")]:
                topf = ranked(full[dim], mi)[0]; top3f = set(ranked(full[dim], mi)[:3])
                tops = [ranked(v[dim], mi)[0] for v in variants]
                top3s = [set(ranked(v[dim], mi)[:3]) for v in variants]
                keys = sorted(full[dim])
                sps = [spearman([full[dim][k][mi] for k in keys], [v[dim].get(k, (0, 0, 0, 0))[mi] for k in keys]) if len(keys) > 2 else float("nan") for v in variants]
                loo.append([c, l, sname, dim, mname, topf, sum(t == topf for t in tops), sum(t == top3f for t in top3s),
                            round(min(sps), 3) if len(keys) > 2 else "", round(mean(sps), 3) if len(keys) > 2 else "", "|".join(tops)])
with open(os.path.join(OUT, "D_loo_structure_stability.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(["compound", "level", "set", "dimension", "metric", "top_group_full", "n_of_4_LOO_same_top1", "n_of_4_LOO_same_top3_set", "min_spearman_vs_full", "mean_spearman_vs_full", "LOO_top1_list"]); w.writerows(loo)

# pair stability: all 4^4 combos of dropped wells (256) per EC level
pst = []
for level in LEVELS:
    combos = list(itertools.product(range(4), repeat=4))
    cache = {(c, d): profile(z, cw[(c, level)], kept, drop=d) for c in COMPOUNDS for d in range(4)}
    for sname, idx in SETS.items():
        closest = defaultdict(int)
        vals = defaultdict(list)
        for combo in combos:
            ps = {c: cache[(c, d)] for c, d in zip(COMPOUNDS, combo)}
            cs = {}
            for a, b in itertools.combinations(COMPOUNDS, 2):
                cs[(a, b)] = cosine(vec(ps[a], idx), vec(ps[b], idx)); vals[(a, b)].append(cs[(a, b)])
            closest[max(cs, key=cs.get)] += 1
        for (a, b), v in vals.items():
            full = cosine(vec(prof[(a, level)], idx), vec(prof[(b, level)], idx))
            pst.append([level, sname, a, b, round(full, 3), round(min(v), 3), round(median(v), 3), round(max(v), 3), closest.get((a, b), 0), len(combos)])
with open(os.path.join(OUT, "D_loo_pair_cosine_range.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(["level", "set", "A", "B", "cosine_full", "min_LOO", "median_LOO", "max_LOO", "n_combos_pair_is_closest", "n_combos"]); w.writerows(pst)

# dose-to-dose cosine within compound (EC50 vs EC90 etc.) with LOO range
dd = []
for c in COMPOUNDS:
    for l1, l2 in [("EC20", "EC50"), ("EC50", "EC90"), ("EC20", "EC90")]:
        for sname, idx in SETS.items():
            full = cosine(vec(prof[(c, l1)], idx), vec(prof[(c, l2)], idx))
            v = [cosine(vec(profile(z, cw[(c, l1)], kept, drop=a), idx), vec(profile(z, cw[(c, l2)], kept, drop=b), idx)) for a in range(4) for b in range(4)]
            dd.append([c, l1, l2, sname, round(full, 3), round(min(v), 3), round(max(v), 3)])
with open(os.path.join(OUT, "C_within_compound_dose_cosine.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(["compound", "level_a", "level_b", "set", "cosine_full", "min_LOO16", "max_LOO16"]); w.writerows(dd)
print("done")
