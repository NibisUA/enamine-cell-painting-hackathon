"""Builds compact tables (text) from the CSVs, so every quoted number is read from the outputs."""
import sys; sys.stdout.reconfigure(encoding="utf-8")
from t3lib import *
h, rows = read_csv("A_group_shares.csv")
d = {}
for r in rows:
    c, l, s, dim, g, n, sh, ex, en, rk, rke = r
    d.setdefault((c, l, s, dim), {})[g] = (float(sh), float(en))
def top(c, l, s, dim, k=1, enrich=False):
    g = d[(c, l, s, dim)]; it = sorted(g.items(), key=lambda kv: -kv[1][1 if enrich else 0])[:k]
    return ", ".join(f"{a} {v[0]*100:.0f}%" for a, v in it)
out = []
out.append("TABLE A: top-1 / top-2 group share of sum z^2: ALL108 -> NoBckg95")
for dim in ["objchan", "channel", "object", "family"]:
    out.append(f"-- {dim}")
    for l in ["EC90", "EC50", "EC20"]:
        for c in COMPOUNDS:
            out.append(f"{c} {l}: ALL [{top(c,l,'ALL108',dim,2)}]  NoB [{top(c,l,'NoBckg95',dim,2)}]  NoB-NoCount [{top(c,l,'NoBckg_NoCount94',dim,1)}]")
# Bckg family share and which top changes
ch = 0; tot = 0
out.append("\nTop-1 changes ALL108 -> NoBckg95 (EC50, EC90 only; 8 conditions):")
for dim in ["object", "channel", "objchan", "family"]:
    n = 0
    for l in ["EC50", "EC90"]:
        for c in COMPOUNDS:
            a = top(c, l, "ALL108", dim).split(" ")[:-1]; b = top(c, l, "NoBckg95", dim).split(" ")[:-1]
            if a != b: n += 1
    out.append(f"  {dim}: top-1 differs in {n}/8")
out.append("\nBackground family share of sum z^2 (ALL108):")
for l in LEVELS:
    out.append(f"  {l}: " + ", ".join(f"{c} {d[(c,l,'ALL108','family')]['background'][0]*100:.0f}% (n_feat 13/108={13/108*100:.0f}%)" for c in COMPOUNDS))
out.append("\nTop feature ratio/bckg flags: number of bckg-derived among top10 (ALL108)")
hb, rb = read_csv("B_top_features.csv")
for l in ["EC90", "EC50"]:
    for c in COMPOUNDS:
        t = [r for r in rb if r[0] == c and r[1] == l and r[2] == "ALL108" and int(r[3]) <= 10]
        out.append(f"  {c} {l}: bckg-derived {sum(int(r[9]) for r in t)}/10, of which ratio {sum(int(r[11]) for r in t)}")
out.append("\nSpearman of objchan shares ALL vs NoBckg (9 groups):")
hr, rr = read_csv("A_ranking_change_bckg.csv")
for r in rr:
    if r[2] == "objchan" and r[1] in ("EC50", "EC90"): out.append(f"  {r[0]} {r[1]}: {r[9]}")
out.append("\nPAIRS (EC90, EC50): cosine ALL / NoB / NoB-NoCount ; pearson NoB ; jaccard top20 NoB ; same-sign in overlap NoB ; spearman objchan shares NoB")
hp, rp = read_csv("C_pairwise.csv")
for r in rp:
    if r[2] == "same_level" and r[0].split()[-1] in ("EC90", "EC50", "EC20"):
        out.append(f"{r[0].split()[-1]} {r[0][:-5]} vs {r[1][:-5]}: cos {r[3]} / {r[10]} / {r[17]} ; pear {r[11]} ; jacc {r[13]} ; sign {r[14]} ; sp-share {r[15]} ({r[16]})")
out.append("\nCmpd 3 EC50 vs EC90 (cos ALL/NoB/NoB-NoCount): " + str([ (r[3], r[10], r[17]) for r in rp if r[0]=='Cmpd 3 EC50' and r[1]=='Cmpd 3 EC90']))
print("\n".join(out))
open("task3_tables.txt", "w", encoding="utf-8").write("\n".join(out))
