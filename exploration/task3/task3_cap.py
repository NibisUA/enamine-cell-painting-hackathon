"""Sensitivity: winsorise |z| at 10 (so that a few extreme features cannot dominate sum z^2)."""
import sys, itertools; sys.stdout.reconfigure(encoding="utf-8")
from t3lib import *
feats, data = load_raw(); plate = load_plate(); kept = load_kept(); z,_ = zscores(feats, data, plate); cw = cond_wells(plate)
nb = [i for i,f in enumerate(kept) if "Bckg" not in f]
def cap(v, c=10.0): return max(-c, min(c, v))
prof = {(c,l): profile(z, cw[(c,l)], kept) for c in COMPOUNDS for l in LEVELS}
def shares(p, idx, dim):
    g=defaultdict(float); t=0
    for i in idx:
        o,m,ch = parse_feature(kept[i]); key={"objchan":o+" "+ch,"channel":ch,"object":o,"family":family(m)}[dim]
        g[key]+=p[i]**2; t+=p[i]**2
    return {k:v/t for k,v in g.items()}
rows=[]
for l in ["EC50","EC90"]:
    for c in COMPOUNDS:
        pc = [cap(v) for v in prof[(c,l)]]
        for sname, idx in [("ALL108", range(108)), ("NoBckg95", nb)]:
            for dim in ["objchan","channel","object","family"]:
                s0 = shares(prof[(c,l)], idx, dim); s1 = shares(pc, idx, dim)
                r0 = sorted(s0, key=lambda k:-s0[k]); r1 = sorted(s1, key=lambda k:-s1[k])
                rows.append([c,l,sname,dim,r0[0],round(s0[r0[0]],3),r1[0],round(s1[r1[0]],3),r1[1],round(s1[r1[1]],3)])
with open("D_capz10_shares.csv","w",newline="",encoding="utf-8-sig") as f:
    w=csv.writer(f); w.writerow(["compound","level","set","dimension","top_uncapped","share","top_capped10","share_capped","second_capped","share2_capped"]); w.writerows(rows)
for r in rows:
    if r[3] in ("objchan","channel") and r[2]=="NoBckg95": print(r)
print("--- cosines capped (NoBckg95), same-level pairs")
cr=[]
for l in LEVELS:
    for a,b in itertools.combinations(COMPOUNDS,2):
        va=[cap(prof[(a,l)][i]) for i in nb]; vb=[cap(prof[(b,l)][i]) for i in nb]
        va2=[cap(prof[(a,l)][i]) for i in range(108)]; vb2=[cap(prof[(b,l)][i]) for i in range(108)]
        u=cosine([prof[(a,l)][i] for i in nb],[prof[(b,l)][i] for i in nb])
        cr.append([l,a,b,round(cosine(va2,vb2),3),round(cosine(va,vb),3),round(u,3)])
        print(cr[-1])
with open("D_capz10_cosines.csv","w",newline="",encoding="utf-8-sig") as f:
    w=csv.writer(f); w.writerow(["level","A","B","cos_ALL_capped","cos_NoBckg_capped","cos_NoBckg_uncapped"]); w.writerows(cr)
