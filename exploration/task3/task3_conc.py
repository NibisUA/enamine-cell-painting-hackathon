import sys; sys.stdout.reconfigure(encoding="utf-8")
from t3lib import *
feats, data = load_raw(); plate = load_plate(); kept = load_kept(); z,_ = zscores(feats, data, plate); cw = cond_wells(plate)
nb = [i for i,f in enumerate(kept) if "Bckg" not in f]
rows=[]
for c in COMPOUNDS:
    for l in ["EC50","EC90"]:
        p = profile(z, cw[(c,l)], kept)
        for name, idx in [("ALL108", range(108)), ("NoBckg95", nb)]:
            sq = sorted((p[i]**2 for i in idx), reverse=True); t = sum(sq)
            na = kept.index("Nuclei Area wv1")
            rows.append([c,l,name, round(sq[0]/t,3), round(sum(sq[:5])/t,3), round(sum(sq[:10])/t,3), round(p[na]**2/t,3) if name=="NoBckg95" else ""])
with open("A_concentration_of_sumsq.csv","w",newline="",encoding="utf-8-sig") as f:
    w=csv.writer(f); w.writerow(["compound","level","set","share_top1_feature","share_top5","share_top10","share_NucleiArea_wv1"]); w.writerows(rows)
for r in rows: print(r)
