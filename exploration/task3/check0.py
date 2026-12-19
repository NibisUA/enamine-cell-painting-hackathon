import sys; sys.stdout.reconfigure(encoding="utf-8")
from t3lib import *
feats, data = load_raw(); plate = load_plate(); kept = load_kept()
print(len(feats), len(data), len(kept))
z, st = zscores(feats, data, plate); cw = cond_wells(plate)
hdr, rows = read_csv(PROFILES)
maxd = 0
for row in rows:
    cname = row[0]; c, d = [s.strip() for s in cname.split("|")]
    p = profile(z, cw[(c, d)], kept)
    maxd = max(maxd, max(abs(a - float(b)) for a, b in zip(p, row[1:])))
print("max diff profile reproduction", maxd)
from collections import Counter
print(Counter(family(parse_feature(f)[1]) for f in kept))
for f in kept:
    o, m, c = parse_feature(f); print(f"{family(m):20s} {o:10s} {c} {m}", "RATIO" if flags(f)['ratio'] else "", "BCK" if flags(f)['bckg'] else "")
