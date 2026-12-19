import sys; sys.stdout.reconfigure(encoding="utf-8")
from t3lib import *
h, rows = read_csv("A_group_shares.csv")
d = defaultdict(dict)
for r in rows:
    c, l, s, dim, g, n, sh, ex, en, rk, rke = r
    d[(c, l, dim)].setdefault(g, {})[s] = (float(sh), float(en), n)
for dim in ["object", "channel", "family", "objchan"]:
    print("=====", dim)
    for c in COMPOUNDS:
        for l in ["EC90", "EC50", "EC20"]:
            g = d[(c, l, dim)]
            def fmt(s):
                items = sorted(g.items(), key=lambda kv: -kv[1].get(s, (0,))[0])
                return "; ".join(f"{k}:{v[s][0]*100:.0f}%(x{v[s][1]:.1f})" for k, v in items if s in v)
            print(c, l, "\n  ALL :", fmt("ALL108"), "\n  NoB :", fmt("NoBckg95"))
