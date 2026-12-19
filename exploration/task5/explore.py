import sys, math
sys.stdout.reconfigure(encoding="utf-8")
from common import *

D = load()
feats = D["feats"]
info = ordered_features(feats)
print(len(info), sum(r["bckg"] for r in info))
# verify against repo profiles.csv
P = read_csv(REPO / "results/warmup/profiles.csv")
mx = 0
for r in P:
    for j, f in enumerate(feats):
        mx = max(mx, abs(float(r[f]) - D["prof"][r["condition"]][j]))
print("max diff vs repo profiles.csv:", mx)
# per-well RMS
for c, ws in D["wells"].items():
    print(c, [round(rms(D["Z"][w]), 1) for w in ws], "profile rms", round(rms(D["prof"][c]), 2),
          "cells%", [round(100 * D["cells"][w] / D["ctrl_cells"]) for w in ws])
allp = [abs(v) for c in D["prof"] for v in D["prof"][c]]
allp_t = [abs(v) for c in D["prof"] if c != "DMSO | vehicle" for v in D["prof"][c]]
print("max |profile z|", max(allp_t))
for t in (3, 5, 8, 10, 15, 20, 40):
    print(t, sum(1 for v in allp_t if v > t), "of", len(allp_t))
allw = [abs(v) for w in D["Z"] for v in D["Z"][w]]
print("wells >40:", sum(1 for v in allw if v > 40), "of", len(allw), "max", max(allw))
s = sorted(allp_t)
print("quantiles", [round(s[int(q * (len(s) - 1))], 2) for q in (.5, .75, .9, .95, .99)])
