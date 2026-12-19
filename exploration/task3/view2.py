import sys; sys.stdout.reconfigure(encoding="utf-8")
from t3lib import *
h, rows = read_csv("B_top_features.csv")
for c in COMPOUNDS:
    for l in ["EC90","EC50"]:
        print("==", c, l)
        for s in ["ALL108","NoBckg95"]:
            print("  ", s)
            for r in rows:
                if r[0]==c and r[1]==l and r[2]==s and int(r[3])<=10:
                    print("    ", r[3], r[4], r[5], f"{r[12]}% (ctrlCV {r[13]}%)", "BCK" if r[9]=="1" else "", "RATIO" if r[10]=="1" else "")
