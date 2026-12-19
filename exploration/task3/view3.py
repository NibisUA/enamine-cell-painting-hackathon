import sys; sys.stdout.reconfigure(encoding="utf-8")
from t3lib import *
h, rows = read_csv("C_pairwise.csv")
print(h[:3], "per set: cos,pear,spear_feat,jacc,sign,spear_objchan,maxdiff")
for r in rows:
    if r[2]=="same_level" or ("Cmpd 3" in r[0] and "Cmpd 3" in r[1]):
        print(r[0],"|",r[1])
        for k,s in enumerate(["ALL","NoB","NoBNoC"]):
            print("   ",s, r[3+7*k:3+7*k+7])
print("ceiling"); print(open("C_split_half_cosine_ceiling.csv",encoding="utf-8-sig").read())
print(open("A_count_feature.csv",encoding="utf-8-sig").read())
print(open("C_sign_concordance_abs2.csv",encoding="utf-8-sig").read())
