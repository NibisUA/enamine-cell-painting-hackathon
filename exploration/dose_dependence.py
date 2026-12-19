import csv, math, random, statistics as st, itertools, json, sys
# Usage (from repo root): python exploration/dose_dependence.py [path to raw main-task CSV]
RAW=sys.argv[1] if len(sys.argv)>1 else 'data/raw/main-task/CP_4T1summary_by_well_raw_data_main_task.csv'
random.seed(7)
raw=list(csv.DictReader(open(RAW,encoding='utf-8-sig')))
pm={r['well']:r for r in csv.DictReader(open('results/metadata/main_plate_map_verified.csv',encoding='utf-8-sig'))}
feats=[c for c in csv.DictReader(open('results/warmup/profiles.csv',encoding='utf-8-sig')).fieldnames if c!='condition']
wells={}
for r in raw:
    w=r['WELL LABEL'].replace(' ','').replace('-','')
    wells[w]={f:float(r[f]) for f in feats}
ctrl=[w for w,m in pm.items() if m['compound']=='DMSO']
mu={f:st.mean(wells[w][f] for w in ctrl) for f in feats}
sd={f:st.stdev([wells[w][f] for w in ctrl]) for f in feats}
Z={w:{f:(wells[w][f]-mu[f])/sd[f] for f in feats} for w in wells}
cond={}
for w,m in pm.items():
    if m['compound']=='DMSO' or m['role']=='control': continue
    cond.setdefault((m['compound'],m['dose']),[]).append(w)
BG=[f for f in feats if 'Bckg' in f]; NOBG=[f for f in feats if f not in BG]
rms=lambda v:math.sqrt(sum(x*x for x in v)/len(v))
def prof(ws,fs): return [st.median(Z[w][f] for w in ws) for f in fs]
def pr(ws,fs): return rms(prof(ws,fs))
comps=['Piperine','Cmpd 1','Cmpd 2','Cmpd 3']; doses=['EC20','EC50','EC90']
B=3000; boot={}
for c in comps:
    for d in doses:
        ws=cond[(c,d)]; boot[(c,d)]=[]
        for _ in range(B):
            s=[random.choice(ws) for _ in ws]
            boot[(c,d)].append((pr(s,feats),pr(s,NOBG),pr(s,BG)))
q=lambda a,p:sorted(a)[int(p*(len(a)-1))]
print(f"{'':10}{'dose':5}{'RMS all (90% CI)':>24}{'RMS без фону':>18}{'RMS лише фон':>16}")
out=[]
for c in comps:
    for d in doses:
        ws=cond[(c,d)]; a,n,b=pr(ws,feats),pr(ws,NOBG),pr(ws,BG)
        ci=lambda k:(q([x[k] for x in boot[(c,d)]],.05),q([x[k] for x in boot[(c,d)]],.95))
        print(f"{c:10}{d:5}{a:8.2f} [{ci(0)[0]:5.2f},{ci(0)[1]:5.2f}]{n:11.2f}{b:16.2f}")
        out.append([c,d,a,ci(0)[0],ci(0)[1],n,b])
print('\nМонотонність (bootstrap, 3000 перевибірок по лунках):')
mono={}
for c in comps:
    for k,name in ((0,'всі ознаки'),(1,'без фонових')):
        p12=sum(boot[(c,'EC20')][i][k]<boot[(c,'EC50')][i][k] for i in range(B))/B
        p23=sum(boot[(c,'EC50')][i][k]<boot[(c,'EC90')][i][k] for i in range(B))/B
        pm_=sum(boot[(c,'EC20')][i][k]<boot[(c,'EC50')][i][k]<boot[(c,'EC90')][i][k] for i in range(B))/B
        print(f"{c:9} {name:12} P(EC20<EC50)={p12:.3f}  P(EC50<EC90)={p23:.3f}  P(обидва)={pm_:.3f}")
json.dump(out,open('exploration/dose_rms.json','w'))
# Cmpd 3 explanation
print('\n== Cmpd 3: EC50 vs EC90')
for d in ('EC50','EC90'):
    ws=cond[('Cmpd 3',d)]
    print(d,'wells',ws,'cells',[int(wells[w]['Nuclei Nuclei Count wv1']) for w in ws],'per-well RMS(own z)',[round(rms([Z[w][f] for f in feats]),2) for w in ws])
p50,p90=prof(cond[('Cmpd 3','EC50')],feats),prof(cond[('Cmpd 3','EC90')],feats)
dot=sum(a*b for a,b in zip(p50,p90)); cos=dot/math.sqrt(sum(a*a for a in p50)*sum(b*b for b in p90))
ma,mb=st.mean(p50),st.mean(p90); pe=sum((a-ma)*(b-mb) for a,b in zip(p50,p90))/math.sqrt(sum((a-ma)**2 for a in p50)*sum((b-mb)**2 for b in p90))
print(f'схожість профілів EC50~EC90: Pearson {pe:.3f}, cosine {cos:.3f}')
diff=sorted(range(len(feats)),key=lambda i:-(p50[i]**2-p90[i]**2))
print('ознаки, що найбільше ПОСЛАБШАЛИ від EC50 до EC90 (z50 -> z90):')
for i in diff[:8]: print(f'  {feats[i]:42} {p50[i]:7.1f} -> {p90[i]:7.1f}')
print('ознаки, що найбільше ПОСИЛИЛИСЬ:')
for i in diff[-5:][::-1]: print(f'  {feats[i]:42} {p50[i]:7.1f} -> {p90[i]:7.1f}')
sq=lambda p,fs:sum(p[feats.index(f)]**2 for f in fs)
print(f'внесок у Σz²: фонові ознаки EC50 {sq(p50,BG):.0f}, EC90 {sq(p90,BG):.0f}; решта EC50 {sq(p50,NOBG):.0f}, EC90 {sq(p90,NOBG):.0f}')
for ch in ('wv1','wv2','wv3','wv4','wv5'):
    fs=[f for f in feats if f.endswith(ch)]; print(f'  {ch}: EC50 {sq(p50,fs):.0f}  EC90 {sq(p90,fs):.0f}')
