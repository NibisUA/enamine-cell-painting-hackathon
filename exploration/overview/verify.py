"""Independent verification of numbers shown on the page. Own code (does not import prep.py).
Compares recomputed values with repo CSVs. Pure Python. Read-only on repo and raw CSV."""
import csv, json, math, os, re, random, statistics as st, itertools
from pathlib import Path
HERE=Path(__file__).resolve().parent; REPO=HERE.parents[1]
RAW=Path(os.environ.get('MAIN_RAW')
         or REPO/'data/raw/main-task/CP_4T1summary_by_well_raw_data_main_task.csv')
def rd(p): return list(csv.DictReader(open(p,encoding='utf-8-sig',newline='')))
prof=rd(REPO/'results/warmup/profiles.csv'); feats=[c for c in prof[0] if c!='condition']
pm={r['well']:(r['compound'],r['dose']) for r in rd(REPO/'results/metadata/main_plate_map_verified.csv')}
raw={r['WELL LABEL'].replace(' ','').replace('-',''):r for r in rd(RAW)}
X={w:[float(raw[w][f]) for f in feats] for w in pm}
ctrl=[w for w in pm if pm[w][0]=='DMSO']
mu=[sum(X[w][j] for w in ctrl)/4 for j in range(108)]
sd=[math.sqrt(sum((X[w][j]-mu[j])**2 for w in ctrl)/3) for j in range(108)]
Z={w:[(X[w][j]-mu[j])/sd[j] for j in range(108)] for w in X}
conds=[('DMSO','vehicle')]+[(c,l) for c in ['Piperine','Cmpd 1','Cmpd 2','Cmpd 3'] for l in ['EC20','EC50','EC90']]
cid={c:f'{c[0]} | {c[1]}' for c in conds}
W={c:sorted([w for w in pm if pm[w]==c]) for c in conds}
def med(v): v=sorted(v); n=len(v); return v[n//2] if n%2 else (v[n//2-1]+v[n//2])/2
P={c:[med([Z[w][j] for w in W[c]]) for j in range(108)] for c in conds}
rms=lambda v:math.sqrt(sum(x*x for x in v)/len(v))
res=[]  # (label, mine, theirs)
def chk(label,a,b): res.append((label,a,b,abs(a-b)))
# 1 profiles
mx=0
for r in prof:
    c=[c for c in conds if cid[c]==r['condition']][0]
    mx=max(mx,max(abs(P[c][j]-float(r[f])) for j,f in enumerate(feats)))
chk('profiles.csv (13x108) max |diff|',mx,0)
# 2 effect measures
eff={r['condition']:r for r in rd(REPO/'results/main/effect_measures.csv')}
for c in conds:
    e=eff[cid[c]]; p=P[c]
    chk(f'RMS {cid[c]}',rms(p),float(e['effect_rms_z']))
    chk(f'norm {cid[c]}',math.sqrt(sum(x*x for x in p)),float(e['euclidean_norm_z']))
    chk(f'median|z| {cid[c]}',med([abs(x) for x in p]),float(e['median_abs_z']))
    chk(f'share|z|>2 {cid[c]}',sum(abs(x)>2 for x in p)/108,float(e['share_abs_z_above_2']))
# 3 spread + separation
def d(a,b): return math.sqrt(sum((x-y)**2 for x,y in zip(a,b)))
spread={c:st.mean([d(Z[a],Z[b]) for a,b in itertools.combinations(W[c],2)]) for c in conds}
for r in rd(REPO/'results/main/replicate_spread.csv'):
    c=[c for c in conds if cid[c]==r['condition']][0]; chk('spread '+r['condition'],spread[c],float(r['mean_within_distance']))
for r in rd(REPO/'results/main/condition_separation.csv'):
    a=[c for c in conds if cid[c]==r['condition_1']][0]; b=[c for c in conds if cid[c]==r['condition_2']][0]
    dist=d(P[a],P[b]); chk('between '+r['condition_1']+'~'+r['condition_2'],dist,float(r['between_distance']))
    chk('ratio '+r['condition_1']+'~'+r['condition_2'],dist/((spread[a]+spread[b])/2),float(r['separation_ratio']))
# 4 well rms
for r in rd(REPO/'exploration/dose_per_well.csv'):
    chk('well rms '+r['well'],round(rms(Z[r['well']]),2),float(r['rms_all']))
for r in rd(REPO/'results/main/well_diagnostics.csv'):
    pass
# 5 rms_ratio_results sets A,B
names=feats
bk=[j for j,f in enumerate(feats) if 'Bckg' in f]; cnt=feats.index('Nuclei Nuclei Count wv1')
for r in rd(REPO/'exploration/rms_ratio_results.csv'):
    if r['set'][0] in 'AB':
        c=[c for c in conds if cid[c]==r['condition']][0]; m=[j for j in range(108) if not(r['set'][0]=='B' and j==cnt)]
        v=[P[c][j] for j in m]; ma=sum(abs(x) for x in v)/len(v)
        chk(f"set{r['set'][0]} rms {r['condition']}",round(rms(v),4),float(r['rms'])); chk(f"set{r['set'][0]} ratio {r['condition']}",round(rms(v)/ma,4),float(r['ratio']))
# 6 group shares vs A_group_shares.csv (same logic as the page)
def parse(f):
    m=re.match(r'^(Nuclei|Cells|Organelles)\s+(.*)\s+(wv[1-5])$',f); return m.groups()
def family(me):
    if 'Bckg' in me: return 'background'
    if me=='Nuclei Count': return 'count'
    if any(t in me for t in ['CV','Skewness','Kurtosis','Energy','Entropy','Grey Level','Run Length','Run Emphasis','Spreading']): return 'texture'
    if any(t in me for t in ['Displacement','cg X','cg Y','Major Axis Angle','Spacing']): return 'position/technical'
    if any(t in me for t in ['Area','Form Factor','Elongation','Gyration','Compactness','Chord','Diameter','Org per Cell']): return 'size/shape'
    return 'intensity'
meta=[(parse(f)[0],parse(f)[2],family(parse(f)[1])) for f in feats]
setmask={'ALL108':list(range(108)),'NoBckg95':[j for j in range(108) if j not in bk],'NoBckg_NoCount94':[j for j in range(108) if j not in bk and j!=cnt]}
keyf={'object':lambda m:m[0],'channel':lambda m:m[1],'objchan':lambda m:m[0]+' '+m[1],'family':lambda m:m[2]}
n_sh=0
for r in rd(REPO/'exploration/task3/A_group_shares.csv'):
    if r['set'] not in setmask or r['dimension'] not in keyf: continue
    c=(r['compound'],r['level']); idx=setmask[r['set']]; tot=sum(P[c][j]**2 for j in idx)
    ss=sum(P[c][j]**2 for j in idx if keyf[r['dimension']](meta[j])==r['group'])
    chk(f"share {r['set']} {c} {r['dimension']} {r['group']}",round(ss/tot,4),float(r['share_sumsq'])); n_sh+=1
# 7 core vs specific
core_csv=[r for r in rd(REPO/'exploration/task3/C_core_vs_specific.csv')]
for lv in ['EC50','EC90']:
    ps=[P[(c,lv)] for c in ['Piperine','Cmpd 1','Cmpd 2','Cmpd 3']]
    core=[j for j in setmask['NoBckg95'] if all(abs(p[j])>=2 for p in ps) and (all(p[j]>0 for p in ps) or all(p[j]<0 for p in ps))]
    chk(f'core count {lv}',len(core),sum(1 for r in core_csv if r['kind']=='core' and r['level']==lv))
# 8 bootstrap exact vs stats.json MC
sj=json.load(open(REPO/'exploration/task5/stats.json',encoding='utf-8'))
bdiff=[]
for e in sj['conditions']:
    c=[c for c in conds if cid[c]==e['condition']][0]; ws=[Z[w] for w in W[c]]; out=[]
    for pick in itertools.product(range(4),repeat=4):
        out.append(rms([med([ws[k][j] for k in pick]) for j in range(108)]))
    out.sort(); lo,hi=out[int(.05*256)],out[int(.95*256)]
    bdiff.append((e['condition'],round(lo,3),round(e['ci90_lo'],3),round(hi,3),round(e['ci90_hi'],3)))
# 9 data.json rounding
dj=json.load(open(HERE/'data.json',encoding='utf-8')); order=[f['n'] for f in dj['feats']]; pos={f:i for i,f in enumerate(feats)}
rmax=max(abs(dj['z'][w][k]-Z[w][pos[n]]) for w in Z for k,n in enumerate(order))
chk('data.json z vs independent z, max |diff|',rmax,0)
# 10 plate-position permutation test (independent RNG)
cond_w=[W[c] for c in conds]; R={}
for ws in cond_w:
    for j in range(108):
        m=sum(Z[w][j] for w in ws)/4
        for w in ws: R.setdefault(w,[0]*108)[j]=Z[w][j]-m
sst=sum(v*v for w in R for v in R[w]); K=13
def sscol(assign):
    s=[[0.0]*108 for _ in range(4)]
    for ws,a in zip(cond_w,assign):
        for w,cc in zip(ws,a):
            for j in range(108): s[cc][j]+=R[w][j]
    return sum(v*v for r in s for v in r)/K
obs=sscol([(0,1,2,3)]*K); random.seed(2026); perms=list(itertools.permutations(range(4)))
null=[sscol([random.choice(perms) for _ in range(K)]) for _ in range(2000)]
pv=(sum(v>=obs for v in null)+1)/2001
print(f'plate column test (independent RNG): explained {100*obs/sst:.1f}%  null median {100*st.median(null)/sst:.1f}%  p={pv:.3f}   (team: 7.8% / 7.1% / 0.400)')
# report
for k in ['profiles.csv','RMS','norm','median','share|z|>2','spread','between','ratio','well rms','setA','setB','share ','core','data.json']:
    rr=[r for r in res if r[0].startswith(k)]
    if rr: print(f'{k:14s} n={len(rr):4d}  max|diff|={max(r[3] for r in rr):.2e}')
print('TOTAL compared values:',len(res),' overall max |diff| (excluding 2-decimal-rounded well rms and data.json rounding):',f"{max(r[3] for r in res if not r[0].startswith(('well rms','data.json'))):.2e}")
print('well rms (CSV rounded to 2 dp) max diff:',max(r[3] for r in res if r[0].startswith('well rms')))
print('bootstrap exact vs team MC (lo_mine,lo_mc,hi_mine,hi_mc):'); [print('  ',b) for b in bdiff]
print('max bootstrap |diff| exact vs MC:',max(max(abs(b[1]-b[2]),abs(b[3]-b[4])) for b in bdiff))
