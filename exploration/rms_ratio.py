import csv, math, sys
rows=list(csv.DictReader(open('results/warmup/profiles.csv',encoding='utf-8-sig')))
feats=[c for c in rows[0] if c!='condition']
COUNT=[f for f in feats if 'Nuclei Count' in f]
TECH=[f for f in feats if (('Bckg Intensity' in f) or ('Max Intensity' in f) or ('cg X' in f) or ('cg Y' in f) or ('Angle' in f))]
sets={'A: усі ознаки':feats,
      'B: без Count':[f for f in feats if f not in COUNT],
      'C: без Count і технічних':[f for f in feats if f not in COUNT+TECH]}
print('n features',{k:len(v) for k,v in sets.items()}); print('TECH removed:',TECH)
def m(r,fs):
    z=[float(r[f]) for f in fs]; n=len(z)
    rms=math.sqrt(sum(x*x for x in z)/n); ma=sum(abs(x) for x in z)/n
    return rms,ma,rms/ma
import json; out={}
for name,fs in sets.items():
    print('\n==',name)
    print(f"{'condition':18}{'RMS':>8}{'mean|z|':>9}{'ratio':>7}")
    res=[]
    for r in rows:
        a=m(r,fs); res.append((r['condition'],)+a)
        print(f"{r['condition']:18}{a[0]:8.2f}{a[1]:9.2f}{a[2]:7.2f}")
    out[name]=res
# rank orders
print('\nПорядок за RMS (спадання):')
for name,res in out.items():
    print(name, [c.replace(' | ',' ') for c,*_ in sorted(res,key=lambda t:-t[1])])
# top contributors for C, top 3 features per condition share of sum z^2
fs=sets['C: без Count і технічних']
print('\nДомінуючі ознаки (частка у сумі z2), набір C:')
for r in rows:
    z={f:float(r[f]) for f in fs}; s=sum(v*v for v in z.values())
    top=sorted(z.items(),key=lambda kv:-kv[1]**2)[:3]
    print(r['condition'],'|',', '.join(f"{k} ({v**2/s*100:.0f}%)" for k,v in top))
import csv as c2
with open('exploration/rms_ratio_results.csv','w',newline='',encoding='utf-8-sig') as f:
    w=c2.writer(f); w.writerow(['set','condition','rms','mean_abs_z','ratio'])
    for name,res in out.items():
        for t in res: w.writerow([name,t[0],f'{t[1]:.4f}',f'{t[2]:.4f}',f'{t[3]:.4f}'])
