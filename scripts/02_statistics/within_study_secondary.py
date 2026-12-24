# Secondary analyses of the within-study cohort:
# (1) pooled swab/blood ratio without the 2 studies of patients with hematologic disease;
# (2) paired swab/blood ratio in PRJNA375757 (donors with both sample types);
# (3) leukemic peripheral blood vs purified lymphocytes in PRJNA604582.
import pandas as pd, numpy as np, json, math
from scipy import stats
M=json.load(open('results/within_study_meta.json'))['swab/blood']['per']
def meta(P):
    e=np.array([p['e'] for p in P]); v=np.array([p['v'] for p in P]); w=1/v; k=len(e)
    fe=(w*e).sum()/w.sum(); Q=(w*(e-fe)**2).sum(); C=w.sum()-(w**2).sum()/w.sum(); t2=max(0,(Q-(k-1))/C)
    w2=1/(v+t2); mu=(w2*e).sum()/w2.sum(); se=w2.sum()**-.5; q=(w2*(e-mu)**2).sum()/(k-1); se*=max(1,q)**.5; t=stats.t.ppf(.975,k-1)
    return f"{math.exp(mu):.2f} ({math.exp(mu-t*se):.2f}-{math.exp(mu+t*se):.2f}), k={k}"
print("swab/blood without PRJNA965921 and PRJNA604582:",meta([p for p in M if p['study'] not in ('PRJNA965921','PRJNA604582')]))
e=pd.read_csv('results/exome_levels_corrected.csv')
g=e[e.BioProject=='PRJNA375757'].copy(); g['donor']=g.Sample.str.replace(r'-(Blood|Buccal)$','',regex=True)
w=g.pivot_table(index='donor',columns='grp',values='y').dropna(); d=w.swab-w.blood; n=len(d); se=d.std(ddof=1)/n**.5; t=stats.t.ppf(.975,n-1)
print(f"PRJNA375757 paired swab/blood: {math.exp(d.mean()):.2f} ({math.exp(d.mean()-t*se):.2f}-{math.exp(d.mean()+t*se):.2f}), n={n}, swab higher in {(d>0).sum()} of {n}")
x=e[e.BioProject=='PRJNA604582']; a=x[x.grp=='leuk_PB'].y; b=x[(x.grp=='blood')&x.tissue.str.contains('Lymphocytes')].y
va,vb=a.var(ddof=1)/len(a),b.var(ddof=1)/len(b); dd=a.mean()-b.mean(); v=va+vb; df=v**2/(va**2/(len(a)-1)+vb**2/(len(b)-1)); t=stats.t.ppf(.975,df)
print(f"PRJNA604582 leukemic blood / lymphocytes: {math.exp(dd):.2f} ({math.exp(dd-t*v**.5):.2f}-{math.exp(dd+t*v**.5):.2f}), n={len(a)} vs {len(b)}")
