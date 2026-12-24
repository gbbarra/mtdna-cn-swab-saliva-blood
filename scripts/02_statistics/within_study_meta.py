# Within-study cohort: ratio per study (Welch or paired t), DerSimonian-Laird pooling with Hartung-Knapp CI,
# prediction interval, leave-one-out, and sensitivity analyses -> results/within_study_meta.json
import pandas as pd, numpy as np, json, math
from scipy import stats
D=pd.read_csv('results/within_study_per_run.csv')
donor={'SRR8595490':'PGPC-0002','SRR8595494':'PGPC-0002','SRR8595498':'PGPC-0002','SRR8595491':'PGPC-0005','SRR8595495':'PGPC-0005','SRR8595499':'PGPC-0005','SRR8595492':'PGPC-0006','SRR8595496':'PGPC-0006','SRR8595500':'PGPC-0006','SRR8595493':'PGPC-0050','SRR8595497':'PGPC-0050','SRR8595501':'PGPC-0050'}
for l in open('data/derived/giab_cn.jsonl'):
    j=json.loads(l); donor[j['run']]=j['amostra'].split('_')[0]
D['donor']=D.run.map(donor)
PAIRED={'PRJNA523344','PRJNA1143955'}
def est(g,A,B,col='y'):
    a=g[g.type==A]; b=g[g.type==B]
    if g.study.iloc[0] in PAIRED:
        d=(a.set_index('donor')[col]-b.set_index('donor')[col]).dropna(); n=len(d)
        e=d.mean(); v=d.var(ddof=1)/n; df=n-1; kind='paired'
    else:
        a=a[col]; b=b[col]; va,vb=a.var(ddof=1)/len(a),b.var(ddof=1)/len(b); e=a.mean()-b.mean(); v=va+vb
        df=v**2/(va**2/(len(a)-1)+vb**2/(len(b)-1)); kind='welch'
    t=stats.t.ppf(.975,df)
    return dict(e=e,v=v,df=df,r=math.exp(e),lo=math.exp(e-t*v**.5),hi=math.exp(e+t*v**.5),p=2*stats.t.sf(abs(e)/v**.5,df),kind=kind)
def meta(es,vs):
    e=np.array(es,float); v=np.array(vs,float); w=1/v; k=len(e)
    fe=(w*e).sum()/w.sum(); Q=(w*(e-fe)**2).sum(); C=w.sum()-(w**2).sum()/w.sum(); t2=max(0,(Q-(k-1))/C)
    w2=1/(v+t2); mu=(w2*e).sum()/w2.sum(); se=w2.sum()**-.5
    q=(w2*(e-mu)**2).sum()/(k-1); sehk=se*max(1,q)**.5; t=stats.t.ppf(.975,k-1)
    I2=max(0,(Q-(k-1))/Q)*100 if Q>0 else 0
    pi=None
    if k>=3:
        tp=stats.t.ppf(.975,k-2); s=(t2+sehk**2)**.5; pi=(math.exp(mu-tp*s),math.exp(mu+tp*s))
    return dict(r=math.exp(mu),lo=math.exp(mu-t*sehk),hi=math.exp(mu+t*sehk),I2=I2,p=2*stats.t.sf(abs(mu)/sehk,k-1),k=k,tau2=t2,pi=pi)
f=lambda d:f"{d['r']:.2f} ({d['lo']:.2f}-{d['hi']:.2f}) p={d['p']:.4f}"+(f" I2={d['I2']:.0f} k={d['k']} PI={d['pi']}" if 'I2' in d else f" df={d['df']:.1f} {d['kind']}")
out={}
for A,B in [('swab','blood'),('saliva','blood'),('swab','saliva')]:
    per=[]
    for st,g in D.groupby('study',sort=False):
        if (g.type==A).sum()>=2 and (g.type==B).sum()>=2:
            d=est(g,A,B); d.update(study=st,strategy=g.strategy.iloc[0],nA=int((g.type==A).sum()),nB=int((g.type==B).sum())); per.append(d); print(A,B,st,f(d))
    P=pd.DataFrame(per); res=meta(P.e,P.v); print(' POOLED',f(res))
    if len(P)>2:
        for i in P.index: print('   LOO',P.study[i],f(meta(P.e.drop(i),P.v.drop(i))))
    ex=P[P.strategy.isin(['Exome','Targeted'])]; wg=P[~P.strategy.isin(['Exome','Targeted'])]
    if len(ex)>1: print('  exome/targ',f(meta(ex.e,ex.v)))
    if len(wg)>1: print('  WGS',f(meta(wg.e,wg.v)))
    out[f'{A}/{B}']=dict(per=per,pooled=res)
json.dump(out,open('results/within_study_meta.json','w'),indent=1,default=float)
# sensitivity: uncorrected and on-target for the 4 exome/targeted swab-blood studies
g=pd.read_csv('results/exome_levels_corrected.csv'); g=g[g.Run.isin(D.run)].copy()
g['unc']=np.log((g.chrM+.5)/g.n); g['on']=g.unc-np.log((g.c21-g.off21)/g.n4); g['study']=g.BioProject; g['type']=g.grp; g['donor']=None
wgs=[p for p in out['swab/blood']['per'] if 'WGS' in p['strategy']]
for col in ['unc','on']:
    ev=[est(g[g.study==s],'swab','blood',col) for s in ['PRJNA965921','PRJNA604582','PRJNA1270758','PRJNA375757']]
    print(col,[round(x['r'],2) for x in ev],'exome',f(meta([x['e'] for x in ev],[x['v'] for x in ev])),'| all6',f(meta([x['e'] for x in ev+wgs],[x['v'] for x in ev+wgs])))
