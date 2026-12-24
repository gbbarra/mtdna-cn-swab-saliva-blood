# Relative mtDNA level per exome/targeted run, before and after the off-target correction -> results/exome_levels_*.csv
import pandas as pd, numpy as np, json, re
import statsmodels.formula.api as smf
import os
m=pd.read_csv('data/derived/exome/run_metadata.csv').fillna('')
c=pd.DataFrame([json.loads(l) for l in open('data/derived/exome/chrM_counts.jsonl')])
d=m.merge(c,left_on='Run',right_on='run')
d=d[d.n>=500000]
d['tumor']=d.Sample.str.match(r'.*\dT$')
d['grp']=d.cls
d.loc[(d.BioProject=='PRJNA604582')&d.tissue.str.contains('Lymphocytes'),'grp']='blood'
d.loc[(d.BioProject=='PRJNA604582')&d.tissue.str.contains('tissue=Peripheral blood'),'grp']='leuk_PB'
d.loc[d.tumor&(d.grp=='blood'),'grp']='leuk_PB'
d['y']=np.log((d.chrM+0.5)/d.n*1e6)
d.loc[(d.BioProject=='PRJNA598961')&(d.grp=='blood'),'grp']='leuk_PB'
d.loc[(d.BioProject=='PRJNA1236309')&(d.grp=='blood'),'grp']='leuk_PB'
d['pair']=d.tissue.str.extract(r'_title=(WES\d+)_')[0]
d.to_csv('results/exome_levels_uncorrected.csv',index=False)
print(d.groupby(['BioProject','grp']).agg(n=('y','size'),chrM_med=('chrM','median'),perM=('y',lambda x:round(np.exp(x.median()),1))).to_string())
rows=[]
for p,g in d.groupby('BioProject'):
    for a,b in [('swab','blood'),('saliva','blood')]:
        x=g[g.grp==a].y; y=g[g.grp==b].y
        if len(x)>=2 and len(y)>=2:
            diff=x.mean()-y.mean(); se=np.sqrt(x.var()/len(x)+y.var()/len(y))
            rows.append(dict(estudo=p,contraste=f'{a}/{b}',n=f'{len(x)} vs {len(y)}',razao=np.exp(diff),lo=np.exp(diff-1.96*se),hi=np.exp(diff+1.96*se),d=diff,se=se))
r=pd.DataFrame(rows); print(r.round(2).to_string(index=False))
for ct,g in r.groupby('contraste'):
    w=1/g.se**2; fe=(w*g.d).sum()/w.sum(); Q=(w*(g.d-fe)**2).sum(); k=len(g)
    tau2=max(0,(Q-(k-1))/(w.sum()-(w**2).sum()/w.sum())) if k>1 else 0
    w2=1/(g.se**2+tau2); re_=(w2*g.d).sum()/w2.sum(); se=np.sqrt(1/w2.sum())
    from scipy.stats import norm
    print(f'META {ct}: k={k} razão {np.exp(re_):.2f} ({np.exp(re_-1.96*se):.2f}–{np.exp(re_+1.96*se):.2f}) P={2*norm.sf(abs(re_/se)):.2g} tau2={tau2:.3f}')
pp=d[d.pair.notna()&d.grp.isin(['swab','blood'])].pivot_table(index='pair',columns='grp',values='y')
pp=pp.dropna()
if len(pp):
    dd=pp.swab-pp.blood; from scipy.stats import ttest_1samp
    print(f'PAREADO PRJNA1501411 n={len(dd)} swab/sangue {np.exp(dd.mean()):.2f} ({np.exp(dd.mean()-2.26*dd.std()/np.sqrt(len(dd))):.2f}–{np.exp(dd.mean()+2.26*dd.std()/np.sqrt(len(dd))):.2f}) P={ttest_1samp(dd,0).pvalue:.2g}; swab>sangue em {(dd>0).sum()}/{len(dd)}')

# ===== correção pelo fora do alvo (chr21) =====
import os
if os.path.exists('results/exome_offtarget.csv'):
    o=pd.read_csv('results/exome_offtarget.csv')
    e=d.merge(o[['Run','n4','off21','c21']],on='Run')
    e=e[e.off21>=50]
    e['offfrac']=e.off21/e.n4
    e['y']=np.log((e.chrM+0.5)/e.n)-np.log(e.off21/e.n4)
    print('\n=== CORRIGIDO por leituras nucleares fora do alvo ===')
    print(e.groupby(['BioProject','grp']).agg(n=('y','size'),fora_alvo_chr21_por_M=('offfrac',lambda x:round(1e6*x.median())),chrM_por_fora=('y',lambda x:round(np.exp(x.median()),2))).to_string())
    rows=[]
    for p,g in e.groupby('BioProject'):
        for a,b in [('swab','blood'),('saliva','blood')]:
            x=g[g.grp==a].y; y=g[g.grp==b].y
            if len(x)>=2 and len(y)>=2:
                diff=x.mean()-y.mean(); se=np.sqrt(x.var()/len(x)+y.var()/len(y))
                rows.append(dict(estudo=p,contraste=f'{a}/{b}',n=f'{len(x)} vs {len(y)}',razao=np.exp(diff),lo=np.exp(diff-1.96*se),hi=np.exp(diff+1.96*se),d=diff,se=se))
    r=pd.DataFrame(rows); print(r.round(2).to_string(index=False))
    from scipy.stats import norm, ttest_1samp
    for ct,g in r.groupby('contraste'):
        w=1/g.se**2; fe=(w*g.d).sum()/w.sum(); Q=(w*(g.d-fe)**2).sum(); k=len(g)
        tau2=max(0,(Q-(k-1))/(w.sum()-(w**2).sum()/w.sum())) if k>1 else 0
        w2=1/(g.se**2+tau2); re_=(w2*g.d).sum()/w2.sum(); se=np.sqrt(1/w2.sum())
        print(f'META corr {ct}: k={k} razão {np.exp(re_):.2f} ({np.exp(re_-1.96*se):.2f}–{np.exp(re_+1.96*se):.2f}) P={2*norm.sf(abs(re_/se)):.2g} tau2={tau2:.3f}')
    pp=e[e.pair.notna()&e.grp.isin(['swab','blood'])].pivot_table(index='pair',columns='grp',values='y').dropna()
    if len(pp)>1:
        dd=pp.swab-pp.blood
        print(f'PAREADO corr n={len(dd)} swab/sangue {np.exp(dd.mean()):.2f} P={ttest_1samp(dd,0).pvalue:.2g}; swab>sangue em {(dd>0).sum()}/{len(dd)}')
    e.to_csv('results/exome_levels_corrected.csv',index=False)
