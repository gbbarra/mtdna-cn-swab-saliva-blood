# Within-donor ratios in PRJNA523344 -> results/within_donor_PRJNA523344.csv
import pandas as pd, numpy as np, json, os, sys
d=pd.read_csv('data/between_study_per_run.csv'); d=d[(d.mtDNA_copias_por_celula>=5)&(d.mtDNA_copias_por_celula<=2000)]
donor={'SRR8595489':'HuRef','SRR8595488':'HuRef','SRR8595490':'PGPC-0002','SRR8595494':'PGPC-0002','SRR8595498':'PGPC-0002',
'SRR8595491':'PGPC-0005','SRR8595495':'PGPC-0005','SRR8595499':'PGPC-0005','SRR8595492':'PGPC-0006','SRR8595496':'PGPC-0006','SRR8595500':'PGPC-0006',
'SRR8595493':'PGPC-0050','SRR8595497':'PGPC-0050','SRR8595501':'PGPC-0050'}
p=d[d.Estudo=='PRJNA523344'][['Run','Material','mtDNA_copias_por_celula']].copy()
if os.path.exists('data/derived/assignments/gu4_cn.jsonl'):
    for l in open('data/derived/assignments/gu4_cn.jsonl'):
        try: j=json.loads(l)
        except: continue
        r=j.get('run'); cn=j.get('mtDNA_cn_genoma')
        if r and cn: p=pd.concat([p,pd.DataFrame([dict(Run=r,Material='saliva' if r=='SRR8595497' else 'sangue',mtDNA_copias_por_celula=cn)])])
p['donor']=p.Run.map(donor)
w=p.groupby(['donor','Material']).mtDNA_copias_por_celula.mean().unstack()
print(w.round(1).to_string())
w['swab/saliva']=w.swab/w.saliva; w['swab/blood']=w.swab/w.sangue; w['saliva/blood']=w.saliva/w.sangue
print(w.round(2).to_string())
for c in ['swab/saliva','swab/blood','saliva/blood']:
    x=np.log(w[c].dropna()); g=np.exp(x.mean()); se=x.std(ddof=1)/np.sqrt(len(x))
    from scipy import stats; t=stats.t.ppf(.975,len(x)-1)
    print(c,len(x),'geo mean %.2f (%.2f-%.2f)'%(g,np.exp(x.mean()-t*se),np.exp(x.mean()+t*se)),'p=%.3g'%stats.ttest_1samp(x,0).pvalue)
# other multi-material studies: saliva vs blood
for s in ['PRJNA817409','PRJNA470966','PRJNA883017']:
    g=d[d.Estudo==s]; a=g[g.Material=='saliva'].mtDNA_copias_por_celula; b=g[g.Material=='sangue'].mtDNA_copias_por_celula
    print(s,'saliva n=%d med %.0f'%(len(a),a.median()),'blood n=%d med %.0f'%(len(b),b.median()),'ratio %.2f'%(a.median()/b.median()))
w.to_csv('results/within_donor_PRJNA523344.csv')
