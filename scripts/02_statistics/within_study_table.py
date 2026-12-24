# Builds the per-run table of the within-study cohort (log levels) -> results/within_study_per_run.csv
import pandas as pd, numpy as np, json
rows=[]
c=pd.read_csv('results/exome_levels_corrected.csv')
c.loc[(c.BioProject=='PRJNA604582')&c.tissue.str.contains('Lymphocytes'),'grp']='blood'
lvl=lambda r: np.log((r.chrM+0.5)/r.n)-np.log(r.off21/r.n4)
for bp,strat in [('PRJNA965921','Exome'),('PRJNA604582','Exome'),('PRJNA1270758','Exome'),('PRJNA375757','Targeted')]:
    for _,r in c[(c.BioProject==bp)&c.grp.isin(['blood','swab'])].iterrows(): rows.append((bp,strat,r.grp,lvl(r),r.Run))
for _,r in c[c.BioProject=='PRJNA954345'].iterrows(): rows.append(('PRJNA954345','Exome',r.grp,lvl(r),r.Run))
x=pd.read_csv('data/between_study_per_run.csv'); x=x[x.mtDNA_copias_por_celula.between(5,2000)]
plat=json.load(open('data/kpgp_platform.json')); mp={'sangue':'blood','swab':'swab','saliva':'saliva'}
for _,r in x[(x.Estudo=='PRJNA523344')&(x.Run!='SRR8595489')].iterrows(): rows.append(('PRJNA523344','WGS',mp[r.Material],np.log(r.mtDNA_copias_por_celula),r.Run))
for _,r in x[(x.Estudo=='PRJNA284338')].iterrows():
    if plat.get(r.Run)=='Illumina HiSeq 2000': rows.append(('PRJNA284338','WGS',mp[r.Material],np.log(r.mtDNA_copias_por_celula),r.Run))
for l in open('data/derived/giab_cn.jsonl'):
    j=json.loads(l); t=j['amostra'].split('_',1)[1]
    if t in ('Blood','Saliva','Swab'): rows.append(('PRJNA1143955','WGS long-read',t.lower(),np.log(j['cn']),j['run']))
D=pd.DataFrame(rows,columns=['study','strategy','type','y','run']); D.to_csv('results/within_study_per_run.csv',index=False)
ref=pd.read_csv('data/within_study_per_run.csv').sort_values('run').reset_index(drop=True); new=D.sort_values('run').reset_index(drop=True)
same=len(ref)==len(new) and (ref.run==new.run).all() and (ref.type==new.type).all() and np.allclose(ref.y,new.y,atol=1e-3)
print(len(D),'runs;',D.groupby('type').size().to_dict(),'; matches data/within_study_per_run.csv:',bool(same))
