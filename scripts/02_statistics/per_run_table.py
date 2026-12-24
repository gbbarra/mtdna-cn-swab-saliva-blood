# Table S2: per-run data for the 657 runs counted from reads -> results/TableS2_per_run.csv
import pandas as pd, numpy as np, json
a=pd.read_csv('data/between_study_counted_runs.csv'); m=a.N_chrM.isna(); a.loc[m,'N_chrM']=(a.mtDNA_copias_por_celula*a.N_chr21*16569/(2*40088619)).round()[m]
b=set(pd.read_csv('data/between_study_per_run.csv').Run); plat=json.load(open('data/kpgp_platform.json'))
A={}
for l in open('data/derived/autosome_counts.jsonl'):
    j=json.loads(l); A[j['run']]=j
L21=38038574; LA=2745186691; MAT={'swab':'Buccal swab','saliva':'Saliva','sangue':'Blood'}; rows=[]
for _,r in a.iterrows():
    cn=r.mtDNA_copias_por_celula
    if r.Run not in b: an,why='No','Random cap of 100 runs per study and sample type (seed 42)'
    elif not (5<=cn<=2000): an,why='No','Technical failure (outside 5-2000 copies per diploid genome)'
    else: an,why='Yes',''
    j=A.get(r.Run); f=(j['chr21']/L21)/((j['auto']-j['chr21'])/(LA-L21)) if j and j['chr21'] else np.nan
    p=plat.get(r.Run,r.Plataforma) if r.Estudo=='PRJNA284338' else r.Plataforma
    rows.append([r.Estudo,r.Run,MAT[r.Material],p,int(r.N_chrM),int(r.N_chr21),round(cn,1),round(f,3),round(cn*f,1),an,why])
H=['Study','Run','Sample type','Platform','chrM reads','chr21 reads','mtDNA-CN (chr21 reference)','chr21/autosome read-density factor','mtDNA-CN (chr1-22 reference)','Analyzed','Exclusion reason']
df=pd.DataFrame(rows,columns=H).sort_values(['Study','Sample type','Run']); df.to_csv('results/TableS2_per_run.csv',index=False)
print(df.Analyzed.value_counts().to_dict(), df.shape)
