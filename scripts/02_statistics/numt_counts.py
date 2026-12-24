# Reads lost to competitive whole-genome assignment (NUMT) per run -> results/numt.csv
import json, glob, pandas as pd, numpy as np
d=pd.read_csv('data/between_study_per_run.csv'); d=d[(d.mtDNA_copias_por_celula>=5)&(d.mtDNA_copias_por_celula<=2000)&d.Metodo.str.contains('leituras')]
rec={}
for f in ['data/derived/assignments/genome_cn.jsonl','data/derived/assignments/genome_cn_bgi.jsonl','data/derived/assignments/genome_cn_extra.jsonl','data/derived/assignments/genome_cn_kg.jsonl','data/derived/assignments/genome_cn_new.jsonl','data/derived/assignments/genome_cn_unif.jsonl','data/derived/assignments/genome_cn_unif2.jsonl','data/derived/assignments/gu4_cn.jsonl','data/derived/assignments/gu5_cn.jsonl','data/derived/assignments/gu6_cn.jsonl','data/derived/assignments/gu7_cn.jsonl','data/derived/assignments/gu8_cn.jsonl']:
    for l in open(f):
        try: j=json.loads(l)
        except: continue
        if j.get('idx_mt') is None: continue
        rec[j['run']]=j
G=40088619; L=16569
rows=[]
for _,r in d.iterrows():
    j=rec.get(r.Run)
    if not j or not j.get('chr21'): continue
    if abs(j['mt']-r.N_chrM)>0.5 or abs(j['chr21']-r.N_chr21)>0.5: continue  # same counts as the dataset
    lost=j['idx_mt']-j['mt']
    rows.append(dict(Run=r.Run,Estudo=r.Estudo,Material=r.Material,CN=r.mtDNA_copias_por_celula,idx_mt=j['idx_mt'],mt=j['mt'],
        frac_numt=lost/j['idx_mt'] if j['idx_mt'] else np.nan, numt_cn=2*(lost/L)/(j['chr21']/G)))
x=pd.DataFrame(rows); print(len(x),'samples matched')
print(x.groupby('Material').agg(n=('Run','size'),idx_mt=('idx_mt','sum'),mt=('mt','sum'),frac_med=('frac_numt','median'),numt_cn_med=('numt_cn','median'),numt_cn_mean=('numt_cn','mean'),CN_med=('CN','median')).round(3))
print('overall reassigned', 1-x.mt.sum()/x.idx_mt.sum())
x.to_csv('results/numt.csv',index=False)
