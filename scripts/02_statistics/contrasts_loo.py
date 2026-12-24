# usage: contrasts_loo.py data/between_study_per_run.csv -> main contrasts and leave-one-study-out (between-study cohort)
import sys,json
src=open('scripts/02_statistics/stats_main.py').read(); src=src[:src.index('m = fit(d); R["main"]')]
F=sys.argv[1]; sys.argv=['x',F]; exec(src)
o={}
m=fit(d)
for k,(a,b) in {"swab_saliva":("swab","saliva"),"swab_blood":("swab","sangue"),"saliva_blood":("saliva","sangue")}.items(): o["main_"+k]=contrast(m,a,b)
print("re/resid SD", m.cov_re.values.ravel()**.5, m.scale**.5)
loo={}
for s in sorted(d.Estudo.unique()):
    x=d[d.Estudo!=s]
    if x.Material.nunique()<3: continue
    loo[s]=contrast(fit(x),"swab","saliva")
o["loo_523344"]=loo.get("PRJNA523344")
r=[v["r"] for k,v in loo.items() if k!="PRJNA523344"]; o["loo_other_range"]=(min(r),max(r))
o["n_mat"]=d.Material.value_counts().to_dict(); o["median_mat"]=d.groupby("Material").mtDNA_copias_por_celula.median().to_dict()
o["n_studies"]=d.Estudo.nunique()
print(json.dumps(o,indent=0,default=str))
