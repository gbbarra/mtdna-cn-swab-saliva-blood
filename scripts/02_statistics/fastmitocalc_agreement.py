# Agreement between the read-sampling estimate and fastMitoCalc (Figure 4A): Spearman correlation,
# geometric mean ratio with 95% CI, and 95% limits of agreement.
import glob, os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr, t
d=pd.read_csv("data/between_study_per_run.csv"); d=d[d.mtDNA_copias_por_celula.between(5,2000)]
un={}
for l in open("data/derived/assignments/gu5_cn.jsonl"):
    try: j=json.loads(l); un[j["run"]]=j["mtDNA_cn_genoma"]
    except Exception: pass
pts=[]
for f in sorted(glob.glob("data/derived/fastmitocalc/*.txt")):
    r=os.path.basename(f)[:-4]
    try: v=float(open(f).read().split("\n")[1].split("\t")[0])
    except Exception: continue
    o=un.get(r) or (d.loc[d.Run==r,"mtDNA_copias_por_celula"].iloc[0] if (d.Run==r).any() else None)
    if o and v>0: pts.append((r,v,o))
p=pd.DataFrame(pts,columns=["run","fastmitocalc","this_study"]); lr=np.log(p.this_study/p.fastmitocalc); n=len(p)
m,s=lr.mean(),lr.std(ddof=1); se=s/np.sqrt(n); tc=t.ppf(.975,n-1)
print(f"n = {n}; Spearman rho = {spearmanr(p.fastmitocalc,p.this_study)[0]:.3f}")
print(f"mean ratio (this study / fastMitoCalc) = {np.exp(m):.2f} (95% CI {np.exp(m-tc*se):.2f}-{np.exp(m+tc*se):.2f}); 95% limits of agreement {np.exp(m-1.96*s):.2f}-{np.exp(m+1.96*s):.2f}")
p.to_csv("results/fastmitocalc_agreement.csv",index=False)
