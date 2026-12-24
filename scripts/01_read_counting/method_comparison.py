# Compares read-sampling mtDNA-CN with counts from the submitter's full alignment (Figure 2B).
import json, csv, statistics as st, math, collections
import pandas as pd, numpy as np
from scipy.stats import spearmanr
al={}
for fn in ("data/derived/mt_extra.jsonl","data/derived/mt_blood.jsonl","data/derived/mt_1000G_full.jsonl"):
    for l in open(fn):
        d=json.loads(l)
        if d.get("modo")=="alinhado_submissor" and d.get("mtDNA_cn"): al[d["run"]]=d
un={}
for l in open("data/derived/assignments/genome_cn_unif2.jsonl"):
    d=json.loads(l)
    if d.get("mtDNA_cn_genoma") is not None: un[d["run"]]=d
rows=[]
for r,d in un.items():
    if r not in al: continue
    e,m=d["tag"].split("|")
    rows.append(dict(Estudo=e.split("_")[0],Material=m,Run=r,CN_alinhado=al[r]["mtDNA_cn"],CN_unificado=d["mtDNA_cn_genoma"],N_chrM_unif=d["mt"],N_chr21_unif=d["chr21"]))
c=pd.DataFrame(rows); c["razao"]=c.CN_unificado/c.CN_alinhado; c["log2"]=np.log2(c.razao)
c.to_csv("data/derived/method_comparison.csv",index=False)
print("Comparação por amostra (unificado / alinhado):")
for e,g in c.groupby("Estudo"):
    rho=spearmanr(g.CN_alinhado,g.CN_unificado)[0]
    print(f"  {e:13} n={len(g):2} mediana alinhado={g.CN_alinhado.median():6.1f} unificado={g.CN_unificado.median():6.1f} razão mediana={g.razao.median():.2f} (IQR {g.razao.quantile(.25):.2f}-{g.razao.quantile(.75):.2f}) Spearman={rho:.2f}")
rho=spearmanr(c.CN_alinhado,c.CN_unificado)[0]
la=np.log(c.CN_alinhado); lu=np.log(c.CN_unificado); dd=lu-la
print(f"  TOTAL n={len(c)} Spearman={rho:.2f}; Bland-Altman (log): viés ×{np.exp(dd.mean()):.2f}, limites ×{np.exp(dd.mean()-1.96*dd.std()):.2f} a ×{np.exp(dd.mean()+1.96*dd.std()):.2f}")
