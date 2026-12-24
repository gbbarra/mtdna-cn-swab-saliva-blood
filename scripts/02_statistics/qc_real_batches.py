# usage: qc_real_batches.py data/between_study_per_run.csv -> results/qc_real_batches.csv (Table S6)
# Sample-type check on real batches (same study/platform, >= 24 samples of one type): 20 references drawn without
# replacement; false alarm = a remaining real sample above the limit; detection = a remaining real sample x ratio.
import sys, json, numpy as np, pandas as pd
from scipy.stats import t as tdist
d=pd.read_csv(sys.argv[1]); d=d[d.mtDNA_copias_por_celula.between(5,2000)].copy()
plat=json.load(open("data/kpgp_platform.json"))
d["Lote"]=[f"KPGP {plat.get(r,'?')}" if e=="PRJNA284338" else e for e,r in zip(d.Estudo,d.Run)]
d["y"]=np.log(d.mtDNA_copias_por_celula)
rng=np.random.default_rng(13); N=4000; NREF=20; K=10; rows=[]
for (lote,mat),g in d.groupby(["Lote","Material"]):
    y=g.y.values
    if len(y)<24: continue
    q95,q99=tdist.ppf(.95,NREF-1),tdist.ppf(.99,NREF-1)
    for ratio in [1.9,2.6,4.4]:
        D=np.log(ratio); f95=f99=s95=s99=b=bf=0
        for _ in range(N):
            p=rng.permutation(len(y)); ref=y[p[:NREF]]; rest=y[p[NREF:]]
            mu,sd=ref.mean(),ref.std(ddof=1)
            l95=mu+q95*sd*np.sqrt(1+1/NREF); l99=mu+q99*sd*np.sqrt(1+1/NREF)
            a,c=rng.choice(rest,2,replace=False)
            s95+=a+D>l95; s99+=a+D>l99; f95+=c>l95; f99+=c>l99
            lim=mu+q99*sd*np.sqrt(1/K+1/NREF)
            rep=len(rest)<2*K; bb=rng.choice(rest,2*K,replace=rep)
            b+=(bb[:K]+D).mean()>lim; bf+=bb[K:].mean()>lim
        rows.append(dict(lote=lote,material=mat,n=len(y),sd_log=round(y.std(ddof=1),3),ratio=ratio,
            single_det95=s95/N,single_fa95=f95/N,single_det99=s99/N,single_fa99=f99/N,batch10_det=b/N,batch10_fa=bf/N))
q=pd.DataFrame(rows); q.to_csv("results/qc_real_batches.csv",index=False); pd.set_option("display.width",250); print(q.round(3).to_string())
print(q.groupby("ratio")[["single_det95","single_fa95","single_det99","single_fa99","batch10_det","batch10_fa"]].agg(['min','median','max']).round(3).T.to_string())
