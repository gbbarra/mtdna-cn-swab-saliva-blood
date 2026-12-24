# usage: exome_offtarget.py [K=10] [OUT] -> results/exome_offtarget.csv
# Off-target chr21 reads per run: 1-kb bins of chr21; targets = bins with pooled (per study) density >= K x median.
# fração fora do alvo por corrida: bins de 1 kb em chr21; alvo = bins com densidade agrupada (por estudo) >= K x mediana
import pandas as pd, numpy as np, glob, os, sys
K=float(sys.argv[1]) if len(sys.argv)>1 else 10
m=pd.read_csv('data/derived/exome/run_metadata.csv'); rows=[]
for p,g in m.groupby('BioProject'):
    P={}
    for r in g.Run:
        f=f'data/derived/exome/chr21_positions/{r}.npy'
        if os.path.exists(f) and os.path.exists(f'data/derived/exome/chr21_positions/{r}.n'): P[r]=np.load(f)
    if not P: continue
    nb=46709983//1000+1
    pool=np.zeros(nb)
    for r,x in P.items(): pool+=np.bincount(x//1000,minlength=nb)/max(len(x),1)
    nz=pool[pool>0]; thr=K*np.median(nz)
    tgt=pool>=thr; tgt=tgt|np.roll(tgt,1)|np.roll(tgt,-1)   # margem de 1 kb
    for r,x in P.items():
        n=int(open(f'data/derived/exome/chr21_positions/{r}.n').read().split()[1])
        b=x//1000; off=(~tgt[b]).sum()
        rows.append(dict(Run=r,BioProject=p,n4=n,c21=len(x),off21=int(off),frac_alvo_bins=tgt.mean()))
pd.DataFrame(rows).to_csv('results/exome_offtarget.csv',index=False); print(pd.DataFrame(rows).groupby('BioProject')[['off21','c21','frac_alvo_bins']].median())
