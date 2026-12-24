# usage: numt_regression.py results/numt.csv data/between_study_per_run.csv
import pandas as pd,numpy as np,sys,statsmodels.api as sm
from scipy.stats import spearmanr
n=pd.read_csv(sys.argv[1]); n=n.merge(pd.read_csv(sys.argv[2])[['Run','N_chr21']].rename(columns={'N_chr21':'chr21'}),on='Run'); n['lost']=n.idx_mt-n.mt
m=sm.OLS(n.lost,n[['mt','chr21']]).fit(); G=40088619
b=m.params.chr21; ci=m.conf_int().loc['chr21']
k=2*G/16569
print(len(n),'a',round(m.params.mt,4),'R2(uncentered)',round(m.rsquared,3),'nuclear CN',round(b*k,2),(ci*k).round(2).tolist())
print('reassigned overall',round(1-n.mt.sum()/n.idx_mt.sum(),4)); print(n.groupby('Material').apply(lambda q:1-q.mt.sum()/q.idx_mt.sum()).round(4).to_dict())
n['nocomp']=n.CN*n.idx_mt/n.mt; print('rho',round(spearmanr(n.CN,n.nocomp)[0],3))
