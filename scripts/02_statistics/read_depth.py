# Read-depth subsampling (empirical and theoretical) -> results/coverage_*.csv
import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu, spearmanr
rng=np.random.default_rng(1)
d=pd.read_csv('data/between_study_per_run.csv'); d=d[(d.mtDNA_copias_por_celula>=5)&(d.mtDNA_copias_por_celula<=2000)]
d=d[d.Metodo.str.contains('leituras')&d.N_chrM.notna()&(d.N_chr21>0)].copy()
G=40088619; L=16569
k=d.mtDNA_copias_por_celula/(2*(d.N_chrM/L)/(d.N_chr21/G))  # scale factor (1)
reads0=np.where(d.Estudo=='1000G',1e6,2e5)
print('n samples',len(d),'median chrM',d.N_chrM.median(),'chr21',d.N_chr21.median())
out=[]
for R in [200000,100000,50000,20000,10000,5000,2000]:
    f=np.minimum(1,R/reads0)
    cvs=[];rhos=[];aucs=[];fails=[]
    for b in range(200):
        m=rng.binomial(d.N_chrM.astype(int),f); c=rng.binomial(d.N_chr21.astype(int),f)
        ok=(c>0)&(m>0)
        cn=np.where(ok,2*(m/L)/np.maximum(c,1)*G,np.nan)
        lr=np.log(cn)-np.log(d.mtDNA_copias_por_celula.values)
        cvs.append(np.nanstd(lr)); fails.append((~ok).mean())
        rhos.append(spearmanr(cn,d.mtDNA_copias_por_celula,nan_policy='omit')[0])
        s=cn[(d.Material=='swab').values]; v=cn[(d.Material=='saliva').values]
        s=s[~np.isnan(s)]; v=v[~np.isnan(v)]
        aucs.append(mannwhitneyu(s,v).statistic/(len(s)*len(v)))
    cov=R*150/3.1e9
    out.append(dict(reads=R,coverage=cov,tech_SD_log=np.mean(cvs),spearman=np.mean(rhos),AUC_swab_saliva=np.mean(aucs),pct_zero=100*np.mean(fails)))
o=pd.DataFrame(out); print(o.round(4).to_string()); o.to_csv('results/coverage_empirical.csv',index=False)
# theoretical: reads needed for technical SD 0.10 and 0.05 at CN=50,150,500
for cn in [50,150,500]:
    pm=cn*L/(2*3.1e9); pc=G/3.1e9  # fraction of reads (approx, ignoring mapping loss)
    for sd in [0.2,0.1,0.05]:
        R=(1/pm+1/pc)/sd**2
        print(f'CN {cn}: SD {sd} needs ~{R:,.0f} mapped reads ({R*150/3.1e9:.4f}x)')
# theoretical (Poisson) technical SD of log CN per sample at each read depth, from observed per-read rates
pm=d.N_chrM/reads0; pc=d.N_chr21/reads0
rows=[]
for R in [2000,5000,10000,20000,50000,100000,200000,500000,1e6,3e6,1e7]:
    sd=np.sqrt(1/(pm*R)+1/(pc*R))
    rows.append(dict(reads=R,coverage=R*150/3.1e9,sd_median=sd.median(),sd_p90=sd.quantile(.9),
                     tech_var_frac=(sd.median()**2)/(sd.median()**2+0.47**2)))
t=pd.DataFrame(rows); print(t.round(4).to_string()); t.to_csv('results/coverage_theoretical.csv',index=False)
print('median chrM per 1M reads',(pm*1e6).median(),'chr21 per 1M',(pc*1e6).median())
