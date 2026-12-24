# usage: qc_simulation.py data/between_study_per_run.csv -> results/qc_sim.csv (Table S5) (QC simulation with empirical within-lot residuals, SD 0.43)
import sys, json, numpy as np, pandas as pd
from scipy.stats import t as tdist
d = pd.read_csv(sys.argv[1]); d = d[d.mtDNA_copias_por_celula.between(5, 2000)].copy()
plat = json.load(open("data/kpgp_platform.json"))
d["Lote"] = [f"KPGP {plat.get(r,'?')}" if e == "PRJNA284338" else e for e, r in zip(d.Estudo, d.Run)]
d["y"] = np.log(d.mtDNA_copias_por_celula)
sz = d.groupby("Lote").y.transform("size")
res = (d.y - d.groupby("Lote").y.transform("mean"))[sz >= 5].values; res = res / res.std() * 0.43
rng = np.random.default_rng(11); N = 4000; rows = []
for ratio in [1.9, 2.6, 4.4]:
    for nref in [5, 10, 20, 50, 200]:
        q95, q99 = tdist.ppf(.95, nref-1), tdist.ppf(.99, nref-1)
        f95 = f99 = s95 = s99 = 0; b = {5: 0, 10: 0, 20: 0}; bf = {5: 0, 10: 0, 20: 0}
        for _ in range(N):
            ref = rng.choice(res, nref); mu, sd = ref.mean(), ref.std(ddof=1)
            l95 = mu + q95*sd*np.sqrt(1+1/nref); l99 = mu + q99*sd*np.sqrt(1+1/nref)
            s = rng.choice(res) + np.log(ratio); f95 += s > l95; f99 += s > l99
            c = rng.choice(res); s95 += c <= l95; s99 += c <= l99
            for k in b:
                lim = mu + q99*sd*np.sqrt(1/k+1/nref)
                b[k] += (rng.choice(res, k)+np.log(ratio)).mean() > lim; bf[k] += rng.choice(res, k).mean() > lim
        rows.append(dict(ratio=ratio, n_ref=nref, flag95_sens=f95/N, flag95_spec=s95/N, flag99_sens=f99/N, flag99_spec=s99/N,
                         **{f"batch{k}_sens": b[k]/N for k in b}, **{f"batch{k}_falsealarm": bf[k]/N for k in bf}))
q = pd.DataFrame(rows); q.to_csv("results/qc_sim.csv", index=False); print(q.round(3).to_string())
