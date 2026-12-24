# usage: stats_main.py data/between_study_per_run.csv -> results/stats.json (mixed model, sensitivity, meta-analysis, variance)
import sys, json, warnings; warnings.filterwarnings("ignore")
import pandas as pd, numpy as np, statsmodels.formula.api as smf
from scipy.stats import norm, t as tdist
DATA = sys.argv[1] if len(sys.argv) > 1 else "data/between_study_per_run.csv"
d = pd.read_csv(DATA); d = d[d.mtDNA_copias_por_celula.between(5, 2000)].copy()
plat = json.load(open("data/kpgp_platform.json"))
d["Lote"] = [f"KPGP {plat.get(r,'?')}" if e == "PRJNA284338" else e for e, r in zip(d.Estudo, d.Run)]
d["y"] = np.log(d.mtDNA_copias_por_celula)
d["Material"] = pd.Categorical(d.Material, ["sangue", "saliva", "swab"])
PCR = ["PRJEB70516", "PRJNA1291614", "PRJNA1297939"]
PCRFREE = ["PRJNA523344", "PRJNA1055092"]
d["lib"] = np.where(d.Estudo.isin(PCR), "pcr", np.where(d.Estudo.isin(PCRFREE), "pcrfree", "std"))
ALT = ["PRJNA420511", "PRJNA883976", "PRJNA470966"]  # high-altitude populations
R = {}

def contrast(m, a, b):
    idx = list(m.fe_params.index); c = np.zeros(len(idx))
    for k, s in ((a, 1), (b, -1)):
        if k != "sangue": c[idx.index(f"C(Material)[T.{k}]")] = s
    est = c @ m.fe_params.values; se = np.sqrt(c @ m.cov_params().loc[idx, idx].values @ c)
    p = 2 * norm.sf(abs(est / se))
    return dict(r=round(float(np.exp(est)), 2), lo=round(float(np.exp(est - 1.96 * se)), 2), hi=round(float(np.exp(est + 1.96 * se)), 2), p=float(p))

def fit(df, extra=""):
    return smf.mixedlm(f"y ~ C(Material){extra}", df, groups=df["Lote"]).fit(reml=True)

m = fit(d); R["main"] = contrast(m, "swab", "saliva")
# 1. covariate: library protocol
m = fit(d, " + C(lib)"); R["lib_covariate"] = contrast(m, "swab", "saliva")
R["lib_covariate_saliva_blood"] = contrast(m, "saliva", "sangue")
# 2. without high-altitude populations; without children (Kawasaki); both
R["no_altitude"] = contrast(fit(d[~d.Estudo.isin(ALT)]), "swab", "saliva")
R["no_altitude_no_kawasaki"] = contrast(fit(d[~d.Estudo.isin(ALT + ["PRJNA1055092"])]), "swab", "saliva")
R["no_1000G"] = contrast(fit(d[d.Estudo != "1000G"]), "swab", "saliva")
R["no_1000G_saliva_blood"] = contrast(fit(d[d.Estudo != "1000G"]), "saliva", "sangue")
R["no_1000G_swab_blood"] = contrast(fit(d[d.Estudo != "1000G"]), "swab", "sangue")
# 3. leave-one-study-out
loo = []
for s in d.Estudo.unique():
    x = d[d.Estudo != s]
    if x.Material.value_counts().min() == 0: continue
    loo.append((s, contrast(fit(x), "swab", "saliva")["r"]))
R["loo_min"] = min(loo, key=lambda z: z[1]); R["loo_max"] = max(loo, key=lambda z: z[1])
# 4. study-level random-effects meta-analysis (DerSimonian-Laird) of study means per material
g = d.groupby(["Material", "Estudo"]).y.agg(["mean", "std", "size"]).reset_index()
sw = d.groupby("Estudo").y.std().median()  # pooled SD for single-sample studies
def dl(sub):
    se2 = np.where(sub["size"] > 1, (sub["std"].fillna(sw) ** 2) / sub["size"], sw ** 2)
    w = 1 / se2; mu = (w * sub["mean"]).sum() / w.sum(); Q = (w * (sub["mean"] - mu) ** 2).sum(); k = len(sub)
    tau2 = max(0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())) if k > 1 else 0
    ws = 1 / (se2 + tau2); mu = (ws * sub["mean"]).sum() / ws.sum(); return mu, np.sqrt(1 / ws.sum()), k
meta = {m_: dl(g[g.Material == m_]) for m_ in ["swab", "saliva", "sangue"]}
def mr(a, b):
    e = meta[a][0] - meta[b][0]; se = np.hypot(meta[a][1], meta[b][1])
    return dict(r=round(float(np.exp(e)), 2), lo=round(float(np.exp(e - 1.96 * se)), 2), hi=round(float(np.exp(e + 1.96 * se)), 2), k=f"{meta[a][2]} vs {meta[b][2]} studies")
R["meta_swab_saliva"] = mr("swab", "saliva"); R["meta_swab_blood"] = mr("swab", "sangue"); R["meta_saliva_blood"] = mr("saliva", "sangue")
gg = g[g.Estudo != "1000G"]; meta = {m_: dl(gg[gg.Material == m_]) for m_ in ["swab", "saliva", "sangue"]}
R["meta_swab_saliva_no1000G"] = mr("swab", "saliva")
# 5. within-study saliva/blood across the four multi-material studies (fixed study effect)
multi = ["PRJNA523344", "PRJNA817409", "PRJNA470966", "PRJNA883017", "PRJNA284338"]
x = d[d.Estudo.isin(multi)].copy()
mm = smf.ols("y ~ C(Material) + C(Lote)", x).fit()
b = mm.params["C(Material)[T.saliva]"]; se = mm.bse["C(Material)[T.saliva]"]; df_ = mm.df_resid; q = tdist.ppf(.975, df_)
R["within_saliva_blood"] = dict(r=round(float(np.exp(b)), 2), lo=round(float(np.exp(b - q * se)), 2), hi=round(float(np.exp(b + q * se)), 2), p=float(mm.pvalues["C(Material)[T.saliva]"]), n=x.Material.value_counts().to_dict())
# 6. QC rule with empirical (non-normal) within-study residuals, ratios 1.5-3.5
res = (d.y - d.groupby("Lote").y.transform("mean"))[d.groupby("Lote").y.transform("size") >= 5].values
res = res / res.std() * 0.45
rng = np.random.default_rng(7); out = []
for ratio in [1.5, 2.0, 2.2, 3.5]:
    for nref in [20]:
        hit1 = hit5 = bat = fa = 0; N = 4000
        for _ in range(N):
            ref = rng.choice(res, nref); mu, sd = ref.mean(), ref.std(ddof=1)
            lim95 = mu + tdist.ppf(.95, nref - 1) * sd * np.sqrt(1 + 1 / nref); lim99 = mu + tdist.ppf(.99, nref - 1) * sd * np.sqrt(1 + 1 / nref)
            s = rng.choice(res) + np.log(ratio); hit5 += s > lim95; hit1 += s > lim99
            fa += rng.choice(res) > lim95
            bm = (rng.choice(res, 10) + np.log(ratio)).mean(); blim = mu + tdist.ppf(.99, nref - 1) * sd * np.sqrt(1 / 10 + 1 / nref); bat += bm > blim
        out.append(dict(ratio=ratio, nref=nref, single5=round(100 * hit5 / N), single1=round(100 * hit1 / N), batch10_1=round(100 * bat / N), false_alarm5=round(100 * fa / N, 1)))
R["qc_empirical"] = out
# 7. real-data check in PRJNA523344: leave-one-donor-out, references = other donors' saliva
w = pd.read_csv("results/within_donor_PRJNA523344.csv", index_col=0).dropna()
flag = []
for k in w.index:
    ref = np.log(w.drop(k).saliva); mu, sd = ref.mean(), ref.std(ddof=1); n = len(ref)
    lim = mu + tdist.ppf(.95, n - 1) * sd * np.sqrt(1 + 1 / n)
    flag.append(dict(donor=k, swab_flagged=bool(np.log(w.loc[k, "swab"]) > lim), saliva_flagged=bool(np.log(w.loc[k, "saliva"]) > lim)))
R["loo_523344"] = flag
# 8. expected within-study AUC from effect and within-study SD
sdw = np.sqrt(fit(d).scale); R["expected_auc"] = dict(r22=round(float(norm.cdf(np.log(2.2) / (sdw * np.sqrt(2)))), 2), r35=round(float(norm.cdf(np.log(3.5) / (sdw * np.sqrt(2)))), 2), sdw=round(float(sdw), 3))
json.dump(R, open("results/stats.json", "w"), indent=1, default=str); print(json.dumps(R, indent=1, default=str))
