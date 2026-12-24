# usage: figures_main.py data/between_study_per_run.csv -> results/figures/Figure3.png, Figure4.png, Figure5.png
import sys, json, glob, os, warnings; warnings.filterwarnings("ignore")
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import statsmodels.formula.api as smf, statsmodels.api as sm
from scipy.stats import norm, spearmanr
from matplotlib.ticker import ScalarFormatter, NullFormatter
plt.rcParams.update({"font.family":"Inter","font.size":8,"axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#bdbdbd","axes.titlesize":8.6})
INK,INK2,GRID="#191919","#666666","#ececec"; COL={"swab":"#257de0","saliva":"#f47230","sangue":"#00b894"}; NM={"swab":"Swab","saliva":"Saliva","sangue":"Blood"}
W,H=7.2,9.8
DATA=sys.argv[1] if len(sys.argv)>1 else "data/between_study_per_run.csv"
d=pd.read_csv(DATA); d=d[d.mtDNA_copias_por_celula.between(5,2000)].copy()
plat=json.load(open("data/kpgp_platform.json"))
d["Lote"]=[f"KPGP {plat.get(r,'?')}" if e=="PRJNA284338" else f"{e}" for e,r in zip(d.Estudo,d.Run)]
d["y"]=np.log(d.mtDNA_copias_por_celula); d["Material"]=pd.Categorical(d.Material,["sangue","saliva","swab"])
def fit(df):
    m=smf.mixedlm("y ~ C(Material)",df,groups=df["Lote"]).fit(reml=True)
    idx=list(m.fe_params.index); c=np.zeros(len(idx)); c[idx.index("C(Material)[T.swab]")]=1; c[idx.index("C(Material)[T.saliva]")]=-1
    b=c@m.fe_params.values; se=np.sqrt(c@m.cov_params().loc[idx,idx].values@c)
    n=df.Material.value_counts()
    return dict(r=np.exp(b),lo=np.exp(b-1.96*se),hi=np.exp(b+1.96*se),n=f"{n['swab']} / {n['saliva']} / {n['sangue']}",vb=float(m.cov_re.iloc[0,0]),vw=m.scale)
PCR=["PRJEB70516","PRJNA1291614","PRJNA1297939"]
big=d.groupby("Estudo").size(); small=big[big<3].index
ALT=["PRJNA420511","PRJNA883976","PRJNA470966"]
SENS=[("Main model",d),("Without high-altitude populations",d[~d.Estudo.isin(ALT)]),("Without altitude and Kawasaki studies",d[~d.Estudo.isin(ALT+["PRJNA1055092"])]),
      ("Without 1000 Genomes",d[d.Estudo!="1000G"]),("Without PCR / low-pass libraries",d[~d.Estudo.isin(PCR)]),("Without PRJNA523344",d[d.Estudo!="PRJNA523344"])]
RES=[(l,fit(x)) for l,x in SENS]; main=RES[0][1]
print({l:(round(r['r'],2),round(r['lo'],2),round(r['hi'],2),r['n']) for l,r in RES})
def plainlog(ax):
    for a in (ax.xaxis,ax.yaxis): a.set_major_formatter(ScalarFormatter()); a.set_minor_formatter(NullFormatter())
def lab(ax,t): ax.set_title(t,loc="left",fontweight="bold")
def logy(ax,ticks):
    ax.set_yscale("log"); ax.set_yticks(ticks); ax.yaxis.set_major_formatter(ScalarFormatter()); ax.yaxis.set_minor_formatter(NullFormatter())
# ---------------- Figure 1: material effect ----------------
fig=plt.figure(figsize=(W,H)); gs=fig.add_gridspec(3,2,height_ratios=[1,1.05,1],hspace=0.55,wspace=0.45)
ax=fig.add_subplot(gs[0,0]); n=d.Material.value_counts(); ns=d.groupby("Material").Estudo.nunique()
inc=[(NM[m],n[m],ns[m],COL[m]) for m in ["swab","saliva","sangue"]]
exc=[("Host-depleted saliva metagenomes",60),("Salivary cell-free DNA",30),("Single-cell WGA",5),("Methylation-enriched libraries",8),("Material not resolvable",187),("Contradictory sample type",18)]
y=0;yt=[];yl=[]
for n_,v,s,c in inc: ax.barh(y,v,color=c,height=.7); ax.text(v+4,y,f"{v} · {s} studies",va="center",fontsize=7); yt.append(y); yl.append(n_); y+=1
y+=0.9; ax.text(0,y-0.55,"Excluded",fontsize=7,fontweight="bold")
for n_,v in exc: ax.barh(y,v,color="#c9c9c9",height=.6); ax.text(v+4,y,f"{v}",va="center",fontsize=6.5,color=INK2); yt.append(y); yl.append(n_); y+=0.8
ax.set_yticks(yt); ax.set_yticklabels(yl,fontsize=6.6); ax.invert_yaxis(); ax.set_xlim(0,330); ax.set_xlabel("Runs"); ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
lab(ax,f"A  {len(d)} samples, {d.Estudo.nunique()} studies")
ax=fig.add_subplot(gs[0,1]); g=d.groupby(["Material","Estudo"]).mtDNA_copias_por_celula.agg(["median","size"]).reset_index(); rng=np.random.default_rng(3)
for k,m in enumerate(["swab","saliva","sangue"]):
    s=g[g.Material==m]; ax.scatter(k+rng.uniform(-.18,.18,len(s)),s["median"],s=8+np.sqrt(s["size"])*7,color=COL[m],alpha=.75,edgecolor="white",lw=.5)
    ax.hlines(np.median(d[d.Material==m].mtDNA_copias_por_celula),k-.3,k+.3,color=INK,lw=1.6)
ax.set_xticks([0,1,2]); ax.set_xticklabels([f"{NM[m]}\n({ns[m]} studies)" for m in ["swab","saliva","sangue"]]); logy(ax,[50,100,200,400]); ax.grid(axis="y",color=GRID)
ax.set_ylabel("mtDNA copies per cell"); ax.text(2.45,600,f"SD between studies {np.sqrt(main['vb']):.2f}\nSD within study {np.sqrt(main['vw']):.2f} (log)",fontsize=6.5,ha="right",va="top",color=INK2)
lab(ax,"B  Study medians overlap (batch effect)")
ax=fig.add_subplot(gs[1,:])
w=pd.read_csv("results/within_donor_PRJNA523344.csv",index_col=0).dropna(); x=np.log(w.swab/w.saliva); se=x.std(ddof=1)/np.sqrt(len(x)); from scipy.stats import t as tdist; tq=tdist.ppf(.975,len(x)-1)
giab={}
for l in open("data/derived/giab_cn.jsonl"):
    j=json.loads(l)
    if "SRE" not in j["amostra"]: dn,m=j["amostra"].split("_"); giab.setdefault(dn,{})[m]=j["cn"]
R=[(f"{l} ({r['n']})",r["r"],r["lo"],r["hi"],"main" if i==0 else ("crit" if "523344" in l else "sens")) for i,(l,r) in enumerate(RES)]
mt=json.load(open("results/stats.json"))["meta_swab_saliva"]; R+=[(f"Study-level meta-analysis ({mt['k']})",mt["r"],mt["lo"],mt["hi"],"crit")]
R+= [(f"Same donors, same laboratory (PRJNA523344, n = {len(w)})",np.exp(x.mean()),np.exp(x.mean()-tq*se),np.exp(x.mean()+tq*se),"pair")]
R+= [(f"Same donor, long reads (GIAB {k})",v["Swab"]/v["Saliva"],None,None,"giab") for k,v in giab.items()]
C2={"main":INK,"sens":"#8a8a8a","crit":"#c0392b","pair":"#257de0","giab":"#257de0"}
for i,(l,e,lo,hi,k) in enumerate(R):
    if lo: ax.plot([lo,hi],[i,i],color=C2[k],lw=2,solid_capstyle="round")
    ax.scatter(e,i,s=40 if k=="main" else 28,color=C2[k],zorder=3,marker="D" if k=="giab" else "o",edgecolor="white")
    ax.text(11.5,i,f"{e:.2f}×"+(f" ({lo:.2f}–{hi:.2f})" if lo else ""),va="center",fontsize=6.8,color=C2[k])
ax.axvline(1,color=INK2,ls=(0,(3,3)),lw=.8); ax.set_yticks(range(len(R))); ax.set_yticklabels([r[0] for r in R],fontsize=6.8); ax.invert_yaxis(); ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
ax.set_xscale("log"); ax.set_xlim(0.5,20); ax.set_xticks([0.5,1,2,4,8]); ax.set_xticklabels(["0.5×","1×","2×","4×","8×"]); ax.minorticks_off(); ax.grid(axis="x",color=GRID)
ax.set_xlabel("Swab / saliva mtDNA-CN ratio (95% CI); n = swab / saliva / blood"); lab(ax,"C  Swab/saliva ratio: pooled models, study-level and within-donor estimates")
for col,(title,data,mk,cc,ticks) in enumerate([("D  Paired donors, short reads (PRJNA523344)",{k.replace("PGPC-",""):[r.sangue,r.saliva,r.swab] for k,r in w.iterrows()},"o","#257de0",[50,100,200,400,800]),
                                         ("E  Paired donors, long reads (GIAB)",{k:[v["Blood"],v["Saliva"],v["Swab"]] for k,v in giab.items()},"D","#e07b39",[5,10,20,40,80,160])]):
    ax=fig.add_subplot(gs[2,col])
    ys=sorted([(v[2],k) for k,v in data.items()]); adj={}; prev=None
    for y_,k in ys:
        ly=np.log(y_)
        if prev is not None and ly-prev<0.14: ly=prev+0.14
        adj[k]=np.exp(ly); prev=ly
    for k,v in data.items(): ax.plot([0,1,2],v,"-"+mk,color=cc,ms=4,lw=1.3); ax.text(2.08,adj[k],k,fontsize=6.3,va="center",color=INK2)
    ax.set_xticks([0,1,2]); ax.set_xticklabels(["Blood","Saliva","Swab"]); ax.set_xlim(-.3,2.6); logy(ax,ticks); ax.grid(axis="y",color=GRID); lab(ax,title)
    if col==0: ax.set_ylabel("mtDNA copies per cell")
fig.savefig("results/figures/Figure3.png",dpi=300,facecolor="white",bbox_inches="tight")
# ---------------- Figure 2: measurement and practical use ----------------
fig=plt.figure(figsize=(W,H)); gs=fig.add_gridspec(3,2,hspace=0.6,wspace=0.38)
ax=fig.add_subplot(gs[0,0])
fm={os.path.basename(f)[:-4]:f for f in glob.glob("data/derived/fastmitocalc/*.txt") if not f.endswith("runs.txt") and not f.endswith("progress.txt")}
un={}
for f in ["data/derived/assignments/gu5_cn.jsonl"]:
    if os.path.exists(f):
        for l in open(f):
            try: j=json.loads(l); un[j["run"]]=j["mtDNA_cn_genoma"]
            except: pass
pts=[]
for r,f in fm.items():
    try: v=float(open(f).read().split("\n")[1].split("\t")[0])
    except: continue
    o=un.get(r) or (d.loc[d.Run==r,"mtDNA_copias_por_celula"].iloc[0] if (d.Run==r).any() else None)
    st=d.loc[d.Run==r,"Estudo"].iloc[0] if (d.Run==r).any() else "?"
    if o and v>0: pts.append((v,o,st))
if pts:
    p=pd.DataFrame(pts,columns=["fmc","ours","st"])
    for st,c in [("1000G",COL["sangue"]),("PRJEB70516",COL["saliva"])]:
        q=p[p.st==st]; ax.scatter(q.fmc,q.ours,s=14,color=c,edgecolor="white",lw=.4,label=f"{'Blood, 1000 Genomes' if st=='1000G' else 'Saliva, PRJEB70516'} (n={len(q)})")
    ex=[]
    for g in glob.glob("data/derived/fastmitocalc/*.bad_incomplete_autosomal"):
        r=os.path.basename(g).split(".")[0]
        try: ex.append((float(open(g).read().split("\n")[1].split("\t")[0]),un[r]))
        except Exception: pass
    if ex:
        e=pd.DataFrame(ex,columns=["fmc","ours"]); ax.scatter(e.fmc,e.ours,s=22,marker="x",color=INK2,lw=.9,label=f"Excluded (n={len(e)})")
        allp=pd.concat([p[["fmc","ours"]],e])
    else: allp=p[["fmc","ours"]]
    lim=[allp.min().min()*0.8,allp.max().max()*1.2]; ax.plot(lim,lim,color=INK2,lw=.7,ls="--")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim); plainlog(ax)
    ax.text(.03,.97,f"Spearman ρ = {spearmanr(p.fmc,p.ours)[0]:.3f}\nmedian ratio {np.median(p.ours/p.fmc):.2f}",transform=ax.transAxes,va="top",fontsize=6.8,color=INK2)
    ax.legend(frameon=False,fontsize=6,loc="upper left",bbox_to_anchor=(0,0.85))
ax.set_xlabel("fastMitoCalc (full alignments)"); ax.set_ylabel("This study (200k–1M reads)"); lab(ax,"A  Agreement with fastMitoCalc")
ax=fig.add_subplot(gs[0,1]); c=pd.read_csv("data/derived/method_comparison.csv"); c=c[c.Estudo!="PRJNA883976"]
for m in ["swab","saliva","sangue"]:
    q=c[c.Material==m]
    if len(q)==0: continue
    ax.scatter(q.CN_alinhado,q.CN_unificado,s=12,color=COL[m],edgecolor="white",lw=.4,label=f"{NM[m]} (n={len(q)})")
lim=[c[["CN_alinhado","CN_unificado"]].min().min()*0.8,c[["CN_alinhado","CN_unificado"]].max().max()*1.2]; ax.plot(lim,lim,color=INK2,lw=.7,ls="--")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim); plainlog(ax); ax.legend(frameon=False,fontsize=6,loc="lower right")
ax.text(.03,.97,f"Spearman ρ = {spearmanr(c.CN_alinhado,c.CN_unificado)[0]:.2f}",transform=ax.transAxes,va="top",fontsize=6.8,color=INK2)
ax.set_xlabel("Deposited alignments (authors' pipeline)"); ax.set_ylabel("This study (200k–1M reads)"); lab(ax,"B  Agreement with deposited alignments")
t=pd.read_csv("results/coverage_theoretical.csv"); e=pd.read_csv("results/coverage_empirical.csv")
ax=fig.add_subplot(gs[1,0]); ax.fill_between(t.reads,0,t.sd_p90,color="#257de0",alpha=.15,label="90th percentile"); ax.plot(t.reads,t.sd_median,"-o",color="#257de0",ms=3,label="Median sample")
ax.axhline(0.43,color="#c0392b",ls="--",lw=.8); ax.text(8e6,0.51,"Biological SD within a study",color="#c0392b",fontsize=6.3,ha="right")
ax.axvline(2e5,color=INK2,lw=.6); ax.text(2.3e5,1.7,"this study",fontsize=6.3,color=INK2)
ax.set_xscale("log"); ax.set_ylim(0,2); ax.set_xlabel("Mapped reads"); ax.set_ylabel("Technical SD (log mtDNA-CN)"); ax.legend(frameon=False,fontsize=6,loc="center right"); ax.grid(color=GRID)
sec=ax.secondary_xaxis("top",functions=(lambda r:r*150/3.1e9,lambda c:c*3.1e9/150)); sec.set_xlabel("Coverage (×)",fontsize=6.5); sec.tick_params(labelsize=6)
lab(ax,"C  Counting error by read depth")
ax=fig.add_subplot(gs[1,1]); ax.plot(e.reads,e.AUC_swab_saliva,"-o",color="#e07b39",ms=3,label="AUC swab vs saliva"); ax.plot(e.reads,e.spearman,"-s",color="#555",ms=3,label="ρ vs full depth")
ax.set_xscale("log"); ax.set_ylim(0.3,1.02); ax.set_xlabel("Reads after thinning"); ax.legend(frameon=False,fontsize=6,loc="lower right"); ax.grid(color=GRID); lab(ax,"D  Stable down to ~50,000 reads")
q=pd.read_csv("results/qc_sim.csv"); C3={1.9:"#9b9b9b",2.6:"#257de0",4.4:"#e07b39"}
ax=fig.add_subplot(gs[2,0]); ax2=fig.add_subplot(gs[2,1])
for R_,gq in q.groupby("ratio"):
    ax.plot(gq.n_ref,100*gq.flag95_sens,"-o",color=C3[R_],ms=3,label=f"{R_}×, 5%"); ax.plot(gq.n_ref,100*gq.flag99_sens,"--o",color=C3[R_],ms=2.5,alpha=.7,label=f"{R_}×, 1%")
    for k,mk,a in [(5,"v",.45),(10,"o",.7),(20,"s",1)]: ax2.plot(gq.n_ref,100*gq[f"batch{k}_sens"],"-",marker=mk,color=C3[R_],ms=3,alpha=a,label=f"{R_}×, n={k}")
for a_,tt in [(ax,"E  One swab labelled as blood"),(ax2,"F  Mislabelled batch (1% false alarm)")]:
    a_.set_xscale("log"); a_.set_xticks([5,10,20,50,200]); a_.set_xticklabels([5,10,20,50,200]); a_.set_ylim(0,142); a_.set_yticks([0,20,40,60,80,100]); a_.grid(color=GRID); a_.set_xlabel("Local references per sample type"); a_.legend(frameon=False,fontsize=5.2,loc="upper left",ncol=3,columnspacing=0.8,handlelength=1.6,borderaxespad=0.1); lab(a_,tt)
ax.set_ylabel("Detection (%)")
fig.savefig("results/figures/Figure4.png",dpi=300,facecolor="white",bbox_inches="tight")
# ---------------- Figure 3: interferents ----------------
fig=plt.figure(figsize=(W,H)); gs=fig.add_gridspec(3,2,hspace=0.6,wspace=0.4)
cp=pd.read_csv("data/derived/composicao_detalhada.csv"); cp=cp[cp.informativo==True] if "informativo" in cp else cp
ax=fig.add_subplot(gs[0,:])
cats=[("Technical","pct_tecnico","#bdbdbd"),("Human outside GRCh38","hum","#7f7f7f"),("Bacteria (Kraken2)","pct_bacteria","#d1495b"),("Unclassified","pct_nao_classificado","#f2a7a7")]
cp["hum"]=cp.pct_humano_T2T+cp.pct_humano_parcial; left=np.zeros(3); mats=["sangue","saliva","swab"]
for n_,col,cc in cats:
    vals=[cp[cp.material==m][col].median() for m in mats]; ax.barh(range(3),vals,left=left,color=cc,label=n_,height=.6); left+=np.array(vals)
for i,(tt,m) in enumerate(zip(left,mats)): ax.text(tt+.15,i,f"{tt:.1f}%",va="center",fontsize=6.8)
ax.set_yticks(range(3)); ax.set_yticklabels([f"{NM[m]} (n={(cp.material==m).sum()})" for m in mats]); ax.invert_yaxis(); ax.set_xlim(0,14); ax.set_xlabel("% of all reads not assigned to GRCh38 (median of each category)")
ax.legend(frameon=False,fontsize=6.3,ncol=1,loc="upper right",bbox_to_anchor=(1,1.05)); ax.spines["left"].set_visible(False); ax.tick_params(axis="y",length=0); lab(ax,"A  Composition of non-human reads")
ax=fig.add_subplot(gs[1,0]); rng=np.random.default_rng(1)
for k,m in enumerate(mats):
    v=cp[cp.material==m].micro_total; ax.scatter(k+rng.uniform(-.2,.2,len(v)),v,s=7,color=COL[m],alpha=.6,edgecolor="none"); ax.hlines(v.median(),k-.3,k+.3,color=INK,lw=1.5)
ax.set_xticks(range(3)); ax.set_xticklabels([NM[m] for m in mats]); ax.set_ylabel("Microbial reads (% of all)"); ax.grid(axis="y",color=GRID); lab(ax,"B  Microbial load per sample")
ax=fig.add_subplot(gs[1,1]); sb=json.load(open("data/derived/sim_bact_hits.json")); bb=pd.read_csv("data/derived/sim_bact_best.csv")
stages=[("Simulated reads",sb["n"]),("Any alignment",len(bb)),("Loose filter",int(bb.loose.sum())),("Strict filter",int(bb.strict.sum())),("On chrM",int(bb.mt.sum()))]
ax.bar(range(len(stages)),[max(s[1],0.8) for s in stages],color=["#bdbdbd","#d1495b","#d1495b","#d1495b","#191919"])
for i,s in enumerate(stages): ax.text(i,max(s[1],0.8)*1.4,f"{s[1]:,}",ha="center",fontsize=6.5)
ax.set_yscale("log"); ax.set_ylim(0.5,2e7); ax.set_yticks([1,100,1e4,1e6]); ax.set_yticklabels(["1","100","10,000","1,000,000"]); ax.yaxis.set_minor_formatter(NullFormatter()); ax.set_xticks(range(len(stages))); ax.set_xticklabels([s[0] for s in stages],rotation=30,ha="right",fontsize=6.5); ax.set_ylabel("Reads (log)"); lab(ax,"C  Bacterial reads do not reach chrM")
nm=pd.read_csv("results/numt.csv"); nm["lost"]=nm.idx_mt-nm.mt
ax=fig.add_subplot(gs[2,0])
for m in mats: q=nm[nm.Material==m]; ax.scatter(q.mt,q.lost,s=8,color=COL[m],alpha=.7,edgecolor="none",label=NM[m])
xx=np.linspace(0,nm.mt.max(),10); ax.plot(xx,0.091*xx,color=INK,lw=.8); ax.text(.03,.97,"Discarded ≈ 9.1% of mtDNA reads\n+ nuclear part ≈ 2.2 copies/cell",transform=ax.transAxes,va="top",fontsize=6.5,color=INK2)
ax.set_xlabel("Retained chrM reads"); ax.set_ylabel("Discarded as NUMT-like"); ax.legend(frameon=False,fontsize=6,loc="lower right"); lab(ax,"D  NUMT filter removes few reads")
ax=fig.add_subplot(gs[2,1]); nm["nocomp"]=nm.CN*nm.idx_mt/nm.mt
for m in mats: q=nm[nm.Material==m]; ax.scatter(q.CN,q.nocomp,s=8,color=COL[m],alpha=.7,edgecolor="none")
lim=[20,1200]; ax.plot(lim,lim,color=INK2,ls="--",lw=.7); ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim); plainlog(ax); ax.set_xticks([30,100,300,1000]); ax.set_yticks([30,100,300,1000])
ax.text(.03,.97,f"Spearman ρ = {spearmanr(nm.CN,nm.nocomp)[0]:.3f}",transform=ax.transAxes,va="top",fontsize=6.8,color=INK2)
ax.set_xlabel("mtDNA-CN, NUMT-filtered"); ax.set_ylabel("mtDNA-CN, unfiltered"); lab(ax,"E  Filtering does not change ranking")
fig.savefig("results/figures/Figure5.png",dpi=300,facecolor="white",bbox_inches="tight")
