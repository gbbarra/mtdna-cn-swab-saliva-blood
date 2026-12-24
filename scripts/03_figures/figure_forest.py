# usage: figure_forest.py [en|pt] -> results/figures/Figure2_<lang>.png (forest plot of the within-study cohort)
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, sys, json
lang=sys.argv[1] if len(sys.argv)>1 else 'en'; EN=lang=='en'
dec=(lambda s:s) if EN else (lambda s:s.replace('.',','))
M=json.load(open('results/within_study_meta.json'))
strat={'Exome':'exome' if EN else 'exoma','Targeted':'targeted' if EN else 'painel','WGS':'WGS','WGS long-read':'long-read WGS' if EN else 'WGS leitura longa'}
sec=[('swab/blood','Buccal swab / blood' if EN else 'Swab bucal / sangue'),('saliva/blood','Saliva / blood' if EN else 'Saliva / sangue'),('swab/saliva','Buccal swab / saliva' if EN else 'Swab bucal / saliva')]
lines=[]
for key,title in sec:
    lines.append(('h',title))
    for p in M[key]['per']: lines.append(('s',f"{p['study']} ({strat[p['strategy']]})",f"{p['nA']}/{p['nB']}",p['r'],p['lo'],p['hi']))
    q=M[key]['pooled']
    if q['k']<3: lines.append(('np','Not pooled (2 studies)' if EN else 'Não combinado (2 estudos)')); lines.append(('gap',)); continue
    lines.append(('p',('Pooled, %d studies' if EN else 'Combinado, %d estudos')%q['k'],f"I² = {q['I2']:.0f}%",q['r'],q['lo'],q['hi']))
    lines.append(('gap',))
lines.pop()
n=len(lines); plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7.5})
fig=plt.figure(figsize=(7.0,0.19*n+0.75))
b=0.55/(0.19*n+0.75); h=1-b-0.04
L=fig.add_axes([0.01,b,0.33,h]); A=fig.add_axes([0.35,b,0.38,h]); R=fig.add_axes([0.74,b,0.25,h])
top=n+0.8
for ax in (L,R,A): ax.set_ylim(0.3,top+0.4)
for ax in (L,R): ax.set_xlim(0,1); ax.axis('off')
L.text(0,top,'Study (strategy)' if EN else 'Estudo (estratégia)',weight='bold',va='center')
R.text(0.12,top,'n',weight='bold',ha='center',va='center'); R.text(0.42,top,'Ratio (95% CI)' if EN else 'Razão (IC 95%)',weight='bold',va='center')
y=n; XL,XH=0.2,40
for ln in lines:
    if ln[0]=='h': L.text(0,y,ln[1],weight='bold',style='italic',va='center',color='#333')
    elif ln[0]=='s':
        _,lab,nn,r,lo,hi=ln; A.plot([max(lo,XL),min(hi,XH)],[y,y],color='#1f4e79',lw=1.1); A.plot(r,y,'s',color='#1f4e79',ms=4.5,zorder=3)
        if lo<XL: A.plot(XL*1.04,y,'<',color='#1f4e79',ms=3.5)
        if hi>XH: A.plot(XH/1.04,y,'>',color='#1f4e79',ms=3.5)
        L.text(0.03,y,lab,va='center'); R.text(0.12,y,nn,va='center',ha='center'); R.text(0.42,y,dec(f"{r+1e-9:.1f} ({lo+1e-9:.1f}–{hi+1e-9:.1f})"),va='center')
    elif ln[0]=='p':
        _,lab,i2,r,lo,hi=ln; A.fill([lo,r,hi,r],[y,y+0.32,y,y-0.32],color='#c55a11',zorder=3)
        L.text(0.03,y,lab,va='center',weight='bold'); R.text(0.12,y,i2,va='center',ha='center',fontsize=6.5); R.text(0.42,y,dec(f"{r+1e-9:.1f} ({lo+1e-9:.1f}–{hi+1e-9:.1f})"),va='center',weight='bold')
    elif ln[0]=='np': L.text(0.03,y,ln[1],va='center',style='italic',color='#555')
    y-=1
A.axvline(1,color='k',lw=0.6,ls='--'); A.set_xscale('log'); A.set_xlim(XL,XH)
A.set_xticks([0.25,0.5,1,2,4,8,16,32]); A.set_xticklabels([dec('0.25'),dec('0.5'),'1','2','4','8','16','32']); A.minorticks_off(); A.set_yticks([])
for s in ['top','right','left']: A.spines[s].set_visible(False)
A.set_xlabel('mtDNA ratio within study (log scale)' if EN else 'Razão de mtDNA dentro do estudo (escala log)')
plt.savefig(f'results/figures/Figure2_{lang}.png',dpi=600)
