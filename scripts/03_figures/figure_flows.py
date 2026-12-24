# Flow diagrams: Figure 1 (within-study cohort) and Figure S1 (between-study cohort), EN and PT
import sys, json
import pandas as pd, matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
plt.rcParams.update({"font.family": "Inter", "font.size": 7.5})
d = pd.read_csv("data/between_study_per_run.csv"); a = d[d.mtDNA_copias_por_celula.between(5, 2000)]
n = a.Material.value_counts(); s = a.groupby("Material").Estudo.nunique()
da = pd.read_csv("data/between_study_counted_runs.csv")
NC = 383 + 3 + 1 + 1; CT = 18; PR = 290
cap = len(da) - len(d); fail = len(d) - len(a)
tot_runs = len(da) + NC + CT + PR; elig = tot_runs - PR
T = {
 "en": dict(
  top=f"Short-read WGS runs from public projects\nwith declared buccal swab, saliva, or blood\n(n = {tot_runs} runs)",
  ex1=f"Excluded at protocol review (n = {PR})\n• Saliva metagenomes with host depletion: 60\n• Salivary cell-free DNA: 30\n• Single-cell amplifications: 5\n• Methylation-enriched libraries: 8\n• No individual sample type: 187",
  mid1=f"Eligible runs (n = {elig})",
  ex2=f"Contradictory sample type (n = {CT} runs)\n• PRJNA883976 (12): saliva in SRA; paper\n  describes swabs and dried blood spots\n• PRJNA1262921 (6): library saliva/buccal;\n  BioSample skin",
  mid1b=f"Eligible runs, consistent type (n = {elig-CT})",
  ex2b=f"Not counted (n = {NC} runs)\n• PRJNA1055092: random 100 of 483 swabs\n  analyzed (seed 42; 4.8 TB): 383\n• Extra runs of the same sample: 4\n• Complete Genomics chemistry: 1",
  mid2=f"Runs counted from reads\n(n = {len(da)} runs, {da.Estudo.nunique()} studies)",
  ex3=f"Cap of 100 per study and sample type,\nrandom (seed 42) (n = {cap})\n• PRJEB70516 saliva: 149 • KPGP blood: 1",
  mid3=f"Runs retained (n = {len(d)})",
  ex4=f"Technical failure (n = {fail})\nmtDNA-CN outside 5–2000 copies",
  fin=f"Analyzed (n = {len(a)} samples, {a.Estudo.nunique()} studies)",
  sw=f"Swab\n{n['swab']} samples\n{s['swab']} studies", sa=f"Saliva\n{n['saliva']} samples\n{s['saliva']} studies", bl=f"Blood\n{n['sangue']} samples\n{s['sangue']} studies",
  side="Within-donor subset: PRJNA523344\n(4 donors: swab, saliva, blood)\n+ 2 Genome in a Bottle donors\n(long reads, analyzed separately)"),
 "pt": dict(
  top=f"Corridas de WGS de leituras curtas de projetos\npúblicos com swab bucal, saliva ou sangue declarado\n(n = {tot_runs} corridas)",
  ex1=f"Excluídas na revisão dos protocolos (n = {PR})\n• Metagenomas de saliva com depleção do hospedeiro: 60\n• DNA livre de células salivar: 30\n• Amplificações de célula única: 5\n• Bibliotecas enriquecidas por metilação: 8\n• Sem tipo de amostra individual: 187",
  mid1=f"Corridas elegíveis (n = {elig})",
  ex2=f"Tipo de amostra contraditório (n = {CT} corridas)\n• PRJNA883976 (12): saliva no SRA; a publicação\n  descreve swabs e gotas de sangue seco\n• PRJNA1262921 (6): biblioteca saliva/bucal;\n  BioSample pele",
  mid1b=f"Elegíveis com tipo coerente (n = {elig-CT})",
  ex2b=f"Não contadas (n = {NC} corridas)\n• PRJNA1055092: 100 de 483 swabs sorteados\n  (semente 42; 4,8 TB): 383\n• Corridas extras da mesma amostra: 4\n• Química Complete Genomics: 1",
  mid2=f"Corridas contadas a partir das leituras\n(n = {len(da)} corridas, {da.Estudo.nunique()} estudos)",
  ex3=f"Limite de 100 por estudo e tipo de amostra,\nsorteio (semente 42) (n = {cap})\n• PRJEB70516 saliva: 149 • KPGP sangue: 1",
  mid3=f"Corridas mantidas (n = {len(d)})",
  ex4=f"Falha técnica (n = {fail})\nmtDNA-CN fora de 5–2000 cópias",
  fin=f"Analisadas (n = {len(a)} amostras, {a.Estudo.nunique()} estudos)",
  sw=f"Swab\n{n['swab']} amostras\n{s['swab']} estudos", sa=f"Saliva\n{n['saliva']} amostras\n{s['saliva']} estudos", bl=f"Sangue\n{n['sangue']} amostras\n{s['sangue']} estudos",
  side="Subgrupo intradoador: PRJNA523344\n(4 doadores: swab, saliva, sangue)\n+ 2 doadores do Genome in a Bottle\n(leituras longas, analisados à parte)"),
}

import sys, itertools
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
plt.rcParams.update({"font.family":"Inter","font.size":8})
PAD=0.13; M=0.15; GAP=0.32; HG=0.45
_f=plt.figure(figsize=(12,12),dpi=200); _r=_f.canvas.get_renderer()
def size(t,bold=False):
    o=_f.text(0,0,t,weight='bold' if bold else 'normal',linespacing=1.45); b=o.get_window_extent(_r); o.remove(); return b.width/200, b.height/200
def draw(steps, out, split=None, note=None):
    for s in steps: s['w'],s['h']=size(s['t'],s.get('bold',False))
    Wm=max(s['w'] for s in steps if s['k']=='main')+2*PAD
    sides=[s for s in steps if s['k']!='main']; Ws=max([s['w'] for s in sides]+[0])+2*PAD
    xs=M+Wm+HG; W=xs+Ws+M; cx=M+Wm/2
    # passo 1: alturas (de cima para baixo, y negativo)
    y=0; boxes=[]; prev=None
    for i,s in enumerate(steps):
        bh=s['h']+2*PAD
        if s['k']=='main':
            if prev is not None and prev['k']=='main': y-=GAP
            s['box']=(M,y-bh,Wm,bh); y-=bh
        else:
            y-=0.16; s['box']=(xs,y-bh,Ws,bh); y-=bh+0.16
        prev=s
    if split:
        for s in split: s['w'],s['h']=size(s['t']); 
        bw=max(s['w'] for s in split)+2*PAD; bh=max(s['h'] for s in split)+2*PAD; g=0.22
        tot=3*bw+2*g; x0=max(M,cx-tot/2); y-=0.75
        for j,s in enumerate(split): s['box']=(x0+j*(bw+g),y-bh,bw,bh)
        if note:
            note['w'],note['h']=size(note['t']); nw=note['w']+2*PAD; nh=note['h']+2*PAD
            nx=max(xs,x0+tot+0.3); note['box']=(nx,y-bh/2-nh/2,nw,nh); W=max(W,nx+nw+M)
        y-=max(bh,0)
    H=-y+2*M
    allb=[s for s in steps]+(split or [])+([note] if note else [])
    for a,b in itertools.combinations(allb,2):
        (x1,y1,w1,h1),(x2,y2,w2,h2)=a['box'],b['box']
        assert x1+w1<=x2+1e-6 or x2+w2<=x1+1e-6 or y1+h1<=y2+1e-6 or y2+h2<=y1+1e-6,(a['t'][:20],b['t'][:20])
    for s in allb:
        x,yy,w,h=s['box']; assert x>=0 and x+w<=W and s['w']<=w-2*PAD+1e-6
    fig=plt.figure(figsize=(W,H)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,W); ax.set_ylim(y-M,M); ax.axis('off')
    def B(s,fc='white',ec='#555',lw=0.9):
        x,yy,w,h=s['box']; ax.add_patch(FancyBboxPatch((x,yy),w,h,boxstyle='round,pad=0,rounding_size=0.06',fc=fc,ec=ec,lw=lw))
        if s['k']=='main' or s['k']=='c': ax.text(x+w/2,yy+h/2,s['t'],ha='center',va='center',weight='bold' if s.get('bold') else 'normal',linespacing=1.45)
        else: ax.text(x+PAD,yy+h/2,s['t'],ha='left',va='center',linespacing=1.45)
    A=dict(arrowstyle='-|>',color='#555',lw=0.9,shrinkA=0,shrinkB=0,mutation_scale=9)
    mains=[s for s in steps if s['k']=='main']
    for a,b in zip(mains,mains[1:]): ax.annotate('',xy=(cx,b['box'][1]+b['box'][3]),xytext=(cx,a['box'][1]),arrowprops=A)
    for s in steps:
        if s['k']=='main': B(s,fc=s.get('fc','white'))
        else:
            B(s,fc='#f3f3f3'); ym=s['box'][1]+s['box'][3]/2
            if s['k']=='out': ax.annotate('',xy=(xs,ym),xytext=(cx,ym),arrowprops=A)
            else: ax.annotate('',xy=(cx,ym),xytext=(xs,ym),arrowprops=A)
    if split:
        last=mains[-1]; yb=last['box'][1]; yt=split[0]['box'][1]+split[0]['box'][3]; ymid=(yb+yt)/2
        ax.plot([cx,cx],[yb,ymid],color='#555',lw=0.9); xc=[s['box'][0]+s['box'][2]/2 for s in split]
        ax.plot([xc[0],xc[-1]],[ymid,ymid],color='#555',lw=0.9)
        for s,x in zip(split,xc): ax.annotate('',xy=(x,yt),xytext=(x,ymid),arrowprops=A); s['k']='c'; B(s,ec=s['ec'],lw=1.3)
        if note: note['k']='side'; B(note,fc='#eaf2fc',ec='#257de0',lw=1.1)
    fig.savefig(out,dpi=600,facecolor='white'); plt.close(fig)
for L in ['en','pt']:
    t=T[L]; m=lambda k,**kw:dict(k='main',t=t[k],**kw); o=lambda k:dict(k='out',t=t[k])
    draw([m('top'),o('ex1'),m('mid1'),o('ex2'),m('mid1b'),o('ex2b'),m('mid2'),o('ex3'),m('mid3'),o('ex4'),m('fin',bold=True)], f'results/figures/FigureS1_{L}.png',
         split=[dict(t=t['sw'],ec='#257de0'),dict(t=t['sa'],ec='#e07b39'),dict(t=t['bl'],ec='#1fa187')], note=dict(t=t['side']))
    E=L=='en'; X=lambda a,b:a if E else b
    draw([dict(k='main',t=X('121 studies with buccal swab samples\n(exome, targeted, or WGS)','121 estudos com amostras de swab bucal\n(exoma, painel ou WGS)')),
          dict(k='out',t=X('44 with restricted access','44 com acesso restrito')),
          dict(k='main',t=X('77 studies with unrestricted access','77 estudos de acesso aberto')),
          dict(k='out',t=X('58 without blood in the same study','58 sem sangue no mesmo estudo')),
          dict(k='main',t=X('19 studies with swab and blood','19 estudos com swab e sangue')),
          dict(k='in',t=X('+ 6 studies with saliva and blood but no swab,\namong the 87 studies deposited as WGS that were\nreviewed for the between-study cohort (Figure S1)','+ 6 estudos com saliva e sangue, mas sem swab,\nentre os 87 estudos depositados como WGS,\nrevisados para a coorte entre estudos (Figura S1)')),
          dict(k='main',t=X('25 studies with at least 2 sample types','25 estudos com pelo menos 2 tipos de amostra'),bold=True),
          dict(k='out',t=X('17 excluded\n• Fewer than 2 samples of 1 type: 8\n• Exome or targeted, too few chrM reads: 5\n• Blood from patients with leukemia or lymphoma: 2\n• Oral lesion biopsies, not swab: 1\n• Read counts inconsistent with the deposited strategy: 1',
                             '17 excluídos\n• Menos de 2 amostras de um tipo: 8\n• Exoma ou painel, poucas leituras do chrM: 5\n• Sangue de pacientes com leucemia ou linfoma: 2\n• Biópsias de lesões orais, não swab: 1\n• Contagens incompatíveis com a estratégia depositada: 1')),
          dict(k='main',t=X('8 studies in the within-study cohort\n55 swab, 12 saliva, 120 blood samples\n6 swab/blood, 4 saliva/blood, 2 swab/saliva','8 estudos na coorte dentro do mesmo estudo\n55 swabs, 12 salivas, 120 sangues\n6 swab/sangue, 4 saliva/sangue, 2 swab/saliva'),bold=True,fc='#eaf2fc')],
         f'results/figures/Figure1_{L}.png')
print('ok')
