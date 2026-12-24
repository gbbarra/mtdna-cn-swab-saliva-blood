# usage: assign_reads.py JOBS DIR -> JSON por run: CN com atribuição competitiva no genoma completo (GRCh38 primário, 6 índices)
import sys, json, mappy, os
jobs=[l.split() for l in open(sys.argv[1])]; Dd=sys.argv[2]
R=os.environ.get("REF_DIR","ref")
G=int(open(f"{R}/chr21_acgt.txt").read())
A=mappy.Aligner(f"{R}/mt_chr21.mmi",preset="sr")
def sc(h): return (h.q_en-h.q_st)-4*h.NM
C={}; N={}
for run,tag in jobs:
    fa=f"{Dd}/{run}.fa"
    if not os.path.exists(fa): continue
    cand=[]; n=0
    for l in open(fa):
        if l.startswith(">"): continue
        s=l.strip(); n+=1
        for h in A.map(s):
            if h.is_primary and h.mapq>=20 and (h.q_en-h.q_st)>=0.9*len(s) and h.NM<=0.02*len(s):
                cand.append([s,"mt" if h.ctg.startswith("NC_012920") else "21",sc(h),-10**9])
            break
    C[(run,tag)]=cand; N[run]=n
for p in ("p1","p2","p3","p4","p5"):
    B=mappy.Aligner(f"{R}/{p}.mmi",preset="sr")
    for cand in C.values():
        for c in cand:
            for h in B.map(c[0]):
                if h.is_primary: c[3]=max(c[3],sc(h))
                break
    del B
def cn(m,c): return round(2*(m/16569)/(c/G),1) if c else None
for (run,tag),cand in C.items():
    a={"mt":0,"21":0}; g={"mt":0,"21":0}
    for s,k,v,bo in cand:
        a[k]+=1
        if bo<v: g[k]+=1
    print(json.dumps(dict(run=run,tag=tag,reads=N[run],idx_mt=a["mt"],idx_chr21=a["21"],cn_idx=cn(a["mt"],a["21"]),mt=g["mt"],chr21=g["21"],mtDNA_cn_genoma=cn(g["mt"],g["21"]))),flush=True)
