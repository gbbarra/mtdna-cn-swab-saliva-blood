# Discards chrM candidates that align equally well or better to the nuclear genome (possible NUMTs) -> data/derived/exome/chrM_counts.jsonl
# remove candidatas a chrM que alinham igual ou melhor no genoma nuclear (NUMT)
import glob, os, mappy, json
fs=sorted(glob.glob(os.environ.get('WORK','work')+'/*.mt.fa')); reads={}
for f in fs:
    r=os.path.basename(f).split('.')[0]
    if not os.path.exists(os.environ.get('WORK','work')+f'/{r}.n'): continue
    reads[r]=[l.strip() for l in open(f) if l[0]!='>']
A=mappy.Aligner(os.environ.get("REF_DIR","ref")+"/mt_chr21.mmi",preset="sr")
def sc(h,s):
    return (h.q_en-h.q_st)-4*h.NM if (h.q_en-h.q_st)>=0.9*len(s) else -10**8
mt={r:[max([sc(h,s) for h in A.map(s) if h.ctg=='NC_012920.1'] or [-10**8]) for s in v] for r,v in reads.items()}
nuc={r:[-10**9]*len(v) for r,v in reads.items()}
for p in ["p1","p2","p3","p4","p5"]:
    B=mappy.Aligner(os.environ.get("REF_DIR","ref")+f"/{p}.mmi",preset="sr")
    for r,v in reads.items():
        for i,s in enumerate(v):
            for h in B.map(s):
                if h.ctg in ('NC_012920.1','chrM','MT'): continue
                nuc[r][i]=max(nuc[r][i],sc(h,s))
    del B
with open('data/derived/exome/chrM_counts.jsonl','w') as o:
    for r in reads:
        n,m=open(os.environ.get('WORK','work')+f'/{r}.n').read().split()[1:3]
        keep=sum(1 for a,b in zip(mt[r],nuc[r]) if a>b)
        o.write(json.dumps(dict(run=r,n=int(n),cand=int(m),chrM=keep))+"\n")
print(len(reads))
