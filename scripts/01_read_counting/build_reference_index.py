# Splits GRCh38 primary assembly (ref/grch38_primary.fa + .fai) into 5 minimap2/mappy short-read indices (p1-p5).
# Also build ref/mt_chr21.mmi from NC_012920.1 + NC_000021.9 (see README).
import mappy, sys, os
D=os.environ.get("REF_DIR","ref")
fai={l.split("\t")[0]:list(map(int,l.split("\t")[1:5])) for l in open(f"{D}/grch38.fai")}
P={"p1":["chr1","chr2","chr3"],"p2":["chr4","chr5","chr6","chr7"],"p3":["chr8","chr9","chr10","chr11","chr12"],
   "p4":["chr13","chr14","chr15","chr16","chr17","chr18","chr19","chr20","chr22"],"p5":["chrX","chrY"]}
f=open(f"{D}/grch38_primary.fa","rb")
for p,chs in P.items():
    if os.path.exists(f"{D}/{p}.mmi"): continue
    with open(f"{D}/{p}.fa","wb") as o:
        for c in chs:
            L,off,lb,lB=fai[c]; nlines=(L+lb-1)//lb; f.seek(off); o.write(f">{c}\n".encode()+f.read(L+nlines))
    mappy.Aligner(f"{D}/{p}.fa",preset="sr",fn_idx_out=f"{D}/{p}.mmi"); os.remove(f"{D}/{p}.fa"); print(p,"ok",flush=True)
