# usage: vdb-dump ... -R <2 blocks of 500,000 spots> -f tab RUN | exome_chr21_positions.py OUT.npy
# Positions of reads on chr21 (used to separate on-target from off-target reads).
# posições das leituras em chr21 (para separar alvo/fora do alvo do exoma)
import sys, mappy, numpy as np
out=sys.argv[1]; A=mappy.Aligner(os.environ.get("REF_DIR","ref")+"/mt_chr21.mmi",preset="sr"); n=0; pos=[]
for line in sys.stdin:
    a=line.rstrip('\n').split('\t')
    if len(a)<2: continue
    s=a[0][:int(a[1].split(',')[0])]
    if len(s)<50: continue
    n+=1
    for h in A.map(s):
        if not h.is_primary: continue
        if h.ctg=='NC_000021.9' and h.mapq>=20 and (h.q_en-h.q_st)>=0.9*len(s) and h.NM<=0.02*len(s): pos.append(h.r_st)
        break
np.save(out, np.array(pos,dtype=np.int32)); print(out, n, len(pos))
