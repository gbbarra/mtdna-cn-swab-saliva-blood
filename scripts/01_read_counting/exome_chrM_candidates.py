# usage: vdb-dump -T SEQUENCE -C READ,READ_LEN -R <8 blocks of 500,000 spots> -f tab RUN | exome_chrM_candidates.py OUT.mt.fa
# Reads read 1 of each spot from stdin, counts reads (N) and writes chrM candidates.
# lê fasta/tab de leituras do stdin (READ\tREAD_LEN), conta N e grava candidatas a chrM
import sys, mappy
out=sys.argv[1]; A=mappy.Aligner(os.environ.get("REF_DIR","ref")+"/mt_chr21.mmi",preset="sr"); n=0; m=0; c21=0
with open(out,'w') as o:
    for line in sys.stdin:
        a=line.rstrip('\n').split('\t')
        if len(a)<2: continue
        s=a[0][:int(a[1].split(',')[0])]
        if len(s)<50: continue
        n+=1
        for h in A.map(s):
            if not h.is_primary: continue
            if (h.q_en-h.q_st)>=0.9*len(s) and h.NM<=0.02*len(s):
                if h.ctg=='NC_012920.1': o.write(f">{m}\n{s}\n"); m+=1
            break
print(out, n, m)
