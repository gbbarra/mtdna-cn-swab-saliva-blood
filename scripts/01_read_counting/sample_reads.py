# usage: sample_reads2.py FILE.sra OUT.fa [N=200000] -> amostra sistemática de N spots INDIVIDUAIS (1 a cada S/N), R1
import sys, subprocess, os, re
f,out=sys.argv[1],sys.argv[2]; N=int(sys.argv[3]) if len(sys.argv)>3 else 200000
VD=os.environ.get("VDB_DUMP","vdb-dump")
ENV={k:v for k,v in os.environ.items() if k.lower()!="https_proxy"}
info=subprocess.run([VD,"--info",f],capture_output=True,text=True,env=ENV).stdout
S=int(re.search(r"SEQ\s*:\s*([\d,]+)",info).group(1).replace(",",""))
N=min(N,S); step=S/N
rows=[1+int(i*step) for i in range(N)]
n=0; err=""; bad=[0]
def run(rs,o):
    global n,err
    p=subprocess.run([VD,"-T","SEQUENCE","-C","READ,READ_LEN","-R",",".join(map(str,rs)),"-f","tab",f],capture_output=True,text=True,env=ENV)
    if p.returncode!=0:
        err=p.stderr[-300:]
        if len(rs)==1: bad[0]+=1; return
        m=len(rs)//2; run(rs[:m],o); run(rs[m:],o); return
    for line in p.stdout.splitlines():
        parts=line.split("\t")
        if len(parts)<2: continue
        r1=parts[0][:int(parts[1].split(",")[0])]
        if r1: o.write(f">{n}\n{r1}\n"); n+=1
with open(out,"w") as o:
    for c in range(0,N,1000): run(rows[c:c+1000],o)
print(f"linhas_falhas={bad[0]}",file=sys.stderr)
print(f"{n} leituras de {S} spots", file=sys.stderr)
if n<0.9*N: print("POUCAS LEITURAS", err, file=sys.stderr); sys.exit(1)
