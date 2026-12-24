# usage: sample_par.py URL OUT.fa N WORKERS -> same systematic sampling as sample_reads2, parallel batches
import sys, subprocess, os, re
from concurrent.futures import ThreadPoolExecutor
f,out,N,W=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4])
VD=os.environ.get("VDB_DUMP","vdb-dump")
ENV={k:v for k,v in os.environ.items() if k.lower()!="https_proxy"}
S=int(re.search(r"SEQ\s*:\s*([\d,]+)",subprocess.run([VD,"--info",f],capture_output=True,text=True,env=ENV).stdout).group(1).replace(",",""))
N=min(N,S); step=S/N; rows=[1+int(i*step) for i in range(N)]
def run(rs):
    p=subprocess.run([VD,"-T","SEQUENCE","-C","READ,READ_LEN","-R",",".join(map(str,rs)),"-f","tab",f],capture_output=True,text=True,env=ENV)
    if p.returncode!=0 and len(rs)>1:
        m=len(rs)//2; return run(rs[:m])+run(rs[m:])
    o=[]
    for line in p.stdout.splitlines():
        a=line.split("\t")
        if len(a)>=2: o.append(a[0][:int(a[1].split(",")[0])])
    return o
chunks=[rows[c:c+200] for c in range(0,N,200)]
with ThreadPoolExecutor(W) as ex: res=list(ex.map(run,chunks))
n=0
with open(out,"w") as o:
    for r in res:
        for s in r:
            if s: o.write(f">{n}\n{s}\n"); n+=1
print(f"{n} leituras de {S} spots",file=sys.stderr)
