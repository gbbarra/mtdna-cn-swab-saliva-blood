# usage: giab_longread_cn.py JOBS (lines: RUN LABEL) -> JSON per run: depth-based mtDNA-CN from submitter alignments (chrM vs 10 x 1 Mb chr21 windows)
import subprocess, re, json, sys
import os; T=os.environ.get("SRATOOLKIT_BIN","")
W=[(s*1000000,(s+1)*1000000) for s in range(16,46,3)]  # 10 janelas de 1 Mb no braço longo do chr21
def cov(U,reg,a,b):
    p=subprocess.run(f"{T}/sam-dump --aligned-region {reg} --primary {U}",shell=True,capture_output=True,text=True,timeout=3600)
    tot=0; n=0
    for l in p.stdout.splitlines():
        if l.startswith("@"): continue
        f=l.split("\t"); flag=int(f[1]); pos=int(f[3]); mq=int(f[4])
        if flag&0x904 or mq<20: continue
        x=pos
        for k,op in re.findall(r"(\d+)([MIDNSHP=X])",f[5]):
            k=int(k)
            if op in "M=X":
                lo,hi=max(x,a),min(x+k,b); tot+=max(0,hi-lo); x+=k
            elif op in "DN": x+=k
        n+=1
    return tot,n
for run,lab in [l.split() for l in open(sys.argv[1])]:
    U=f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
    mt,nm=cov(U,"chrM",1,16570)
    c21=0; n21=0
    for a,b in W:
        t,n=cov(U,f"chr21:{a}-{b}",a,b); c21+=t; n21+=n
    L=sum(b-a for a,b in W)
    info=subprocess.run(f"{T}/vdb-dump --info {U}",shell=True,capture_output=True,text=True).stdout
    g=lambda k:int(re.search(rf"{k}\s*:\s*([\d,]+)",info).group(1).replace(",",""))
    seq,prim=g("SEQ"),g("PRIM")
    d=dict(run=run,amostra=lab,mt_depth=round(mt/16569,1),chr21_depth=round(c21/L,2),n_mt=nm,n_chr21=n21,cn=round(2*(mt/16569)/(c21/L),1),pct_nao_alinhado=round(100*(1-prim/seq),2))
    print(json.dumps(d),flush=True)
