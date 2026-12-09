import os,subprocess,json,time,resource
from pathlib import Path
prefix=Path('work/596_full_pfaffians.sing').read_text().split('ideal J=')[0].replace('ring r=1009,','ring r=0,');basis=Path('work/626_rational_candidate.txt').read_text().strip().split(',');selected=json.loads(Path('work/629_report.json').read_text())[0]['indices'];hp=Path('work/601_proper_pfaffians.sing').read_text().split('ideal J=',1)[1].split(';',1)[0].split(',')[-1];polys=[basis[j]for j in selected]+[hp];order=sorted(range(len(polys)),key=lambda j:len(polys[j]),reverse=True);text=prefix+'ideal P='+','.join(polys)+';\nintvec active=1..'+str(len(polys))+';\nintvec sequence='+','.join(str(j+1)for j in order)+';\nideal T;ideal G;int k;int j;\nfor(int step=1;step<=size(sequence);step++){k=sequence[step];T=g*z0*z1*z2*z9*z12*z13*z15*z16-1;for(j=1;j<=size(active);j++){if(active[j]!=0 && j!=k){T=T,P[j];}}G=slimgb(T);if(size(G)==1 && G[1]==1){active[k]=0;}print("STEP "+string(step)+" KEPT "+string(size(active)-size(ideal(active))));}\nprint("CORE");for(j=1;j<=size(active);j++){if(active[j]!=0){print(j);}}print("COMPLETED");quit;\n';Path('work/630_minimal_core.sing').write_text(text)
env=os.environ.copy();env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
tm=time.monotonic()
with Path('work/630_minimal_core.log').open('w')as f:
 try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(Path('work/630_minimal_core.sing'))],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,timeout=55);rc=r.returncode
 except subprocess.TimeoutExpired:rc=124
print({'exit':rc,'seconds':time.monotonic()-tm},flush=True)
