import os,resource,subprocess,time,json,re
from pathlib import Path
text=Path('work/519_full12_mod.sing').read_text();body=text.split('ideal J=',1)[1].split(';',1)[0];parts=body.split(',');assert len(parts)==17
pf=parts[-2];assert pf.startswith('h*(')and pf.endswith(')-1');pf=pf[3:-3]
base=['z4','z5','z8','z10','z11','z14','z0','z1','z2','z9','z12','z13','z15','z16'];nonzero=['z0','z1','z2','z9','z12','z13','z15','z16'];inverses=['v'+str(j)for j in range(8)];extra=[v+'*'+z+'-1'for v,z in zip(inverses,nonzero)]+['pp-('+pf+')','h*pp-1']
env=os.environ.copy();env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
reports=[]
for case,variables in enumerate([base+inverses+['pp','h'],inverses+['pp','h']+base]):
 path=Path('work/588_'+str(case)+'.sing');path.write_text('ring r=1009,('+','.join(variables)+'),dp;\nideal J='+','.join(parts[:15]+extra)+';\nideal G=slimgb(J);\nprint("SIZE");size(G);print("DIM");dim(G);\nwrite("work/588_'+str(case)+'_basis.txt",string(G));\nprint("COMPLETED");quit;\n')
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 start=time.monotonic()
 with Path('work/588_'+str(case)+'.log').open('w')as f:
  try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,timeout=45);rc=r.returncode
  except subprocess.TimeoutExpired:rc=124
 output=Path('work/588_'+str(case)+'.log').read_text();rec={'case':case,'exit_code':rc,'seconds':round(time.monotonic()-start,3),'completed':'COMPLETED'in output,'interpretation':'No conclusion unless complete output checked; finite field only.'};reports.append(rec);print(rec,flush=True)
Path('work/588_report.json').write_text(json.dumps(reports,indent=2)+'\n')
