import os,resource,subprocess,time,json
from pathlib import Path
text=Path('work/519_full12_mod.sing').read_text();body=text.split('ideal J=',1)[1].split(';',1)[0];parts=body.split(',');assert len(parts)==17
path=Path('work/591_open_pfaffian.sing');path.write_text('ring r=1009,(z4,z5,z8,z10,z11,z14,z0,z1,z2,z9,z12,z13,z15,z16,h),dp;\nideal J='+','.join(parts[:16])+';\nideal G=slimgb(J);\nprint("SIZE");size(G);print("DIM");dim(G);\nwrite("work/591_open_pfaffian_basis.txt",string(G));\nprint("COMPLETED");quit;\n')
env=os.environ.copy();env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
start=time.monotonic()
with Path('work/591_open_pfaffian.log').open('w')as f:
 try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,timeout=55);rc=r.returncode
 except subprocess.TimeoutExpired:rc=124
rec={'exit_code':rc,'seconds':round(time.monotonic()-start,3),'completion_marker':'COMPLETED'in Path('work/591_open_pfaffian.log').read_text(),'scope':'All support boundaries included, Pfaffian open; finitefield1009 only.'};Path('work/591_report.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec,flush=True)
