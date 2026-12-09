import json,os,resource,subprocess,sys,time
from pathlib import Path
pattern=sys.argv[1];seconds=int(sys.argv[2]);items=sorted(Path('work').glob(pattern));records=[]
env=os.environ.copy();env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
def limit():resource.setrlimit(resource.RLIMIT_AS,(600*1024*1024,600*1024*1024))
for p in items:
 start=time.monotonic();out=p.with_suffix('.log')
 with out.open('w')as f:
  try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,timeout=seconds);code=r.returncode
  except subprocess.TimeoutExpired:code=124
 rec={'path':str(p),'exit_code':code,'seconds':round(time.monotonic()-start,2)};records.append(rec);print(rec,flush=True)
 Path('work/464_'+pattern.replace('*','ALL').replace('.sing','')+'_summary.json').write_text(json.dumps(records,indent=2)+'\n')
