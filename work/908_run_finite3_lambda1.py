import os,resource,subprocess,time,json,sys
from pathlib import Path
name=sys.argv[1];p=Path('work/907_finite3_simple3_lambda1_'+name+'.sing');env=os.environ.copy();env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
start=time.monotonic()
with Path('work/908_finite3_lambda1_'+name+'.log').open('w')as f:
 try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,timeout=55);rc=r.returncode
 except subprocess.TimeoutExpired:rc=124
report={'exit_code':rc,'seconds':round(time.monotonic()-start,2),'memory_cap_bytes':2*1024**3,'source':str(p),'field_characteristic':0,'mathematical_conclusion':'No result adopted unless complete output is checked.'};Path('work/908_finite3_lambda1_'+name+'_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
