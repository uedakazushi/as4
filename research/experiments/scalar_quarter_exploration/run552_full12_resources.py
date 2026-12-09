import os,resource,subprocess,time,json
from pathlib import Path
p=Path('work/519_full12_mod.sing');env=os.environ.copy();env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
def limit():resource.setrlimit(resource.RLIMIT_AS,(4*1024**3,4*1024**3))
start=time.monotonic()
with Path('work/552_full12_mod.log').open('w')as f:
 try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,timeout=120);rc=r.returncode
 except subprocess.TimeoutExpired:rc=124
report={'exit_code':rc,'seconds':round(time.monotonic()-start,2),'memory_cap_bytes':4*1024**3,'source':str(p),'field_characteristic':1009,'mathematical_conclusion':'No result adopted unless the complete output is independently checked.'};Path('work/552_full12_resource_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
