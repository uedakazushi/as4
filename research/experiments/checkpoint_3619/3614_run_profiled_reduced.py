from pathlib import Path
import subprocess,os,time,json
st=time.monotonic();env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';prefix='work/3614_profiled_reduced_prime1'
try:
 with open(prefix+'.txt','w')as f:r=subprocess.run(['work/3614_profiled_PML_with_raw_export','work/3612_reduced_PML_prime1.coo',prefix+'.out','1608'],stdout=f,stderr=subprocess.STDOUT,env=env,timeout=800)
except subprocess.TimeoutExpired:status='TIMEOUT800_NO_QQ_PROOF'
else:status='GF_KERNEL_COMPLETED_NOT_QQ_PROOF'if r.returncode==0 else'FAILED_NO_ADOPTION'
q={'status':status,'seconds':time.monotonic()-st,'raw_saved':Path(prefix+'.out.raw').exists(),'canonical_saved':Path(prefix+'.out.all').exists()};Path(prefix+'_run.json').write_text(json.dumps(q,indent=2)+'\n');print(q,flush=True)
