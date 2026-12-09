from pathlib import Path
import os,subprocess,time,json
st=time.monotonic();env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
try:
 with open('work/3376_PML_canonical_prime1.log','w')as f:r=subprocess.run(['work/3376_pml_canonical_kernel','work/3364_PML_preconditioned_M5.coo','work/3376_PML_canonical_prime1.out','1665'],env=env,stdout=f,stderr=subprocess.STDOUT,timeout=900)
except subprocess.TimeoutExpired:rec={'status':'TIMEOUT_NO_CONCLUSION','limit':900}
else:rec={'status':'CANONICAL_GF_PARAMETER_KERNEL_FULL14_IDENTITY_CHECK_NOT_QQ_PROOF','returncode':r.returncode}
rec['seconds']=time.monotonic()-st;Path('work/3376_run_canonical_PML_prime1.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');print(rec)
