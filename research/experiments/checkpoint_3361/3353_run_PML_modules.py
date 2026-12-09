from pathlib import Path
import subprocess,os,json,time
st=time.monotonic();env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';reports=[]
for label,target,limit in [('odd_M4',-1,45),('even_M5_targets',2955,150)]:
 name='work/3352_PML_'+label;dest='work/3353_PML_'+label;print('PML_KERNEL_START',label,'limit',limit,flush=True)
 try:
  with open(dest+'.log','w')as out:r=subprocess.run(['work/3351_pml_kernel_client',name+'.coo',dest+'.out',str(target)],env=env,stdout=out,stderr=subprocess.STDOUT,timeout=limit)
 except subprocess.TimeoutExpired:rec={'module':label,'status':'TIMEOUT_NO_CONCLUSION','limit':limit}
 else:rec={'module':label,'status':'PML_GF_KERNEL_COMPUTED_CHECK_OUTPUT_NOT_QQ_PROOF','returncode':r.returncode,'summary':Path(dest+'.log').read_text()[-1200:]}
 reports.append(rec);Path('work/3353_run_PML_modules.json').write_text(json.dumps({'status':'FINITE_FIELD_POLYNOMIAL_KERNEL_DISCOVERY_NOT_QQ_OR_CLOSED_NECESSITY','results':reports,'seconds':time.monotonic()-st},indent=2,default=int)+'\n');print('PML_KERNEL_RESULT',rec,time.monotonic()-st,flush=True)
 if label=='odd_M4'and(rec.get('returncode')!=0):break
