from pathlib import Path
import os,subprocess,time,json
st=time.monotonic();env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';reports=[]
for label,src,target,limit in [('smoke','work/3351_smoke_input.txt',0,10),('odd_M4','work/3352_PML_odd_M4.coo',0,30),('preconditioned_M5','work/3364_PML_preconditioned_M5.coo',1665,600)]:
 name='work/3369_PML_'+label;print('PML_INTERPOLATION_THREADED_START',label,'limit',limit,flush=True)
 try:
  with open(name+'.log','w')as f:r=subprocess.run(['work/3369_pml_interpolation_threaded',src,name+'.out',str(target)],env=env,stdout=f,stderr=subprocess.STDOUT,timeout=limit)
 except subprocess.TimeoutExpired:rec={'case':label,'status':'TIMEOUT_NO_CONCLUSION','limit':limit}
 else:rec={'case':label,'status':'GF_POLYNOMIAL_KERNEL_FULL_IDENTITY_CHECK_NOT_QQ_PROOF','returncode':r.returncode,'summary':Path(name+'.log').read_text()[-1000:]}
 reports.append(rec);Path('work/3369_run_PML_threaded_interpolation.json').write_text(json.dumps({'status':'PML_ZLS_INTERPOLATION_8_THREADS_BOUNDED_EXPERIMENT','results':reports,'seconds':time.monotonic()-st},indent=2,default=int)+'\n');print('PML_INTERPOLATION_RESULT',rec,time.monotonic()-st,flush=True)
 if rec.get('returncode')!=0:break
