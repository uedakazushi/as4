from pathlib import Path
import os,subprocess,json,time
st=time.monotonic();base=Path('work/3352_prepare_PML_parity_modules.py').read_text();base=base[:base.index("indices=raw['sources']")];reports=[]
for pnum,prime in enumerate([998244353,1004535809],1):
 prefix='work/3375_even_M4_prime'+str(pnum);script=base.replace('prime=998244353','prime='+str(prime)).replace("if sg==-1]","if sg==1]").replace('work/3352_PML_odd_M4',prefix);exec(compile(script,'fresh_QQ_even_quartic_FFTprime'+str(prime),'exec'))
 env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
 try:
  with open(prefix+'.log','w')as f:r=subprocess.run(['work/3370_pml_guarded_interpolation',prefix+'.coo',prefix+'.out','0'],env=env,stdout=f,stderr=subprocess.STDOUT,timeout=45)
 except subprocess.TimeoutExpired:rec={'prime':prime,'status':'TIMEOUT_NO_CONCLUSION','limit':45}
 else:rec={'prime':prime,'returncode':r.returncode,'status':'GF_EVEN_QUARTIC_KERNEL_ONLY_NOT_QQ','summary':Path(prefix+'.log').read_text()[-1000:]}
 reports.append(rec);print('EVEN_M4_PML',rec,flush=True)
Path('work/3375_PML_even_M4_two_primes.json').write_text(json.dumps({'status':'TWO_GF_KERNEL_DISCOVERY_NOT_QQ_PROOF','results':reports,'seconds':time.monotonic()-st},indent=2,default=int)+'\n')
