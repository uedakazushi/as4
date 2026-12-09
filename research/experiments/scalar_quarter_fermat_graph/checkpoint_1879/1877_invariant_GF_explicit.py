import sys,json,os,subprocess,time,resource,hashlib
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from exact_msolve_input import write_native_msolve_input,parse_expanded_integer_polynomial
from flint import fmpq_mpoly_ctx
name=sys.argv[1];file={'open':'work/1860_top_K_open.sing','pivot70':'work/1861_top_K_pivot70.sing','third_zero':'work/1863_top_K_third_zero.sing','invariant':'work/1875_invariant_top_K.sing'}[name];src=Path(file).read_text();names=src.split('ring r=0,(')[1].split('),dp;')[0].split(',');variables=s.symbols(' '.join(names));loc=dict(zip(names,variables));polys=src.split('ideal I=',1)[1].split(';',1)[0].split(',');context=fmpq_mpoly_ctx.get(tuple(names),ordering='lex');polys=[context.from_dict(parse_expanded_integer_polynomial(p,names)) for p in polys];base='work/1877_'+name;metadata=write_native_msolve_input(base+'.in',variables,polys,469762049);print('SAFE_MSOLVE_INPUT',name,metadata,'bytes',Path(base+'.in').stat().st_size,flush=True);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu');start=time.monotonic()
def limit():resource.setrlimit(resource.RLIMIT_AS,(4*1024**3,4*1024**3))
with open(base+'.stdout','w') as out,open(base+'.stderr','w') as err:
 try:
  rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',base+'.in','-o',base+'.out','-t','1','-v','2','-g','2','-l','2','-c','0'],env=env,stdout=out,stderr=err,timeout=180,preexec_fn=limit);status={'returncode':rr.returncode}
 except subprocess.TimeoutExpired:status={'timeout_seconds':180}
record={'name':name,'input_metadata':metadata,'status':status,'seconds':time.monotonic()-start,'input_sha256':hashlib.sha256(Path(base+'.in').read_bytes()).hexdigest(),'scope':'Finite field discovery ONLY,no QQ classification/exclusion assertion. Groebner output under-g2isfirstprime not a QQ proof.'};Path(base+'.json').write_text(json.dumps(record,indent=2)+'\n');print('SAFE_MSOLVE_DONE',name,record,flush=True)
if Path(base+'.out').exists():print(Path(base+'.out').read_text()[-1500:],flush=True)
