from pathlib import Path
import sys,os,subprocess,resource,time,json,gzip,hashlib,re
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from sympy.polys.modulargcd import _integer_rational_reconstruction
st=time.monotonic();names=('z','A','B','C','D','f','j','p','x','y');ctx=fmpq_mpoly_ctx.get(names);raw=Path('work/5151_Szero_V11zero_Gamma_satP.in').read_text().splitlines();sources=[q.strip()for q in '\n'.join(raw[2:]).split(',')];P=fmpq_mpoly(sources[-1],ctx);sources=sources[:-1]+[str(ctx.gen(0)*P-1)];I=[fmpq_mpoly(q,ctx)for q in sources];assert len(I)==32
base_script=Path('work/5154_Szero_V11zero_Singular_lift_65537.sing').read_text();env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
crt={};modulus=1;prime=1000000007;used=[]
for iteration in range(10):
 if iteration:prime=int(S.nextprime(prime))
 path=Path('work/5156_unit_lift_p'+str(prime));path.with_suffix('.sing').write_text(base_script.replace('ring rr=65537,','ring rr='+str(prime)+','))
 try:r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(path.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=30,preexec_fn=limit)
 except subprocess.TimeoutExpired as ex:print('PRIME_LIFT_TIMEOUT',prime,time.monotonic()-st,flush=True);break
 with gzip.GzipFile(str(path.with_suffix('.stdout.gz')),'wb',mtime=0)as f:f.write(r.stdout.encode())
 assert r.returncode==0 and'LIFT_VERIFIED_UNIT'in r.stdout,(prime,r.returncode,r.stdout[:500],r.stderr)
 polys={int(m.group(1))-1:fmpq_mpoly(m.group(2),ctx)for line in r.stdout.splitlines()if(m:=re.fullmatch(r'COEF (\d+) (.*)',line))};assert set(polys)==set(range(32));res={}
 for j,p in polys.items():
  for mon,co in p.to_dict().items():assert co.denominator==1;res[(j,mon)]=int(co.numerator)%prime
 inv=pow(modulus%prime,-1,prime)
 for key in set(crt)|set(res):crt[key]=crt.get(key,0)+modulus*((res.get(key,0)-crt.get(key,0))*inv%prime)
 modulus*=prime;used.append(prime);answer={};pending=0
 for key,co in crt.items():
  q=_integer_rational_reconstruction(int(co),int(modulus),S.ZZ)
  if q is None:pending+=1
  else:answer[key]=q
 print('UNIT_LIFT_CRT',len(used),'bits',modulus.bit_length(),'terms',len(crt),'pending',pending,'seconds',time.monotonic()-st,flush=True)
 if pending:continue
 coeffs=[]
 for j in range(32):coeffs.append(fmpq_mpoly({mon:str(co)for(kk,mon),co in answer.items()if kk==j and co},ctx))
 total=ctx.constant(0)
 for a,b in zip(I,coeffs):total+=a*b
 print('UNIT_LIFT_EXACT_QQ_REMAINDER_TERMS',len(total.to_dict()),'verified',total==ctx.constant(1),time.monotonic()-st,flush=True)
 if total!=ctx.constant(1):continue
 report={'status':'PASS_EXACT_QQ_SZERO_V11ZERO_UNIT_IDENTITY_MOD_GAMMA','variables':names,'sources':sources,'coefficients':[str(p)for p in coeffs],'discovery_primes':used,'CRT_bits':modulus.bit_length(),'identity_sum_sources_times_coefficients_equals_one':True,'finite_field_not_an_assumption':True,'seconds':time.monotonic()-st}
 with gzip.GzipFile('work/5156_Szero_V11zero_QQ_unit_witness.json.gz','wb',mtime=0)as f:f.write((json.dumps(report,indent=2)+'\n').encode())
 print(report['status'],report['seconds'],flush=True);break
else:print('UNIT_QQ_RECONSTRUCTION_NOT_COMPLETED',time.monotonic()-st,flush=True)
