from pathlib import Path
import json,gzip,time,os,subprocess
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();prime=1004535809;ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');g=ctx.gens();raw=json.loads(gzip.decompress(Path('work/3364_PML_preconditioned_native.json.gz').read_bytes()));meta=json.loads(Path('work/3364_PML_preconditioned_M5.json').read_text());pf=[fmpq_mpoly(p,ctx)for p in raw['pf']];P=fmpq_mpoly(raw['P'],ctx);forms=[fmpq_mpoly(p,ctx)for p in raw['forms']];keys=raw['source_keys'];polys=[pf[k//12]*g[k%12]for k in keys]+[P*f*f for f in forms];mons=list(map(tuple,meta['compact_monomials']));where={m:i for i,m in enumerate(mons)};ds=[]
for p in polys:
 dd={}
 for m,c in p.to_dict().items():dd.setdefault(tuple(map(int,m[:12])),{})[int(m[-1])]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
 ds.append(dd)
with open('work/3377_PML_canonical_prime2.coo','w')as f:
 f.write(f'{prime} {len(ds)} {len(mons)} {sum(map(len,ds))}\n')
 for i,dd in enumerate(ds):
  for m,co in dd.items():f.write(f'{i} {where[m]} {max(co)+1} '+' '.join(str(co.get(k,0))for k in range(max(co)+1))+'\n')
print('TRUE_QQ_COEFFICIENTS_PRIME2_READY',len(ds),len(mons),time.monotonic()-st,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
try:
 with open('work/3377_PML_canonical_prime2.log','w')as f:r=subprocess.run(['work/3376_pml_canonical_kernel','work/3377_PML_canonical_prime2.coo','work/3377_PML_canonical_prime2.out','1665'],env=env,stdout=f,stderr=subprocess.STDOUT,timeout=900)
except subprocess.TimeoutExpired:rec={'status':'TIMEOUT_NO_CONCLUSION','limit':900}
else:rec={'status':'SECOND_CANONICAL_GF_PARAMETER_KERNEL_FULL14_IDENTITY_CHECK_NOT_QQ_PROOF','returncode':r.returncode}
rec['seconds']=time.monotonic()-st;Path('work/3377_prepare_run_canonical_prime2.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');print(rec)
