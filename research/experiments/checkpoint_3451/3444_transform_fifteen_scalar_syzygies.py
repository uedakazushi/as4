from pathlib import Path
import sys,json,gzip,time,sympy as s
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();exec(compile(Path('work/3303_univariate_coefficient_RF.py').read_text(),'exact_RF','exec'));ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');g=ctx.gens();old=json.loads(gzip.decompress(Path('work/3325_formIII_parity_even_normalized.data.json.gz').read_bytes()));new=json.loads(gzip.decompress(Path('work/3364_PML_preconditioned_native.json.gz').read_bytes()));prim=json.loads(Path('work/3326_formIII_primitive_sparse_kernel.json').read_text());oldpf=[fmpq_mpoly(p,ctx)for p in old['pf']];newpf=[fmpq_mpoly(p,ctx)for p in new['pf']];D=4*g[-1]**3*(g[-1]+1);cf=[fmpq_mpoly(c.replace('**','^'),ctx)for c in prim['column_contents']];sub=[g[i]*(D//cf[i])for i in range(12)]+[g[-1]];ratios=[]
for p,q in zip(oldpf,newpf):
 pp=p.compose(*sub)
 if not q:assert not pp;ratios.append(ctx.constant(1));continue
 ratio,rem=divmod(pp,q);assert not rem and all(not any(m[:12])for m in ratio.monoms());ratios.append(ratio)
print('PASS_ALL495_UNIT_COORDINATE_PF_TRANSFORMS',time.monotonic()-st,flush=True)
records=[]
for name in ['work/3360_lift_PML_odd_popov_CRT_QQ.json','work/3435_even_popov_CRT_QQ.json']:
 data=json.loads(Path(name).read_text());assert all(r['exact_QQ_original_source_syzygy']for r in data['reports']);ids=data['source_indices']
 for number,row in enumerate(data['weights']):
  weights={ids[j]:fmpq_mpoly(text,ctx)*ratios[ids[j]]for j,text in row};content=None
  for p in weights.values():content=p if content is None else content.gcd(p)
  if content:weights={k:p//content for k,p in weights.items()if p}
  total=sum((newpf[k]*p for k,p in weights.items()),ctx.constant(0));assert not total
  pols={k:next(iter(polynomial_coefficients(p).values())).n for k,p in weights.items()};assert all(len(polynomial_coefficients(p))==1 and not any(next(iter(polynomial_coefficients(p))))for p in weights.values());records.append({'parity':-1 if '3360_'in name else 1,'row':number,'weights':{str(k):list(map(str,p))for k,p in pols.items()}});print('PASS_SCALAR_SYZYGY_PRIMITIVE',len(records),max(p.degree()for p in pols.values()),time.monotonic()-st,flush=True)
out={'status':'PASS_ALL15_EXACT_GLOBAL_PRIMITIVE_SCALAR_PF_SYZYGIES','rows':records,'seconds':time.monotonic()-st};Path('work/3444_primitive_fifteen_scalar_syzygies.json.gz').write_bytes(gzip.compress(json.dumps(out).encode()));print(out['status'],time.monotonic()-st,flush=True)
