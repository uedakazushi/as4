from pathlib import Path
import json,gzip,time,collections
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();prime=1000000007;ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');g=ctx.gens();D=json.loads(gzip.decompress(Path('work/3326_formIII_primitive_sparse_kernel.data.json.gz').read_bytes()));pf=[fmpq_mpoly(p,ctx)for p in D['pf']];pp=fmpq_mpoly(D['P'],ctx);sp=list(g);sp[-1]=ctx.constant(3);ds=[]
for p in pf:
 dd={m[:12]:int(c.numerator)*pow(int(c.denominator),-1,prime)%prime for m,c in p.compose(*sp).to_dict().items()};ds.append(dd)
report=[]
for var in range(12):
 mons=sorted(set(m for dd in ds for m in dd if not m[var]));where={m:i for i,m in enumerate(mons)};M=nmod_mat(len(mons),495,prime)
 for j,dd in enumerate(ds):
  for m,c in dd.items():
   if not m[var]:M[where[m],j]=c
 R,rank=M.rref();rec={'coordinate':var,'restricted_rank':rank,'implied_cubic_dimension':480-rank,'individual_divisible':[i for i,p in enumerate(pf)if all(m[var]for m in p.monoms())]};report.append(rec);print('COORDINATE_RESTRICTION',rec,time.monotonic()-st,flush=True)
Path('work/3334_formIII_v9_restriction_GF.json').write_text(json.dumps({'status':'GF_POINT_RESTRICTION_RANK_DISCOVERY_NOT_QQ_PROOF','lambda':3,'prime':prime,'results':report,'seconds':time.monotonic()-st},indent=2,default=int)+'\n')
