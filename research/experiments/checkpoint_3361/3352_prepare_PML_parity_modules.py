from pathlib import Path
import json,gzip,time,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
st=time.monotonic();prime=998244353;ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');g=ctx.gens();meta=json.loads(Path('work/3323_formIII_double_parity_sparse.json').read_text());raw=json.loads(gzip.decompress(Path('work/3325_formIII_parity_even_normalized.data.json.gz').read_bytes()));pf=[fmpq_mpoly(p,ctx)for p in raw['pf']];P=fmpq_mpoly(raw['P'],ctx);forms=[fmpq_mpoly(p,ctx)for p in raw['forms']]
def write(name,ps,ids,target_start):
 ds=[]
 for p in ps:
  dd={}
  for m,c in p.to_dict().items():dd.setdefault(tuple(map(int,m[:12])),{})[int(m[-1])]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
  ds.append(dd)
 mons=sorted(set(m for dd in ds for m in dd));where={m:i for i,m in enumerate(mons)};entries=sum(len(dd)for dd in ds)
 with open(name+'.coo','w')as out:
  out.write(f'{prime} {len(ds)} {len(mons)} {entries}\n')
  for i,dd in enumerate(ds):
   for m,co in dd.items():out.write(f'{i} {where[m]} {max(co)+1} '+' '.join(str(co.get(k,0))for k in range(max(co)+1))+'\n')
 Path(name+'.json').write_text(json.dumps({'status':'EXACT_QQ_TO_GF_COEFFICIENT_MODULE_INPUT_NOT_PROOF','prime':prime,'source_indices':ids,'target_start':target_start,'rows':len(ds),'columns':len(mons),'compact_monomials':mons,'entries':entries,'seconds':time.monotonic()-st},indent=2,default=int)+'\n');print('PML_INPUT_READY',name,len(ds),len(mons),entries,time.monotonic()-st,flush=True)
ids=[i for i,sg in enumerate(meta['pf_parity'])if sg==-1];write('work/3352_PML_odd_M4',[pf[i]for i in ids],ids,-1)
indices=raw['sources'];ss=[pf[i]*g[j]for i,j in indices];tt=[P*f*f for f in forms];write('work/3352_PML_even_M5_targets',ss+tt,indices,len(ss))
