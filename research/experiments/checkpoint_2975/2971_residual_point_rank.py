from pathlib import Path
import json
from flint import fmpq_mpoly,fmpq_mpoly_ctx,nmod_mat
ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(j)for j in range(12)]+['xi','eta']),ordering='lex');d=json.loads(Path('work/2968_global_P_linear_targets.json').read_text());prime=1000000007;result=[]
for xx,ee in [(3,5),(7,11)]:
 rows=[];allmon=set();inverses={}
 for rec in d['targets']:
  rr=rec['residual'];p=fmpq_mpoly(rr['polynomial'],ctx);row={}
  for m,c in p.to_dict().items():
   den=int(c.denominator)
   if den not in inverses:inverses[den]=pow(den,-1,prime)
   key=m[:12];co=int(c.numerator)*inverses[den]*pow(xx,int(m[-2])+rr['xi_shift'],prime)*pow(ee,int(m[-1])+rr['eta_shift'],prime)%prime;row[key]=(row.get(key,0)+co)%prime
  rows.append(row);allmon.update(row)
 mons=sorted(allmon);rank=nmod_mat([[r.get(m,0)for m in mons]for r in rows],prime).rank();result.append({'point':[xx,ee],'prime':prime,'residual_rank':rank});print('TARGET_RESIDUAL_POINT_RANK',xx,ee,rank,flush=True)
Path('work/2971_residual_point_rank.json').write_text(json.dumps({'status':'POINT_GF_DIAGNOSTIC_ONLY','basis_count':d['basis_count'],'results':result},indent=2)+'\n')
