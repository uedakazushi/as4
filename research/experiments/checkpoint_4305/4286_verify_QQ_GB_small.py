from pathlib import Path
import json,itertools,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('z',)+tuple('u'+str(j)for j in range(9)),ordering='degrevlex')
s=Path('work/4280_closed_q1_v11_one.txt').read_text().splitlines();a=s.index('MU3_v11_one_GENERATORS=24')+1;b=s.index('MU3_CURVE_QQ_GEOMETRY_DONE');G=[fmpq_mpoly(q.rstrip(','),ctx)for q in s[a:b]];assert len(G)==24;G=[g/g.leading_coefficient()for g in G];lt=[next(g.terms())[0]for g in G]
def mon(m,c=1):return ctx.from_dict({m:fmpq(c)})
def zero_remainder(f):
 while f:
  m,c=next(f.terms());j=next((j for j,l in enumerate(lt)if all(a>=b for a,b in zip(m,l))),None)
  if j is None:return False
  f-=mon(tuple(a-b for a,b in zip(m,lt[j])),c)*G[j]
 return True
for i,j in itertools.combinations(range(len(G)),2):
 l=tuple(max(a,b)for a,b in zip(lt[i],lt[j]));sp=mon(tuple(a-b for a,b in zip(l,lt[i])))*G[i]-mon(tuple(a-b for a,b in zip(l,lt[j])))*G[j];assert zero_remainder(sp),(i,j)
print('ALL276_QQ_BUCHBERGER_SPAIRS_ZERO',time.monotonic()-st,flush=True)
# Enumerate the standard monomials directly from the leading ideal.
seen={(0,)*10};queue=[(0,)*10]
while queue:
 m=queue.pop()
 for k in range(10):
  mm=list(m);mm[k]+=1;mm=tuple(mm)
  if mm in seen or any(all(a>=b for a,b in zip(mm,l))for l in lt):continue
  seen.add(mm);queue.append(mm);assert len(seen)<=8
assert len(seen)==8;print('EXACT_QQ_STANDARD_MONOMIAL_COUNT8',sorted(seen),flush=True)
# Negative control: adding the unit cannot have zero remainder in this proper ideal.
assert not zero_remainder(ctx.constant(1))
Path('work/4286_small_GB_check.json').write_text(json.dumps({'status':'PASS_QQ_BUCHBERGER_AND_STANDARD_MONOMIALS','S_pairs':276,'standard_monomials':[list(v)for v in sorted(seen)],'unit_negative_control_rejected':True,'seconds':time.monotonic()-st},indent=2)+'\n')
