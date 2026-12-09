from pathlib import Path
from collections import Counter
import json,math,time
from flint import nmod_mpoly_ctx,nmod_mpoly,fmpq_mpoly_ctx,fmpq_mpoly,fmpq
st=time.monotonic();prime=469762049;mc=nmod_mpoly_ctx.get(('k','tau'),prime);qc=fmpq_mpoly_ctx.get(('k','tau'));vc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));source=json.load(open('work/6018_quadric_double_kernel_GF_verified.json'));mons=json.load(open('work/6017_quadric_monomial_rows.json'))['monomials']
def rr(a):
 a%=prime;bound=math.isqrt(prime//2);r0,r1=prime,a;t0,t1=0,1
 while abs(r1)>bound:
  q=r0//r1;r0,r1=r1,r0-q*r1;t0,t1=t1,t0-q*t1
 if not t1 or abs(t1)>bound or math.gcd(r1,t1)!=1:raise ValueError('not reconstructible')
 if t1<0:r1,t1=-r1,-t1
 assert(r1-a*t1)%prime==0
 return fmpq(r1,t1)
records=[]
for j in[0,1,8]:
 vector=[nmod_mpoly(s,mc)for s in source['quadric_coefficient_columns'][j]];terms=[(r,e,int(c))for r,p in enumerate(vector)for e,c in p.to_dict().items()];counts=Counter(min(c,prime-c)for r,e,c in terms);norms=[c for c,n in counts.most_common(6)];lift=None
 for normalizer in norms:
  inv=pow(normalizer,-1,prime);dd=[{}for _ in range(45)]
  try:
   for r,e,c in terms:dd[r][e]=rr(c*inv%prime)
  except ValueError:continue
  lift=[qc.from_dict(d)for d in dd];break
 assert lift is not None,('NO_SMALL_LIFT',j)
 allcoeff=[c for p in lift for c in p.to_dict().values()];D=math.lcm(*(int(c.denominator)for c in allcoeff));G=math.gcd(*(abs(int(c*D))for c in allcoeff));lift=[p*D/G for p in lift];d={}
 for mon,p in zip(mons,lift):
  for e,c in p.to_dict().items():d[tuple(mon)+tuple(e)]=c
 poly=vc.from_dict(d);factor=poly.factor();record={'modular_source_column':j,'normalizer':normalizer,'coefficients':list(map(str,lift)),'quadric':str(poly),'factors':[[str(p),int(e)]for p,e in factor[1]],'parameter_degrees':[max(int(p.degrees()[i])for p in lift if p)for i in range(2)],'terms':len(poly)};records.append(record);print('SMALL_QUADRIC_LIFT_PROPOSAL',j,'terms',len(poly),'parameterdegrees',record['parameter_degrees'],'factors',[(len(p),int(e))for p,e in factor[1]],flush=True)
report={'status':'THREE_SMALL_QQ_COEFFICIENT_LIFTS_FROM_ONE_PRIME_PROPOSALS_ONLY','prime':prime,'records':records,'seconds':time.monotonic()-st};Path('work/6023_small_quadric_QQ_lift_proposals.json').write_text(json.dumps(report,indent=2)+'\n')
