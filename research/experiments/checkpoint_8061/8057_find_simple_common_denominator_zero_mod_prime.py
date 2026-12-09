"""A simple GF(p) common zero outside S21 admits a characteristic-zero Hensel lift."""
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_poly
import json,time,math
start=time.monotonic();r=json.load(open('work/7818_frozen_generic_L_denominator_S21_division.json'))
ctx=fmpq_mpoly_ctx.get(('k','tau'));D=fmpq_mpoly(r['records'][0]['remaining_denominator'],ctx)
coeff=D.to_dict();den=math.lcm(*(int(q.denominator)for q in coeff.values()));ints={(int(a),int(b)):int(q.numerator)*(den//int(q.denominator))for(a,b),q in coeff.items()};content=math.gcd(*(abs(v)for v in ints.values()));ints={ex:v//content for ex,v in ints.items()};dk=max(a for a,b in ints);rev={(dk-a,b):v for(a,b),v in ints.items()}
def values(a,b):
 return[a,b,b-2,b-4,a*a-a*b+2*a+1,a-1,a+1,(a+5)*b-6*a+6,(5*a+1)*b+6*a-6,a-2,2*a-1,a-8,8*a-1,a-3,3*a-1,a-5,5*a-1,a+2,2*a+1,a+5,5*a+1]
def evaluate(poly,a,b,p,dx=0,dy=0):
 total=0
 for(i,j),q in poly.items():
  if i<dx or j<dy:continue
  if dx:q*=i
  if dy:q*=j
  total+=q*pow(a,i-dx,p)*pow(b,j-dy,p)
 return total%p
def fiber(poly,a,p):
 out=[0]*(max(b for x,b in poly)+1)
 for(i,j),q in poly.items():out[j]=(out[j]+q*pow(a,i,p))%p
 return nmod_poly(out,p)
def roots(poly,p):
 if poly.degree()<1:return[]
 X=nmod_poly([0,1],p);h=poly.gcd(pow(X,p,poly)-X)
 return[(-int(f[0])*pow(int(f[1]),-1,p))%p for f,m in h.factor()[1]if f.degree()==1]
reports=[];found=None
for p in [1009,1013,1019]:
 nc=nmod_mpoly_ctx.get(('k','tau'),p);A=nc.from_dict({ex:q%p for ex,q in ints.items()});B=nc.from_dict({ex:q%p for ex,q in rev.items()})
 res=A.resultant(B,'tau');assert res
 cs={int(a):int(q)for(a,b),q in res.to_dict().items()if int(b)==0};assert len(cs)==len(res)
 raw=[0]*(max(cs)+1)
 for a,q in cs.items():raw[a]=q
 R=nmod_poly(raw,p);rr=roots(R,p);summary=dict(p=p,resultant_k_degree=int(R.degree()),rational_k_roots=rr,seconds=time.monotonic()-start);reports.append(summary)
 print('DENOMINATOR_RECIPROCAL_RESULTANT',p,R.degree(),len(rr),time.monotonic()-start,flush=True)
 for a in rr:
  for b in roots(fiber(ints,a,p).gcd(fiber(rev,a,p)),p):
   units=[v%p for v in values(a,b)]
   if not all(units):continue
   jac=[[evaluate(F,a,b,p,dx=1),evaluate(F,a,b,p,dy=1)]for F in [ints,rev]];det=(jac[0][0]*jac[1][1]-jac[0][1]*jac[1][0])%p
   if not det:continue
   assert evaluate(ints,a,b,p)==evaluate(rev,a,b,p)==0
   found=dict(p=p,k_mod_p=a,tau_mod_p=b,all21_factor_values_mod_p=units,jacobian_mod_p=jac,jacobian_determinant_mod_p=det,primitive_D_integer_terms=[[i,j,str(q)]for(i,j),q in ints.items()],reciprocal_D_integer_terms=[[i,j,str(q)]for(i,j),q in rev.items()])
   break
  if found:break
 if found or time.monotonic()-start>75:break
result=dict(status='SIMPLE_COMMON_DENOMINATOR_ZERO_OUTSIDE_S21_FOUND_HENSEL_PROOF_OBLIGATION'if found else'NO_SIMPLE_GF_POINT_FOUND_IN_THE_BOUNDED_PRIME_SCAN',records=reports,point=found,seconds=time.monotonic()-start,original_AS_candidate_or_counterexample_claim=False,original_target_membership_claim=False,char0_obstruction_requires_independent_integer_checks_and_Hensel_argument=True)
Path('work/8057_reciprocal_denominator_simple_point.json').write_text(json.dumps(result,indent=2)+'\n')
print(result['status'],None if found is None else(found['p'],found['k_mod_p'],found['tau_mod_p']),flush=True)
