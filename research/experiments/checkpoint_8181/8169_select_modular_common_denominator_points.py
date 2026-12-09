"""Find diagnostic F_p points on both residual denominator curves; no char0 claim."""
from pathlib import Path
import json,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly
r=json.load(open('work/7818_frozen_generic_L_denominator_S21_division.json'));text=r['records'][0]['remaining_denominator'];ctx=fmpq_mpoly_ctx.get(('k','tau'));D=fmpq_mpoly(text,ctx);coeffs={(int(a),int(b)):q for(a,b),q in D.to_dict().items()};assert D.degrees()==(39,39)
def units(k,t,p):
 return [x%p for x in [k,t,t-2,t-4,k*k-k*t+2*k+1,k-1,k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6,k-2,2*k-1,k-8,8*k-1,k-3,3*k-1,k-5,5*k-1,k+2,2*k+1,k+5,5*k+1]]
points=[];counts=[]
for p in [101,103,107,109,127,131,137,139,149,151,157,163]:
 reduced={(a,b):(int(q.numerator)%p)*pow(int(q.denominator)%p,-1,p)%p for(a,b),q in coeffs.items()};assert any(reduced.values())
 roots={}
 for k in range(1,p):
  ct=[]
  for b in range(40):
   value=0
   for a in range(39,-1,-1):value=(value*k+reduced.get((a,b),0))%p
   ct.append(value)
  z=set()
  for t in range(p):
   value=0
   for c in reversed(ct):value=(value*t+c)%p
   if value==0:z.add(t)
  roots[k]=z
 n=0
 for k in range(1,p):
  inv=pow(k,-1,p)
  for t in sorted(roots[k]&roots[inv]):
   u=units(k,t,p)
   if not all(u):continue
   for x in [k,inv]:assert sum(c*pow(x,a,p)*pow(t,b,p)for(a,b),c in reduced.items())%p==0
   points.append(dict(p=p,k=k,tau=t,known_S21_values=u));n+=1
 counts.append(dict(p=p,common_points_with_all_S21_units=n))
chosen=points[:24];assert chosen,'No admissible rational finite-field common point found in this bounded prime list.'
literal=str(len(chosen))+'\n'+''.join(f'{v["p"]} {v["k"]} {v["tau"]}\n'for v in chosen);spec='work/8169_modular_common_points.txt';Path(spec).write_text(literal)
report=dict(status='DIAGNOSTIC_FINITE_FIELD_COMMON_DENOMINATOR_POINTS_ALL_S21_NONZERO_NO_CHAR0_CLAIM',D_literal_sha256=hashlib.sha256(text.encode()).hexdigest(),D_bidegrees=[39,39],point_count=len(chosen),total_found=len(points),points=chosen,prime_counts=counts,point_list_file=spec,point_list_sha256=hashlib.sha256(literal.encode()).hexdigest(),full_original_rank_and_target_membership_not_checked=True,char0_existence_rank_or_nonmembership_not_claimed=True)
Path('work/8169_modular_common_points.json').write_text(json.dumps(report,indent=2)+'\n');print('COMMON_D_DREF_Fp_POINTS',len(chosen),'total',len(points),counts)
