from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly,fmpq
s=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');xi,eta=pc.gens();d=json.loads(Path('work/3279_exact_scalar_branch_resultant_cover.json').read_text());polys=[fmpq_mpoly(p,pc)for p in d['branches'][1]['polynomials']];H30=fmpq_mpoly(json.loads(Path('work/3236_frame_40_target_0.json').read_text())['nonunit_multiplier_H'],pc);polys.append(H30)
def univ(p):
 dd={int(m[0]):c for m,c in p.to_dict().items()};v=[fmpq(0)]*(max(dd,default=0)+1)
 for k,c in dd.items():v[k]=c
 return fmpq_poly(v)
gcd=fmpq_poly([]);record=[]
for p in polys:
 a=univ(p.compose(xi,pc.constant(1)));record.append(str(a));gcd=a if not gcd else gcd.gcd(a)
gcd=gcd/gcd.leading_coefficient();B=univ((xi*eta*(xi**2-4*eta)*(eta-xi+1)*(9*eta-2*xi**2-xi+1)).compose(xi,pc.constant(1)));rest=gcd;steps=[]
while rest.degree()>0:
 q=rest.gcd(B);assert q.degree()>0;steps.append(str(q));rest,rem=divmod(rest,q);assert not rem
assert rest.degree()==0
report={'status':'EXACT_QQ_ETA1_LAST_SCALAR_CASE_ALL_OUTSIDE_R_PASS','eta':1,'specialized_G_R_J_H30':record,'common_gcd_xi':str(gcd),'base_F_at_eta1':str(B),'base_supported_division_factors':steps,'seconds':time.monotonic()-s};Path('work/3282_eta1_scalar_coverage.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
