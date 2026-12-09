from pathlib import Path
import json,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();s=json.load(open('work/6300_two_parameter_double_root_original_source.json'));ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k','tau'));uc=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k',));fc=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12)))
def group(p):
 out={}
 for ex,c in p.to_dict().items():out.setdefault(tuple(map(int,ex[:12])),{})[int(ex[12])]=c
 return {e:fmpq_poly([v.get(j,0)for j in range(max(v)+1)])for e,v in out.items()}
def unit_ratio(p,q):
 a,b=group(p),group(q)
 if not a or not b:assert a==b;return {'both_zero':True}
 key=next(iter(b));N=a.get(key,fmpq_poly([]));D=b[key];g=N.gcd(D);assert g;N//=g;D//=g;lc=D.leading_coefficient();N/=lc;D/=lc
 assert N and D and sum(bool(c)for c in N.coeffs())==sum(bool(c)for c in D.coeffs())==1,'SPECIALIZATION_RATIO_NOT_K_UNIT'
 assert set(a)==set(b)and all(a[e]*D==b[e]*N for e in a),'UNIVARIATE_SPECIALIZATION_NOT_IDENTICAL'
 return {'n':list(map(str,N.coeffs())),'d':list(map(str,D.coeffs()))}
reports=[]
for value,path in [(2,'work/6207_tau2_univariate_source.json'),(4,'work/6189_tau4_univariate_source.json')]:
 known=json.load(open(path));images=list(uc.gens())+[uc.constant(value)];left=s['congruence_C_upper']+s['quadrics']+s['original_all495_Pf8']+[s['P']];right=known['congruence_C_upper']+known['quadrics']+known['original_all495_Pf8']+[known['P']];ratios=[]
 for p,q in zip(left,right):ratios.append(unit_ratio(fmpq_mpoly(p,ctx).compose(*images),fmpq_mpoly(q,uc)))
 Cratios=[r for r in ratios[:66]if not r.get('both_zero')];assert Cratios and all(r==Cratios[0]for r in Cratios),'C_CONGRUENCE_NOT_ONE_GLOBAL_UNIT_SCALE'
 reports.append({'tau':value,'all_Q15_Pf495_P_and_C66_exact_unit_proportional':len(ratios),'C_common_unit_ratio':Cratios[0],'all_ratios_k_monomial_units':True});print('PASS_TWO_PARAMETER_FIXED_TAU_CONTROL',value,len(ratios),'seconds',time.monotonic()-st,flush=True)
known=json.load(open('work/6301_k2_tau3_source.json'));images=list(fc.gens())+[fc.constant(2),fc.constant(3)];left=s['congruence_C_upper']+s['quadrics']+s['original_all495_Pf8']+[s['P']];right=known['congruence_C_upper']+known['quadrics']+known['original_all495_Pf8']+[known['P']]
for p,q in zip(left,right):
 p=fmpq_mpoly(p,ctx).compose(*images);q=fmpq_mpoly(q,fc)
 if not p or not q:assert p==q;continue
 e=next(iter(q.to_dict()));ratio=p.to_dict().get(e,0)/q.to_dict()[e];assert ratio and p==ratio*q,'FIXED_K2_TAU3_SOURCE_CONTROL_MISMATCH'
out={'status':'PASS_TWO_PARAMETER_ORIGINAL_SOURCE_EXACT_SPECIALIZATIONS_TO_TAU2_TAU4_AND_FRESH_K2_TAU3_ALL_Q_PF_P_C','univariate_controls':reports,'k2_tau3_all577_conditions_exact_QQ_constant_proportional':len(left),'seconds':time.monotonic()-st,'scope':'ExactsourcebindingONLY, notallclosednecessity/classification. Onlyκτunitparametercontents removed; allotherparameterspreserved.'};Path('work/6302_two_parameter_source_specialization_controls.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',out['seconds'],flush=True)
