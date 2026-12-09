from pathlib import Path
import json,time
from flint import fmpq_poly
src=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_two_filtration_degree14_open.py').read_text();stop=src.index('from apolar_native_quadratic_filtration import certify');exec(compile(src[:stop],'original_axis_six_points','exec'))
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
D=json.load(open('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_two_filtration_degree14_open_certificate.json'));target_q=D['remaining_q_exclusion_factors'][-2:];assert[len(v)-1 for v in target_q]==[5,3]
hpoly=fmpq_poly([0,1]);z=hpoly**3;target=fmpq_poly([1])
for coeff in target_q:
 deg=len(coeff)-1;target*=sum((c*(1-z)**(3*j)*z**(deg-j)for j,c in enumerate(coeff)),fmpq_poly([]))
assert target.degree()==72 and target.gcd(target.derivative())==fmpq_poly([1])
def poly(q):
 dc=q.to_dict();n=max(m[0]for m in dc);return fmpq_poly([dc.get((j,),0)for j in range(n+1)])
passed=set();rejected=[]
def unit_gaussian(b):
 num=b.real*b.real+b.imag*b.imag;key=(str(num),str(b.den))
 if key in passed:return
 a=poly(num).gcd(target);c=poly(b.den).gcd(target)
 if a.degree()>0 or c.degree()>0:
  rejected.append([a.degree(),c.degree()]);raise NonUnitPivotError('target norm numerator/denominator gcd degrees '+str(rejected[-1]))
 passed.add(key)
def callback(n):unit_gaussian(n.norm().norm())
# Reuse the complete original input localization list, excluding only the actual pivot norms.
a=src.index('import functools',stop);b=src.index('for nn in norms+[P]:',a);exec(compile(src[a:b],'all_original_regular_input_conditions','exec'))
v=P.norm().norm();remember(v.den);remember(v.real*v.real+v.imag*v.imag)
for pp in excluded:
 q=fmpq_mpoly(pp,B.context);assert poly(q).gcd(target)==fmpq_poly([1]),('InputNotUnit',pp)
print('ALL_INPUT_COEFFICIENTS_TOWER_DISCRIMINANTS_AND_P_UNIT_ON_TARGET',len(excluded),flush=True)
try:result=certify(wd,Q,sampleQ,prime,spaces,points,table,int(ref['full']),unit_callback=callback,unit_pivot_search=True,pivot_priority='lex')
except NonUnitPivotError as exc:
 rep={'status':'NO_GLOBAL_UNIT_MINOR_FOUND_FOR_CURRENT_FILTRATION_NOT_NON_AS','error':str(exc),'rejected_norm_gcd_degrees':rejected,'seconds':time.monotonic()-begin};Path('work/3738_targeted_pivot_unit_search.json').write_text(json.dumps(rep,indent=2)+'\n');print(rep['status'],rep['error'],rep['seconds'],flush=True)
else:
 norms=result.pop('pivot_norms');assert len(norms)==197
 rep={'status':'PASS_ALL_TARGETED_197_UNIT_NORMS_ON_B5_C3_ROOTS','filtration':result,'pivot_norms':[enc4(n)for n in norms],'target_modulus_coefficients':[str(c)for c in target.coeffs()],'input_unit_polynomials':sorted(excluded),'rejected_norm_gcd_degrees':rejected,'unit_norm_count':len(norms),'seconds':time.monotonic()-begin};Path('work/3738_targeted_pivot_unit_search.json').write_text(json.dumps(rep,separators=(',',':'))+'\n');print(rep['status'],rep['seconds'],flush=True)
