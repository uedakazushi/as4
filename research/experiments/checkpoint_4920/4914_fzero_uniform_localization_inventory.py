from pathlib import Path
import sys,json,time,itertools
import sympy as S
from flint import fmpq_poly
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import full_norm
from first_I_tzero_resonant_quartic import build_candidate,original_tensors
st=time.monotonic();hs=S.Symbol('h');B=GaussianMultivariateFunctionField(hs);K=NativeQuadraticFunctionField(B,2);h=K(B(hs));r=K.generator;model=build_candidate(Path.cwd(),K,h,r);w=original_tensors(model,K)[0]['tensor'];polys={}
def walk(v):
 if isinstance(v,GaussianMultivariateFraction):polys[str(v.den)]=v.den
 else:walk(v.a);walk(v.b)
for v in model['V']+w+[model['P'],model['auxiliary_denominator']]:walk(v)
for v in [model['P'],model['auxiliary_denominator']]:
 n=full_norm(v);assert n;walk(n);poly=n.real*n.real+n.imag*n.imag;polys[str(poly)]=poly
factors={}
for pol in polys.values():
 d=pol.to_dict();deg=max(e[0]for e in d);p=fmpq_poly([d.get((j,),0)for j in range(deg+1)])
 for f,m in p.factor()[1]:
  if f.degree()>0:f=f/f.leading_coefficient();factors[tuple(map(str,f.coeffs()))]=f
print('CANDIDATE_REGULAR_PUNIT_INVENTORY',[(f.degree(),str(f))for f in factors.values()],time.monotonic()-st,flush=True)
report={'status':'PASS_EXACT_FZERO_CANDIDATE_AND_TENSOR_REGULARITY_PUNIT_EXCLUSION_INVENTORY','factor_count':len(factors),'squarefree_degree':sum(f.degree()for f in factors.values()),'factors':[list(k)for k in sorted(factors,key=lambda k:(len(k),k))],'AS_sufficiency_at_closed_coefficients_proved':False,'seconds':time.monotonic()-st};Path('work/4914_fzero_uniform_localization_inventory_verified.json').write_text(json.dumps(report,indent=2)+'\n')
