from pathlib import Path
import ast
s=Path('work/4916_resonant_fzero_finite_Koszul.py').read_text();tree=ast.parse(Path('work/4629_candidate_finite_filtration.py').read_text());old=Path('work/4629_candidate_finite_filtration.py').read_text();functions=[]
for node in tree.body:
 if isinstance(node,ast.FunctionDef) and node.name in ['echelon','null','point_quadratic']:
  t=ast.get_source_segment(old,node).replace('F(ii)','F(F.base(S.I))').replace('Q=NativeQuadraticFunctionField(F,b*b-4*c);assert Q.square\n q=(-Q(b)+Q.generator)/2',"disc=b*b-4*c;Q=NativeQuadraticFunctionField(F,disc) if disc else F\n q=(-Q(b)+Q.generator)/2 if disc else -b/2");functions.append(t)
start=s.index('st=time.monotonic();');end=s.index('report={');body=s[start:end].replace('build_candidate(Path.cwd(),F,h,r)','build_candidate(root,F,h,r)').replace("json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'))","json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json').read_text())")
body=body.replace("original=original_tensors(model,F)[0];R=original['relation_frame'];W=original['tensor'];", "tensors=original_tensors(model,F);original=tensors[0];R=original['relation_frame'];W=original['tensor'];")
extra='''assert Q is F and len(norms)==197 and len(result['basis_trace'])==154
# Gaussian conjugation transfers the complete localized filtration to the other sign.
def conj_i(v):
 if isinstance(v,GaussianMultivariateFraction):return GaussianMultivariateFraction(v.K,v.real,-v.imag,v.den,False)
 return NativeQuadraticFraction(v.F,conj_i(v.a),conj_i(v.b))
assert all(conj_i(a)==b for a,b in zip(W,tensors[1]['tensor']))
assert all(conj_i(a)==b for row,other in zip(R,tensors[1]['relation_frame']) for a,b in zip(row,other))
polys={}
def put(p):
 assert p;polys[str(p)]=p
def walk(v):
 if isinstance(v,GaussianMultivariateFraction):put(v.den)
 else:walk(v.a);walk(v.b)
for v in model['V']+W+[model['P'],model['auxiliary_denominator']]+[v for row in points for v in row]:walk(v)
for v in [model['P'],model['auxiliary_denominator']]+norms:
 nn=full_norm(v);assert nn;walk(nn);put(nn.real*nn.real+nn.imag*nn.imag)
factors={}
for pol in polys.values():
 d=pol.to_dict();degree=max(ex[0]for ex in d);pp=fmpq_poly([d.get((j,),0)for j in range(degree+1)])
 for fac,mul in pp.factor()[1]:
  if fac.degree()>0:fac=fac/fac.leading_coefficient();factors[tuple(map(str,fac.coeffs()))]=fac
D=fmpq_poly([1])
for key in sorted(factors,key=lambda k:(len(k),k)):D*=factors[key]
assert D.degree()==133 and len(factors)==15 and D.gcd(D.derivative()).degree()==0
return {'status':'PASS_RESONANT_FZERO_UNIFORM_CLOSED_AS_ON_EXPLICIT_DEGREE133_OPEN','chart':chart,'collapsed_auxiliary_quadratic':True,'embedding':[p,im,rm,at,qm],'four_distinct_two_periodic_points':True,'points':[[encode(v)for v in row]for row in points],'finite_filtration':result,'unit_norms':len(norms),'Gaussian_conjugation_transfers_all_original_tensor_and_relation_coefficients':True,'all_localization_factors':[list(k)for k in sorted(factors,key=lambda k:(len(k),k))],'factor_count':len(factors),'squarefree_D_degree':D.degree(),'D_coefficients':list(map(str,D.coeffs())),'exact_localization_covers_all_original_coordinate_tensor_point_denominators_and_all197_norm_numerators':True,'uniform_AS_conclusion_uses_written_localized_finite_filtration_argument':True,'excluded_closed_roots_classified':False,'seconds':time.monotonic()-st}
'''
header='''"""Finite localized Koszul filtration for the resonant f=0 family."""
from pathlib import Path
import json,itertools,time
import sympy as S
from flint import fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import full_norm
from first_I_tzero_resonant_quartic import build_candidate,original_tensors
from apolar_finite_filtration_basis_trace import certify
'''
Path('code/first_I_resonant_fzero_uniform_Koszul.py').write_text(header+'\n\n'.join(functions)+'\n\ndef verify_uniform_fzero(root):\n'+''.join(' '+line+'\n'for line in (body+extra).splitlines()))
