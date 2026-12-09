from pathlib import Path
import json,sys
import sympy as S
from sympy.polys.rings import ring
from flint import fmpq_mpoly
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
zsym,rs=S.symbols('z formal_r');B=GaussianMultivariateFunctionField(zsym);F=IteratedQuadraticAlgebra(B,2);z=F(B(zsym));r=F.generator;rr=S.sqrt(2);record=json.load(open('work/4964_other_s_normalized_primitive_candidate_verified.json'))
def poly(expr):
 pp=S.Poly(S.expand(expr.xreplace({rr:rs})),zsym,rs,domain=S.QQ);return sum((F(int(c.p))/int(c.q)*z**int(e)*r**int(f)for(e,f),c in pp.terms()),F.zero)
def cv(text):
 a,b=S.sympify(text).as_numer_denom();return poly(a)/poly(b)
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return{'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return[encode(v.a),encode(v.b)]
V=[cv(s)for s in record['primitive_compact_polynomials']];scale=cv(record['scale']);A=S.QQ.algebraic_field(rr);ar=A.from_sympy(rr);R,zz=ring('z',A)
def to_ring(v):
 assert not v.a.imag and not v.b.imag and v.a.den.total_degree()==v.b.den.total_degree()==0
 aa=v.a.real.to_dict();bb=v.b.real.to_dict();return R.from_dict({e:A.convert(S.Rational(str(aa.get(e,0))))+ar*A.convert(S.Rational(str(bb.get(e,0))))for e in set(aa)|set(bb)})
ps=[to_ring(v)for v in V];g=R.zero;coeffs=[R.zero]*12
for j,p in enumerate(ps):
 ss,tt,newg=g.gcdex(p);coeffs=[ss*c for c in coeffs];coeffs[j]+=tt;g=newg
 if g==R.one:break
assert g==R.one and sum((a*b for a,b in zip(coeffs,ps)),R.zero)==R.one
native=[cv(str(p.as_expr()))for p in coeffs];assert sum((a*b for a,b in zip(native,V)),F.zero)==F.one
out={'schema_version':1,'scope':'Primitive projective compact candidate curve, exact rational scale and Bezout basepoint-free certificate. Source tensor must be rebuilt fresh.','primitive_compact_coordinates':[encode(v)for v in V],'scale_from_original_invariant_frame':encode(scale),'bezout_coefficients':[encode(v)for v in native],'projective_degree':8,'normalization':'coefficient of z^8 in coordinate4 equals1'};Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_projective_classification_literals.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_EXACT_PRIMITIVE_VECTOR_AND_BEZOUT',sum(bool(v)for v in coeffs),len(json.dumps(out)),flush=True)
