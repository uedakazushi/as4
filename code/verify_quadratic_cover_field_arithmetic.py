"""Independent rational-polynomial reductions for the quadratic field adapter."""
import json
from pathlib import Path
import sympy as s
from apolar_quadratic_cover_filtration import QuadraticFunctionField
n,t=s.symbols('n t');K=s.QQ_I.frac_field(n);L=s.I*(2*n-1)*(4*n-1)/2;modulus=s.Poly(t*t-L,t,domain=K);F=QuadraticFunctionField(modulus)
def native(expr):
 a,b=s.cancel(expr).as_numer_denom();A=s.Poly(a,t,domain=K);B=s.Poly(b,t,domain=K);return(A*B.invert(modulus)).rem(modulus)
values=[s.Integer(0),s.Integer(1),n,t,n+t,(n+1)/(2*n-1)+(n-1)*t/(4*n-3),s.I*n+(2*n+1)*t,(n*n+1)/(4*n-1)+s.I*t/(2*n-1)];checks=0
for j,a in enumerate(values):
 b=values[(j+3)%len(values)];aa=F.from_sympy(a);bb=F.from_sympy(b)
 for name,result,expected in(('add',aa+bb,a+b),('multiply',aa*bb,a*b),('subtract',aa-bb,a-b)):
  assert native(F.to_sympy(result)-expected).is_zero,(j,name);checks+=1
 if bb:
  result=F.exquo(aa,bb);assert native(F.to_sympy(result)-a/b).is_zero;assert result*bb==aa;checks+=1
report={'status':'PASS','exact_independent_comparisons':checks,'field':str(F),'reference':'Polynomial Euclidean inverses and remainders in Q(i)(n)[t]/(t²-L),independent of the domain-matrix adapter.'};Path(__file__).resolve().parents[1].joinpath('certificates/quadratic_cover_field_arithmetic_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:',checks,'quadratic-field operations against independent polynomial remainders')
