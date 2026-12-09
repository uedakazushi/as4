"""Certify a proper ideal and correct the earlier misreading of its CAS output."""
import json,sympy as s
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];D=json.loads((ROOT/'research_inputs/singular_six_triangle_backend_counterexample.json').read_text());a=s.Symbol('a');minpoly=s.Poly(s.sympify(D['minimal_polynomial']),a,domain=s.QQ);assert minpoly.is_irreducible
vars={name:s.Symbol(name)for name in D['point']};su={vars[name]:s.sympify(value,locals={'a':a})for name,value in D['point'].items()};assert len(D['generators'])==17
for value in D['generators']:
 e=s.cancel(s.sympify(value.replace('^','**'),locals=vars).subs(su));num,den=e.as_numer_denom();assert s.rem(den,minpoly.as_expr(),a)!=0;assert s.rem(num,minpoly.as_expr(),a)==0
# All coefficients inverted in this chart really are nonzero at the point.
for name in ['z0','z1','z2','z13','z16','h','g']:assert s.rem(su[vars[name]],minpoly.as_expr(),a)!=0
prefix=ROOT/'research/experiments/scalar_quarter_exploration/487_9_8'
basis=prefix.with_name(prefix.name+'_basis.txt').read_text().strip().split(',')
stdout=prefix.with_suffix('.txt').read_text()
assert basis==D['recorded_basis'] and stdout==D['recorded_stdout']
lines=stdout.splitlines()
assert lines[lines.index('SIZE')+1]=='16' and lines[lines.index('DIM')+1]=='0'
assert len(basis)==16 and basis!=['1']
for value in basis:
 e=s.cancel(s.sympify(value.replace('^','**'),locals=vars).subs(su));num,den=e.as_numer_denom()
 assert s.rem(den,minpoly.as_expr(),a)!=0 and s.rem(num,minpoly.as_expr(),a)==0
report={'status':'PASS','scope':'All17 original generators and all16 archived basis polynomials vanish at the exact quartic point;all required inverses are nonzero.','minimal_polynomial':D['minimal_polynomial'],'point':D['point'],'backend_observation':'Archived output says SIZE 16, DIM 0 and gives a nonunit basis, consistent with the point. The earlier assertion that the execution returned1 was a reading error.','limitations':['The historical filename is retained for traceability. This is a proper-ideal regression example,not a counterexample to the backend and not an AS regularity proof.']}
(ROOT/'certificates/singular_backend_counterexample_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: proper ideal and16-polynomial archived basis agree with the exact point;previous output misreading corrected')
