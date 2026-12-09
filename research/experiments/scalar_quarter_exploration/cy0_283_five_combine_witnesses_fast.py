import json,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
x=s.Symbol('x');t=s.symbols('t:7');domain=s.QQ.poly_ring(x);rr,*_=ring(t,domain)
A=json.load(open('work/283_five_quartic_witness_adaptive_forward.json'));B=json.load(open('work/283_five_quartic_witness_adaptive_reverse.json'));assert A['target_labels']==B['target_labels']
d1=s.Poly(s.sympify(A['common_denominator']),x,domain=s.QQ);d2=s.Poly(s.sympify(B['common_denominator']),x,domain=s.QQ);u,v,g=s.gcdex(d1,d2);assert u*d1+v*d2==g;print('gcd denominator',s.factor(g.as_expr()),flush=True)
expr=list(map(s.sympify,json.load(open('work/283_five_polynomial_pf.json'))['pf8']));units=[s.I if any(s.im(c)!=0 for c in s.Poly(q,*t,x).coeffs())else s.S.One for q in expr];pp=[rr.from_expr(s.expand(q/unit))for q,unit in zip(expr,units)];out=[]
def cleared(value,D,unit):
 num,den=s.fraction(s.sympify(value));NP=s.Poly(s.expand(num*unit/s.I),x,domain=s.QQ);DP=s.Poly(den,x,domain=s.QQ);return NP*D.exquo(DP)
for j,(a,b)in enumerate(zip(A['targets'],B['targets'])):
 assert s.expand(s.sympify(a['target'])-s.sympify(b['target']))==0
 ZZ=[u*cleared(c,d1,unit)+v*cleared(d,d2,unit)for c,d,unit in zip(a['combination'],b['combination'],units)]
 assert sum((q*domain.from_sympy(z.as_expr())for q,z in zip(pp,ZZ)),rr.zero)==rr.from_expr(s.expand(s.sympify(a['target'])/s.I))*domain.from_sympy(g.as_expr())
 co=[]
 for z,unit in zip(ZZ,units):
  if z.is_zero:co.append('0');continue
  gcd=z.gcd(g);co.append(str((s.I/unit)*z.exquo(gcd).as_expr()/g.exquo(gcd).as_expr()))
 out.append({'target':a['target'],'combination':co});print('combined',j,flush=True)
result={'coefficient_field':'QQ(i)(x)','construction':'Two independently verified coefficient bases, patched by the exact Bezout identity u*D1+v*D2=g; all original identities rechecked after clearing g.','target_labels':A['target_labels'],'common_denominator':str(s.factor(g.as_expr())),'patching':{'D1':str(d1.as_expr()),'D2':str(d2.as_expr()),'u':str(u.as_expr()),'v':str(v.as_expr()),'g':str(g.as_expr())},'targets':out}
Path('work/283_five_quartic_witness_combined.json').write_text(json.dumps(result,indent=2)+'\n');print('ALL34_PATCHED_UNIVERSAL_IDENTITIES_PASS',flush=True)
