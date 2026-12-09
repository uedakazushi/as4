import json,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
x=s.Symbol('x');t=s.symbols('t:7');field=s.QQ_I.frac_field(x);rr,*_=ring(t,field)
A=json.load(open('work/283_five_quartic_witness_adaptive_forward.json'));B=json.load(open('work/283_five_quartic_witness_adaptive_reverse.json'));assert A['target_labels']==B['target_labels']
d1=s.Poly(s.sympify(A['common_denominator']),x,domain=s.QQ);d2=s.Poly(s.sympify(B['common_denominator']),x,domain=s.QQ);u,v,g=s.gcdex(d1,d2);assert u*d1+v*d2==g
print('gcd denominator',s.factor(g.as_expr()),flush=True)
U,V,G,D1,D2=[field.from_sympy(q.as_expr())for q in[u,v,g,d1,d2]]
pp=[rr.from_expr(s.sympify(q))for q in json.load(open('work/283_five_polynomial_pf.json'))['pf8']];out=[]
for j,(a,b)in enumerate(zip(A['targets'],B['targets'])):
 assert s.expand(s.sympify(a['target'])-s.sympify(b['target']))==0
 coeff=[(U*D1*field.from_sympy(s.sympify(c))+V*D2*field.from_sympy(s.sympify(d)))/G for c,d in zip(a['combination'],b['combination'])]
 assert sum((q*c for q,c in zip(pp,coeff)),rr.zero)==rr.from_expr(s.sympify(a['target']))
 out.append({'target':a['target'],'combination':[str(field.to_sympy(c))for c in coeff]});print('combined',j,flush=True)
result={'coefficient_field':'QQ(i)(x)','construction':'Two independently verified coefficient bases, patched by the exact Bezout identity u*D1+v*D2=g; all original identities rechecked.','target_labels':A['target_labels'],'common_denominator':str(s.factor(g.as_expr())),'patching':{'D1':str(d1.as_expr()),'D2':str(d2.as_expr()),'u':str(u.as_expr()),'v':str(v.as_expr()),'g':str(g.as_expr())},'targets':out}
Path('work/283_five_quartic_witness_combined.json').write_text(json.dumps(result,indent=2)+'\n')
print('ALL34_PATCHED_UNIVERSAL_IDENTITIES_PASS',flush=True)
