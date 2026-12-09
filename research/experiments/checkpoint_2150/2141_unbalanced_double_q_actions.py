import sympy as s,json
from pathlib import Path
a,b,c,d=s.symbols('a b c d');Y=(a,b,c,d);U0=[b*c,b*d,a*a,a*c-b*b,a*d]
def mod(Q):
 P=s.Poly(s.expand(Q),*Y);return s.Matrix([P.coeff_monomial(a*b),P.coeff_monomial(a*c)+P.coeff_monomial(b*b),P.coeff_monomial(c*c),P.coeff_monomial(c*d),P.coeff_monomial(d*d)])
A,B,D=s.symbols('A B D',nonzero=True);ell=s.Symbol('ell');sub={a:A*a,b:B*b,c:B*B/A*c+ell*d,d:D*d};assert all(mod(Q.subs(sub,simultaneous=True))==s.zeros(5,1) for Q in U0)
x,y,u,v,w=s.symbols('x y u v w');image=mod((x*a*b+y*a*c+u*c*c+v*c*d+w*d*d).subs(sub,simultaneous=True));print('U21_Q_ACTION',image,flush=True);Path('work/2141_unbalanced_double_q_actions.json').write_text(json.dumps({'image':list(map(str,image))},indent=2)+'\n')
