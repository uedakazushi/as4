import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
r=json.loads(Path('work/261_smooth_conic.json').read_text())[-1];B0=s.Matrix([[s.sympify(v) for v in row] for row in r['B']]);ts=s.symbols('t:7');a,b,c,d=Y
A,B,C,T,u,w=s.symbols('A B C T u w',nonzero=True);images=[A*a,B*b+T*c+u*a,C*c,B**2/C*d-2*B*T/C*b-T**2/C*c+w*a];G=s.Matrix(images).jacobian(Y).T
Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K);piv=Z.T.rref()[1];P=s.kronecker_product(G,G)*Z;L=(Z[list(piv),:].inv()*P[list(piv),:]).applyfunc(s.factor);assert (P-Z*L).applyfunc(s.expand)==s.zeros(16,10)
sub={ts[4]:0,ts[6]:0,ts[5]:-s.Rational(1,4)};out=(L*B0.subs(sub)*L.T/(A*B**2*C)).applyfunc(s.factor)
coords=[out[0,1]/(2*s.I),out[0,2]/(2*s.I),-out[1,5],out[4,5],out[0,3]/2,-out[2,3]/4,-out[1,3]/2];coords=list(map(s.factor,coords));print('last action',coords,flush=True)
assert (out-B0.subs(dict(zip(ts,coords)),simultaneous=True)).applyfunc(s.expand)==s.zeros(10)
# Universal square certificate in the first chart; no generic-only denominator is permitted.
first=B0.subs({ts[4]:s.Rational(1,2),ts[6]:0,ts[5]:0});sol,par=first.gauss_jordan_solve(s.eye(10)[:,0]);sol=sol.subs({p:0 for p in par});print('first e0 preimage',list(map(s.factor,sol)),flush=True);assert (first*sol-s.eye(10)[:,0]).applyfunc(s.expand)==s.zeros(10,1)
Path('work/262_inside_action.json').write_text(json.dumps({'images':list(map(str,images)),'last_action':list(map(str,coords)),'first_e0_preimage':list(map(str,sol))},indent=2)+'\n')
