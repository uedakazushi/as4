import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
r=json.loads(Path('work/261_smooth_conic.json').read_text())[0];B0=s.Matrix([[s.sympify(v) for v in row] for row in r['B']]);ts=s.symbols('t:7');a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();basis=s.Matrix(list(B0)).jacobian(ts);idx=basis.T.rref()[1];BI=basis[list(idx),:].inv()
A,B,C,T,e=s.symbols('A B C T e',nonzero=True)
cases=[('noniso_diagonal',[A*a,B*b,C*c,B**2/C*d],{ts[0]:0,ts[1]:0,ts[2]:0,ts[3]:e,ts[4]:0,ts[5]:-s.Rational(1,2)-e,ts[6]:0},A*B**3),('noniso_reverse',[a,b,d,c],{ts[0]:0,ts[1]:0,ts[2]:0,ts[3]:e,ts[4]:0,ts[5]:-s.Rational(1,2)-e,ts[6]:0},1),('iso_stabilizer',[A*a,B*b+T*c,C*c,B**2/C*d-2*B*T/C*b-T*T/C*c],{ts[0]:0,ts[1]:0,ts[2]:0,ts[3]:e,ts[4]:-s.Rational(1,4),ts[5]:-e,ts[6]:0},A*C*B**2)]
records=[]
for name,images,sub,scale in cases:
 G=s.Matrix(images).jacobian(Y).T;P=s.kronecker_product(G,G)*Z;L=(ZI*P[list(rows),:]).applyfunc(s.factor);assert (P-Z*L).applyfunc(s.expand)==s.zeros(16,10)
 out=(L*B0.subs(sub)*L.T/scale).applyfunc(s.factor);coords=(BI*s.Matrix(list(out))[list(idx),:]).applyfunc(s.factor);assert (out-B0.subs(dict(zip(ts,coords)),simultaneous=True)).applyfunc(s.expand)==s.zeros(10)
 print(name,list(map(str,coords)),flush=True);records.append({'name':name,'images':list(map(str,images)),'scale':str(scale),'parameters':list(map(str,coords))})
Path('work/263_outside_actions.json').write_text(json.dumps(records,indent=2)+'\n')
