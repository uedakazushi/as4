import sys,json,sympy as s,time
from pathlib import Path
sys.path.insert(0,'code')
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
j=json.load(open('work/281_cycle_polynomial_B.json'));B=s.Matrix(j['B']);t=s.symbols('t:7');x=s.Symbol('x');a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d-x*a*b,b*c-a*b,b*d,c*d-a*b]),*K);out=[]
for ep in[1,-1]:
 BB=B.subs(dict(zip(t,[1,ep*x,0,0,-ep*x,0,1]))).applyfunc(s.expand);R=Z*BB;M=s.Matrix.hstack(s.kronecker_product(s.eye(4),R),s.kronecker_product(R,s.eye(4)));D=DomainMatrix.from_Matrix(M).convert_to(s.QQ_I.frac_field(x));rr,piv=D.rref();print('epsilon',ep,'cubic rank',len(piv),'dim',64-len(piv),flush=True);out.append({'epsilon':ep,'B':BB.tolist(),'cubic_rank':len(piv),'cubic_dimension':64-len(piv)})
Path('work/281_cycle_middle_hilbert.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
