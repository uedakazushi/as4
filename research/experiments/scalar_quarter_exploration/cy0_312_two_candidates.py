import json,sympy as s,sys
from sympy.polys.matrices import DomainMatrix
from itertools import permutations
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
l=s.symbols('l');u=s.symbols('u:7');rec=json.load(open('work/312_x1_e1_minimal_pf.json'));Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in rec['U']],*K);D=s.diag(*([1]*5+[s.I]*6));F0=Z*D*s.Matrix(rec['Cr'])*D
for sign in[-1,1]:
 sub={l:sign,u[0]:0,u[2]:0,u[3]:0,u[4]:0,u[1]:-sign,u[5]:-1,u[6]:1};F=F0.subs(sub,simultaneous=True).applyfunc(s.expand);cols=F.rref()[1];R=F[:,cols];assert len(cols)==6;print('SIGN',sign,'R',F.T.rref()[0][:6,:],flush=True)
 for n in[3,4,5]:
  T=s.Matrix.hstack(*[s.kronecker_product(s.eye(4**j),R,s.eye(4**(n-2-j)))for j in range(n-1)]);rank=len(DomainMatrix.from_Matrix(T).convert_to(s.QQ_I).rref()[1]);print('DEG',n,'DIM',4**n-rank,flush=True)
