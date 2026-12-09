import json,sympy as s,sys
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
h,k=s.symbols('h k')
for name in ['x1_two','x0_zero_two']:
 rec=json.load(open('work/312_'+name+'_pf.json'));n=len(rec['N']);u=s.symbols('u:'+str(n));Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in rec['U']],*K);D=s.diag(*([1]*5+[s.I]*6));F0=(Z*D*s.Matrix(rec['Cr'])*D).applyfunc(s.expand)
 if name=='x1_two':
  X=h*(2+k*k)/4;Y=h*(2-k*k)/(4*s.I);Zc=h*k;sub={u[3]:X-Y-Zc,u[5]:Y,u[6]:Zc,u[1]:Zc,u[2]:-2*X,u[4]:0};sub0={u[3]:h*(1-s.I)/2,u[5]:s.I*h/2,u[6]:0,u[1]:0,u[2]:-h,u[4]:0};subs=[(sub,[h,k,u[0]]),(sub0,[h,u[0]])]
 else:
  sub=dict.fromkeys([u[j]for j in[1,2,4,6,7]],0);subs=[(sub,[u[0],u[3],u[5],u[8],u[9]])]
 for ix,(sub,vs)in enumerate(subs):
  F=F0.subs(sub,simultaneous=True).applyfunc(s.expand);dom=s.QQ_I.frac_field(*vs);T=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));rank=len(DomainMatrix.from_Matrix(T).convert_to(dom).rref()[1]);print(name,ix,'A3',64-rank,flush=True)
