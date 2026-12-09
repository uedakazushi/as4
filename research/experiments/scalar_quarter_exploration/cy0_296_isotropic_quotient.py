import json,sympy as s,sys
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
r=json.load(open('work/296_conic_pf.json'))[0];C=s.Matrix(r['C']);u=s.symbols('u:14');Dinv=s.diag(*([1]*5+[s.I]*6));B=Dinv*C*Dinv;a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*a,a*b,a*c,a*d,b*c-d*d]),*K)
sub={u[3]:0,u[9]:1,u[12]:0,u[13]:0,u[10]:0,u[11]:0,u[6]:0,u[7]:-2*u[4],u[1]:2*u[4]**2,u[5]:-u[8]/2};F=(Z*B.subs(sub,simultaneous=True)).applyfunc(s.expand);pi=s.Matrix([[0,0,1,0],[0,0,0,1]]);P=s.kronecker_product(pi,pi)*F;print(P);assert all(v==0 for v in P[:3,:]);print('ALL_RELATIONS_PROJECT_TO_MULTIPLES_OF_D_SQUARED',flush=True)
