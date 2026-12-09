import json,sys,sympy as s
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;u=s.symbols('u:10');data={r['name']:r for r in json.load(open('work/315_constant.json'))}
cases=[('22_100_g0','H0',dict.fromkeys([u[5],u[6],u[7],u[8]],0)),('22_100_g0','H5',{u[9]:0,u[8]:0,u[7]:0,u[5]:-2*u[4]}),('22_100_g1','all',{u[9]:0,u[8]:0,u[7]:0,u[3]:-2*u[4]}),('31_010_g0','all',{u[8]:0,u[9]:2*u[7],u[1]:0,u[3]:0,u[4]:0})]
for name,tag,sub in cases:
 rec=data[name];Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in rec['U']],*K);D=s.diag(*([1]*5+[s.I]*6));F=(Z*D*s.Matrix(rec['C'])*D).subs(sub,simultaneous=True).applyfunc(s.expand)
 print(name,tag,'H',[s.factor(s.sympify(q).subs(sub,simultaneous=True))for q in rec['H']],flush=True)
 for keep in combinations(range(4),2):
  ix=[4*j+k for j in keep for k in keep];Q=F[ix,:];vars0=sorted(Q.free_symbols,key=str);rk=DomainMatrix.from_Matrix(Q).convert_to(s.QQ_I.frac_field(*vars0)if vars0 else s.QQ_I).rank()
  if rk<=1:print('QUOTIENT',keep,rk,Q,flush=True)
 for j in range(11):
  if F[:,j]!=s.zeros(16,1):print(j,[(str(Y[ii//4])+str(Y[ii%4]),s.factor(F[ii,j]))for ii in range(16)if F[ii,j]!=0],flush=True)
