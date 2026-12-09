import sys;sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
for name in('simple3_flag_edge_eps0','simple3_flag_edge_eps1'):
 D=build_model(True,name);Z=D['frame'];v=D['symbols'];t=s.Symbol('t');rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();L=s.Matrix(12,16,lambda i,j:ZI[i,rr.index(j)]if j in rr else 0);P=s.eye(4);P[3,0]=t;P[3,1]=-t;T=(L*s.kronecker_product(P,P)*Z).applyfunc(s.expand);assert(s.kronecker_product(P,P)*Z-Z*T).applyfunc(s.expand)==s.zeros(16,12);C=(T*D['matrix']*T.T).applyfunc(s.expand);nv=s.Matrix([C[a,b]for a,b in D['free_pairs']]);M=nv.jacobian(v);print(name,'GA',[(j,str(s.expand(nv[j]-v[j])))for j in range(15)if s.expand(nv[j]-v[j])!=0],flush=True);print('WEIGHTS',D['weights'],flush=True)
 if name.endswith('eps0'):
  B=s.zeros(1,15);B[0,3]=1
  while True:
   A=s.Matrix.vstack(B,*[B*M.applyfunc(lambda co:s.expand(co).coeff(t,power))for power in range(1,5)]);E,piv=A.rref();N=E[:len(piv),:]
   if N.rows==B.rows:break
   B=N
  print('V3_ORBIT',list(map(str,B*s.Matrix(v))),flush=True)
