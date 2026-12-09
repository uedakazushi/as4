import sys;sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
for name in('double3_lambda100','double3_lambda101'):
 D=build_model(True,name);Z=D['frame'];sv=D['symbols'];A=s.Symbol('A');P=s.eye(4);P[1,0]=A;rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();L=s.Matrix(12,16,lambda i,j:ZI[i,rr.index(j)]if j in rr else 0);T=(L*s.kronecker_product(P,P)*Z).applyfunc(s.expand);assert(s.kronecker_product(P,P)*Z-Z*T).applyfunc(s.expand)==s.zeros(16,12);Cnew=(T*D['matrix']*T.T).applyfunc(s.expand);new=[Cnew[a,b]for a,b in D['free_pairs']];print(name,'GA',[(j,str(s.expand(new[j]-sv[j])))for j in range(15)if s.expand(new[j]-sv[j])!=0],flush=True)
