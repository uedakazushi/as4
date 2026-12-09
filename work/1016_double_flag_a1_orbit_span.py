import sys;sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_square_growth_front import square_growth_front
D=build_model(True,'double3_flag_a_eps1');Z=D['frame'];sv=D['symbols'];t=s.Symbol('t');rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();L=s.Matrix(12,16,lambda i,j:ZI[i,rr.index(j)]if j in rr else 0);actions=[]
for name,pos in [('a+d',[(3,0,1)]),('b+d',[(3,1,1)]),('a+b,c-d',[(1,0,1),(3,2,-1)])]:
 P=s.eye(4)
 for i,j,co in pos:P[i,j]=t*co
 T=(L*s.kronecker_product(P,P)*Z).applyfunc(s.expand);assert(s.kronecker_product(P,P)*Z-Z*T).applyfunc(s.expand)==s.zeros(16,12);C=(T*D['matrix']*T.T).applyfunc(s.expand);nv=s.Matrix([C[a,b]for a,b in D['free_pairs']]);M=nv.jacobian(sv);assert M*s.Matrix(sv)==nv;actions.append((name,M));print('ACTION',name,'v0',nv[0],'CHANGES',[(j,str(s.expand(nv[j]-sv[j])))for j in range(15)if s.expand(nv[j]-sv[j])!=0],flush=True)
B=s.zeros(1,15);B[0,0]=1
while True:
 rows=[B]
 for name,M in actions:
  for power in range(1,5):rows.append(B*M.applyfunc(lambda co:s.expand(co).coeff(t,power)))
 A=s.Matrix.vstack(*rows);E,piv=A.rref();N=E[:len(piv),:]
 if N.rows==B.rows:break
 B=N
print('ORBIT_SPAN_RANK',B.rows,'FORMS',list(map(str,B*s.Matrix(sv))),flush=True)
F=square_growth_front(D);print('FRONT',list(map(str,F['forms'])),flush=True)
