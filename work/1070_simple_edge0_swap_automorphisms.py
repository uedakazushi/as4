import sys;sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_flag_edge_eps0');Z=D['frame'];v=D['symbols'];rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();L=s.Matrix(12,16,lambda i,j:ZI[i,rr.index(j)]if j in rr else 0);P=s.eye(4);P[0,0]=P[1,1]=0;P[0,1]=P[1,0]=1;T=L*s.kronecker_product(P,P)*Z;u=s.Symbol('u');c,d=s.symbols('c d',nonzero=True)
for name,vals in [('family',{0:1,1:u,5:1,6:1,9:u,10:-1,11:-2,12:(1-u)/u}),('v12one',{0:1,1:1,6:-1,10:1,11:2,12:1}),('extra',{0:1,1:1,6:-s.Rational(1,2),10:s.Rational(1,2),11:1})]:
 C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(v)}).applyfunc(s.cancel);CS=(T*C*T.T).applyfunc(s.cancel);cv=[CS[a,b]for a,b in D['free_pairs']];print(name,'SWAP',[(j,str(q))for j,q in enumerate(cv)if q!=0],flush=True);assert cv[4]==0
 for which,CN in [('id',C),('swap',CS)]:
  vv=[c**D['weights'][j][1]*d**D['weights'][j][2]*CN[a,b]for j,(a,b)in enumerate(D['free_pairs'])];equations=[s.factor(vv[j]-vv[0]*C[a,b])for j,(a,b)in enumerate(D['free_pairs'])];print(name,which,'EQ',sorted(set(map(str,[q for q in equations if q!=0]))),flush=True)
