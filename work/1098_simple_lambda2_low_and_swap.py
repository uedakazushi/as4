import sys;sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_lambda2');Z=D['frame'];v=D['symbols'];rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();L=s.Matrix(12,16,lambda i,j:ZI[i,rr.index(j)]if j in rr else 0);P=s.eye(4);P[1,1]=P[2,2]=0;P[1,2]=P[2,1]=1;T=L*s.kronecker_product(P,P)*Z;assert Z*T==s.kronecker_product(P,P)*Z;C=T*D['matrix']*T.T;cv=[s.expand(C[j,k])for j,k in D['free_pairs']];print('SWAP',list(map(str,cv)),flush=True);print('PF_LOW_ZERO',s.factor(D['pfaffian'].as_expr().subs({v[0]:0,v[11]:0,v[12]:0})),flush=True)
