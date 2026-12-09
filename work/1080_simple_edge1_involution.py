import sys,json;sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_flag_edge_eps1');Z=D['frame'];v=D['symbols'];rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();L=s.Matrix(12,16,lambda i,j:ZI[i,rr.index(j)] if j in rr else 0)
J=s.Matrix([[0,1,0,0],[1,0,0,0],[0,0,-1,0],[0,0,1,1]])
assert J*J==s.eye(4)
TJ=L*s.kronecker_product(J,J)*Z;assert Z*TJ==s.kronecker_product(J,J)*Z
C=D['matrix'];CJ=TJ*C*TJ.T;cv=[s.factor(CJ[a,b])for a,b in D['free_pairs']];print('FULL_J',[(j,str(q))for j,q in enumerate(cv)],flush=True)
n,p=s.symbols('n p');den=(1-4*n)**2-8*n*p;eps=1-6*n+8*n*n-4*n*p;vals={0:1/den,1:1,6:2*n/den,7:-s.Rational(1,2),9:2*n,10:s.Rational(1,2)-2*n,11:1-2*n,12:p,13:n};su={var:vals.get(j,0)for j,var in enumerate(v)};jj=[s.factor(q.subs(su))for q in cv];print('NORMAL_J',[(j,str(q))for j,q in enumerate(jj)],flush=True)
x=s.factor(jj[11]+2*jj[13]);nn=s.factor(jj[13]/x);pp=s.factor(jj[12]/x);dd=s.factor(den.subs({n:nn,p:pp},simultaneous=True));ee=s.factor(eps.subs({n:nn,p:pp},simultaneous=True));print('X',x,'NEWn',nn,'NEWp',pp,'NEW_D',dd,'NEW_E',ee,flush=True)
assert s.cancel(nn.subs({n:nn,p:pp},simultaneous=True)-n)==0;assert s.cancel(pp.subs({n:nn,p:pp},simultaneous=True)-p)==0
print('FIX_NUM',s.factor(nn-n),s.factor(pp-p),flush=True)
print('WEIGHTS',D['weights'],flush=True)
