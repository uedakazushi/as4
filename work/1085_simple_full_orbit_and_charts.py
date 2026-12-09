import sys;sys.path.insert(0,'code')
import sympy as s
from itertools import permutations
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_flag_full');Z=D['frame'];v=D['symbols'];rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();L=s.Matrix(12,16,lambda i,j:ZI[i,rr.index(j)]if j in rr else 0);acts=[]
for perm in permutations(range(3)):
 P=s.zeros(4);P[3,3]=1
 for j,k in enumerate(perm):P[k,j]=1
 T=L*s.kronecker_product(P,P)*Z;assert Z*T==s.kronecker_product(P,P)*Z;C=T*D['matrix']*T.T;cv=[s.expand(C[j,k])for j,k in D['free_pairs']];acts.append(cv);print('PERM',perm,'LOW',[str(cv[j])for j in(0,1,6)],'V2',str(cv[2]),flush=True)
M=s.Matrix([[s.diff(cv[2],var)for var in v]for cv in acts]);print('ORBITRANK',M.rank(),'PIVOT',M.rref()[1],flush=True)
