import sys,json,sympy as s
from pathlib import Path
from itertools import product
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_model import build_model
D=build_model(False,'noncurvilinear31');values={2:1,5:2,8:-2,9:-2,10:1,12:1,16:1};C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(D['symbols'])});Z=D['frame'];W=Z*C*Z.T;R=(Z*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);E,Dd,f=s.symbols('E D f',nonzero=True);P=s.Matrix([[E,0,0,0],[E*(f*f+2*f),E,E*f,0],[2*E*f,0,E,0],[0,0,0,Dd]]);Q=s.kronecker_product(P,P);delta=(Q*W*Q.T-E**3*Dd*W).applyfunc(s.expand);print('AUT_GA_GM2',delta==s.zeros(16),flush=True)
order=(1,2,0,3);words=list(product(range(4),repeat=2));ordered=sorted(words,key=lambda w:tuple(order.index(j)for j in w),reverse=True);cols=[words.index(w)for w in ordered];B,piv=DomainMatrix.from_Matrix(R.T[:,cols]).convert_to(s.QQ_I).rref();print('PBW_RULES',flush=True)
for j,row in enumerate(B.to_Matrix().tolist()):
 lead=ordered[piv[j]];print(''.join('abcd'[a]for a in lead),'=',[( ''.join('abcd'[a]for a in ordered[k]),s.simplify(-co))for k,co in enumerate(row)if co and k!=piv[j]],flush=True)
