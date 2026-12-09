import sys,json;sys.path.insert(0,'code')
import sympy as s
from itertools import product
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_lambda2');n=s.Symbol('n');K=s.QQ_I.frac_field(n);vals={int(j):s.sympify(co,locals={'n':n})for j,co in json.loads(Path('work/1104_lambda2_maincurves_report.json').read_text())[0]['coordinates'].items()};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])});R=(D['frame']*C[:,:6]).applyfunc(s.expand)
M=s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R));B,piv=DomainMatrix.from_Matrix(M.T).convert_to(K).rref();free=[j for j in range(64)if j not in piv];B=B.to_Matrix();Q=s.zeros(64,len(free))
for k,j in enumerate(free):Q[j,k]=1
for k,j in enumerate(piv):
 for l,a in enumerate(free):Q[j,l]=-B[k,a]
assert(M.T*Q).applyfunc(s.cancel)==s.zeros(48,len(free))
for lam in(1,-1,s.I,-s.I):
 comm=s.Matrix(4*len(free),16,lambda row,col:Q[16*(row//len(free))+col,row%len(free)]-lam*Q[4*col+row//len(free),row%len(free)]);E=DomainMatrix.from_Matrix(comm).convert_to(K);null=E.nullspace().to_Matrix();quot=DomainMatrix.from_Matrix(s.Matrix.hstack(R,null.T)).convert_to(K);print('LAMBDA',lam,'CENTER_DIM',len(quot.rref()[1])-6,'NULL_DIM',null.rows,flush=True)
 # Display a complement to relation space, with exact normality identities.
 _,ii=quot.rref()
 if len(ii)>6:
  for j in ii[6:]:print('NORMAL_QUAD',[( 'abcd'[k//4]+'abcd'[k%4],str(s.factor(quot.to_Matrix()[k,j])))for k in range(16)if quot.to_Matrix()[k,j]!=0],flush=True)
