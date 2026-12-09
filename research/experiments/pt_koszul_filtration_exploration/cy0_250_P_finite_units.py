"""Explore universal finite dual with canonical symmetric degree-two basis."""
import sys,json,sympy as s
sys.path.insert(0,'code')
from sympy.polys.matrices import DomainMatrix
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import normal
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
la,x,g,U,Km,A,B,C,J,D,R=setup();r=s.symbols('r');a=2*la**2+2*la+1;b=2*la+1;d=a-b*r;e=(la+1)*r-a;f=a*r-2*la*a-1
RR=R.subs(normal(la,r,x,g,1),simultaneous=True).applyfunc(s.cancel);LU=(U.T*U).inv()*U.T
assert (LU*RR).applyfunc(s.cancel)==s.eye(6)
E=s.Matrix.hstack(*[s.eye(16)[:,5*i] for i in range(4)],Km-LU.T*RR.T*Km).applyfunc(s.cancel)
assert (RR.T*E).applyfunc(s.cancel)==s.zeros(6,10)
K=s.QQ_I.frac_field(la,r);allowed=[la,la+1,r-1,a,la+(1+s.I)/2,la+(1-s.I)/2,d,e,f]
linear=UnitLinear(K,allowed);rels=[[(i//4,i%4,K.from_sympy(E[i,j])) for i in range(16) if E[i,j]!=0] for j in range(10)]
hist={1:{i:{i:K.one} for i in range(4)},2:{i:{j:K.from_sympy(RR[i,j]) for j in range(6) if RR[i,j]!=0} for i in range(16)}};dims=[1,4,6];reports=[]
for n in range(3,6):
 data={}
 for pre in range(dims[n-2]):
  for ell,rel in enumerate(rels):
   row={}
   for i,j,co in rel:
    for k,v in hist[n-1].get(4*pre+i,{}).items():row[4*k+j]=row.get(4*k+j,K.zero)+co*v
   row={j:v for j,v in row.items() if v}
   if row:data[10*pre+ell]=row
 matrix=DomainMatrix(data,(10*dims[n-2],4*dims[n-1]),K)
 print('DEGREE_START',n,matrix.shape,flush=True)
 C,free,report=linear.quotient(matrix);hist[n]=C.to_dod();dims.append(len(free));reports.append(report)
 print('DEGREE_DONE',n,'DIM',len(free),flush=True)
json.dump({'dimensions':dims,'reports':reports},open('work/250_P_finite_units.json','w'),indent=2)
