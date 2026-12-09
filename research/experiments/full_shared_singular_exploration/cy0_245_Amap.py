import sys,pickle
sys.path.insert(0,'code');import sympy as s
from itertools import permutations
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import normal,POSITIONS
RR,vv=pickle.load(open('work/cy0_245_candidate_A_normal.pkl','rb'));lam,x,g,U,Km,A,B,C,J,D,R=setup();BB=B.subs(vv,simultaneous=True);CC=(C+g*J).subs(vv,simultaneous=True);lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T
for perm in permutations(range(4)):
 if perm[0]!=0:continue
 P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;T=lk*PP*Km;AA=S*A*S.T;sc=s.cancel(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/sc);BP=(S*BB*T.T/sc).applyfunc(s.cancel);gp=s.cancel((T*CC*T.T/sc)[0,5]);Td=s.diag(1,BP[1,2],BP[0,2],BP[0,1]);TT=s.kronecker_product(Td,Td);ST=lu*TT*U;KT=lk*TT*Km;BN=(ST*BP*KT.T/s.det(Td)).applyfunc(s.cancel)
 for eta in [-1,1]:
  target=B.subs(normal(lam,1,x,g,eta),simultaneous=True).subs(lam,lp)
  if gp==0 and (BN-target).applyfunc(s.cancel)==s.zeros(6):print('MATCH',perm,'LAMBDA',lp,'ETA',eta,'DIAG',Td,flush=True)
