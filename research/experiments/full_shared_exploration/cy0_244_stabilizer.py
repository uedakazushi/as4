import sys,itertools,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
lam,x,g,U,Km,A,B,C,J,D,R=setup();lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;records=[]
for sigma in itertools.permutations([1,2,3]):
 perm=(0,*sigma);P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;Kp=lk*PP*Km;AA=S*A*S.T;sc=s.cancel(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/sc);gp=s.cancel((Kp*(C+g*J)*Kp.T/sc)[0,5]);BP=(S*B*Kp.T/sc).subs({x[1]:1,x[3]:1,x[4]:1},simultaneous=True);Td=s.diag(1,1/sc,1/sc,1/sc);TT=s.kronecker_product(Td,Td);ST=lu*TT*U;KT=lk*TT*Km;BN=(ST*BP*KT.T/s.det(Td)).applyfunc(s.cancel);print(perm,'L',lp,'G',gp,'DIAG',BN[0,0],BN[1,1],BN[2,2],'GROOTS',[s.factor(gp.subs(g,gv)) for gv in [0,lam/8,(lam+1)/8]],flush=True);records.append((perm,lp,gp,BN))
pickle.dump(records,open('work/cy0_244_stabilizer.pkl','wb'))
