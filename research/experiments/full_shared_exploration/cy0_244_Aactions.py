import sys,pickle,itertools
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
lam,x,g,U,Km,A,B,C,J,D,R=setup();lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;RR,vv=pickle.load(open('work/cy0_244_gzero_Afamily.pkl','rb'));r=s.symbols('r');positions=[(0,0),(0,1),(1,1),(0,2),(1,2),(2,2),(3,0),(3,1),(3,2),(3,3),(4,0),(4,1),(4,2),(3,4),(4,4),(5,0),(5,1),(5,2),(5,3),(4,5),(5,5)];records=[]
for perm in itertools.permutations(range(4)):
 P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;Kp=lk*PP*Km;AA=S*A*S.T;sc=s.cancel(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/sc);gp=s.cancel((Kp*C*Kp.T/sc)[0,5])
 if gp!=0:continue
 BP=(S*B.subs(vv,simultaneous=True)*Kp.T/sc).applyfunc(s.cancel);co={x[j]:BP[pos] for j,pos in enumerate(positions)};Td=s.diag(1,co[x[4]],co[x[3]],co[x[1]]);TT=s.kronecker_product(Td,Td);ST=lu*TT*U;KT=lk*TT*Km;BN=(ST*BP*KT.T/s.det(Td)).applyfunc(s.cancel);nc={x[j]:BN[pos] for j,pos in enumerate(positions)};pd=s.factor(nc[x[0]]-1);rp=s.factor(nc[x[5]]);eta=s.factor(nc[x[6]]/(s.I*(lp+1)/(8*lp)));print('ACTION',perm,'lambda',lp,'p-1',pd,'r',rp,'eta',eta,flush=True);records.append((perm,lp,pd,rp,eta,Td,nc))
pickle.dump(records,open('work/cy0_244_Aactions.pkl','wb'))
