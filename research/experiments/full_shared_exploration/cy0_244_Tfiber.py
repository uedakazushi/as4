import sys,pickle,itertools
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_adjacent_shared_boundary_reduction import setup,normals
lam,x,g,U,Km,A,B,C,J,D,R=setup();lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;RR,vv=pickle.load(open('work/cy0_244_gzero_Afamily.pkl','rb'));r=s.symbols('r');r0=(2*lam**2+2*lam+1)/(lam+1);vv={k:s.factor(e.subs(r,r0)) for k,e in vv.items()};positions=[(0,0),(0,1),(1,1),(0,2),(1,2),(2,2),(3,0),(3,1),(3,2),(3,3),(4,0),(4,1),(4,2),(3,4),(4,4),(5,0),(5,1),(5,2),(5,3),(4,5),(5,5)]
for perm in [(1,3,2,0),(3,1,2,0)]:
 P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;Kp=lk*PP*Km;AA=S*A*S.T;sc=s.cancel(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/sc);gp=s.cancel((Kp*C*Kp.T/sc)[0,5]);BP=(S*B.subs(vv,simultaneous=True)*Kp.T/sc).applyfunc(s.cancel);co={x[j]:BP[pos] for j,pos in enumerate(positions)};Td=s.diag(1,co[x[4]],co[x[0]]*co[x[4]]/co[x[1]],co[x[1]]);TT=s.kronecker_product(Td,Td);ST=lu*TT*U;KT=lk*TT*Km;BN=(ST*BP*KT.T/s.det(Td)).applyfunc(s.cancel);matches=[]
 for eta in [-1,1]:
  target={k:e.subs(lam,lp) for k,e in normals(lam,x,g,eta).items()}
  if all(s.cancel(e)==0 for e in BN-B.subs(target,simultaneous=True)) and s.cancel(gp-target[g])==0:matches.append(eta)
 print('MATCH',perm,'lambda',lp,'g',gp,'diag',Td,'eta',matches,flush=True)
