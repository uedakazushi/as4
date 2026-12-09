import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
lam,x,g,U,Km,A,B,C,J,D,R=setup();p,q,h,z1,z2,alpha=s.symbols('p q h z1 z2 alpha');d=p*q-1;r=(p+q-2)/d;M=s.Matrix([[p,1,1],[1,q,1],[1,1,r]]);k=s.Matrix([1-q,1-p,d]);assert (M*k).applyfunc(s.cancel)==s.zeros(3,1);H=A[:3,3:];Sk=h*s.Matrix([[0,-k[2],k[1]],[k[2],0,-k[0]],[-k[1],k[0],0]]);z=s.Matrix([[z1,z2,alpha-(z1*k[0]+z2*k[1])/d]]);X=s.Matrix.vstack(M[:2,:2].inv()*(Sk[:2,:]-s.ones(2,1)*z),z).applyfunc(s.cancel);N=(H.T*X).applyfunc(s.cancel);assert (M*X+X.T*M).applyfunc(s.cancel)==s.zeros(3);assert (X*k-alpha*k).applyfunc(s.cancel)==s.zeros(3,1)
v={x[0]:p,x[1]:1,x[2]:q,x[3]:1,x[4]:1,x[5]:r};v.update(dict(zip([x[6],x[7],x[8],x[10],x[11],x[12],x[15],x[16],x[17]],list(N))));L=B[:3,3:].subs(v,simultaneous=True);target=(C+g*J)[:3,3:];eq=(k.T*L-k.T*target/alpha).applyfunc(s.factor);vars=[h,z1,z2];MM=s.Matrix([[s.diff(e,a) for a in vars] for e in eq]);print('CONSISTENCY_DET',s.factor(MM.det()),flush=True)
for e in eq:print('EQ',s.factor(e),flush=True)
pickle.dump((lam,x,g,U,Km,A,B,C,J,D,R,p,q,h,z1,z2,alpha,d,M,k,H,X,N,L,v,eq,MM),open('work/cy0_248_ranktwo_blocks.pkl','wb'))
