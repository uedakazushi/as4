import sys,pickle
sys.path.insert(0,'code');import sympy as s
from exact_multivariate_hilbert import hilbert
from exact_gaussian_hilbert import GaussianField
D,vv,qv,ss=pickle.load(open('work/cy0_245_four_candidate_A.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,ini,b0,e0,t0,un,Y,Z,W=D;uv=s.I*(lam+1)*(lam**2+1)/(8*lam);v1={k:s.cancel(v.subs(x[6],uv)) for k,v in vv.items()};BB=B.subs(v1,simultaneous=True);print('G',v1[g],flush=True)
for I in [[0,1,2],[0,3,4],[1,3,5],[2,4,5]]:print('STAR',I,'RANK',BB[I,I].rank(),flush=True)
RR=R.subs(v1,simultaneous=True).applyfunc(s.cancel);K=GaussianField((lam,));relations=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]!=0] for j in range(6)];print(hilbert(relations,K,4),flush=True);pickle.dump((RR,v1),open('work/cy0_245_candidate_A_normal.pkl','wb'))
