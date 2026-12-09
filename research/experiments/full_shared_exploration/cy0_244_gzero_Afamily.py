import sys,pickle
sys.path.insert(0,'code');import sympy as s
from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import hilbert
D0,ss,rep,ker,amp,hsub,v0,N0,L0,M0,Q0,red=pickle.load(open('work/cy0_244_gzero_Afast.pkl','rb'));lam,x,g,U,Km,A,B,C,J,D,R,p,q,r,h1,h2,h3,M,H,N,L,Q,delta,vals,es=D0;s0=amp[0];den=2*lam**2+2*lam+1-(2*lam+1)*r;sv=s.I*den/(8*lam*(lam+1)**2*(r-1));v1={k:s.factor(s.cancel(s.sympify(e).subs(s0,sv))) for k,e in v0.items()};Q1=Q0.subs(s0,sv).applyfunc(lambda e:s.factor(s.cancel(e)));v1.update(dict(zip([x[9],x[13],x[18],x[14],x[19],x[20]],[Q1[0,0],Q1[0,1],Q1[2,0],Q1[1,1],Q1[1,2],Q1[2,2]])));v1[lam]=lam
assert all(s.cancel(e.subs(v1,simultaneous=True))==0 for e in D);print('FULL_D',flush=True)
for k,e in v1.items():print(k,e,flush=True)
RR=R.subs(v1,simultaneous=True).applyfunc(s.cancel);pickle.dump((RR,v1),open('work/cy0_244_gzero_Afamily.pkl','wb'));K=GaussianField([lam,r]);rels=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)];dims,report=hilbert(rels,K,4);print('HILBERT',dims,flush=True);pickle.dump((dims,report),open('work/cy0_244_gzero_Afamily_hilbert.pkl','wb'))
