import sys,pickle
sys.path.insert(0,'code');import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
D0,MM,M0,polys,G=pickle.load(open('work/cy0_244_gzero.pkl','rb'));lam,x,g,U,Km,A,B,C,J,D,R,p,q,r,h1,h2,h3,M,H,N,L,Q,delta,vals,es=D0;den=2*lam**2+2*lam+1-(2*lam+1)*r;qv=((2*lam**2+2*lam+1)*r-2*lam-1)/den;ss={p:1,q:qv,g:0};mat=M0.subs(ss,simultaneous=True).applyfunc(s.factor);K=s.QQ.frac_field(lam,r);lin=UnitLinear(K,[lam,lam+1,r-1,den]);C0,free,rep=lin.quotient(DomainMatrix.from_Matrix(mat).convert_to(K));amp=s.symbols('s0:'+str(len(free)));hv=C0.to_Matrix()*s.Matrix(amp);hsub=dict(zip([h1,h2,h3],hv));N0=N.subs(ss,simultaneous=True).subs(hsub,simultaneous=True).applyfunc(lambda e:s.factor(s.cancel(e)));print('N',N0,flush=True)
v0=dict(zip([x[6],x[7],x[8],x[10],x[11],x[12],x[15],x[16],x[17]],list(N0)));v0.update({x[0]:1,x[1]:1,x[2]:qv,x[3]:1,x[4]:1,x[5]:r,g:0});L0=B[:3,3:].subs(v0,simultaneous=True);M0=M.subs(ss,simultaneous=True).applyfunc(s.cancel);Q0=(H.T*M0.inv()*((C+0*J)[:3,3:]-N0.T*H.inv()*L0)).applyfunc(lambda e:s.factor(s.cancel(e)));print('Q',Q0,flush=True)
red=[s.factor(s.cancel(Q0[0,1]-Q0[1,0])),s.factor(s.cancel(Q0[0,2]+Q0[2,0])),s.factor(s.cancel(Q0[1,2]-Q0[2,1]))]
for e in red:print('EQ',s.count_ops(e),e,flush=True)
pickle.dump((D0,ss,rep,C0.to_Matrix(),amp,hsub,v0,N0,L0,M0,Q0,red),open('work/cy0_244_gzero_Afast.pkl','wb'))
