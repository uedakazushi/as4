import sys,pickle
sys.path.insert(0,'code');import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
D0,MM,mins,G=pickle.load(open('work/cy0_243_low_minors.pkl','rb'));lam,x,g,U,Km,A,B,C,J,D,R,p,q,r,h1,h2,h3,M,H,N,L,Q,delta,vals,es=D0;mat=s.Matrix.vstack(MM[0,:]/(8*g-lam),MM[3,:]/(8*g-lam-1),MM[5,:]/g).subs(p,1).applyfunc(s.cancel);K=s.QQ.frac_field(lam,q,r);lin=UnitLinear(K,[lam,lam+1,q-1,r-1]);C0,free,rep=lin.quotient(DomainMatrix.from_Matrix(mat).convert_to(K));print('KERNEL',C0.to_Matrix(),'FREE',free,flush=True);amp=s.symbols('s0:'+str(len(free)));hv=C0.to_Matrix()*s.Matrix(amp);hsub=dict(zip([h1,h2,h3],hv));vv={k:s.factor(s.cancel(s.sympify(e).subs(p,1).subs(hsub,simultaneous=True))) for k,e in vals.items()};print('VALUES',vv,flush=True)
red=[s.factor(s.cancel(e.subs(p,1).subs(hsub,simultaneous=True))) for e in es]
for e in red:print('EQ',s.count_ops(e),e if s.count_ops(e)<400 else'large',flush=True)
pickle.dump((D0,rep,C0.to_Matrix(),amp,hsub,vv,red),open('work/cy0_244_pone_generic.pkl','wb'))
