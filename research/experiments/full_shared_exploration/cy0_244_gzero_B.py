import sys,pickle
sys.path.insert(0,'code');import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
D0,MM,M0,polys,G=pickle.load(open('work/cy0_244_gzero.pkl','rb'));lam,x,g,U,Km,A,B,C,J,D,R,p,q,r,h1,h2,h3,M,H,N,L,Q,delta,vals,es=D0
ss={p:1/r,q:r,g:0};mat=M0.subs(ss,simultaneous=True).applyfunc(s.factor);K=s.QQ.frac_field(lam,r);lin=UnitLinear(K,[lam,lam+1,r,r-1]);C0,free,rep=lin.quotient(DomainMatrix.from_Matrix(mat).convert_to(K));print('KERNEL',C0.to_Matrix(),'FREE',free,flush=True);amp=s.symbols('s0:'+str(len(free)));hv=C0.to_Matrix()*s.Matrix(amp);hsub=dict(zip([h1,h2,h3],hv));vv={k:s.factor(s.cancel(s.sympify(e).subs(ss,simultaneous=True).subs(hsub,simultaneous=True))) for k,e in vals.items()};vv[g]=0;print('ALL_VALUES',vv,flush=True)
red=[s.factor(s.cancel(s.sympify(e).subs(ss,simultaneous=True).subs(hsub,simultaneous=True))) for e in es]
for e in red:print('EQ',s.count_ops(e),e,flush=True)
pickle.dump((D0,ss,rep,C0.to_Matrix(),amp,hsub,vv,red),open('work/cy0_244_gzero_B.pkl','wb'))
