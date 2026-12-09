import sys,pickle,sympy as s
from functools import reduce
sys.path.insert(0,'code');from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
D,theta,z,pv,qv,N,L,Q,LOW=pickle.load(open('work/cy0_248_alpha_Hzero_native.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,NN,LL,v,eq,MM=D
units=[lam,lam+1,theta,theta-lam,lam**2*(lam+2)-(2*lam+1)*theta,lam**2+2*lam+(2*lam+1)*theta,lam-1,2*lam+1];c=lam**2+2*lam*theta+2*lam+theta
for tag,gv in [('plus',s.Rational(1,8)),('minus',-s.Rational(1,8)),('middle',(2*lam+1)/8),('linear',(2*lam+1)*(lam+1)*theta/(8*c))]:
 es=[core(e.subs(g,gv),units+([c] if tag=='linear' else [])) for e in LOW];es=[e for e in dict.fromkeys(es) if e!=0];GG=reduce(lambda a,b:a.gcd(b),[s.Poly(e,z,domain=s.QQ.frac_field(lam,theta)) for e in es]);print('BRANCH',tag,'GCD',s.factor(GG.as_expr()),flush=True);print('OPS',[s.count_ops(e) for e in es],flush=True)
 if GG.degree()==1:
  zv=s.factor(-GG.TC()/GG.LC());print('Z',tag,zv,flush=True)
  vals=[s.factor(e.subs(z,zv)) for e in es];print('REST',tag,list(dict.fromkeys(vals)),flush=True)
 pickle.dump((gv,es,GG),open('work/cy0_248_alpha_Hzero_gbranch_'+tag+'.pkl','wb'))
