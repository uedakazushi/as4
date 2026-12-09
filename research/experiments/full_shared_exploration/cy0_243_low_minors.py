import sys,pickle,itertools
sys.path.insert(0,'code');import sympy as s
from sympy.polys.matrices import DomainMatrix
D0=pickle.load(open('work/cy0_243_invertible_top.pkl','rb'));lam,x,g,U,Km,A,B,C,J,D,R,p,q,r,h1,h2,h3,M,H,N,L,Q,delta,vals,es=D0
MM=s.Matrix([[s.cancel(s.diff(e,h)*16*delta) for h in [h1,h2,h3]] for e in es[3:]]);K=s.QQ.frac_field(lam,p,q,r);GG=None;mins=[]
for rows in [(0,3,5)]+[rr for rr in itertools.combinations(range(6),3) if rr!=(0,3,5)]:
 det=s.factor(MM[list(rows),:].det());mins.append((rows,det));print('MINOR',rows,'OPS',s.count_ops(det),det if s.count_ops(det)<350 else'large',flush=True)
 if det:
  pol=s.Poly(det,g,domain=K);GG=pol.monic() if GG is None else s.gcd(GG,pol).monic();print('GCD',s.factor(GG.as_expr()),flush=True)
  if GG.degree()==0:break
pickle.dump((D0,MM,mins,GG),open('work/cy0_243_low_minors.pkl','wb'))
