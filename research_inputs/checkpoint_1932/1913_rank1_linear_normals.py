exec(open('work/1908_rank1_quadratic_center.py').read().split('M=s.Matrix.hstack')[0])
from pathlib import Path
from functools import reduce
NN=s.Matrix.hstack(*R.T.nullspace()).T;lam=s.Symbol('lam');z=s.Matrix([0,0,1,lam]);right=s.kronecker_product(s.eye(4),z);left=s.kronecker_product(z,s.eye(4));T=NN*right;both=NN*s.Matrix.hstack(right,left)
# Over rationalfunctionfield,normality means rankboth==rankright4. Testall5minors via pivotborder,remainder symbolic.
rows=list(T.T.rref()[1]);cols=list(range(4));B=T[rows,:];print('RIGHT_PIVOTS',rows,'DET',s.factor(B.det()),flush=True);rem=(NN*left-T*B.inv()*(NN*left)[rows,:]).applyfunc(s.cancel);polys=[s.Poly(s.fraction(x)[0],lam) for x in rem if x!=0];g=reduce(s.gcd,polys);print('NORMAL_LAM_GCD',g.as_expr(),flush=True)
for value in s.solve(g.as_expr(),lam):
 tt=T.subs(lam,value);ll=(NN*left).subs(lam,value);print('VALUE',value,'RANKS',tt.rank(),tt.row_join(ll).rank(),flush=True)
 if tt.rank()==tt.row_join(ll).rank():
  rows=list(tt.T.rref()[1]);sig=tt[rows,:].inv()*ll[rows,:];print('SIGMA',sig,flush=True)
