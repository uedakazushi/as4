import sys
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import normal
lam,x,g,U,Km,A,B,C,J,D,R=setup();r=s.symbols('r');v=normal(lam,1,x,g,1);assert all(s.cancel(e.subs(v,simultaneous=True))==0 for e in D)
BB=B.subs(v,simultaneous=True);print('STAR DETS',[s.factor(BB[I,I].det()) for I in [[0,1,2],[0,3,4],[1,3,5],[2,4,5]]],flush=True)
from exact_multivariate_hilbert import hilbert
from exact_gaussian_hilbert import GaussianField
RR=R.subs(v,simultaneous=True).applyfunc(s.cancel);K=GaussianField((lam,));relations=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]!=0] for j in range(6)]
print(hilbert(relations,K,4),flush=True)
