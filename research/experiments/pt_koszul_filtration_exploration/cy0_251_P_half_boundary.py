import sys,json,sympy as s
sys.path.insert(0,'code')
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import normal
from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import hilbert
la,x,g,U,Km,A,B,C,J,D,R=setup();r=s.symbols('r');RR=R.subs(normal(la,r,x,g,1),simultaneous=True).subs(la,-s.Rational(1,2)).applyfunc(s.cancel)
K=GaussianField([r]);rels=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]!=0] for j in range(6)]
dims,rank=hilbert(rels,K,5);print('HALF_BOUNDARY',dims,flush=True);json.dump({'dimensions':dims,'rank_report':rank},open('work/251_P_half_boundary.json','w'),indent=2)
