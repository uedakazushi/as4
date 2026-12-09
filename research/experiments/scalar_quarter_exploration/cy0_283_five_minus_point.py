import sys,json,sympy as s,itertools
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_x_full22 import exact_hilbert_from_coefficients
j=json.load(open('work/283_five_polynomial_B.json'));t=s.symbols('t:7');x=s.Symbol('x');a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c-a*b,a*d-a*b,b*c-a*b,b*d+a*b,c*d]),*K);B=s.Matrix(j['B']).subs({x:-1,**dict(zip(t,[1,-1,0,-1,1,1,1]))});print('rank',B.rank(),'SSrows',B[:5,:].rank(),flush=True);piv=B.rref()[1];R=Z*B[:,piv];rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k]))for i,j in itertools.product(range(4),repeat=2)if R[4*i+j,k]]for k in range(6)];dims,cert=exact_hilbert_from_coefficients(rel,s.QQ_I,5);print('Hilbert',dims,flush=True);Path('work/283_five_minus_point.json').write_text(json.dumps({'B':B.tolist(),'R':R.tolist(),'hilbert':dims,'quotient_certificate':cert},indent=2,default=str)+'\n')
