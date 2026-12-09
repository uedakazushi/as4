import sys,json;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
D=build_model(False,'simple3_flag_full');values={0:1,1:1,2:1,4:-2,7:1,9:-1,10:s.Rational(1,2),11:2,12:3,14:-4};C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(D['symbols'])}).applyfunc(s.expand);R=(D['frame']*C[:,:6]).applyfunc(s.expand);K=s.QQ_I;relations=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(relations,K,5);print('SAMPLE_Z1_DIMENSIONS',dims,flush=True)
