import sys;sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'double3_lambda110');x=s.Symbol('x');vals={0:1,1:1,2:1/x,3:(3*x*x-1)/(2*x*(x*x-1)),4:x*(3-x*x)/(2*(x*x-1)),5:x*(3-x*x)/(4*(x*x-1)),6:1-x*x,7:-2*x,9:(3*x*x-1)/x,10:-(x*x-1)**2/(2*x),11:4,12:-(3*x**4+1)/(2*x*x),13:x,14:(x**4-8*x*x-1)/(4*x*x)};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])}).applyfunc(s.cancel);R=(D['frame']*C[:,:6]).applyfunc(s.cancel).applyfunc(s.expand);from exact_gaussian_univariate import GaussianUnivariateField
K=GaussianUnivariateField(x)
from exact_multivariate_hilbert import hilbert
rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a in range(4)for b in range(4)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,5);print('GENERIC_H',dims,flush=True)
import json
from pathlib import Path
Path('work/1053_double110_curve_flint_hilbert_report.json').write_text(json.dumps({'dimensions':dims,'stages':stages,'scope':'Exactfunctionfield Hilbert;all-specialization lowerbound by polynomialfullrelationmatrixrank.'},indent=2)+'\n')
