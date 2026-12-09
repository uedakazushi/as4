import sys,json;sys.path.insert(0,'code')
import sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
from itertools import product
from scalar_quarter_finite_three_model import build_model
from exact_gaussian_univariate import GaussianUnivariateField
from exact_multivariate_hilbert import hilbert
D=build_model(True,'simple3_lambda2');n=s.Symbol('n');vals={int(j):s.sympify(co,locals={'n':n})for j,co in json.loads(Path('research_inputs/scalar_quarter_finite_three_simple_lambda2_main_candidates.json').read_text())[0].items()};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])});R=(D['frame']*C[:,:6]).applyfunc(s.expand);null=DomainMatrix.from_Matrix(R.T).convert_to(s.QQ_I.frac_field(n)).nullspace().to_Matrix();assert(R.T*null.T).applyfunc(s.cancel)==s.zeros(6,10);K=GaussianUnivariateField(n);rels=[[(a,b,K.from_sympy(null[j,4*a+b]))for a,b in product(range(4),repeat=2)if null[j,4*a+b]!=0]for j in range(10)];dims,stages=hilbert(rels,K,6);print('QUADRATIC_DUAL_DIMENSIONS',dims,flush=True);Path('work/1127_lambda2_maincurve_quadratic_dual_report.json').write_text(json.dumps({'dims':dims,'stages':stages},indent=2)+'\n')
