import sys,json;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product
from scalar_quarter_finite_three_model import build_model
from exact_gaussian_univariate import GaussianUnivariateField
from exact_multivariate_hilbert import hilbert
D=build_model(True,'simple3_lambda2');v=D['symbols'];n=s.Symbol('n');reports=[]
curves=[{0:1,1:n-s.Rational(3,4),2:1,4:-s.Rational(3,2),5:2*n-s.Rational(5,4),6:n-s.Rational(1,4),7:1,8:1-2*n,9:-2*n*n+3*n-s.Rational(9,8),10:n/2-s.Rational(1,8),11:2*n+s.Rational(1,2),12:-s.Rational(3,2),13:n,14:4*n*n-5*n+s.Rational(5,2)},
{0:1,1:s.Rational(1,4)-n,2:1,3:s.Rational(1,2)-2*n,4:-1,5:-s.Rational(1,2),6:s.Rational(3,4)-n,7:s.Rational(3,2),8:2*n-1,9:s.Rational(1,8)-n/2,10:2*n*n-3*n+s.Rational(9,8),11:s.Rational(3,2),12:-2*n-s.Rational(1,2),13:n,14:4*n*n-5*n+s.Rational(5,2)}]
for j,vals in enumerate(curves[:1]):
 C=D['matrix'].subs({var:vals.get(k,0)for k,var in enumerate(v)}).applyfunc(s.expand);assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);print('PF',j,s.factor(D['pfaffian'].as_expr().subs({var:vals.get(k,0)for k,var in enumerate(v)})),flush=True);R=(D['frame']*C[:,:6]).applyfunc(s.expand);K=GaussianUnivariateField(n);rels=[[(a,b,K.from_sympy(R[4*a+b,k]))for a,b in product(range(4),repeat=2)if R[4*a+b,k]!=0]for k in range(6)];dims,stages=hilbert(rels,K,7);print('CURVE',j,'DIMENSIONS',dims,flush=True);reports.append({'curve':j,'coordinates':{str(k):str(q)for k,q in vals.items()},'dims':dims,'stages':stages})
Path('work/1112_lambda2_maincurve_H7_report.json').write_text(json.dumps(reports,indent=2)+'\n')
