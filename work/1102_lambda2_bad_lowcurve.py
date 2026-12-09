import sys,json;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product
from scalar_quarter_finite_three_model import build_model
from exact_gaussian_univariate import GaussianUnivariateField
from exact_multivariate_hilbert import hilbert
D=build_model(True,'simple3_lambda2');v=D['symbols'];A=s.Symbol('A');reports=[]
for sig in(1,-1):
 t=-1+sig*s.I;vals={3:t,4:2*A,5:A,7:2,8:2+4*(A+1)/t,11:1,13:1};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(v)}).applyfunc(s.expand);assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(D['frame']*C[:,:6]).applyfunc(s.expand);K=GaussianUnivariateField(A);rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,5);print('SIGN',sig,'DIMENSIONS',dims,flush=True);reports.append({'sign':sig,'dims':dims,'stages':stages})
Path('work/1102_lambda2_bad_lowcurve_report.json').write_text(json.dumps(reports,indent=2)+'\n')
