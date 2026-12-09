import sys,json;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
from itertools import product
from scalar_quarter_finite_three_model import build_model
from exact_gaussian_univariate import GaussianUnivariateField
from exact_multivariate_hilbert import hilbert
D=build_model(True,'simple3_flag_full');v=D['symbols'];z=s.Symbol('z');rr=2/(z*z-2);xx=-2*(z+1)/(z*(z+2));base={v[0]:1,v[1]:rr+1,v[2]:1,v[3]:xx,v[5]:xx/2,v[6]:rr,v[7]:1,v[8]:xx,v[10]:s.Rational(1,2)};data=json.loads(Path('work/1152_simple_full_filtered_Schur_elimination_report.json').read_text());loc={str(q):q for q in v};vals={j:s.sympify(co)for j,co in {0:1,1:rr+1,2:1,3:xx,5:xx/2,6:rr,7:1,8:xx,10:s.Rational(1,2)}.items()}
for kind in('middle_solutions','high_solutions'):
 for name,co in data[kind].items():
  j=int(name[1:]);vals[j]=s.factor(s.cancel(s.sympify(co,locals=loc).subs(base,simultaneous=True)))
print('CURVE_COORDINATES',[(j,str(co))for j,co in vals.items()],flush=True);C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(v)}).applyfunc(s.cancel);assert(C[6:,6:]-C[6:,:6]*DomainMatrix.from_Matrix(C[:6,:6]).convert_to(s.QQ.frac_field(z)).inv().to_Matrix()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);pf=s.factor(D['pfaffian'].as_expr().subs({var:vals.get(j,0)for j,var in enumerate(v)}));print('PF',pf,flush=True);R=(D['frame']*C[:,:6]).applyfunc(s.cancel).applyfunc(s.expand);K=GaussianUnivariateField(z);relations=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(relations,K,5);print('BRANCH1_GENERIC_DIMENSIONS',dims,flush=True);Path('work/1166_fullflag_branch1_growth_report.json').write_text(json.dumps({'coords':{str(j):str(co)for j,co in vals.items()},'pf':str(pf),'dims':dims,'stages':stages},indent=2)+'\n')
