import sys,json;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product
from scalar_quarter_finite_three_model import build_model
from exact_gaussian_univariate import GaussianUnivariateField
from exact_multivariate_hilbert import hilbert
D=build_model(True,'simple3_lambda2');v=D['symbols'];A=s.Symbol('A');jobs=[];reports=[]
for sig in(1,-1):
 ii=sig*s.I;n=(-1+ii)/2
 jobs.append(('off1point'+str(sig),{1:1,3:-2*n-1,4:2,5:1,7:2*n,8:-2*n-2,9:s.Rational(1,2),13:n,14:-2},False))
 jobs.append(('off1curve'+str(sig),{1:1,4:2,5:1,6:A/2,7:-2,8:2*ii,9:(1+ii)/2,10:-A*A/(4*(1+ii)),13:-1,14:A-2},True))
 jobs.append(('off6point1_'+str(sig),{4:2,5:1,6:1,7:-2,8:2*ii,10:(ii-1)/2,13:-1,14:2},False))
 jobs.append(('off6point2_'+str(sig),{4:2*ii,5:1,6:1,7:-2*(1+ii),8:2,10:(-1+ii)/4,13:-ii,14:2},False))
 jobs.append(('singlecurve2_'+str(sig),{4:-2*ii,5:1,7:-(A+2)/(1+ii),8:A,13:ii},True))
 n=A;t=-1+ii
 jobs.append(('singlecurve3_'+str(sig),{3:n*t,4:2,5:1,7:2*n,8:-2*ii*n-2-2*ii,13:n},True))
for name,vals,variable in jobs:
 C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(v)}).applyfunc(s.cancel);assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);pf=s.factor(D['pfaffian'].as_expr().subs({var:vals.get(j,0)for j,var in enumerate(v)}));R=(D['frame']*C[:,:6]).applyfunc(s.cancel).applyfunc(s.expand);K=GaussianUnivariateField(A)if variable else s.QQ_I;rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,5);print('CANDIDATE',name,'PF',pf,'DIMS',dims,flush=True);reports.append({'name':name,'coordinates':{str(j):str(co)for j,co in vals.items()},'pf':str(pf),'dims':dims,'stages':stages});Path('work/1115_lambda2_low_candidates_growth_report.json').write_text(json.dumps(reports,indent=2)+'\n')
