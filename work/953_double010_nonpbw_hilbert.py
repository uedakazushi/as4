import sys,json
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
D=build_model(False,'double3_lambda010');v=D['symbols'];values={0:4,1:1,2:1,3:6,4:-2,5:-1,6:-1,7:-2,9:3,10:-s.Rational(1,2),11:4,12:-s.Rational(3,2),13:1,14:1};C=D['matrix'].subs({a:values.get(j,0)for j,a in enumerate(v)});R=(D['frame']*C[:,:6]).applyfunc(s.expand);K=s.QQ_I;relations=[[(a,b,K.from_sympy(R[4*a+b,j]))for a in range(4)for b in range(4)if R[4*a+b,j]!=0]for j in range(6)];dims,reports=hilbert(relations,K,6);print('HILBERT',dims,flush=True);open('work/953_double010_nonpbw_hilbert_report.json','w').write(json.dumps({'dimensions':dims,'stages':reports,'scope':'Exact fixed-candidate Hilbert dimensions;not all-value regularity.'},indent=2)+'\n')
