import sys,json;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
D=build_model(False,'simple3_flag_full');v=D['symbols'];loc={str(q):q for q in v};data=json.loads(Path('work/1152_simple_full_filtered_Schur_elimination_report.json').read_text());base={v[0]:1,v[1]:-1,v[2]:1,v[3]:-s.Rational(4,3),v[5]:-s.Rational(2,3),v[6]:-2,v[7]:1,v[8]:-s.Rational(4,3),v[10]:s.Rational(1,2)};su=dict(base)
for kind in('middle_solutions','high_solutions'):
 for name,co in data[kind].items():su[loc[name]]=s.cancel(s.sympify(co,locals=loc).subs(base))
C=D['matrix'].subs(su).applyfunc(s.expand);R=(D['frame']*C[:,:6]).applyfunc(s.expand);K=s.QQ_I;relations=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(relations,K,7);print('SAMPLE_Z1_DIMENSIONS',dims,flush=True)
