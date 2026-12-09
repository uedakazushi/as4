import sys,json;sys.path.insert(0,'code')
import sympy as s
from pathlib import Path
from itertools import combinations
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_lambda2');vv=D['symbols'];n=s.Symbol('n');vals={int(j):s.sympify(co,locals={'n':n})for j,co in json.loads(Path('work/1104_lambda2_maincurves_report.json').read_text())[0]['coordinates'].items()};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(vv)});R=(D['frame']*C[:,:6]).applyfunc(s.expand);x,y=s.symbols('x y')
for basepoint in (2,):
 others=[j for j in range(3)if j!=basepoint];F=s.zeros(2,4);F[0,basepoint]=1;F[1,3]=1;F[1,others[0]]=-x;F[1,others[1]]=-y;M=(s.kronecker_product(F,F)*R).applyfunc(s.expand);assert M[0,:]==s.zeros(1,6)
 polys=list({s.expand(M[1:,list(cols)].det())for cols in combinations(range(6),3)}-{s.Integer(0)});G=s.groebner(polys,x,y,domain=s.QQ_I.frac_field(n));print('BASEPOINT',basepoint,'QUOTIENT_RANK2_IDEAL',[str(q)for q in G.polys],flush=True)
