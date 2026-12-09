import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_flag_full');z,y=s.symbols('z y');vals=json.loads(Path('work/1166_fullflag_branch1_growth_report.json').read_text())['coords'];C=D['matrix'].subs({D['symbols'][int(j)]:s.sympify(co,locals={'z':z})for j,co in vals.items()});R=(D['frame']*C[:,:6]).applyfunc(s.cancel);g=z*(z+2)/(z*z-2);reports=[]
for sign in(1,-1):
 point=s.Matrix([1,-(z+1-sign*s.I)/z-(1-sign*s.I)*y/z,y,sign*s.I*g]);M=s.Matrix(6,4,lambda j,k:s.cancel(sum(point[a]*R[4*a+k,j]for a in range(4))));clean=[]
 for row in M.tolist():
  den=s.lcm([q.as_numer_denom()[1]for q in row]);clean.append([s.cancel(q*den).expand()for q in row])
 PR=s.QQ_I.poly_ring(z,y);MM=DM.from_Matrix(s.Matrix(clean)).convert_to(PR);field=s.QQ_I.frac_field(z);gcd=None
 for rows in combinations(range(6),4):
  pp=PR.to_sympy(MM.extract(list(rows),list(range(4))).det());poly=s.Poly(pp,y,domain=field)
  if poly.is_zero:continue
  gcd=poly.monic()if gcd is None else s.gcd(gcd,poly).monic()
  print('QUAD_GCD',sign,rows,gcd.degree(),flush=True)
 assert gcd is not None;qq=s.factor(gcd.as_expr());disc=s.factor(s.discriminant(gcd.as_expr(),y));print('POINT_QUADRATIC',sign,qq,'DISCRIMINANT',disc,flush=True);reports.append({'sign':sign,'point_template':list(map(str,point)),'quadratic':str(qq),'discriminant':str(disc)})
Path('work/1190_fullflag_generic_cover_points_report.json').write_text(json.dumps(reports,indent=2)+'\n')
