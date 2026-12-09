import sys,json,time,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix as DM
u=s.Symbol('u');x=s.symbols('x1 x2 x3');xx=[s.Integer(1),*x];K=s.QQ_I.frac_field(u);PR=K.poly_ring(*x);rec=json.loads(Path('work/1495_lambda3_onezero_F0_corner_1_hilbert_report.json').read_text());rows=[[K.from_sympy(s.sympify(q,locals={'u':u}))for q in row]for row in rec['relations']];M=[[sum((PR.from_sympy(xx[a])*PR.ring.ground_new(rows[j][4*a+k])for a in range(4)),PR.zero)for k in range(4)]for j in range(6)];polys=[];real=True;start=time.monotonic()
for ids in combinations(range(6),4):
 val=DM([[M[j][k]for k in range(4)]for j in ids],(4,4),PR).det();p=val;p=p/p.LC
 for co in p.values():
  for pp in(co.numer,co.denom):
   if any(q.y for q in pp.values()):real=False
 expr=p.as_expr();polys.append(s.sstr(expr));print('GENERIC_POINT_MINOR',ids,'TERMS',len(p),'REAL',real,'SECONDS',time.monotonic()-start,flush=True)
Path('work/1505_lambda3_corner_generic_pointscheme_data.json').write_text(json.dumps({'scope':'QQI(u)allfifteen4minorsonpatcha1','all_monic_minors_real':real,'polynomials':polys},indent=2)+'\n')
