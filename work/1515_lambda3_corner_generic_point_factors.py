import sympy as s,json,re
from pathlib import Path
u,x1,x2,x3,ii=s.symbols('u x1 x2 x3 ii');loc={str(q):q for q in[u,x1,x2,x3,ii]};text=Path('work/1510_lambda3_corner_generic_pointscheme_reduced.out').read_text();gs=[s.sympify(line.split('=',1)[1].replace('^','**'),locals=loc)for line in text.splitlines()if re.match(r'G\[\d+\]=',line)];print('G2_FACTOR',s.factor(gs[1],extension=s.I),flush=True);factors=s.factor_list(gs[1],extension=s.I)[1];report=[]
for q,e in factors:
 if s.degree(q,x3)<=1:continue
 pp=s.Poly(q,x3,domain=s.QQ_I.frac_field(u));disc=s.factor(s.discriminant(pp.as_expr(),x3));print('FACTOR',s.factor(pp.as_expr()),'DISC',disc,flush=True);report.append({'polynomial':str(pp.as_expr()),'discriminant':str(disc)})
Path('work/1515_lambda3_corner_generic_point_factors_report.json').write_text(json.dumps(report,indent=2)+'\n')
