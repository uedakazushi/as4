from pathlib import Path
import sympy as s,json
x=s.Symbol('x3');ii=s.Symbol('ii');text=Path('work/1268_lambda3_special_pointscheme/patch0_basis.txt').read_text();p=s.sympify(text.split(',')[0].replace('^','**'),locals={'x3':x,'ii':s.I});factors=s.factor_list(p,x,extension=s.I)[1];pts=json.loads(Path('work/1302_lambda3_special_modular_points_report.json').read_text());prime=pts['prime'];imag=pts['i']
def gf(c):
 a,b=s.expand(c).as_real_imag();return(int(a.p)*pow(int(a.q)%prime,-1,prime)+imag*int(b.p)*pow(int(b.q)%prime,-1,prime))%prime
report=[]
for j,(q,e)in enumerate(factors):
 P=s.Poly(q,x,domain=s.QQ_I);roots=[k for k,point in enumerate(pts['points'])if point[0]==1 and sum(gf(c)*pow(point[3],m[0],prime)for m,c in P.terms())%prime==0];disc=s.factor(s.discriminant(q,x),extension=s.I);print('FACTOR',j,'DEGREE',P.degree(),'DISC',disc,'POINTS',roots,flush=True);report.append({'polynomial':str(q),'degree':P.degree(),'discriminant':str(disc),'modular_point_indices':roots})
print('QUAD_DISC_RATIO',s.factor(s.sympify(report[1]['discriminant'])/s.sympify(report[2]['discriminant'])),flush=True);Path('work/1307_lambda3_filtration_point_fields_report.json').write_text(json.dumps(report,indent=2)+'\n')
