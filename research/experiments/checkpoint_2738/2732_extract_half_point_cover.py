from pathlib import Path
import json,time
import sympy as s
start=time.monotonic();p1,p2,p3,ii=s.symbols('p1 p2 p3 ii');raw=Path('work/2731_half_closed_polynomial_QQ_points_raw.txt').read_text().split('HALF_ORIGINAL_QQ_LEX\n')[1].strip();polys=[s.sympify(line.strip().rstrip(',').replace('^','**'),locals={'p1':p1,'p2':p2,'p3':p3,'ii':ii})for line in raw.splitlines()if line.strip()];assert s.expand(polys[0]-(ii*ii+1))==0;polys=polys[1:];assert len(polys)==4
factors=s.factor_list(s.Poly(polys[0],p3,domain=s.QQ_I))[1];print('HALF_QQI_P3_FACTORS',[(f.degree(),str(f.monic().as_expr())if f.degree()<=2 else'quartic')for f,e in factors],flush=True)
linear=next(f for f,e in factors if f.degree()==1);root=s.cancel(-linear.nth(0)/linear.nth(1),extension=s.I)
L2=s.Poly(s.cancel(polys[1].subs(p3,root),extension=s.I),p2,domain=s.QQ_I);assert L2.is_zero
L3=s.Poly(s.cancel(polys[2].subs(p3,root),extension=s.I),p2,domain=s.QQ_I).monic();assert L3.degree()==2
b,c=L3.nth(1),L3.nth(0);disc=s.factor(s.cancel(b*b-4*c,extension=s.I),extension=s.I)
p1expr=s.Poly(polys[3],p1).monic();alpha=s.cancel(-p1expr.nth(0).subs(p3,root),extension=s.I)
print('HALF_POINT_QUADRATIC_DATA','p3',root,'p2quad',L3.as_expr(),'disc',disc,'p1',alpha,flush=True)
Path('work/2732_half_point_cover.json').write_text(json.dumps({'status':'EXACT_QQI_POINT_COVER_DATA_ORIGINAL_RELATION_REPLAY_NEXT','p3':str(root),'p2_b':str(b),'p2_c':str(c),'discriminant':str(disc),'p1':str(alpha),'seconds':time.monotonic()-start},indent=2)+'\n')
