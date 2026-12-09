from pathlib import Path
import sympy as s,json
x1,x2,x3=s.symbols('x1 x2 x3');qq=s.sympify('['+Path('work/1130_lambda2_maincurve_pointscheme/patch0_basis.txt').read_text().replace('^','**')+']',locals={'x1':x1,'x2':x2,'x3':x3});points=[]
for root in(s.Rational(4,5)+2*s.I/5,s.Rational(4,5)-2*s.I/5,s.Rational(8,17)+2*s.I/17,s.Rational(8,17)-2*s.I/17):
 xx1=s.simplify(s.solve(qq[2],x1)[0].subs(x3,root));xx2=s.simplify(s.solve(qq[1],x2)[0].subs(x3,root));point=[s.Integer(1),xx1,xx2,root];points.append(list(map(str,point)));print('POINT',list(map(str,point)))
 j=len(points)-1;t=Path('work/1106_lambda2_maincurve_apolar.py').read_text();start=t.index('P=s.eye(4);');end=t.index('TT=s.kronecker_product',start);t=t[:start]+"P=s.eye(4);P[:,3]=s.Matrix([s.sympify(q)for q in "+repr(list(map(str,point)))+"]);"+t[end:];t=t.replace('TT=s.kronecker_product(P,P)','TT=s.kronecker_product(P.T,P.T)').replace('1106_lambda2_maincurve_apolar_report','1131_lambda2_point'+str(j)+'_apolar_report');Path('work/1131_lambda2_point'+str(j)+'_apolar.py').write_text(t)
Path('work/1131_lambda2_rational_points.json').write_text(json.dumps(points,indent=2)+'\n')
