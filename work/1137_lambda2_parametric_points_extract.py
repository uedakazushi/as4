from pathlib import Path
import sympy as s,json
x0,x1,x2=s.symbols('x0 x1 x2');n=s.Symbol('nn');points={}
for N in(0,1,-1):
 p=Path('work/1136_lambda2_parametric_pointscheme/sample'+str(N)+'_basis.txt')
 if not p.exists():continue
 polys=s.sympify('['+p.read_text().strip().replace('^','**')+']',locals={'x0':x0,'x1':x1,'x2':x2,'ii':s.I});univ=next(q for q in polys if q.free_symbols<={x0});fac=s.factor_list(univ,x0,extension=s.I)[1];roots=[s.solve(q,x0)[0]for q,e in fac if s.degree(q,x0)==1];roots.sort(key=lambda q:(s.re(q),s.im(q)));pts=[]
 for root in roots:
  eq=[s.expand(q.subs(x0,root))for q in polys];sol=s.solve(eq,(x1,x2),dict=True);assert len(sol)==1;point=[root,s.simplify(sol[0][x1]),s.simplify(sol[0][x2]),s.Integer(1)];pts.append(list(map(str,point)));print('N',N,'POINT',pts[-1],flush=True)
 points[str(N)]=pts
Path('work/1137_lambda2_rational_points_samples.json').write_text(json.dumps(points,indent=2)+'\n')
