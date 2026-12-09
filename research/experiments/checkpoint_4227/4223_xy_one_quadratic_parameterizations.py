from pathlib import Path
import json,sympy as s
h,n,sv,fv=s.symbols('hh n v4 v5');D=json.load(open('work/4215_xy_one_constructed_branches.json'));out=[]
for rec in D['records']:
 qs=[s.sympify(q)for q in rec['quadrics']];q0,q1=[s.together(q).as_numer_denom()[0]for q in qs]
 elim=s.factor(s.Poly(q1,fv).coeff_monomial(fv**2)*q0-s.Poly(q0,fv).coeff_monomial(fv**2)*q1);elim=s.Poly(elim,sv).primitive()[1];print(rec['branch'],'S_ELIM',s.factor(elim.as_expr()))
 roots=s.solve(elim.as_expr(),sv);print('ROOTS',list(map(s.factor,roots)))
 if rec['branch'].startswith('rational'):
  hv=-n*n;ss=s.factor((h**3-3+4*n**3)/((h**3+1)*(h**3+9))).subs(h,hv);assert s.factor(elim.as_expr().subs({h:hv,sv:ss},simultaneous=True))==0
  f2=s.factor((-s.Poly(q1,fv).coeff_monomial(1)/s.Poly(q1,fv).coeff_monomial(fv**2)).subs({h:hv,sv:ss},simultaneous=True));out.append({'branch':'rational','h':str(hv),'s':str(s.factor(ss)),'f_square':str(f2)})
 else:
  for ss in roots:
   f2=s.factor((-s.Poly(q0,fv).coeff_monomial(1)/s.Poly(q0,fv).coeff_monomial(fv**2)).subs(sv,ss));out.append({'branch':'quadratic','h':str(h),'s':str(s.factor(ss)),'f_square':str(f2)})
for row in out:print(row)
Path('work/4223_xy_one_quadratic_parameterizations.json').write_text(json.dumps({'status':'EXACT_CONSTRUCTED_BRANCH_PARAMETERIZATIONS_ONLY','records':out},indent=2)+'\n')
