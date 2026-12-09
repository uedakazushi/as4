from pathlib import Path
import json,sympy as S
D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));x,q,s,f,h,y,t=S.symbols('x q v4 v5 hh y t');Q=[S.sympify(z.replace('^','**'))for z in D['quadrics']]
for name,subs in [('R',{h:1/x,y:1/x,t:0,f:x*x*f}),('B',{x:-h*h,y:-1/(h*h),t:0})]:
 p=S.factor(Q[0].subs(subs));sol=S.factor(S.solve(p,f*f)[0]);print(name,'f²',sol)
 if name=='R':
  nn,dd=S.fraction(sol);polys=[]
  for z in [nn,dd]:
   pp=S.Poly(z,x);polys.append(S.Add(*(c*q**(m[0]//3)*x**(m[0]%3)for m,c in pp.terms())))
  print('R invariant f²',S.factor(polys[0]/polys[1]))
