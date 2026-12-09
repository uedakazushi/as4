from pathlib import Path
import sympy as S,json,time
st=time.monotonic();d=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));h,n,s,f=S.symbols('hh nn v4 v5');x,y,t=S.symbols('x y t');read=lambda q:S.sympify(q.replace('^','**'),locals={'hh':h,'v4':s,'v5':f,'x':x,'y':y,'t':t});reports=[]
for branch,sub in [('h1',{h:1,y:n,t:0}),('h_quadratic',{y:h+1+1/h,t:0})]:
 q=[S.factor(read(z).subs(sub,simultaneous=True)) for z in d['quadrics']];f2=S.factor(S.solve(q[1],f**2)[0]);elim=S.factor(q[0].subs(f**2,f2));poly=S.Poly(elim,s);disc=S.factor(S.discriminant(poly.as_expr(),s));resf=S.factor(S.resultant(poly.as_expr(),S.fraction(f2)[0],s));den=S.factor(read(d['auxiliary_denominator']).subs({**sub,x:n if branch=='h1' else h+1+1/h},simultaneous=True));r={'branch':branch,'quadrics':list(map(str,q)),'f_square':str(f2),'s_quadratic':str(elim),'s_discriminant':str(disc),'f_zero_resultant':str(resf),'auxiliary_denominator':str(den),'seconds':time.monotonic()-st};reports.append(r);print(branch,disc,resf,den,flush=True)
Path('work/4647_diagonal_small_model_critical_factors.json').write_text(json.dumps(reports,indent=2)+'\n')
