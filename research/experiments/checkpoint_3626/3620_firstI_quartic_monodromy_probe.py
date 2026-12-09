import json,sympy as S,time
from pathlib import Path
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));s,f,h,y,t,z=S.symbols('v4 v5 hh y t z');qs=[S.sympify(q).subs({h:1,y:0})for q in D['quadrics']];r=S.Poly(S.resultant(*qs,f),s);a,b,c,d,e=r.all_coeffs();res=S.cancel((z**3-c/a*z**2+(b*d/a**2-4*e/a)*z+(4*c*e/a**2-d*d/a**2-b*b*e/a**3))*a**3);res=S.factor(res);disc=S.factor(S.discriminant(r.as_expr(),s));print('RESOLVENT',res,flush=True);print('DISCRIMINANT',disc,flush=True)
fac=S.factor_list(S.together(res).as_numer_denom()[0],z);print('RESOLVENT_FACTORS',fac,flush=True)
Path('work/3620_quartic_monodromy_report.json').write_text(json.dumps({'resolvent':str(res),'discriminant':str(disc),'seconds':time.monotonic()-st,'scope':'Discovery only; factorization over QQ(t) does not prove geometric irreducibility.'},indent=2)+'\n')
