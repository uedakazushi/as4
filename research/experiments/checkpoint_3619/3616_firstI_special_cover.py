from pathlib import Path
import sympy as S,json,time
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));s,f,h,y,t=S.symbols('v4 v5 hh y t');q=[S.sympify(z,locals={str(v):v for v in[s,f,h,y,t]})for z in D['quadrics']]
for sub in [{h:1,t:0},{h:1,y:0},{y:0,t:1}]:
 Q=[S.expand(z.subs(sub))for z in q];r=S.factor(S.resultant(*Q,f));print('SPECIAL',sub,'Q',Q,'RESULTANT',r,flush=True)
print('SECONDS',time.monotonic()-st)
