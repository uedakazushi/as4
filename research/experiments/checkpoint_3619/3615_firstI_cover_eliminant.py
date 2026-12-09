from pathlib import Path
import json,sympy as S,time
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));s,f,h,y,t=S.symbols('v4 v5 hh y t');q=[S.sympify(z,locals={str(v):v for v in[s,f,h,y,t]})for z in D['quadrics']];print('QUADS',q,flush=True)
R=S.factor(S.resultant(q[0],q[1],f));print('RESULTANT',R,flush=True)
for sub in [{h:1,t:0},{h:1,y:0},{y:0,t:1}]:
 Q=[S.expand(z.subs(sub))for z in q];r=S.factor(S.resultant(*Q,f));print('SPECIAL',sub,Q,r,flush=True)
Path('work/3615_firstI_cover_resultants.json').write_text(json.dumps({'quadrics':[str(z)for z in q],'resultant':str(R),'seconds':time.monotonic()-st},indent=2)+'\n')
