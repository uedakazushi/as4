from pathlib import Path
import json,sympy as s,time
st=time.monotonic();d=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));h,y,t,sv,fv,x=s.symbols('hh y t v4 v5 x');parse=lambda q:s.sympify(q.replace('^','**'));reports=[]
for name,yvalue in [('rational_h_equals_y',h),('quadratic_x_equals_minus_h_squared',-1/h**2)]:
 sub={y:yvalue,t:0,x:1/h if name.startswith('rational') else -h**2};qs=[s.factor(parse(q).subs(sub,simultaneous=True))for q in d['quadrics']];den=s.factor(parse(d['auxiliary_denominator']).subs(sub,simultaneous=True));r={'branch':name,'quadrics':list(map(str,qs)),'auxiliary_denominator':str(den)};reports.append(r);print(r,flush=True)
Path('work/4215_xy_one_constructed_branches.json').write_text(json.dumps({'status':'EXACT_CONSTRUCTED_BRANCH_RESTRICTION_ONLY','records':reports,'seconds':time.monotonic()-st},indent=2)+'\n')
