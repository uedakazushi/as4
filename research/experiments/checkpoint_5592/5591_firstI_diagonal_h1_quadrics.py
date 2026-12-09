from pathlib import Path
import sys,json,time
sys.path.insert(0,'code')
import sympy as S
st=time.monotonic();d=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));h,y,t,s,f=S.symbols('hh y t v4 v5');qs=[S.factor(S.sympify(v.replace('^','**')).subs(h,1))for v in d['quadrics']];print('H1_DIAGONAL_QUADRICS',*qs,sep='\n',flush=True)
r=S.factor(S.resultant(*qs,f));print('RESULTANT_F',r,flush=True);print('SECONDS',time.monotonic()-st,flush=True)
Path('work/5591_firstI_diagonal_h1_quadrics.json').write_text(json.dumps({'status':'DISCOVERY_EXACT_H1_SPECIALIZED_GENERIC_CONSTRUCTION_NOT_CLOSED_CLASSIFICATION','quadrics':list(map(str,qs)),'f_resultant':str(r),'seconds':time.monotonic()-st},indent=2)+'\n')
