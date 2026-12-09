import sys,json,sympy as s,time
from pathlib import Path
from sympy.polys.rings import ring
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_finite_three_simple_lambda3_onezero_model import build_onezero_model,cross_kernel_atlas,specialize_onezero_model
D=build_model(False,'simple3_lambda3');r,l,u=s.symbols('r ell u');atlas=cross_kernel_atlas(D);root=build_onezero_model(D);curves=json.loads(Path('research_inputs/scalar_quarter_finite_three_simple_lambda3_onezero_curves.json').read_text());reports=[]
for name,rec in curves.items():
 K=s.QQ.frac_field(u);free=atlas['finite']['free'];R,*_=ring(free,K);maps={r:K.from_sympy(s.sympify(rec['r'],locals={'u':u})),l:K.from_sympy(s.sympify(rec['ell'],locals={'u':u}))};start=time.monotonic();case=specialize_onezero_model(root,atlas['finite'],R,maps);old=json.loads(Path('work/1455_lambda3_onezero_curve_'+name+'_data.json').read_text());loc={str(q):q for q in list(D['symbols'])+[u]};assert len(case['constraints'])==len(old['constraints'])
 for q,text in zip(case['constraints'],old['constraints']):assert not(q-R.from_expr(s.sympify(text,locals=loc)))
 assert not(case['P']-R.from_expr(s.sympify(old['P'],locals=loc)));print('FRESH_PRIMITIVE_CURVE_ALL_Q_P_MATCH_PASS',name,'SECONDS',time.monotonic()-start,flush=True);reports.append({'case':name,'status':'PASS','constraints':len(case['constraints']),'seconds':time.monotonic()-start})
K=s.QQ.frac_field(l);raw=build_onezero_model(D,s.Integer(1),solve_high=False)
for mode,name in(('finite','finite_generic'),('plus','plus'),('infinity','infinity')):
 field=K if mode=='finite'else s.QQ;free=atlas[mode]['free']+[D['symbols'][j]for j in(11,12,14)];R,*_=ring(free,field);maps={r:field.one,l:field.from_sympy(l)if mode=='finite'else field.one};case=specialize_onezero_model(raw,atlas[mode],R,maps);old=json.loads(Path('work/1473_lambda3_onezero_F0_'+name+'_data.json').read_text());loc={str(q):q for q in list(D['symbols'])+[l]};assert len(case['constraints'])==len(old['constraints'])
 for q,text in zip(case['constraints'],old['constraints']):assert not(q-R.from_expr(s.sympify(text,locals=loc)))
 assert not(case['P']-R.from_expr(s.sympify(old['P'],locals=loc)));print('FRESH_F0_ALL_Q_P_MATCH_PASS',mode,flush=True);reports.append({'case':'F0_'+mode,'status':'PASS','constraints':len(case['constraints'])})
Path('work/1571_lambda3_onezero_specialization_controls_report.json').write_text(json.dumps(reports,indent=2)+'\n')
