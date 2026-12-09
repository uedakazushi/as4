import sys,json,sympy as s,time
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_finite_three_simple_lambda3_onezero_model import build_onezero_model
D=build_model(False,'simple3_lambda3');data=build_onezero_model(D);old=json.loads(Path('work/1462_lambda3_onezero_rank4_data.json').read_text());R=data['ring'];loc={str(q):q for q in D['symbols']};loc['r']=data['r'];assert len(data['constraints'])==len(old['constraints'])
for a,text in zip(data['constraints'],old['constraints']):assert not(a-R.from_expr(s.sympify(text,locals=loc)))
assert not(data['P']-R.from_expr(s.sympify(old['PfSS'],locals=loc)))
for row,texts in zip(data['cross'],old['radical_cross']):
 for a,text in zip(row,texts):assert not(a-R.from_expr(s.sympify(text,locals=loc)))
for idx in(11,12,14):assert not(data['values'][idx]-R.from_expr(s.sympify(old['high_solutions']['v'+str(idx)],locals=loc)))
print('PERMANENT_ONEZERO_ROOT_ALL72Q_P_CROSS_HIGH_MATCH_PASS',flush=True);raw=build_onezero_model(D,solve_high=False);rr=data['r'];rring=s.QQ.frac_field(rr);odd=D['symbols'];checks=0
for left,right in zip(sum(data['cross'],[]),sum(raw['cross'],[])):
 assert s.expand(left.as_expr()-right.as_expr())==0;checks+=1
at1=build_onezero_model(D,normalized_r=s.Integer(1),solve_high=False);assert at1['field']==s.QQ;print('UNSOLVED_CROSS_ALL_R_AND_F0_DIRECT_MODEL_PASS',checks,flush=True);Path('work/1568_lambda3_onezero_root_permanent_control_report.json').write_text(json.dumps({'status':'PASS','Fnonzero72Q/P/12cross/3high':'Allcoefficientsmatchindependentcanonical1462derivation','unsolved_cross':'MatcheswithoutFnonzerolocalization,allr!=0','Fzero':'Directr1highfreeQQmodelreconstructed'},indent=2)+'\n')
