import json,sympy as s,time
from pathlib import Path
v=s.symbols('v:15');r,t,A,C,b,p,c,h,k=s.symbols('r s A C b p c h k');loc=dict(zip(map(str,v),v));rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());su={v[0]:1,v[1]:r,v[6]:t,v[2]:b,v[3]:p,v[4]:2*c+A,v[5]:c,v[7]:-b,v[8]:2*h+C,v[9]:k,v[10]:h,v[13]:-(A-C)/4-(r-t)*b/2};out=[]
for i,q in enumerate(rec['constraints']):
 qq=s.factor(s.sympify(q,locals=loc).subs(su,simultaneous=True));print('J',i,qq,flush=True);out.append(str(qq))
Path('work/1367_lambda3_Dzero_new_linear_reduction_report.json').write_text(json.dumps({'scope':'ConditionalnewLidentitypendingQQreplay','constraints':out},indent=2)+'\n')
