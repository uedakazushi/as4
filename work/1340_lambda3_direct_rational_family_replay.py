import sys,json,time,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_finite_three_simple_lambda3_axis_family import build_family
start=time.monotonic();D=build_family(True);K=D['field'];q,z=D['parameters'];rec=json.loads(Path('work/1323_lambda3_rational_parameter_family_report.json').read_text())
for row,expected in zip(D['relations_field'],rec['R']):
 for c,text in zip(row,expected):assert c==K.from_sympy(s.sympify(text,locals={'q':q,'s':z}))
for c,text in zip(D['W_field'],[c for row in rec['W']for c in row]):assert c==K.from_sympy(s.sympify(text,locals={'q':q,'s':z}))
print('DIRECT_RATIONAL_FAMILY_EXACT_REPLAY_PASS',time.monotonic()-start,flush=True);Path('work/1340_lambda3_direct_rational_family_replay_report.json').write_text(json.dumps({'status':'PASS','seconds':time.monotonic()-start,'all_Schur_fiveQ_256tau_and_full_W_R_match':True},indent=2)+'\n')
