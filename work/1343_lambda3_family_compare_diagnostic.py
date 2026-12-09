import sys,json,time,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_finite_three_simple_lambda3_axis_family import build_family
start=time.monotonic();D=build_family(True);K=D['field'];q,z=D['parameters'];current={'R':[[str(K.to_sympy(c))for c in row]for row in D['relations_field']],'W':[[str(K.to_sympy(c))for c in D['W_field'][j*16:j*16+16]]for j in range(16)]};Path('work/1343_lambda3_reconstructed_family_data.json').write_text(json.dumps(current,indent=2)+'\n');old=json.loads(Path('work/1323_lambda3_rational_parameter_family_report.json').read_text());structural=0
for key in('R','W'):
 for j,(row,expected)in enumerate(zip(current[key],old[key])):
  for k,(c,text)in enumerate(zip(row,expected)):
   a=K.from_sympy(s.sympify(c,locals={'q':q,'s':z}));b=K.from_sympy(s.sympify(text,locals={'q':q,'s':z}));structural+=int(a!=b);assert not(a-b),('NONZERO_MISMATCH',key,j,k,str(s.factor(K.to_sympy(a-b))),c,text)
print('ALL_FIELD_DIFFERENCES_ZERO','structural_differences',structural,'SECONDS',time.monotonic()-start,flush=True)
