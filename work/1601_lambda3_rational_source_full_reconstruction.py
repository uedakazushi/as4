import json,sys,time,sympy as s,hashlib
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_finite_three_simple_lambda3_axis_family import build_family
start=time.monotonic();D=build_family(True);K=D['field'];q,t=D['parameters'];loc={'q':q,'s':t};rec=json.loads(Path('work/1323_lambda3_rational_parameter_family_report.json').read_text());checks=0
for row,raw in zip(D['relations_field'],rec['R']):
 for co,text in zip(row,raw):assert not(co-K.from_sympy(s.sympify(text,locals=loc)));checks+=1
for co,text in zip(D['W_field'],sum(rec['W'],[])):assert not(co-K.from_sympy(s.sympify(text,locals=loc)));checks+=1
assert checks==352
Path('work/1601_lambda3_rational_source_full_reconstruction_report.json').write_text(json.dumps({'status':'PASS','scope':'LegacyW/RfixtureexactlymatchesfullprimitivekernelallSchurfiveQand256taupermanentreconstruction.','all_original_coefficient_checks':checks,'source_sha256':hashlib.sha256(Path('work/1323_lambda3_rational_parameter_family_report.json').read_bytes()).hexdigest(),'elapsed_seconds':time.monotonic()-start},indent=2)+'\n');print('FULL_PRIMITIVE_RATIONAL_SOURCE_352_COEFFICIENTS_PASS',time.monotonic()-start,flush=True)
