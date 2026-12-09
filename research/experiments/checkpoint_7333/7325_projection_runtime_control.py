from pathlib import Path
import json,gzip,struct,hashlib,subprocess
from fractions import Fraction
h=Path('work/7251_batch_inverse_independent_controls.py').read_text();import sympy as S
k,t=S.symbols('k tau');factors=[S.Poly(S.sympify(x,locals={'k':k,'tau':t}),k,t,domain='ZZ')for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']];exec(h[h.index('def encode('):h.index('raw=encode(')])
raw=encode([(10,{16:k+1,256:2*(k+1),4096:k+t}),(6000,{16:k*t+3,256:2*(k*t+3),4096:k+7})],1);Path('work/7325_control_input.bin').write_bytes(raw);zero=' '.join(['0']*15);Path('work/7325_control_unit_relation.txt').write_text(f'1\n2 16\n16 -2 1 {zero}\n256 1 1 {zero}\n');prefix='work/7325_control'
with open(prefix+'.txt','w')as log:subprocess.run(['work/7325_stream_three_unit_row_projection','work/7325_control_input.bin','work/7325_control_unit_relation.txt',prefix,hashlib.sha256(raw).hexdigest()],stdout=log,stderr=subprocess.STDOUT,check=True)
r=json.load(open(prefix+'_report.json'));assert r['actual_target_plus_one_rejections']==1
with open(prefix+'_inverse.txt','w')as log:subprocess.run(['work/7212_inverse_R15_unit_row_projection',prefix+'_factorized.bin.gz','work/7325_control_unit_relation.txt',prefix+'_restored.bin.gz',prefix+'_inverse.json'],stdout=log,stderr=subprocess.STDOUT,check=True)
assert gzip.open(prefix+'_restored.bin.gz','rb').read()==raw;Path('work/7325_projection_runtime_control.json').write_text(json.dumps(dict(status='PASS_STREAM_UNIT_ROW_PROJECTION_ALL_ACTUAL_ZZ_TARGET_PLUS_ONE_AND_WHOLE_PARENT_RAW_SHA_WITH_FULL_PARENT_BYTE_INVERSE',small_control_only=True),indent=2)+'\n');print('PASS_STREAM_PROJECTION_RUNTIME_CONTROL')
