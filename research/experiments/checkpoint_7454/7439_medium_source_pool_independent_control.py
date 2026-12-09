from pathlib import Path
import json,subprocess,hashlib,sympy as S
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[:h.index('cols=[')])
cols=[(10,{16:k+2,256:k+t}),(11,{16:2*k+1,256:k+t+1}),(12,{16:5*(k+2)/k,256:(k+t)/(t-2)}),(6000,{16:S.Integer(1),4096:S.Integer(1)})];raw=encode(cols,3);Path('work/7439_control.bin').write_bytes(raw)
with open('work/7439_control.txt','w')as f:subprocess.run(['work/7439_stream_medium_source_row_ideal_pools','work/7439_control.bin','work/7439_control.json',hashlib.sha256(raw).hexdigest()],stdout=f,stderr=subprocess.STDOUT,check=True)
d=json.load(open('work/7439_control.json'));assert d['all_source_known_unit_entries']==0 and d['rows']==3;pool={x['row']:x['entries']for x in d['pools']};assert not pool[4096]and len(pool[16])==len(pool[256])==2
for row,entries in pool.items():
 for x in entries:
  value=S.Rational(x['q'])*S.sympify(x['N'].replace('^','**'),locals={'k':k,'tau':t})*S.prod(F.as_expr()**e for F,e in zip(factors,x['known_factor_powers']));original=dict(cols)[x['source_key']][row];assert S.cancel(value-original)==0
Path('work/7439_source_pool_control.json').write_text(json.dumps(dict(status='PASS_SOURCE_ONLY_ROW_POOLS_INDEPENDENT_SYMPY_VALUES_DUPLICATE_UNKNOWN_IDEAL_GENERATORS_AND_TARGET_ONLY_ROW',target_known_unit_not_used_as_source=True,full_input_RAW_SHA=True),indent=2)+'\n');print('PASS_ROW_SOURCE_POOL_CONTROL',flush=True)
