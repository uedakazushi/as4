from pathlib import Path
import sympy as S,json,struct,gzip,subprocess
k,t=S.symbols('k tau');factors=[S.Poly(S.sympify(x,locals={'k':k,'tau':t}),k,t,domain='ZZ')for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']];h=Path('work/7251_batch_inverse_independent_controls.py').read_text();exec(h[h.index('def encode('):h.index('raw=encode(')])
a=k+t;raw=encode([(10,{16:a,256:a*(k+7)}),(11,{16:a*(k+t+5),256:a*(t+9)}),(6000,{16:S.Integer(1),4096:t+11})],2);Path('work/7290_common_nonunit_input.bin').write_bytes(raw);prefix='work/7290_noop_control';exe='work/7288_polynomial_source_shift_noop_guard_R15_batch_prefix'
with open(prefix+'.txt','w')as log:subprocess.run([exe,'work/7290_common_nonunit_input.bin',prefix,'100','-','compact-only','-','auto','-','-','1'],stdout=log,stderr=subprocess.STDOUT,check=True)
r=json.load(open(prefix+'_no_transformation_report.json'));assert r['unit_pivots']==0 and not r['matrix_export_written'];assert not Path(prefix+'_factorized.bin.gz').exists()and not Path(prefix+'_factorized.bin.gz.incomplete').exists()
zero=' '.join(['0']*15);Path('work/7290_duplicate_weights.txt').write_text(f'1\n16 0 2\n10 1 {zero} 1\n10 1 {zero} 1\n')
with open('work/7290_duplicate_weight_rejection.txt','w')as log:p=subprocess.run([exe,'work/7289_reject_input.bin','work/7290_duplicate_rejection','100','-','compact-only','work/7290_duplicate_weights.txt','-','-','-','1'],stdout=log,stderr=subprocess.STDOUT)
assert p.returncode!=0 and 'duplicate original source weight must be aggregated' in Path('work/7290_duplicate_weight_rejection.txt').read_text()
report=dict(status='PASS_NO_TRANSFORMATION_REPORT_WITHOUT_LARGE_MATRIX_EXPORT_AND_DUPLICATE_ORIGINAL_SOURCE_WEIGHT_REJECTION',noop_report=r,duplicate_key_rejected=True,scope='Small runtime control, no ASclassification conclusion.');Path('work/7290_noop_and_duplicate_source_weight_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'])
