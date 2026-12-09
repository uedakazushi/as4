from pathlib import Path
import json,struct,gzip,hashlib,subprocess,sympy as S
k,t=S.symbols('k tau');factors=[S.Poly(S.sympify(x,locals={'k':k,'tau':t}),k,t,domain='ZZ')for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']]
h=Path('work/7251_batch_inverse_independent_controls.py').read_text();exec(h[h.index('def encode('):h.index('raw=encode(')]);exec(h[h.index('def decode('):h.index('childbytes=')]);results=[]
fixtures=[('high_quotient',[(10,{16:k+t,256:k+t+5}),(11,{16:t*t+t+5,256:k*k+t+2}),(12,{16:(k**4+t**3+5)*(k+t)+(t**4+2)*(t*t+t+5)+1,256:k*k+t*t+3}),(6000,{16:k+t+7,4096:k*k+k+t+3})])]
for name,cols in fixtures:
 raw=encode(cols,len(cols)-1);src=Path('work/7303_'+name+'_input.bin');src.write_bytes(raw);expected=hashlib.sha256(raw).hexdigest();prefix='work/7303_'+name
 with open(prefix+'.txt','w')as log:subprocess.run(['work/7300_polynomial_division_R15_batch_prefix',str(src),prefix,'100','-','compact-only','-','auto','-','-','1'],stdout=log,stderr=subprocess.STDOUT,check=True)
 report=json.load(open(prefix+'_report.json'));assert report['unit_pivots']==1 and report['completion_events']==1
 old=decode(raw);new=decode(gzip.open(prefix+'_factorized.bin.gz','rb').read());CpD=decode(gzip.open(prefix+'_op_0_pivot.bin.gz','rb').read());pc=next(iter(CpD));Cp=CpD[pc];row=int(Path(prefix+'_operators.txt').read_text().split()[2]);words=Path(prefix+'_auto_unitizer_0_weights.txt').read_text().split();n=int(words[3]);at=4;combined={};weights={}
 for _ in range(n):
  key=int(words[at]);q=S.Rational(words[at+1]);e=list(map(int,words[at+2:at+17]));num=S.sympify(words[at+17],locals={'k':k,'tau':t});at+=18;alpha=q*num*S.prod(f.as_expr()**a for f,a in zip(factors,e));assert key not in weights;weights[key]=alpha
  for ww,N in old[key].items():combined[ww]=combined.get(ww,0)+alpha*N
 assert at==len(words)
 for ww in set(combined)|set(Cp):assert S.cancel(combined.get(ww,0)-Cp.get(ww,0))==0
 for key,col in old.items():
  if key==pc:continue
  lam=col.get(row,0)/Cp[row]
  for ww in set(col)|set(Cp)|set(new.get(key,{})):assert S.cancel(new.get(key,{}).get(ww,0)-col.get(ww,0)+lam*Cp.get(ww,0))==0
 with open(prefix+'_inverse.txt','w')as log:subprocess.run(['work/7250_single_pass_R15_batch_inverse',prefix+'_factorized.bin.gz',prefix,prefix+'_restored.bin.gz',prefix+'_inverse.json',expected,'1'],stdout=log,stderr=subprocess.STDOUT,check=True)
 assert gzip.open(prefix+'_restored.bin.gz','rb').read()==raw
 witness=json.load(open(prefix+'_auto_unitizer_0_row_witness.json'))['witness'];results.append(dict(fixture=name,all_values_Sympy_verified=True,full_parent_raw_bytes_restored=True,weights={str(j):str(a)for j,a in weights.items()},nonunit_other_used=any(not x['known_unit']for x in witness['weights']),source_span_destination_known_unit=next(x['known_unit']for x in witness['weights']if x['source_key']==pc)))
assert any(r['nonunit_other_used']for r in results);assert json.load(open('work/7303_high_quotient_division_search_diagnostics.json'))['known_unit_remainders_found']>0;assert len(results[0]['weights'])==3
# Force two nonunit weights, whose row combination is still 1, so that only
# the determinant guard can reject the operation. k+tau vanishes at a point
# where all 15 declared factors remain nonzero.
raw=encode([(10,{16:k+t+2,256:k+7}),(11,{16:k+t+3,256:t+9}),(6000,{16:k+8,4096:t+11})],2)
Path('work/7303_reject_input.bin').write_bytes(raw)
# Their difference is -1. Multiplying both by k+tau would yield a nonunit row,
# so use independent nonunit weights a and 1-a with equal row 1; native input
# itself may contain unit entries for this forced determinant control.
raw=encode([(10,{16:S.Integer(1),256:k+7}),(11,{16:S.Integer(1),256:t+9}),(6000,{16:k+8,4096:t+11})],2);Path('work/7303_reject_input.bin').write_bytes(raw)
a=k+t;zero=' '.join(['0']*15)
Path('work/7303_nonunit_destination_weights.txt').write_text(f'1\n16 0 2\n10 1 {zero} k+tau\n11 1 {zero} -k-tau+1\n')
with open('work/7303_nonunit_destination_rejection.txt','w')as log:p=subprocess.run(['work/7300_polynomial_division_R15_batch_prefix','work/7303_reject_input.bin','work/7303_reject_nonunit_destination','100','-','compact-only','work/7303_nonunit_destination_weights.txt','-','-','-','1'],stdout=log,stderr=subprocess.STDOUT)
assert p.returncode!=0 and 'replacement determinant not known unit' in Path('work/7303_nonunit_destination_rejection.txt').read_text()
r=dict(status='PASS_HIGH_DEGREE_POLYNOMIAL_DIVISION_AUTOMATIC_SOURCE_COMPLETION_ALL_VALUES_SYMPY_ENTIRE_PARENT_RAW_INVERSE_AND_NONUNIT_DESTINATION_REJECTION',fixtures=results,nonunit_destination_rejected_despite_actual_unit_row_combination=True,scope='Small independent controls. Real large matrix execution not yet run.');Path('work/7303_polynomial_shift_independent_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
