from pathlib import Path
import json,struct,gzip,hashlib,subprocess,sympy as S
k,t=S.symbols('k tau');factors=[S.Poly(S.sympify(x,locals={'k':k,'tau':t}),k,t,domain='ZZ')for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']];helpers=Path('work/7251_batch_inverse_independent_controls.py').read_text();exec(helpers[helpers.index('def encode('):helpers.index('raw=encode(')]);exec(helpers[helpers.index('def decode('):helpers.index('childbytes=')]);cols=[(10,{16:k+2,256:k+t+5}),(11,{16:2*k+1,256:k*k+t+2}),(12,{16:2*k+1,256:k*k+t+2}),(6000,{16:k+t+7,4096:k*k+k+t+3})];raw=encode(cols,3);src=Path('work/7271_auto_source_fixture.bin');src.write_bytes(raw);expected=hashlib.sha256(raw).hexdigest();prefix='work/7271_sampled_auto_control'
with open(prefix+'.txt','w')as log:subprocess.run(['work/7270_sampled_source_fill_R15_batch_prefix',str(src),prefix,'100','-','compact-only','-','auto','-','-','1'],stdout=log,stderr=subprocess.STDOUT,check=True)
report=json.load(open(prefix+'_report.json'));w=json.load(open(prefix+'_auto_unitizer_0_row_witness.json'));assert report['unit_pivots']==1 and report['completion_events']==1 and w['source_classes_sampled']>0
old=decode(raw);new=decode(gzip.open(prefix+'_factorized.bin.gz','rb').read());CpD=decode(gzip.open(prefix+'_op_0_pivot.bin.gz','rb').read());pc=next(iter(CpD));Cp=CpD[pc];row=int(Path(prefix+'_operators.txt').read_text().split()[2]);words=Path(prefix+'_auto_unitizer_0_weights.txt').read_text().split();n=int(words[3]);at=4;combined={}
for _ in range(n):
 key=int(words[at]);q=S.Rational(words[at+1]);e=list(map(int,words[at+2:at+17]));at+=17;alpha=q*S.prod(f.as_expr()**a for f,a in zip(factors,e))
 for ww,N in old[key].items():combined[ww]=combined.get(ww,0)+alpha*N
assert at==len(words)
for ww in set(combined)|set(Cp):assert S.cancel(combined.get(ww,0)-Cp.get(ww,0))==0
for key,col in old.items():
 if key==pc:continue
 lam=col.get(row,0)/Cp[row]
 for ww in set(col)|set(Cp)|set(new.get(key,{})):assert S.cancel(new.get(key,{}).get(ww,0)-col.get(ww,0)+lam*Cp.get(ww,0))==0
with open('work/7271_inverse_control.txt','w')as log:subprocess.run(['work/7250_single_pass_R15_batch_inverse',prefix+'_factorized.bin.gz',prefix,'work/7271_restored_parent.bin.gz','work/7271_inverse_native.json',expected,'1'],stdout=log,stderr=subprocess.STDOUT,check=True)
assert gzip.open('work/7271_restored_parent.bin.gz','rb').read()==raw
r=dict(status='PASS_ACTUAL_AUTO_QQ_COMPLETION_SOURCE_CLASS_SAMPLING_BRANCH_INDEPENDENT_SYMPY_ALL_COLUMN_VALUES_AND_ENTIRE_PARENT_RAW_INVERSE',source_classes_sampled=w['source_classes_sampled'],estimated_global_terms=w['estimated_global_numerator_terms_if_pivoted'],actual_updated_coefficients_ZZ_checked=report['batch_all_actual_Gaussian_ZZ_identities'],all_rational_source_and_target_values_independently_checked=True,entire_parent_bytes_restored=True,scope='Small automatic-search source-fill heuristic control only. Estimate isnotproof; arithmeticandfullinverseareexact.');Path('work/7271_sampled_source_auto_completion_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
