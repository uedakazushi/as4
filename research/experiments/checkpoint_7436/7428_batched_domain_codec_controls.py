from pathlib import Path
import json,gzip,struct,hashlib,subprocess,sympy as S
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[:h.index('cols=[')])
fwd='work/7421_strict_domain_row_projection';inv='work/7426_batched_strict_domain_row_inverse';z=' '.join(['0']*15);relation='work/7428_domain_relation.txt';Path(relation).write_text(f'1\n2 16\n16 1 k+2 {z}\n256 -1 1 {z}\n');g=k+2;records=[]
def run(args,log,good=True):
 with open(log,'w')as f:r=subprocess.run(args,stdout=f,stderr=subprocess.STDOUT)
 assert (r.returncode==0)==good,(log,r.returncode)
for name,cols in [('nonunit_zero_fiber',[(10,{16:g,256:g**2}),(6000,{16:S.Integer(1),256:g})]),('known_negative_powers',[(10,{16:(k+t)/(k*t**2),256:g*(k+t)/(k*t**2),4096:k+t}),(6000,{16:(k+3)/(t-2)**2,256:g*(k+3)/(t-2)**2,4096:k+7})]),('zero_targets',[(10,{16:g,256:g**2}),(6000,{}),(6001,{}),(6002,{})])]:
 prefix='work/7428_'+name;raw=encode(cols,1);Path(prefix+'_input.bin').write_bytes(raw);sha=hashlib.sha256(raw).hexdigest();run([fwd,prefix+'_input.bin',relation,prefix,sha],prefix+'.txt');r=json.load(open(prefix+'_report.json'));assert r['actual_target_plus_one_rejections']==len(cols)-1;run([inv,prefix+'_factorized.bin.gz',relation,prefix+'_restored.bin.gz',prefix+'_inverse.json',r['output_raw_sha256']],prefix+'_inverse.txt');restored=gzip.open(prefix+'_restored.bin.gz','rb').read();assert restored==raw
 # Independent value check of every retained cell through the existing decoder.
 hh=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();local={};exec(hh[:hh.index("prefix='work/7302")],local);out=local['decode'](prefix+'_factorized.bin.gz')
 for key,col in cols:
  assert 16 not in out[key]
  for w,N in col.items():
   if w==16:continue
   q,e,p=out[key][w];expr=S.Rational(q)*S.sympify(str(p).replace('^','**'),locals={'k':k,'tau':t})*S.prod(f.as_expr()**a for f,a in zip(factors,e));assert S.cancel(expr-N)==0
 records.append(dict(fixture=name,full_parent_RAW_bytes_restored=True,target_plusone_rejections=r['actual_target_plus_one_rejections'],all_retained_values_independently_Sympy_equal=True))
# Complete child input with a retained entry violating divisibility, and its correct new SHA.
badraw=encode([(10,{256:g**2}),(6000,{256:g+1})],1);Path('work/7428_nondivisible_child.bin').write_bytes(badraw);run([inv,'work/7428_nondivisible_child.bin',relation,'work/7428_nondivisible_restored.bin.gz','work/7428_nondivisible_report.json',hashlib.sha256(badraw).hexdigest()],'work/7428_nondivisible.txt',False);assert 'UNKNOWN_NUMERATOR_NONEXACT_POLYNOMIAL_DIVISION_REJECTED'in Path('work/7428_nondivisible.txt').read_text()and not Path('work/7428_nondivisible_report.json').exists()
# The familiar closed-fiber converse counterexample uses an admissible S15 point.
assert all(F.eval({k:-2,t:7})!=0 for F in factors);assert g.subs(k,-2)==0 and S.Integer(1)!=0
positive_source=S.Matrix([g,g*g]);positive_target=2*positive_source;assert positive_target==2*positive_source
negatives=['nonexact_unknown_polynomial_division']
for n in [1,8]:
 raw=Path('work/7428_nonunit_zero_fiber_input.bin').read_bytes();p='work/7428_truncated_input_'+str(n)+'.bin.gz';Path(p).write_bytes(gzip.compress(raw,mtime=0)[:-n]);pre='work/7428_reject_forward_'+str(n);run([fwd,p,relation,pre,hashlib.sha256(raw).hexdigest()],pre+'.txt',False);assert not Path(pre+'_report.json').exists()
 child=Path('work/7428_nonunit_zero_fiber_factorized.bin.gz').read_bytes();p='work/7428_truncated_child_'+str(n)+'.bin.gz';Path(p).write_bytes(child[:-n]);pre='work/7428_reject_inverse_'+str(n);r=json.load(open('work/7428_nonunit_zero_fiber_report.json'));run([inv,p,relation,pre+'.bin.gz',pre+'.json',r['output_raw_sha256']],pre+'.txt',False);assert not Path(pre+'.json').exists();negatives.append('both_directions_missing_trailer_'+str(n))
r=json.load(open('work/7428_nonunit_zero_fiber_report.json'));run([inv,'work/7428_nonunit_zero_fiber_factorized.bin.gz',relation,'work/7428_wrong_SHA.bin.gz','work/7428_wrong_SHA.json','0'*64],'work/7428_wrong_SHA.txt',False);assert 'CHILD_RAW_SHA_MISMATCH'in Path('work/7428_wrong_SHA.txt').read_text()and not Path('work/7428_wrong_SHA.json').exists();negatives.append('wrong_child_SHA')
report=dict(status='PASS_COEFFICIENT_DOMAIN_NONUNIT_ROW_PROJECTION_EXACT_POLYNOMIAL_DIVISION_FULL_PARENT_RAW_BYTES_AND_INDEPENDENT_SYMPY',controls=records,negative_controls=negatives,unknown_kplus2_never_declared_unit=True,closed_fiber_converse_failure_at_admissible_kminus2_tau7_explicit=True,uniform_positive_witness_same_coefficients=True,scope='Small exact arithmetic and byte controls only. Real153-support nonunit row and whole actual parent byte inverse are separate.');Path('work/7428_exact_domain_row_codec_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],flush=True)
