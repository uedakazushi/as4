from pathlib import Path
import json,gzip,hashlib,subprocess,sympy as S
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[:h.index('cols=[')])
source=[(10,{16:k+2,256:k+t,4096:(k+t)/(t-2)}),(11,{16:2*k+1,256:t+1,4096:(k-1)/(k*t)})];alpha={10:S.Rational(2,3)+t*(2*k+1),11:-S.Rational(1,3)-t*(k+2)};raw=encode(source,2);prefix='work/7446_control';Path(prefix+'_frame.bin').write_bytes(raw);weightbytes=encode([(999,alpha)],1);Path(prefix+'_weights.bin.gz').write_bytes(gzip.compress(weightbytes,mtime=0));hh=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();context={};exec(hh[:hh.index("prefix='work/7302")],context);weights=context['decode'](prefix+'_weights.bin.gz')[999];lines=['2']
for key,(q,e,N)in sorted(weights.items()):lines.append(str(key)+' '+str(q)+' '+str(N).replace(' ','')+' '+' '.join(map(str,e)))
Path(prefix+'_weights.txt').write_text('\n'.join(lines)+'\n');Path(prefix+'_words.txt').write_text('3\n16\n256\n4096\n');exe='work/7446_build_exact_virtual_source'
def run(args,log,good=True):
 with open(log,'w')as f:r=subprocess.run(args,stdout=f,stderr=subprocess.STDOUT)
 assert (r.returncode==0)==good,(log,r.returncode)
run([exe,prefix+'_frame.bin',prefix+'_weights.txt','16',prefix+'_words.txt',prefix,hashlib.sha256(raw).hexdigest()],prefix+'.txt');report=json.load(open(prefix+'_report.json'));assert report['all_row_ZZ_identities']==3 and report['real_nonpivot_plusone_rejections']==1;out=context['decode'](prefix+'_virtual_source.bin.gz')[4000000000];expected={}
for w in [16,256,4096]:
 expected[w]=S.cancel(sum(alpha[key]*col.get(w,0)for key,col in source));q,e,N=out[w];expr=S.Rational(q)*S.sympify(str(N).replace('^','**'),locals={'k':k,'tau':t})*S.prod(F.as_expr()**a for F,a in zip(factors,e));assert S.cancel(expr-expected[w])==0
assert expected[16]==1;Path('work/7446_control_virtual_source_Sympy_values.json').write_text(json.dumps({str(w):str(x)for w,x in expected.items()},indent=2)+'\n');negative=[]
for label,frame,sha in [('wrong_SHA',prefix+'_frame.bin','0'*64),('target_role',prefix+'_wrong_roles.bin',None)]:
 if label=='target_role':bad=encode(source,1);Path(frame).write_bytes(bad);sha=hashlib.sha256(bad).hexdigest()
 outpre=prefix+'_reject_'+label;run([exe,frame,prefix+'_weights.txt','16',prefix+'_words.txt',outpre,sha],outpre+'.txt',False);assert not Path(outpre+'_report.json').exists()and not Path(outpre+'_virtual_source.bin.gz').exists();negative.append(label)
for n in [1,8]:
 p=prefix+'_missing_'+str(n)+'.bin.gz';Path(p).write_bytes(gzip.compress(raw,mtime=0)[:-n]);outpre=prefix+'_reject_missing_'+str(n);run([exe,p,prefix+'_weights.txt','16',prefix+'_words.txt',outpre,hashlib.sha256(raw).hexdigest()],outpre+'.txt',False);assert not Path(outpre+'_report.json').exists();negative.append('missing_trailer_'+str(n))
r=dict(status='PASS_VIRTUAL_SOURCE_BUILDER_ALL_VECTOR_VALUES_INDEPENDENT_SYMPY_NONUNIT_WEIGHTS_UNIT_ROW_REAL_NONPIVOT_NEGATIVE_AND_STRICT_ROLE_SHA_TRAILER_FAILURES',source_count=2,logical_rows=3,unit_row=16,all_source_weights_nonconstant=True,negative_controls=negative,scope='Small exact source-vector and input integrity controls. Actual five-source vector remains separate.');Path('work/7446_virtual_source_builder_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],flush=True)
