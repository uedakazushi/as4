from pathlib import Path
import json,gzip,hashlib,subprocess,sympy as S
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[:h.index('cols=[')])
words=[256,4096,65536,1048576,16777216,268435456,4294967296,68719476736];primes=[3,5,7,11,13,17,19,23];g=k+2;alpha={w:S.Rational(i+1,primes[i])*k**(i%4-2)*t**(i%3-1)*(t-2)**((i+1)%3-1)*(k+t+i+1)for i,w in enumerate(words)};cols=[]
for key,shift in [(10,1),(6000,3)]:
 b={w:(k+shift*i+2)/(t-4)**(i%2)/(k+1)**((i+shift)%2)for i,w in enumerate(words)};col={w:S.cancel(g*b[w])for w in words};col[16]=S.cancel(sum(alpha[w]*b[w]for w in words));assert S.cancel(g*col[16]-sum(alpha[w]*col[w]for w in words))==0;cols.append((key,col))
cols.append((6001,{}));raw=encode(cols,1);prefix='work/7428_multiterm';Path(prefix+'_input.bin').write_bytes(raw)
weights=encode([(999,{16:g,**{w:-alpha[w]for w in words}})],1);Path(prefix+'_weights.bin.gz').write_bytes(gzip.compress(weights,mtime=0));hh=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();context={};exec(hh[:hh.index("prefix='work/7302")],context);decoded=context['decode'](prefix+'_weights.bin.gz')[999];lines=['1','9 16']
for w,(q,e,N)in sorted(decoded.items()):lines.append(str(w)+' '+str(q)+' '+str(N).replace(' ','')+' '+' '.join(map(str,e)))
relation=prefix+'_relations.txt';Path(relation).write_text('\n'.join(lines)+'\n')
def run(args,log):
 with open(log,'w')as f:subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,check=True)
run(['work/7422_native_gzip1_literal_copy',prefix+'_input.bin',prefix+'_input.bin.gz'],prefix+'_copy.txt');run(['work/7421_strict_domain_row_projection',prefix+'_input.bin.gz',relation,prefix,hashlib.sha256(raw).hexdigest()],prefix+'.txt');r=json.load(open(prefix+'_report.json'));assert r['actual_target_plus_one_rejections']==2
for label,exe in [('sequential','work/7421_strict_exact_domain_row_inverse'),('batched','work/7426_batched_strict_domain_row_inverse')]:
 run([exe,prefix+'_factorized.bin.gz',relation,prefix+'_'+label+'_restored.bin.gz',prefix+'_'+label+'_inverse.json',r['output_raw_sha256']],prefix+'_'+label+'.txt');assert gzip.open(prefix+'_'+label+'_restored.bin.gz','rb').read()==raw;assert Path(prefix+'_'+label+'_restored.bin.gz').read_bytes()==Path(prefix+'_input.bin.gz').read_bytes()
report=dict(status='PASS_EIGHT_RETAINED_TERM_BATCH_SUM_VERSUS_SEQUENTIAL_FULL_PARENT_RAW_GZIP_BYTES_AND_INDEPENDENT_SYMPY_NONUNIT_RELATION',rational_denominator_primes=primes,positive_negative_known_factor_powers=True,retained_terms=8,nonunit_divisor='k+2',zero_target_plusone_rejection_included=True,scope='Small independent multivariate arithmetic, zero-target and full gzip byte comparison only. Real full parent inverse separate.');Path(prefix+'_independent_control.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],flush=True)
