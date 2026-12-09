from pathlib import Path
import json,gzip,hashlib,subprocess,sympy as S
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[:h.index('cols=[')])
hh=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();context={};exec(hh[:hh.index("prefix='work/7302")],context);decode=context['decode'];fwd='work/7449_stream_redundant_known_unit_source_projection';inv='work/7449_stream_redundant_source_full_inverse';Bfile='work/7446_control_virtual_source.bin.gz';Breport=json.load(open('work/7446_control_report.json'));Bsha=Breport['output_raw_sha256'];B={int(w):S.sympify(x,locals={'k':k,'tau':t})for w,x in json.load(open('work/7446_control_virtual_source_Sympy_values.json')).items()};C1={16:k+2,256:k+t,4096:(k+t)/(t-2)};C2={16:2*k+1,256:t+1,4096:(k-1)/(k*t)};alpha=[S.Rational(2,3)+t*(2*k+1),-S.Rational(1,3)-t*(k+2)];sigma=k*t/(k*k-k*t+2*k+1);T={w:S.cancel(2*C1[w]-3*C2[w]+sigma*B[w])for w in B};controls=[]
def run(args,log,good=True):
 with open(log,'w')as f:r=subprocess.run(args,stdout=f,stderr=subprocess.STDOUT)
 assert (r.returncode==0)==good,(log,r.returncode)
def expr(a):
 q,e,N=a;return S.Rational(q)*S.sympify(str(N).replace('^','**'),locals={'k':k,'tau':t})*S.prod(F.as_expr()**n for F,n in zip(factors,e))
for name,addzero in [('nonunit_weights',False),('retain_zero_source',True)]:
 prefix='work/7450_'+name;cols=[(10,C1),(11,C2)]+([(12,B)]if addzero else[])+[(6000,T),(6001,{})];ns=3 if addzero else 2;raw=encode(cols,ns);Path(prefix+'_parent.bin').write_bytes(raw);run(['work/7422_native_gzip1_literal_copy',prefix+'_parent.bin',prefix+'_parent.bin.gz'],prefix+'_copy.txt');run([fwd,prefix+'_parent.bin.gz',Bfile,'16',prefix,hashlib.sha256(raw).hexdigest(),Bsha],prefix+'.txt');r=json.load(open(prefix+'_report.json'));assert r['sources_stored']==ns and r['actual_target_plusone_rejections']==2 and r['all_original_source_columns_retained_including_zero'];child=decode(prefix+'_factorized.bin.gz');assert set(child)==set(dict(cols))
 for key,col in cols:
  lam=col.get(16,0)
  for w in [16,256,4096]:
   want=S.cancel(col.get(w,0)-lam*B[w]);got=expr(child[key][w])if w in child[key]else S.Integer(0);assert S.cancel(got-want)==0,(name,key,w)
 if addzero:assert child[12]=={} and r['nonzero_sources']==2
 # The reduced witness (2,-3) lifts to the original one (2+sigma*alpha1,-3+sigma*alpha2).
 for w in [16,256,4096]:
  assert S.cancel(T[w]-(2+sigma*alpha[0])*C1[w]-(-3+sigma*alpha[1])*C2[w])==0
  reduced=expr(child[6000][w])if w in child[6000]else 0;v1=expr(child[10][w])if w in child[10]else 0;v2=expr(child[11][w])if w in child[11]else 0;assert S.cancel(reduced-2*v1+3*v2)==0
 run([inv,prefix+'_factorized.bin.gz',Bfile,prefix+'_multipliers.bin.gz','16',prefix+'_restored.bin.gz',prefix+'_inverse.json',r['output_raw_sha256'],Bsha,r['multipliers_raw_sha256']],prefix+'_inverse.txt');assert gzip.open(prefix+'_restored.bin.gz','rb').read()==raw and Path(prefix+'_restored.bin.gz').read_bytes()==Path(prefix+'_parent.bin.gz').read_bytes();controls.append(dict(fixture=name,all_independent_Sympy_transformed_values=True,all_original_keys_retained=True,whole_parent_RAW_gzip1_bytes_equal=True,explicit_reduced_witness_lift_same_ring=True))
base='work/7450_nonunit_weights';r=json.load(open(base+'_report.json'));negative=[]
for label,parentSHA,virtualSHA in [('wrong_parent_SHA','0'*64,Bsha),('wrong_B_SHA',hashlib.sha256(Path(base+'_parent.bin').read_bytes()).hexdigest(),'0'*64)]:
 pre='work/7450_reject_'+label;run([fwd,base+'_parent.bin.gz',Bfile,'16',pre,parentSHA,virtualSHA],pre+'.txt',False);assert not Path(pre+'_report.json').exists();negative.append(label)
for label,childSHA,lambdaSHA in [('wrong_child_SHA','0'*64,r['multipliers_raw_sha256']),('wrong_multiplier_SHA',r['output_raw_sha256'],'0'*64)]:
 pre='work/7450_reject_'+label;run([inv,base+'_factorized.bin.gz',Bfile,base+'_multipliers.bin.gz','16',pre+'.bin.gz',pre+'.json',childSHA,Bsha,lambdaSHA],pre+'.txt',False);assert not Path(pre+'.json').exists();negative.append(label)
for n in [1,8]:
 p='work/7450_missing_parent_'+str(n)+'.bin.gz';Path(p).write_bytes(Path(base+'_parent.bin.gz').read_bytes()[:-n]);pre='work/7450_reject_parent_trailer_'+str(n);run([fwd,p,Bfile,'16',pre,hashlib.sha256(Path(base+'_parent.bin').read_bytes()).hexdigest(),Bsha],pre+'.txt',False);assert not Path(pre+'_report.json').exists()
 p='work/7450_missing_multiplier_'+str(n)+'.bin.gz';Path(p).write_bytes(Path(base+'_multipliers.bin.gz').read_bytes()[:-n]);pre='work/7450_reject_multiplier_trailer_'+str(n);run([inv,base+'_factorized.bin.gz',Bfile,p,'16',pre+'.bin.gz',pre+'.json',r['output_raw_sha256'],Bsha,r['multipliers_raw_sha256']],pre+'.txt',False);assert not Path(pre+'.json').exists();negative.append('strict_parent_and_multiplier_trailer_'+str(n))
bad=encode([(4000000000,{16:k+2,256:t+1})],1);Path('work/7450_nonunit_virtual_source.bin').write_bytes(bad);pre='work/7450_reject_nonunit_virtual_pivot';run([fwd,base+'_parent.bin.gz','work/7450_nonunit_virtual_source.bin','16',pre,hashlib.sha256(Path(base+'_parent.bin').read_bytes()).hexdigest(),hashlib.sha256(bad).hexdigest()],pre+'.txt',False);assert not Path(pre+'_report.json').exists();negative.append('unknown_nonunit_source_pivot_refused')
report=dict(status='PASS_REDUNDANT_KNOWN_UNIT_SOURCE_PROJECTION_ALL_ORIGINAL_SOURCES_INDEPENDENT_SYMPY_GAUSSIAN_WITNESS_LIFT_FULL_PARENT_RAW_GZIP_BYTES_AND_STRICT_FAILURES',controls=controls,negative_controls=negative,all_source_combination_weights_may_be_nonunit=True,zero_source_columns_kept=True,scope='Small exact source-module and byte controls only. Actual5source virtual vector and actual full primary forward/inverse separate.');Path('work/7450_redundant_source_engine_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],flush=True)
