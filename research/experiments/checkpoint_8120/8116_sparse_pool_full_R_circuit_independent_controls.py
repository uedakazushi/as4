from pathlib import Path
import json,sys,importlib,subprocess,gzip,hashlib,struct,sympy as S,os
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
sys.path.insert(0,'work');compiler=importlib.import_module('8115_sparse_pool_R_circuit_compiler')
base='/tmp/as4-research/8116_sparse_pool_v3';C={20:{16:S.Integer(1),64:k+7,256:S.Integer(5)},30:{16:S.Integer(1),64:k+8,256:t+8},40:{256:S.Integer(1)},50:{16:t+7,64:k*k+1,256:S.Integer(2)}};weights=[(2,3),(-k,t-2),(7,-k*t)]
for key,(a,b)in zip([6000,6001,6002],weights):C[key]={w:S.expand(a*C[20].get(w,0)+b*C[30].get(w,0))for w in [16,64,256]}
fullraw=matrix(C,4);fullsha=save(base+'_full_input.gz',fullraw);selected={key:{w:v for w,v in C[key].items()if w in [16,64]}for key in [20,30,6000,6001,6002]};poolraw=matrix(selected,2);poolsha=save(base+'_pool_root.gz',poolraw)
fullledger=dict(full_parent_raw_sha256=fullsha,projected_root_raw_sha256=fullsha,active_raw_sha256=fullsha,initial_keys=list(C),targets=3,cycles=[]);Path(base+'_full_ledger.json').write_text(json.dumps(fullledger))
# Existing actual-output producer and independent V/W verify the subset module itself.
prefix=base+'_two_G';fd=os.memfd_create('as4_toy_pool_output',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
def run(args,fds=(),ok=True):
 p=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=60);assert(p.returncode==0)==ok,(args,p.stdout,p.stderr);return p
run(['work/7997_raw_unit_producer',base+'_pool_root.gz',prefix,poolsha,'2','32','120',f'/proc/self/fd/{fd}'],[fd]);R=json.load(open(prefix+'_report.json'));assert R['completed_steps']==2 and R['all_targets_zero'];raw=os.pread(fd,os.fstat(fd).st_size,0);assert hashlib.sha256(raw).hexdigest()==R['output_raw_sha256']
run(['work/7986_codec',base+'_pool_root.gz',prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_V',poolsha,R['trace_raw_sha256'],R['output_raw_sha256'],'verify'],[fd]);os.close(fd);fd=os.memfd_create('as4_toy_pool_fresh_W',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
run(['work/7995_materialize_trace24_RAW',base+'_pool_root.gz',prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_W',poolsha,R['trace_raw_sha256'],R['output_raw_sha256'],'restore'],[fd]);assert os.pread(fd,os.fstat(fd).st_size,0)==raw;os.close(fd)
cycle=dict(input_raw_sha256=poolsha,output_raw_sha256=R['output_raw_sha256'],literal_trace_file=prefix+'_trace.bin.gz',literal_trace_raw_sha256=R['trace_raw_sha256'],completed_steps=2)
ledger=dict(full_parent_raw_sha256=fullsha,projected_root_raw_sha256=poolsha,active_raw_sha256=R['output_raw_sha256'],initial_keys=list(selected),targets=3,cycles=[cycle]);Path(base+'_pool_ledger.json').write_text(json.dumps(ledger))
report=compiler.compile_sparse_pool(base+'_full_ledger.json',base+'_pool_ledger.json',base+'_full_circuit.gz');assert len(report['pool_retired_pivots_retained_as_global_sources'])==2 and report['pooled_multi_pivot_source_flushes']>=1
run(['work/7947_verify_full_target_R_linear_circuit',base+'_full_input.gz',base+'_full_circuit.gz','work/8116_positive_full_R',fullsha,report['circuit_raw_sha256']]);V=json.load(open('work/8116_positive_full_R.json'));assert V['all_full_original_targets_zero']and V['original_word_rows']==3 and V['targets']==3
# Independent symbolic replay of all emitted circuit instructions over all 3 rows.
r=compiler.Reader(gzip.open(base+'_full_circuit.gz','rb').read());assert(r.u32(),r.u32(),r.u32())==(0x41533457,31,21);ns,nt=r.u32(),r.u32();assert r.text()==fullsha;assert[r.u32()for _ in range(ns+nt)]==list(C);state={key:dict(v)for key,v in C.items()};identities=0;types=[]
def coefficient():
 assert r.u64()==0;q=S.Rational(r.text());e=struct.unpack('<21q',r.get(168));N=0
 for _ in range(r.u32()):ex=r.u32();N+=S.Integer(r.text())*k**(ex&255)*t**(ex>>8)
 return q*N*S.prod(f**v for f,v in zip(SF,e))
for _ in range(r.u32()):
 typ,key,n=r.u32(),r.u32(),r.u32();types.append(typ);W={}
 for _ in range(n):b=r.u32();W[b]=coefficient()
 assert typ in [1,3]
 for w in [16,64,256]:state[key][w]=S.cancel(state[key].get(w,0)-sum(a*state[b].get(w,0)for b,a in W.items()));identities+=1
assert all(state[key].get(w,0)==0 for key in [6000,6001,6002]for w in [16,64,256]);assert r.u32()==2**32-1 and r.text()=='all_full_actual_targets_must_be_zero'and r.p==len(r.b)
# Same projected pool success, but a changed omitted original target coordinate.
bad={key:dict(v)for key,v in C.items()};bad[6001][256]+=1;badsha=save(base+'_bad_full_input.gz',matrix(bad,4));F=dict(fullledger);F.update(full_parent_raw_sha256=badsha,projected_root_raw_sha256=badsha,active_raw_sha256=badsha);Path(base+'_bad_full_ledger.json').write_text(json.dumps(F));L=dict(ledger);L['full_parent_raw_sha256']=badsha;Path(base+'_bad_pool_ledger.json').write_text(json.dumps(L))
B=compiler.compile_sparse_pool(base+'_bad_full_ledger.json',base+'_bad_pool_ledger.json',base+'_bad_full_circuit.gz');run(['work/7947_verify_full_target_R_linear_circuit',base+'_bad_full_input.gz',base+'_bad_full_circuit.gz','work/8116_negative_omitted_target',badsha,B['circuit_raw_sha256']],ok=False);N=json.load(open('work/8116_negative_omitted_target.json'));assert not N['all_full_original_targets_zero']and N['first_bad_word']==256
# A target or a source absent from the working subset cannot silently be a donor.
negative=[]
for donor in [6000,40]:
 raw=struct.pack('<III',0x41533445,28,21)+txt(poolsha)+struct.pack('<IIII',1,20,1,donor)+item(0,1)+struct.pack('<I',2**32-1)+txt('protected_source_donors_only');path=base+'_bad_donor'+str(donor)+'.gz';sha=save(path,raw);L=dict(ledger);L.update(active_raw_sha256='0'*64,cycles=[dict(input_raw_sha256=poolsha,output_raw_sha256='0'*64,literal_trace_file=path,literal_trace_raw_sha256=sha,completed_steps=0)]);lp=base+'_bad_donor'+str(donor)+'.json';Path(lp).write_text(json.dumps(L))
 try:compiler.compile_sparse_pool(base+'_full_ledger.json',lp,base+'_bad_donor_circuit.gz')
 except AssertionError:pass
 else:raise AssertionError('invalid pool donor accepted')
 negative.append(donor)
Path('work/8116_sparse_pool_circuit_controls.json').write_text(json.dumps(dict(status='PASS_SPARSE_POOL_LAZY_FROZEN_PIVOT_CIRCUIT_ORIGINAL_FULL_TARGET_NATIVE_AND_INDEPENDENT_SYMPY_ALL_ROWS',working_subset_sources=2,full_original_sources=4,working_projected_rows=2,full_original_rows=3,actual_subset_P_native_V_actual_delete_fresh_W=True,pool_unit_steps=2,retired_pool_pivots_retained_in_full_R_circuit=True,source_update_lazily_flushed_before_later_pivot=True,independent_Sympy_full_coordinate_updates=identities,full_native_all_three_targets_zero=True,changed_omitted_original_target_rejected_despite_identical_successful_pool_trace=True,invalid_donor_keys_rejected=negative,full_source_module_equality_not_assumed=True,actual_large_sparse_pool_not_yet_created=True),indent=2)+'\n');print('SPARSE_POOL_FULL_R_CIRCUIT_CONTROLS_PASS',identities)
