from pathlib import Path
import os,gzip,hashlib,json,subprocess,importlib.util,struct
sp=importlib.util.spec_from_file_location('compiler','work/7953_compile_discovery_traces_to_full_R_circuit.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
prefix='/tmp/as4-research/8035_polynomial_weights_native';R=json.load(open(prefix+'_report.json'));parent='/tmp/as4-research/8035_polynomial_weights_root_matrix.bin.gz'
raw=gzip.open(prefix+'_trace.bin.gz','rb').read();r=m.Reader(raw);assert r.u32()==0x41533454 and r.u32()==27
ns,nt=r.u32(),r.u32();assert r.text()==R['input_raw_sha256']
for _ in range(ns+nt):r.u32()
assert r.u32()==3;r.u32();r.u64();assert r.u32()==1;r.u32();assert r.u64()==0;r.text();r.get(168);assert r.u32()==3;r.u32();n=r.u32();pos=r.p;co=int(r.get(n))
replacement=str(co-1 if co==-1 else co+1).encode()
assert int(replacement)!=0
bad=raw[:pos-4]+struct.pack('<I',len(replacement))+replacement+raw[pos+n:];path='/tmp/as4-research/8038_nonunit_donor_changed_fresh_hash.gz';Path(path).write_bytes(gzip.compress(bad,mtime=0));newsha=hashlib.sha256(bad).hexdigest()
fd=os.memfd_create('as4_polynomial_donor_negative',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
q=subprocess.run(['work/8006_native',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}','work/8038_good_reconstruction',R['input_raw_sha256'],R['trace_raw_sha256'],R['output_raw_sha256'],'restore'],pass_fds=[fd],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr)
q=subprocess.run(['work/7958_codec',parent,path,f'/proc/self/fd/{fd}','work/8038_fresh_trace_hash_rejection',R['input_raw_sha256'],newsha,R['output_raw_sha256'],'verify'],pass_fds=[fd],capture_output=True,text=True);os.close(fd)
assert q.returncode!=0 and 'actual A-minus-lambda-B integer identity' in q.stderr,(q.stdout,q.stderr)
Path('work/8038_nonunit_donor_fresh_hash_rejection.json').write_text(json.dumps(dict(status='PASS_CHANGED_NONUNIT_DONOR_POLYNOMIAL_WITH_VALID_FRESH_TRACE_HASH_REJECTED',original_trace_raw_sha256=R['trace_raw_sha256'],changed_trace_raw_sha256=newsha,actual_verified_output_reconstructed=True,failure=q.stderr.strip(),rejection_is_actual_algebraic_identity_not_stale_hash=True),indent=2)+'\n')
print('NONUNIT_DONOR_FRESH_TRACE_HASH_REJECTED',q.stderr.strip())
