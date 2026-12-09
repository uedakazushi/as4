from pathlib import Path
import os,json,gzip,hashlib,sys,importlib,subprocess
sys.path.insert(0,'work');cache=importlib.import_module('8084_complete_source_compressed_cache_loader')
def run(args,fds=()):
 p=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=60);assert p.returncode==0,(p.stdout,p.stderr);return p

def decoded(fd):
 with cache.alias(fd)as p:return subprocess.check_output(['zstd','-q','-f','-d','-c',p],pass_fds=[fd])
cases=[]
# E28 uses the already independently checked polynomial Cohn unit vector fixture.
p='/tmp/as4-research/8068_zero_aux_entire_auxiliary_source_zero';ref=json.load(open(p+'_E_report.json'));ih=ref['input_raw_sha256'];oh=ref['literal_ops_raw_sha256'];prefix='/tmp/as4-research/8088_compressed_E28'
fd=cache.new_cache();run(['work/8088_protected_source_E_compressed_output',p+'_root.bin.gz',p+'_ops.gz',prefix,ih,oh,f'/proc/self/fd/{fd}'],[fd]);R=json.load(open(prefix+'_report.json'));assert R['output_raw_sha256']==ref['output_raw_sha256']
raw=decoded(fd);assert hashlib.sha256(raw).hexdigest()==R['output_raw_sha256'];cache.seal_and_check(fd,R['output_raw_sha256'],len(raw),'work/8088_E28_seal')
with cache.alias(fd)as out:run(['work/7978_source_E',p+'_root.bin.gz',p+'_ops.gz',out,prefix+'_V',ih,oh,R['output_raw_sha256'],'verify'],[fd])
os.close(fd);fd=cache.new_cache();run(['work/8083_materialize_E28_compressed',p+'_root.bin.gz',p+'_ops.gz',f'/proc/self/fd/{fd}',ih,oh,R['output_raw_sha256'],prefix+'_W.json'],[fd]);assert decoded(fd)==raw;os.close(fd);cases.append(dict(kind='E28',all_canonical_RAW_equal_reference=True,independent_actual_full_output_V=True,actual_compressed_child_deleted_then_fresh_literal_W=True))
old='/tmp/as4-research/7959_codec_multi_source_v2'
for count in [1,2,3]:
 parent=old+('_input.gz'if count==2 else'_extra'+str(count)+'_input.gz');scalar=old+('_donors.gz'if count==2 else'_extra'+str(count)+'_scalars.gz');refprefix=old if count==2 else old+'_extra'+str(count);ref=json.load(open(refprefix+'_report.json'));ih=ref['input_raw_sha256'];sh=hashlib.sha256(gzip.open(scalar,'rb').read()).hexdigest();prefix='/tmp/as4-research/8088_compressed_compound'+str(count)
 fd=cache.new_cache();run(['work/8088_multi_source_unit_compressed_output',parent,scalar,prefix,ih,sh,'10','16',f'/proc/self/fd/{fd}'],[fd]);R=json.load(open(prefix+'_report.json'));assert(R['output_raw_sha256'],R['trace_raw_sha256'])==(ref['output_raw_sha256'],ref['trace_raw_sha256']);raw=decoded(fd);assert hashlib.sha256(raw).hexdigest()==R['output_raw_sha256'];cache.seal_and_check(fd,R['output_raw_sha256'],len(raw),'work/8088_compound'+str(count)+'_seal')
 with cache.alias(fd)as out:run(['work/7958_codec',parent,prefix+'_trace.bin.gz',out,prefix+'_V',ih,R['trace_raw_sha256'],R['output_raw_sha256'],'verify'],[fd])
 os.close(fd);fd=cache.new_cache();run(['work/8083_materialize_trace27_compressed',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_W',ih,R['trace_raw_sha256'],R['output_raw_sha256'],'restore'],[fd]);assert decoded(fd)==raw;os.close(fd);cases.append(dict(kind='G27',donors=count,all_canonical_matrix_and_trace_RAW_equal_reference=True,independent_actual_full_output_ZZ_V=True,actual_compressed_child_deleted_then_fresh_literal_W=True))
Path('work/8088_remaining_compressed_producers_controls.json').write_text(json.dumps(dict(status='PASS_COMPRESSED_E28_AND_MULTI_SOURCE_G27_BYTE_EQUAL_FULL_V_ACTUAL_DELETE_FRESH_W',cases=cases,reference_independent_Sympy_certificates=['work/8068_zero_auxiliary_unit_independent_certificate.json','work/8007_RAW_multi_source_independent_certificate.json']),indent=2)+'\n');print('REMAINING_COMPRESSED_PRODUCERS_CONTROLS_PASS',cases)
